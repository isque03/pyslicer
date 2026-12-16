"""CLI entry point for pyslicer."""

import argparse
import logging
import sys
from operator import attrgetter

from pyslicer import clipper_ops
from pyslicer.config import (
    apply_settings_to_model,
    canonicalize_config,
    load_layered_config,
    parse_config_paths,
    validate_config,
    validate_model_settings,
)
from pyslicer.geometry.contour import Contour
from pyslicer.limits import require_distinct_paths
from pyslicer.printers import list_printers, load_printer_profile
from pyslicer.mesh import Model, read_file
from pyslicer.mesh.placement import place_on_bed
from pyslicer.slicing import slice_model
from pyslicer.slicing.support import build_supports
from pyslicer.slicing.skirt import build_skirt
from pyslicer.slicing.solid import build_infill
from pyslicer.timer import Timer

# Seeded for every CLI run so --config and no-config share the same baseline.
_CLI_HISTORICAL_DEFAULTS = {
    "perimeters_only": False,
    "append_perimeters": False,
    "perimeter_overlap_percent": 1.0,
    "number_perimeters": 3,
    "filament_diameter": 1.75,
    "layerHeight": 0.1,
}

_CLI_SETTING_DESTS = frozenset(
    {
        "perimeters_only",
        "append_perimeters",
        "perimeter_overlap_percent",
        "num_perimeters",
        "filament_diameter",
        "layer_height",
        "outer_speed",
        "inner_speed",
        "infill_speed",
        "max_corner_speed",
        "max_accel",
        "max_jerk",
        "min_corner_angle",
        "support_enable",
        "support_angle",
        "support_pattern",
        "support_density",
        "support_interface_layers",
        "support_z_gap",
        "support_xy_gap",
        "support_build_plate_only",
        "support_bridge_length",
    }
)


class _ListPrinters(argparse.Action):
    def __call__(self, parser, namespace, values, option_string=None):
        for name in list_printers():
            print(name)
        parser.exit()


def _add_support_arguments(parser):
    group = parser.add_argument_group("supports")
    group.add_argument(
        "--supports", dest="support_enable", action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS, help="Generate supports under overhangs and islands.",
    )
    group.add_argument(
        "--support-build-plate-only", dest="support_build_plate_only",
        action=argparse.BooleanOptionalAction, default=argparse.SUPPRESS,
        help="Only support from the bed, never from the model.",
    )
    group.add_argument(
        "--support-pattern", dest="support_pattern", choices=["lines", "grid"],
        default=argparse.SUPPRESS, help="Support infill pattern.",
    )
    for flag, kind, text in (
        ("angle", float, "Support overhangs steeper than this (deg from vertical)."),
        ("density", float, "Support infill density, 0-1."),
        ("interface-layers", int, "Dense interface layers under overhangs."),
        ("z-gap", float, "Gap between support and overhang (mm)."),
        ("xy-gap", float, "Clearance between support and model (mm)."),
        ("bridge-length", float, "Longest span printed as a bridge, not supported (mm)."),
    ):
        group.add_argument(
            f"--support-{flag}", dest="support_" + flag.replace("-", "_"),
            type=kind, default=argparse.SUPPRESS, help=text,
        )


def build_arg_parser():
    parser = argparse.ArgumentParser(
        description="An STL slicer for producing 3D printer gcode."
    )
    parser.add_argument("stl", help="STL file to be sliced.")
    parser.add_argument("output", help="Output path for generated gcode.")
    parser.add_argument(
        "--printer",
        metavar="NAME",
        help="Built-in printer profile (see --list-printers). Applied before --config.",
    )
    parser.add_argument(
        "--list-printers",
        action=_ListPrinters,
        nargs=0,
        help="List built-in printer profiles and exit.",
    )
    parser.add_argument(
        "--config",
        metavar="PATHS",
        help=(
            "Comma-separated YAML config files, layered left-to-right "
            "(later files override earlier). CLI flags always win."
        ),
    )
    parser.add_argument(
        "-p",
        "--perimeters-only",
        "--perimeters_only",
        dest="perimeters_only",
        help="Generate only perimeters, no infill.",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-a",
        "--append-perimeters",
        "--append_perimeters",
        dest="append_perimeters",
        help="Include original stl perimeters with no offsetting in the output.",
        action=argparse.BooleanOptionalAction,
        default=argparse.SUPPRESS,
    )
    parser.add_argument("-v", "--verbose", help="Be verbose.", action="store_true")
    parser.add_argument(
        "-o",
        "--perimeter_overlap_percent",
        help="Percent overlap between perimeters. Smaller results in more overlap.",
        type=float,
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-n",
        "--num-perimeters",
        help="Minimum number of perimeters.",
        type=int,
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-d",
        "--filament-diameter",
        help="Measured diameter of filament to at least two decimal places.",
        type=float,
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "-l",
        "--layer-height",
        help="Slicing layer height",
        type=float,
        default=argparse.SUPPRESS,
    )
    parser.add_argument(
        "--outer-speed",
        type=float,
        default=argparse.SUPPRESS,
        help="Outer perimeter print speed (mm/s).",
    )
    parser.add_argument(
        "--inner-speed",
        type=float,
        default=argparse.SUPPRESS,
        help="Inner perimeter print speed (mm/s).",
    )
    parser.add_argument(
        "--infill-speed",
        type=float,
        default=argparse.SUPPRESS,
        help="Infill print speed (mm/s).",
    )
    parser.add_argument(
        "--max-corner-speed",
        type=float,
        default=argparse.SUPPRESS,
        help="Max speed at a 90° corner (mm/s).",
    )
    parser.add_argument(
        "--max-accel",
        type=float,
        default=argparse.SUPPRESS,
        help="Max print acceleration for feed planning (mm/s²).",
    )
    parser.add_argument(
        "--max-jerk",
        type=float,
        default=argparse.SUPPRESS,
        help="Max corner speed change Δv for feed planning (mm/s).",
    )
    parser.add_argument(
        "--min-corner-angle",
        type=float,
        default=argparse.SUPPRESS,
        help="Min turn angle (deg) before accel/jerk caps apply.",
    )
    _add_support_arguments(parser)
    parser.add_argument(
        "--report",
        metavar="PATH",
        help="Also write a JSON report of print-readiness warnings (code, cause, fix) to this path.",
    )
    parser.add_argument(
        "--html-preview",
        metavar="PATH",
        help="Also write an HTML toolpath preview to this path.",
    )
    return parser


def _cli_overrides_to_model_settings(args) -> dict:
    """Map explicitly passed CLI flags to Model-native settings."""
    raw = {k: v for k, v in vars(args).items() if k in _CLI_SETTING_DESTS}
    # Dest names match YAML keys (num_perimeters, layer_height, outer_speed, …).
    validate_config(raw, source="CLI flags")
    return canonicalize_config(raw)


def configure_model(args) -> Model:
    """Build a Model with CLI historical defaults → YAML layers → CLI overrides."""
    model = Model()
    apply_settings_to_model(model, _CLI_HISTORICAL_DEFAULTS)
    printer = getattr(args, "printer", None)
    if printer:
        apply_settings_to_model(model, load_printer_profile(printer))
    config_arg = getattr(args, "config", None)
    if config_arg:
        paths = parse_config_paths(config_arg)
        apply_settings_to_model(model, load_layered_config(paths))
    apply_settings_to_model(model, _cli_overrides_to_model_settings(args))
    validate_model_settings(model)
    return model


def _compute_roofs_and_overhangs(layers):
    for layer_num in range(1, len(layers)):
        zcur = layers[layer_num].z
        if not layers[layer_num].perimeters:
            continue
        current = [c.to_path() for c in layers[layer_num].perimeters[-1]]
        previous = []
        if layers[layer_num - 1].perimeters:
            previous = [
                c.to_path()
                for c in layers[layer_num - 1].perimeters[-1]
                if c.is_closed()
            ]
        nxt = []
        if layer_num < len(layers) - 2 and layers[layer_num + 1].perimeters:
            nxt = [c.to_path() for c in layers[layer_num + 1].perimeters[-1]]

        roofs = clipper_ops.difference_polygons(previous, current)
        for poly in roofs:
            layers[layer_num - 1].roofs.append(Contour.from_path(poly, zcur))

        previous_minus_roof = clipper_ops.difference_polygons(previous, roofs)
        for poly in previous_minus_roof:
            layers[layer_num - 1].normalInfill.append(Contour.from_path(poly, zcur))

        overhang = clipper_ops.difference_polygons(nxt, current)
        for poly in overhang:
            if layer_num + 1 < len(layers):
                layers[layer_num + 1].overhang.append(Contour.from_path(poly, zcur))


def _check_output_paths(args):
    outputs = [args.output]
    if args.html_preview:
        outputs.append(args.html_preview)
    if args.report:
        outputs.append(args.report)
    require_distinct_paths(args.stl, *outputs)
    config_arg = getattr(args, "config", None)
    if config_arg:
        for path in parse_config_paths(config_arg):
            require_distinct_paths(path, *outputs)


def run(args):
    _check_output_paths(args)
    model = configure_model(args)
    try:
        _slice_and_write(args, model)
    except ValueError as exc:
        if args.report:
            from pyslicer.report import failure_report, write_report

            write_report(args.report, failure_report(model, exc))
        raise


def _slice_and_write(args, model):
    logger = logging.getLogger()
    ch = logging.StreamHandler(sys.stdout)
    level = logger.level
    logger.addHandler(ch)
    logger.setLevel(logging.DEBUG if args.verbose else logging.INFO)
    try:
        _slice_and_write_logged(args, model, logger)
    finally:  # library callers (slice_file) must not accumulate handlers
        logger.removeHandler(ch)
        logger.setLevel(level)


def _slice_and_write_logged(args, model, logger):
    sys.setrecursionlimit(6000)
    logger.info("Reading...")
    with Timer() as total_time:
        with Timer() as read_time:
            read_file(args.stl, model)
            place_on_bed(model)
        logger.info("File read took %s seconds", read_time.secs)

        logger.info("Slicing...")
        with Timer() as slice_time:
            layers = slice_model(model)
        logger.warning(
            "Slicing took %s seconds. %s layers", slice_time.secs, len(layers)
        )

        layers.sort(key=attrgetter("z"))
        _compute_roofs_and_overhangs(layers)

        logger.info("Starting infill...")
        with Timer() as infill_time:
            build_infill(layers, model)
            build_supports(layers, model)
            build_skirt(layers, model)
        logger.info("Infill time %s", infill_time.secs)

        with Timer() as model_time:
            for result in layers:
                zcur = result.z
                model.layers.append(result)
                for contour in result.contours:
                    contour.zlevel = zcur
                    model.contours.append(contour)
                model.infillAtLayer[zcur] = result.infill
        logger.warning("Model setup took %s seconds", model_time.secs)

        if args.report:
            from pyslicer.report import build_report, write_report

            write_report(args.report, build_report(model, layers))

        with Timer() as gcode_time:
            model.writeGCode(args.output)
        logger.warning("GCode generation took %s seconds", gcode_time.secs)

        if args.html_preview:
            from pyslicer.preview import write_gcode_preview

            preview_path = write_gcode_preview(
                args.output,
                args.html_preview,
                subtitle=f"From {args.stl}",
                nozzle_diameter=model.nozzle_diameter,
                layer_height=model.layerHeight,
                max_accel=model.max_accel,
                planning_limits={
                    # User-facing speeds are mm/s (G-code F is mm/min)
                    "maxSpeed": model.outer_perimeter_speed / 60.0,
                    "outerSpeed": model.outer_perimeter_speed / 60.0,
                    "innerSpeed": model.inner_perimeter_speed / 60.0,
                    "infillSpeed": model.infill_speed / 60.0,
                    "maxAccel": model.max_accel,
                    "maxJerk": model.max_jerk,
                    "minAngleDeg": model.min_corner_angle,
                    "maxCornerSpeed": model.max_corner_speed / 60.0,
                },
            )
            logger.info("HTML preview wrote %s", preview_path)

    logger.info("TOTAL TIME %s seconds", total_time.secs)
    logger.info(
        "facets: %d  facet end: %d  zmin: %f zmax: %f ",
        len(model.facets),
        model.endLoop,
        model.zmin,
        model.zmax,
    )


def main(argv=None):
    parser = build_arg_parser()
    args = parser.parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    main()
