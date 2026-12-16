"""Automatic supports: overhang/island/bridge geometry on real meshes, and G-code."""

import math
from pathlib import Path
from struct import pack

import pytest

from pyslicer import clipper_ops, slice_file
from pyslicer.cli import build_arg_parser, configure_model, main
from pyslicer.config import ConfigError, validate_config
from pyslicer.mesh import read_file
from pyslicer.mesh.placement import place_on_bed
from pyslicer.report import build_report
from pyslicer.slicing import slice_model
from pyslicer.slicing.skirt import build_skirt
from pyslicer.slicing.solid import build_infill
from pyslicer.slicing.support import build_supports, find_overhangs

LH = 0.2
_FACES = [(0, 2, 1), (0, 3, 2), (4, 5, 6), (4, 6, 7), (0, 1, 5), (0, 5, 4),
          (2, 3, 7), (2, 7, 6), (0, 4, 7), (0, 7, 3), (1, 2, 6), (1, 6, 5)]


def boxes_stl(path, boxes):
    """Binary STL of non-overlapping axis-aligned boxes (x0, y0, z0, x1, y1, z1)."""
    tris = []
    for x0, y0, z0, x1, y1, z1 in boxes:
        c = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
             (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
        tris += [(c[a], c[b], c[d]) for a, b, d in _FACES]
    with open(path, "wb") as f:
        f.write(b"\0" * 80 + pack("<I", len(tris)))
        for tri in tris:
            f.write(pack("<fff", 0, 0, 0))
            for p in tri:
                f.write(pack("<fff", *p))
            f.write(pack("<H", 0))
    return path


def sliced(tmp_path, boxes, *flags):
    """Run the CLI pipeline up to supports; return (model, layers)."""
    stl = boxes_stl(tmp_path / "m.stl", boxes)
    args = build_arg_parser().parse_args(
        [str(stl), str(tmp_path / "o.gcode"), "-l", str(LH), "-n", "1", "--supports", *flags]
    )
    model = configure_model(args)
    read_file(str(stl), model)
    place_on_bed(model)
    layers = sorted(slice_model(model), key=lambda layer: layer.z)
    build_infill(layers, model)
    build_supports(layers, model)
    return model, layers


def first_above(layers, z):
    """First layer whose slice plane (z minus half a layer) is above model height ``z``."""
    return next(i for i, layer in enumerate(layers) if layer.z > z + 1e-6)


def supported(layers):
    return [i for i, layer in enumerate(layers) if layer.support or layer.support_interface]


SECTIONS = {";; Support", ";; Support interface", ";; Infill", ";; Skirt/brim"}
STEM = (8, 8, 0, 12, 12, 10)
BAR = (0, 6, 10, 20, 14, 14)
T_SHAPE = [STEM, BAR]


def test_t_shape_gets_support_under_the_bar_only(tmp_path):
    model, layers = sliced(tmp_path, T_SHAPE)
    bar_first = first_above(layers, 10.0)
    got = supported(layers)
    assert got[0] == 0 and got[-1] < bar_first  # bed to just under the bar
    assert not set(got) & set(range(bar_first, len(layers)))
    stem = [[(8, 8), (12, 8), (12, 12), (8, 12)]]
    for i in got:
        region = layers[i].support_region
        assert not clipper_ops.intersect_polygons(region, stem)  # clearance from the stem
        xs = [p[0] for ring in region for p in ring]
        assert min(xs) >= -1e-6 and max(xs) <= 20 + 1e-6  # inside the bar's footprint


def test_z_gap_and_interface_layers_under_the_overhang(tmp_path):
    model, layers = sliced(tmp_path, T_SHAPE)
    bar_first = first_above(layers, 10.0)
    got = supported(layers)
    assert got[-1] == bar_first - 2  # one empty layer = 0.2 mm gap
    assert [i for i, layer in enumerate(layers) if layer.support_interface] == [
        bar_first - 3, bar_first - 2
    ]
    _, wide = sliced(tmp_path, T_SHAPE, "--support-z-gap", "0.6", "--support-interface-layers", "0")
    assert supported(wide)[-1] == bar_first - 4 and not any(layer.support_interface for layer in wide)


def test_support_off_by_default_and_when_disabled(tmp_path):
    _, layers = sliced(tmp_path, T_SHAPE, "--no-supports")
    assert not supported(layers)
    assert all(layer.support == [] and layer.support_region == [] for layer in layers)


def test_floating_island_is_supported_from_below(tmp_path):
    base, island = (0, 0, 0, 10, 10, 2), (0, 0, 4, 4, 4, 8)
    model, layers = sliced(tmp_path, [base, island])
    first_island = first_above(layers, 4.0)
    got = supported(layers)
    assert got == list(range(first_above(layers, 2.0) + 1, first_island - 1))  # above base, below gap


def test_short_bridge_is_not_supported_but_long_span_is(tmp_path):
    def pillars(gap):
        return [(0, 0, 0, 5, 10, 10), (5 + gap, 0, 0, 10 + gap, 10, 10),
                (0, 0, 10, 10 + gap, 10, 12)]

    _, short = sliced(tmp_path, pillars(10))
    assert not supported(short)
    _, long_ = sliced(tmp_path, pillars(30))
    assert supported(long_)
    _, off = sliced(tmp_path, pillars(10), "--support-bridge-length", "0")
    assert supported(off)


def test_build_plate_only_never_rests_on_the_model(tmp_path):
    arm = [(0, 0, 0, 10, 10, 6), (0, 0, 6, 30, 10, 8), (20, 0, 0, 25, 10, 2)]
    pillar = [[(20, 0), (25, 0), (25, 10), (20, 10)]]
    _, anywhere = sliced(tmp_path, arm)
    _, plate = sliced(tmp_path, arm, "--support-build-plate-only")
    above = first_above(anywhere, 3.0)
    assert clipper_ops.intersect_polygons(anywhere[above].support_region, pillar)
    assert not clipper_ops.intersect_polygons(plate[above].support_region, pillar)
    assert supported(plate)  # still supported where the bed is clear


def test_grid_prints_two_directions_lines_one(tmp_path):
    def directions(layer):
        return {round(math.degrees(math.atan2(s.verticies[1].y - s.verticies[0].y,
                                              s.verticies[1].x - s.verticies[0].x)) % 180)
                for s in layer.support}
    _, lines = sliced(tmp_path, T_SHAPE)
    _, grid = sliced(tmp_path, T_SHAPE, "--support-pattern", "grid")
    assert len(directions(lines[5])) == 1
    assert len(directions(grid[5])) == 2


def test_skirt_wraps_support_that_sticks_out(tmp_path):
    model, layers = sliced(tmp_path, [(8, 8, 0, 12, 12, 10), (0, 8, 10, 20, 12, 14)])
    model.skirt_loops, model.skirt_distance = 1, 1.0
    build_skirt(layers, model)
    xs = [s.verticies[0].x for c in layers[0].skirt for s in c.segments]
    assert min(xs) < 0 < 20 < max(xs)


def test_small_patches_cantilevers_and_angle(tmp_path):
    outline = [[(0, 0), (10, 0), (10, 10), (0, 10)]]
    below = [[(0, 0), (10, 0), (10, 6), (0, 6)]]
    assert find_overhangs(outline, below, 0.2, 0.4, 15)  # 4 mm cantilever
    assert not find_overhangs(outline, below, 5.0, 0.4, 15)  # steep angle tolerated
    assert not find_overhangs(outline, [[(0, 0), (10, 0), (10, 9.95), (0, 9.95)]], 0.0, 0.4, 15)
    assert find_overhangs([], below, 0.2, 0.4, 15) == []
    plate = [[(-15, -15), (15, -15), (15, 15), (-15, 15)],
             [(-5, -5), (-5, 5), (5, 5), (5, -5)]]  # plate with a 10 mm hole
    cover = [[(-15, -15), (15, -15), (15, 15), (-15, 15)]]
    assert not find_overhangs(cover, plate, 0.2, 0.4, 15)  # hole cover bridges
    assert find_overhangs(cover, plate, 0.2, 0.4, 0)


def test_gcode_supports_stay_under_overhang_inside_bed_and_extrude(tmp_path):
    stl = boxes_stl(tmp_path / "t.stl", T_SHAPE)
    out, off = tmp_path / "t.gcode", tmp_path / "off.gcode"
    slice_file(stl, out, supports=True, layer_height=LH, num_perimeters=1)
    slice_file(stl, off, layer_height=LH, num_perimeters=1)
    text = out.read_text()
    assert ";; Support\n" in text and ";; Support interface\n" in text
    assert ";; Support" not in off.read_text()
    assert text.count("\n") > off.read_text().count("\n")
    z, section, e_prev, xs = None, None, 0.0, []
    for line in text.splitlines():
        if line in SECTIONS or line.startswith(";; Perimeter"):
            section = line
        words = {w[0]: float(w[1:]) for w in line.split(";")[0].split()[1:]} if line.startswith("G1") else {}
        z = words.get("Z", z)
        if "E" in words and "X" in words and section.startswith(";; Support"):
            assert words["E"] > e_prev and z < 10.0  # under the bar
            xs.append(words["X"])
        e_prev = words.get("E", e_prev)
    assert xs and min(xs) >= -1e-3 and max(xs) <= 20 + 1e-3  # inside the bar footprint


def test_island_support_is_printed_at_its_own_layer_z(tmp_path):
    stl = boxes_stl(tmp_path / "i.stl", [(0, 0, 0, 10, 10, 2), (0, 0, 4, 4, 4, 8)])
    out = tmp_path / "i.gcode"
    slice_file(stl, out, supports=True, layer_height=LH, num_perimeters=1)
    z, seen = None, []
    section = ""
    for line in out.read_text().splitlines():
        if line in SECTIONS or line.startswith(";; Perimeter"):
            section = line
        if line.startswith("G1") and " Z" in line:
            z = float(line.split("Z")[1].split()[0])
        if section.startswith(";; Support") and "E" in line and "X" in line:
            seen.append(z)
    assert seen and 2.0 < min(seen) and max(seen) < 4.0


def test_report_drops_overhang_warning_when_supported(tmp_path):
    model, layers = sliced(tmp_path, T_SHAPE)
    codes = {w["code"] for w in build_report(model, layers)["warnings"]}
    assert "OVERHANG_NEEDS_SUPPORT" not in codes
    model.support_enable = False
    codes = {w["code"] for w in build_report(model, layers)["warnings"]}
    assert "OVERHANG_NEEDS_SUPPORT" in codes


def test_config_validation_and_cli_flags(tmp_path):
    validate_config({"support_enable": True, "support_pattern": "grid", "support_angle": 50})
    for bad in ({"support_pattern": "tree"}, {"support_angle": 90}, {"support_density": 0},
                {"support_interface_layers": -1}):
        with pytest.raises(ConfigError):
            validate_config(bad)
    args = build_arg_parser().parse_args(
        ["a.stl", "b.gcode", "--supports", "--support-angle", "50", "--support-density", "0.3",
         "--support-interface-layers", "3", "--support-z-gap", "0.3", "--support-xy-gap", "0.5",
         "--support-bridge-length", "10", "--support-pattern", "grid", "--support-build-plate-only"]
    )
    model = configure_model(args)
    assert (model.support_enable, model.support_angle, model.support_density) == (True, 50.0, 0.3)
    assert (model.support_interface_layers, model.support_z_gap, model.support_xy_gap) == (3, 0.3, 0.5)
    assert model.support_pattern == "grid" and model.support_build_plate_only
    assert model.support_bridge_length == 10.0
    assert configure_model(build_arg_parser().parse_args(["a.stl", "b.gcode"])).support_enable is False


def test_yaml_enables_supports_and_cli_overrides(tmp_path):
    cfg = tmp_path / "s.yaml"
    cfg.write_text("support_enable: true\nsupport_angle: 40\n")
    args = build_arg_parser().parse_args(["a.stl", "b.gcode", "--config", str(cfg), "--no-supports"])
    model = configure_model(args)
    assert model.support_enable is False and model.support_angle == 40


def test_slice_file_rejects_unknown_settings_and_cli_runs(tmp_path):
    stl = boxes_stl(tmp_path / "t.stl", T_SHAPE)
    with pytest.raises(ConfigError, match="bogus"):
        slice_file(stl, tmp_path / "x.gcode", bogus=1)
    out = Path(tmp_path / "cli.gcode")
    main([str(stl), str(out), "-l", str(LH), "-n", "1", "--supports"])
    assert ";; Support\n" in out.read_text()


def test_slice_file_does_not_leak_log_handlers(tmp_path):
    import logging

    stl = boxes_stl(tmp_path / "t.stl", T_SHAPE)
    root = logging.getLogger()
    before, level = list(root.handlers), root.level
    slice_file(stl, tmp_path / "a.gcode", layer_height=LH, num_perimeters=1)
    slice_file(stl, tmp_path / "b.gcode", layer_height=LH, num_perimeters=1)
    assert root.handlers == before and root.level == level


def segment_xs(layer):
    return {round(seg.verticies[0].x, 2) for seg in layer.support_interface}


def test_every_interface_layer_has_spread_lines_clear_of_the_stem(tmp_path):
    _, layers = sliced(tmp_path, [(8, 8, 0, 12, 12, 10), (0, 0, 10, 20, 20, 14)])
    stem = [[(8, 8), (12, 8), (12, 12), (8, 12)]]
    faces = [layer for layer in layers if layer.support_interface]
    assert len(faces) == 2
    for layer in faces:
        starts = {(round(s.verticies[0].x, 1), round(s.verticies[0].y, 1))
                  for s in layer.support_interface}
        assert len(starts) > 20  # lines spread over the flange, not stacked on one line
        assert all(not clipper_ops.intersect_polygons(
            [[(s.verticies[0].x, s.verticies[0].y), (s.verticies[1].x, s.verticies[1].y + 1e-3),
              (s.verticies[1].x + 1e-3, s.verticies[1].y)]], stem)
            for s in layer.support_interface)


def test_shallow_slope_beyond_the_angle_still_gets_support(tmp_path):
    # 50 thin boxes, each 0.55 mm wider than the last: a face leaning ~70 degrees from vertical
    steps = [(0, 0, k * LH, 10 + 0.55 * k, 10, (k + 1) * LH) for k in range(50)]
    _, layers = sliced(tmp_path, steps)
    assert len(supported(layers)) > 25
    assert sum(len(layer.support) for layer in layers) > 100


def test_long_cantilever_over_a_slotted_wall_is_not_a_bridge(tmp_path):
    wall = [(0, 0, 0, 14.5, 4, 10), (15.5, 0, 0, 30, 4, 10)]
    _, layers = sliced(tmp_path, wall + [(0, 0, 10, 30, 44, 12)])
    assert len(supported(layers)) > 30


def test_report_keeps_overhang_warning_when_supports_generate_nothing(tmp_path):
    model, layers = sliced(tmp_path, T_SHAPE, "--support-angle", "89")
    assert not supported(layers)
    codes = {w["code"] for w in build_report(model, layers)["warnings"]}
    assert "OVERHANG_NEEDS_SUPPORT" in codes


def test_fractional_z_gap_rounds_up_to_a_whole_layer(tmp_path):
    _, layers = sliced(tmp_path, T_SHAPE, "--support-z-gap", "0.1")
    assert supported(layers)[-1] == first_above(layers, 10.0) - 2
