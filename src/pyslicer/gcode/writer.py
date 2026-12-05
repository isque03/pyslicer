"""GCode emission for a sliced model."""

import logging

from pyslicer.gcode.cooling import estimate_layer_feature_times, layer_speed_scales
from pyslicer.gcode.motion import plan_contour_feeds
from pyslicer.gcode.overhang import apply_overhang_caps, previous_layer_outer_paths
from pyslicer.gcode.pressure import pressure_advance_gcode
from pyslicer.gcode.seam import prepare_contour_segments, wipe_targets
from pyslicer.geometry.line import Line

logger = logging.getLogger(__name__)

# Emit a new F when planned feed differs by more than this (mm/min)
_FEED_EPS = 0.5


def print_speed_for_shell(model, shell_index: int) -> float:
    """Outer shell (index 0) vs inner shells. Outer is typically slower."""
    if shell_index == 0:
        return float(model.outer_perimeter_speed)
    return float(model.inner_perimeter_speed)


def retract(model, e, f):
    if model.retract_amount > 0.0:
        e -= model.retract_amount
        f.write(f"G1 F{model.retract_speed:.6f} E{e:.6f}\n")
    return e


def extrude(model, e, f):
    if model.retract_amount > 0.0:
        e += model.retract_amount
        f.write(f"G1 F{model.unretract_speed:.6f} E{e:.6f}\n")
    return e


def write_segment_gcode(model, f, idx, segment, e, extrude_amount, feed, last_feed=None):
    """Write one extrusion segment. ``feed`` is mm/min. Returns (e, last_feed)."""
    feed = float(feed)
    if idx == 0:
        e = retract(model, e, f)
        f.write(";; travel move\n")
        f.write(
            f"G1 X{segment.verticies[0].x:.6f} Y{segment.verticies[0].y:.6f}\n"
        )
        e = extrude(model, e, f)
        e += extrude_amount
        f.write(
            f"G1 F{feed:.6f} "
            f"X{segment.verticies[1].x:.6f} Y{segment.verticies[1].y:.6f} "
            f"E{e:.6f}\n"
        )
        return e, feed

    e += extrude_amount
    if last_feed is None or abs(feed - last_feed) > _FEED_EPS:
        f.write(
            f"G1 F{feed:.6f} "
            f"X{segment.verticies[1].x:.6f} Y{segment.verticies[1].y:.6f} "
            f"E{e:.6f}\n"
        )
        return e, feed
    f.write(
        f"G1 X{segment.verticies[1].x:.6f} Y{segment.verticies[1].y:.6f} "
        f"E{e:.6f}\n"
    )
    return e, last_feed if last_feed is not None else feed


def _plan_feeds(model, segments, cruise_f, closed=False):
    return plan_contour_feeds(
        segments,
        cruise_f,
        model.max_corner_speed,
        model.max_accel,
        max_jerk=getattr(model, "max_jerk", 20.0),
        min_corner_angle_deg=getattr(model, "min_corner_angle", 20.0),
        closed=closed,
    )


def _write_wipe_moves(model, f, points, travel_feed):
    if not points:
        return
    f.write(";; wipe\n")
    for x, y in points:
        f.write(f"G1 F{travel_feed:.6f} X{x:.6f} Y{y:.6f}\n")


def _fill_placeholders(text, model, **extra):
    """Substitute {name} placeholders; plain replace so other braces survive."""
    values = {
        "print_temperature": f"{model.print_temperature:g}",
        "bed_temperature": f"{(model.bed_temperature or 0):g}",
    }
    values.update({k: f"{v:g}" for k, v in extra.items()})
    for key, val in values.items():
        text = text.replace("{" + key + "}", val)
    return text


def _write_skirt(model, f, layer, e, last_z, last_xy, pirsquared, outer_scale):
    """Print skirt/brim loops (outermost first) at outer-perimeter speed."""
    cruise = float(model.outer_perimeter_speed) * outer_scale
    f.write(";; Skirt/brim\n")
    for contour in layer.skirt:
        if not contour.segments:
            continue
        if last_z != contour.zlevel:
            e = retract(model, e, f)
            f.write(f"G1 F{model.default_z_speed:.6f} Z{contour.zlevel:.6f}\n")
            e = extrude(model, e, f)
            last_z = contour.zlevel
        feeds = _plan_feeds(model, contour.segments, cruise, closed=True)
        f.write(f"G1 F{cruise:.6f}\n")
        last_feed = cruise
        for idx, segment in enumerate(contour.segments):
            amount = model.volume_extruded(segment) / pirsquared
            seg_feed = feeds[idx] if idx < len(feeds) else cruise
            e, last_feed = write_segment_gcode(
                model, f, idx, segment, e, amount, seg_feed, last_feed=last_feed
            )
            last_xy = (segment.verticies[1].x, segment.verticies[1].y)
    return e, last_z, last_xy


def write_gcode(model, filename):
    logger.info("Writing %s", filename)
    with open(filename, "w", encoding="utf-8") as f:
        custom_start = model.start_gcode is not None
        if not custom_start:
            if model.bed_temperature:
                f.write(f"M140 S{model.bed_temperature:g} ; Bed heat\n")
                f.write(f"M190 S{model.bed_temperature:g} ; Wait for bed\n")
            f.write(f"M109 S{model.print_temperature} ; Heat up to {model.print_temperature}C\n")
            f.write("G90       ; Use absolute coordinates\n")
            f.write("G21       ; Set units to millimeters\n")
        f.write(
            f"; pyslicer planning: "
            f"outer={model.outer_perimeter_speed / 60.0:.1f}mm/s "
            f"inner={model.inner_perimeter_speed / 60.0:.1f}mm/s "
            f"infill={model.infill_speed / 60.0:.1f}mm/s "
            f"accel={model.max_accel:.0f}mm/s^2 "
            f"jerk={model.max_jerk:.1f}mm/s "
            f"corner={model.max_corner_speed / 60.0:.1f}mm/s "
            f"min_angle={model.min_corner_angle:.0f}deg\n"
        )
        if custom_start:
            f.write(_fill_placeholders(model.start_gcode, model).rstrip("\n") + "\n")
            # The writer emits absolute XY/E: force the modes regardless of the profile.
            f.write("G90       ; Use absolute coordinates\n")
            f.write("G21       ; Set units to millimeters\n")
            f.write("M82       ; Use absolute distances for extrusion\n")
            f.write("G92 E0    ; Zero extruder\n")
        pa_line = pressure_advance_gcode(model.firmware, model.pressure_advance)
        if pa_line:
            f.write(f"{pa_line}\n")
        elif model.firmware != "none" and model.pressure_advance is None:
            f.write(
                "; pressure_advance unset; no PA/LA command emitted "
                f"(firmware={model.firmware})\n"
            )
        f.write("M106 S0   ; Fan Off\n")
        if not custom_start:
            f.write("G28       ; Home all axes\n")
            f.write("G92 E0    ; Zero extruder\n")
            f.write("M82       ; Use absolute distances for extrusion\n")
            f.write("G92 E0    ; Zero extruder\n")
            f.write("G1 F200 E8  ; prime extruder\n")
            f.write("G92 E0    ; Zero extruder\n")
        f.write("M117 Printing.\n")
        f.write("\n")
        e = 0.0000
        last_z = None
        pirsquared = model.pi_r_squared()
        last_xy: tuple[float, float] | None = None
        sticky_seam_xy: tuple[float, float] | None = None
        seam_mode = model.seam_position
        seam_gap = float(model.seam_gap)
        wipe_dist = float(model.wipe_distance)
        wipe_loops = bool(model.wipe_on_loops)

        for layer_index, layer in enumerate(model.layers):
            f.write(f";; New Layer Z: {layer.z} \n")
            if layer_index == 2 and model.fan_speed:
                f.write(f"M106 S{int(model.fan_speed)} ; Fan on from layer 3\n")
            infill_for_est = model.infillAtLayer.get(layer.z, [])
            outer_t, inner_t, infill_t = estimate_layer_feature_times(
                layer, model, infill_for_est
            )
            outer_scale, inner_scale, infill_scale = layer_speed_scales(
                model, outer_t, inner_t, infill_t
            )
            if layer_index == 0 and model.first_layer_speed:
                cap = float(model.first_layer_speed)
                outer_scale = min(outer_scale, cap / model.outer_perimeter_speed)
                inner_scale = min(inner_scale, cap / model.inner_perimeter_speed)
                infill_scale = min(infill_scale, cap / model.infill_speed)
            prev_paths = previous_layer_outer_paths(model.layers, layer_index)
            if layer.skirt:
                e, last_z, last_xy = _write_skirt(
                    model, f, layer, e, last_z, last_xy, pirsquared, outer_scale
                )

            contour_index = 0
            while True:
                contours_written = 0
                for x in range(len(layer.perimeters) - 1, -1, -1):
                    if len(layer.perimeters[x]) < contour_index + 1:
                        continue
                    f.write(f";; Perimeter {x}\n")
                    contours_written += 1
                    contour = layer.perimeters[x][contour_index]
                    if len(contour.segments) < 1:
                        continue
                    if last_z is None or last_z != contour.zlevel:
                        e = retract(model, e, f)
                        f.write(
                            f"G1 F{model.default_z_speed:.6f} Z{contour.zlevel:.6f}\n"
                        )
                        e = extrude(model, e, f)
                    last_z = contour.zlevel
                    f.write(
                        f";; Contour {contour_index} Area: {abs(contour.winding_area())}\n"
                    )
                    sticky = sticky_seam_xy if x == 0 else None
                    segments, seam_xy = prepare_contour_segments(
                        contour,
                        seam_mode,
                        last_xy=last_xy,
                        sticky_xy=sticky,
                        seam_gap=seam_gap if x == 0 else 0.0,
                    )
                    if (
                        x == 0
                        and contour.is_closed()
                        and seam_mode == "aligned"
                        and seam_xy is not None
                    ):
                        sticky_seam_xy = seam_xy

                    cruise = print_speed_for_shell(model, x)
                    if x == 0:
                        cruise *= outer_scale
                    else:
                        cruise *= inner_scale
                    feeds = _plan_feeds(
                        model,
                        segments,
                        cruise,
                        closed=contour.is_closed() and seam_gap <= 0,
                    )
                    if x == 0:
                        feeds = apply_overhang_caps(
                            segments,
                            feeds,
                            prev_paths,
                            model,
                            float(model.outer_perimeter_speed) * outer_scale,
                        )
                    last_feed = None
                    f.write(f"G1 F{cruise:.6f}\n")
                    last_feed = cruise
                    for idx, segment in enumerate(segments):
                        volume = model.volume_extruded(segment)
                        extrude_amount = volume / pirsquared
                        seg_feed = feeds[idx] if idx < len(feeds) else cruise
                        e, last_feed = write_segment_gcode(
                            model,
                            f,
                            idx,
                            segment,
                            e,
                            extrude_amount,
                            seg_feed,
                            last_feed=last_feed,
                        )
                        last_xy = (segment.verticies[1].x, segment.verticies[1].y)

                    if contour.is_closed() and (wipe_dist > 0 or wipe_loops):
                        targets = wipe_targets(
                            segments,
                            wipe_distance=wipe_dist,
                            wipe_on_loops=wipe_loops,
                        )
                        _write_wipe_moves(
                            model, f, targets, float(model.default_travel_speed)
                        )
                        if targets:
                            last_xy = targets[-1]
                contour_index += 1
                if contours_written == 0:
                    break

            if last_z is None:
                continue
            try:
                infill = model.infillAtLayer[last_z]
            except KeyError as exc:
                raise KeyError(
                    f"GCODE output: no infillAtLayer entry for z={last_z}"
                ) from exc
            f.write(";; Infill\n")
            prev_segment = None
            run_start = 0
            cruise = float(model.infill_speed) * infill_scale
            last_feed = None

            def _flush_infill_run(start, end, e_val, last_f, last_pos):
                if start >= end:
                    return e_val, last_f, last_pos
                run = infill[start:end]
                feeds = _plan_feeds(model, run, cruise, closed=False)
                lf = last_f
                pos = last_pos
                for local_i, segment in enumerate(run):
                    volume = model.volume_extruded(segment)
                    extrude_amount = volume / pirsquared
                    seg_feed = feeds[local_i] if local_i < len(feeds) else cruise
                    e_val += extrude_amount
                    if lf is None or abs(seg_feed - lf) > _FEED_EPS:
                        f.write(
                            f"G1 F{seg_feed:.6f} "
                            f"X{segment.verticies[1].x:.6f} "
                            f"Y{segment.verticies[1].y:.6f} E{e_val:.6f}\n"
                        )
                        lf = seg_feed
                    else:
                        f.write(
                            f"G1 X{segment.verticies[1].x:.6f} "
                            f"Y{segment.verticies[1].y:.6f} E{e_val:.6f}\n"
                        )
                    pos = (segment.verticies[1].x, segment.verticies[1].y)
                return e_val, lf, pos

            for idx, segment in enumerate(infill):
                travel_move = idx == 0
                if prev_segment is not None and (
                    prev_segment.verticies[1] != segment.verticies[0]
                ):
                    travel_move = True
                if travel_move:
                    e, last_feed, last_xy = _flush_infill_run(
                        run_start, idx, e, last_feed, last_xy
                    )
                    run_start = idx
                    travel_distance = 0.0
                    if prev_segment:
                        travel_distance = Line.withVerticies(
                            prev_segment.verticies[1], segment.verticies[0]
                        ).magnitude()
                    if travel_distance >= model.minimum_retract_travel:
                        f.write(";; retract \n")
                        e = retract(model, e, f)
                    f.write(
                        f";;infill travel move. distance: {travel_distance:.6f} \n"
                    )
                    f.write(
                        f"G1 F{model.default_travel_speed:.6f} "
                        f"X{segment.verticies[0].x:.6f} "
                        f"Y{segment.verticies[0].y:.6f}\n"
                    )
                    last_xy = (segment.verticies[0].x, segment.verticies[0].y)
                    if travel_distance >= model.minimum_retract_travel:
                        e = extrude(model, e, f)
                    f.write(f"G1 F{cruise:.6f}\n")
                    last_feed = cruise
                prev_segment = segment

            e, last_feed, last_xy = _flush_infill_run(
                run_start, len(infill), e, last_feed, last_xy
            )

        if model.end_gcode is not None:
            top = model.layers[-1].z if model.layers else 0.0
            park = top + 10.0
            if model.max_z:
                park = min(park, float(model.max_z))
            f.write(
                _fill_placeholders(
                    model.end_gcode,
                    model,
                    print_height=top,
                    park_z=park,
                    bed_x=model.bed_x or 0,
                    bed_y=model.bed_y or 0,
                ).rstrip("\n")
                + "\n"
            )
            return
        f.write("M106 S0 ; Fan off\n")
        f.write(f"M104 S0 ; Heat off {model.print_temperature}C\n")
        f.write("M140 S0 ; Bed heat off\n")
        f.write("G91     ; Relative\n")
        f.write("G1 E-1 F400 ; Retract\n")
        f.write("G1 Z+1.0 E-5 X-20 Y-20 F9000\n")
        f.write("G28 X0 Y0\n")
        f.write("M84     ; Motors off\n")
        f.write("G90     ; Absolute\n")
