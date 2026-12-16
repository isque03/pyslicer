"""GCode emission for a sliced model."""

import logging
import math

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


def _write_header(model, f):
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


def _write_footer(model, f):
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


class _LayerWriter:
    """Mutable print state (extruder E, Z, last XY, seam) shared across layers."""

    def __init__(self, model, f):
        self.model = model
        self.f = f
        self.e = 0.0
        self.last_z = None
        self.last_xy = None
        self.sticky_seam_xy = None
        self.pirsquared = model.pi_r_squared()

    # -- per layer ---------------------------------------------------------
    def _speed_scales(self, layer_index, layer):
        model = self.model
        outer_t, inner_t, infill_t = estimate_layer_feature_times(
            layer, model, model.infillAtLayer.get(layer.z, [])
        )
        scales = layer_speed_scales(model, outer_t, inner_t, infill_t)
        if layer_index == 0 and model.first_layer_speed:
            cap = float(model.first_layer_speed)
            speeds = (
                model.outer_perimeter_speed,
                model.inner_perimeter_speed,
                model.infill_speed,
            )
            scales = tuple(min(sc, cap / sp) for sc, sp in zip(scales, speeds))
        return scales

    def write_layer(self, layer_index, layer):
        model, f = self.model, self.f
        f.write(f";; New Layer Z: {layer.z} \n")
        if layer_index == 2 and model.fan_speed:
            f.write(f"M106 S{int(model.fan_speed)} ; Fan on from layer 3\n")
        outer_scale, inner_scale, infill_scale = self._speed_scales(layer_index, layer)
        prev_paths = previous_layer_outer_paths(model.layers, layer_index)
        if layer.skirt:
            self.e, self.last_z, self.last_xy = _write_skirt(
                model, f, layer, self.e, self.last_z, self.last_xy,
                self.pirsquared, outer_scale,
            )
        self._write_perimeters(layer, outer_scale, inner_scale, prev_paths)
        if self.last_z is not None:
            try:
                infill = model.infillAtLayer[self.last_z]
            except KeyError as exc:
                raise KeyError(
                    f"GCODE output: no infillAtLayer entry for z={self.last_z}"
                ) from exc
            self._write_infill(infill, float(model.infill_speed) * infill_scale)
        self._write_support(layer, float(model.infill_speed) * infill_scale)

    # -- perimeters --------------------------------------------------------
    def _write_perimeters(self, layer, outer_scale, inner_scale, prev_paths):
        contour_index = 0
        while True:
            written = 0
            for x in range(len(layer.perimeters) - 1, -1, -1):
                if len(layer.perimeters[x]) < contour_index + 1:
                    continue
                self.f.write(f";; Perimeter {x}\n")
                written += 1
                contour = layer.perimeters[x][contour_index]
                if len(contour.segments) < 1:
                    continue
                self._write_contour(
                    contour, contour_index, x, outer_scale, inner_scale, prev_paths
                )
            contour_index += 1
            if written == 0:
                break

    def _move_to_z(self, z):
        model, f = self.model, self.f
        if self.last_z is None or self.last_z != z:
            self.e = retract(model, self.e, f)
            f.write(f"G1 F{model.default_z_speed:.6f} Z{z:.6f}\n")
            self.e = extrude(model, self.e, f)
        self.last_z = z

    def _write_contour(
        self, contour, contour_index, x, outer_scale, inner_scale, prev_paths
    ):
        model, f = self.model, self.f
        seam_mode = model.seam_position
        seam_gap = float(model.seam_gap)
        self._move_to_z(contour.zlevel)
        f.write(f";; Contour {contour_index} Area: {abs(contour.winding_area())}\n")
        segments, seam_xy = prepare_contour_segments(
            contour,
            seam_mode,
            last_xy=self.last_xy,
            sticky_xy=self.sticky_seam_xy if x == 0 else None,
            seam_gap=seam_gap if x == 0 else 0.0,
        )
        if x == 0 and contour.is_closed() and seam_mode == "aligned" and seam_xy is not None:
            self.sticky_seam_xy = seam_xy

        cruise = print_speed_for_shell(model, x) * (outer_scale if x == 0 else inner_scale)
        feeds = _plan_feeds(
            model, segments, cruise, closed=contour.is_closed() and seam_gap <= 0
        )
        if x == 0:
            feeds = apply_overhang_caps(
                segments,
                feeds,
                prev_paths,
                model,
                float(model.outer_perimeter_speed) * outer_scale,
            )
        f.write(f"G1 F{cruise:.6f}\n")
        last_feed = cruise
        for idx, segment in enumerate(segments):
            amount = model.volume_extruded(segment) / self.pirsquared
            seg_feed = feeds[idx] if idx < len(feeds) else cruise
            self.e, last_feed = write_segment_gcode(
                model, f, idx, segment, self.e, amount, seg_feed, last_feed=last_feed
            )
            self.last_xy = (segment.verticies[1].x, segment.verticies[1].y)
        self._write_wipe(contour, segments)

    def _write_wipe(self, contour, segments):
        model = self.model
        wipe_dist = float(model.wipe_distance)
        wipe_loops = bool(model.wipe_on_loops)
        if not (contour.is_closed() and (wipe_dist > 0 or wipe_loops)):
            return
        targets = wipe_targets(
            segments, wipe_distance=wipe_dist, wipe_on_loops=wipe_loops
        )
        _write_wipe_moves(model, self.f, targets, float(model.default_travel_speed))
        if targets:
            self.last_xy = targets[-1]

    # -- infill ------------------------------------------------------------
    def _flush_infill_run(self, run, cruise, last_feed):
        if not run:
            return last_feed
        f, model = self.f, self.model
        feeds = _plan_feeds(model, run, cruise, closed=False)
        for local_i, segment in enumerate(run):
            self.e += model.volume_extruded(segment) / self.pirsquared
            seg_feed = feeds[local_i] if local_i < len(feeds) else cruise
            x, y = segment.verticies[1].x, segment.verticies[1].y
            if last_feed is None or abs(seg_feed - last_feed) > _FEED_EPS:
                f.write(f"G1 F{seg_feed:.6f} X{x:.6f} Y{y:.6f} E{self.e:.6f}\n")
                last_feed = seg_feed
            else:
                f.write(f"G1 X{x:.6f} Y{y:.6f} E{self.e:.6f}\n")
            self.last_xy = (x, y)
        return last_feed

    def _infill_travel(self, prev_segment, segment, cruise, origin=None):
        model, f = self.model, self.f
        distance = 0.0
        if prev_segment is None and origin is not None:
            distance = math.dist(origin, (segment.verticies[0].x, segment.verticies[0].y))
        if prev_segment:
            distance = Line.withVerticies(
                prev_segment.verticies[1], segment.verticies[0]
            ).magnitude()
        long_move = distance >= model.minimum_retract_travel
        if long_move:
            f.write(";; retract \n")
            self.e = retract(model, self.e, f)
        f.write(f";;infill travel move. distance: {distance:.6f} \n")
        f.write(
            f"G1 F{model.default_travel_speed:.6f} "
            f"X{segment.verticies[0].x:.6f} Y{segment.verticies[0].y:.6f}\n"
        )
        self.last_xy = (segment.verticies[0].x, segment.verticies[0].y)
        if long_move:
            self.e = extrude(model, self.e, f)
        f.write(f"G1 F{cruise:.6f}\n")

    def _write_support(self, layer, cruise):
        for label, lines in (
            (";; Support", layer.support),
            (";; Support interface", layer.support_interface),
        ):
            if lines:
                self._move_to_z(layer.z)
                self._write_infill(lines, cruise, label, origin=self.last_xy)

    def _write_infill(self, infill, cruise, label=";; Infill", origin=None):
        self.f.write(label + "\n")
        prev_segment = None
        run_start = 0
        last_feed = None
        for idx, segment in enumerate(infill):
            if idx == 0 or prev_segment.verticies[1] != segment.verticies[0]:
                last_feed = self._flush_infill_run(infill[run_start:idx], cruise, last_feed)
                run_start = idx
                self._infill_travel(prev_segment, segment, cruise, origin)
                last_feed = cruise
            prev_segment = segment
        self._flush_infill_run(infill[run_start:], cruise, last_feed)


def write_gcode(model, filename):
    logger.info("Writing %s", filename)
    with open(filename, "w", encoding="utf-8") as f:
        _write_header(model, f)
        state = _LayerWriter(model, f)
        for layer_index, layer in enumerate(model.layers):
            state.write_layer(layer_index, layer)
        _write_footer(model, f)
