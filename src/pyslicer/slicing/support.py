"""Automatic support generation: overhang/island detection, column projection, toolpaths.

Per layer, the outline minus the layer below (grown by ``layer_height * tan(angle)``)
is the overhang. Overhangs are projected down as columns, cut back from the model by
an XY clearance and a Z gap, and filled with sparse lines/grid plus dense interface
layers under the overhang. Ideas follow the common slicer approach (Slic3r/Cura/Prusa
family); the code is original.
"""

import math

from pyslicer import clipper_ops
from pyslicer.geometry.contour import Contour
from pyslicer.infill import simple_linear_infill

SMALL_OVERHANG_MM2 = 1.0  # ignore noise: clipper slivers and sub-mm patches
BRIDGE_ANCHOR_FRACTION = 0.75  # share of a patch's surroundings that is solid below
INTERFACE_DENSITY = 0.6


def _outline(layer, width):
    """True part outline of a layer (outer wall centreline grown by half a bead)."""
    if not layer.perimeters or not layer.perimeters[0]:
        return []
    rings = [c.to_path() for c in layer.perimeters[0] if c.segments]
    return clipper_ops.offset_polygons(rings, width / 2.0) if rings else []


def _area(rings):
    return sum(clipper_ops.ring_area(r) for r in rings)


def _is_bridge(ring, below, width, max_len):
    """Spans anchored on solid below: a cover over a hole, or two anchors close together."""
    if max_len <= 0:
        return False
    band = clipper_ops.difference_polygons(
        clipper_ops.offset_polygons([ring], 2.0 * width), [ring]
    )
    anchored = clipper_ops.intersect_polygons(band, below)
    if _area(anchored) >= BRIDGE_ANCHOR_FRACTION * _area(band):
        return not clipper_ops.offset_polygons([ring], -max_len / 2.0)  # narrow cover
    pieces = [r for r in clipper_ops.outer_rings(anchored) if _area([r]) >= width * width]
    # Two anchors, and every point of the patch within half the span of one: a real
    # bridge, not a long cantilever that merely has a slot in its root.
    return len(pieces) >= 2 and not clipper_ops.difference_polygons(
        [ring], clipper_ops.offset_polygons(pieces, max_len / 2.0)
    )


def find_overhangs(outline, below, reach, width, bridge_len):
    """Rings of ``outline`` that need support given the layer ``below``.

    Islands (outer loops touching nothing below) are always kept; other patches
    must exceed the small-overhang area and not be short bridges.
    """
    if not outline:
        return []
    islands = [r for r in clipper_ops.outer_rings(outline)
               if not clipper_ops.intersect_polygons([r], below)]
    over = clipper_ops.difference_polygons(
        outline, clipper_ops.offset_polygons(below, reach) if below else []
    )
    kept = list(islands)
    for ring in clipper_ops.outer_rings(over):  # disjoint from islands, or XOR would cancel
        if (
            _area([ring]) >= SMALL_OVERHANG_MM2
            and not clipper_ops.intersect_polygons([ring], islands)
            and not _is_bridge(ring, below, width, bridge_len)
        ):
            kept.append(ring)
    if not kept:
        return []
    # Support the whole step under the sloped surface, not just the part beyond
    # ``reach``: shallow slopes would otherwise leave disjoint strips too thin to print.
    step = clipper_ops.difference_polygons(outline, below) if below else outline
    hit = clipper_ops.merge_polygons(kept)
    chosen = [r for r in clipper_ops.outer_rings(step)
              if clipper_ops.intersect_polygons([r], hit)]
    return clipper_ops.intersect_polygons(step, clipper_ops.merge_polygons(chosen))


def _blockers(outlines, i, gap_layers, xy_gap, shadow):
    """Where support layer ``i`` may not be: beside the model, in the Z gap, or under it."""
    rings = clipper_ops.offset_polygons(outlines[i], xy_gap) if outlines[i] else []
    for j in range(max(0, i - gap_layers), i):
        rings += outlines[j]
    return clipper_ops.merge_polygons(rings + (shadow[i] if shadow is not None else []))


def _shadows(outlines, xy_gap):
    """shadow[i] = everything the model occupies below layer i (build-plate-only)."""
    shadow, acc = [[]], []
    for i in range(1, len(outlines)):
        if outlines[i - 1]:
            acc = clipper_ops.merge_polygons(
                acc + clipper_ops.offset_polygons(outlines[i - 1], xy_gap)
            )
        shadow.append(acc)
    return shadow


def project_columns(over, outlines, model, width):
    """Return (columns, interface_sources) per layer, projected top-down."""
    count = len(outlines)
    gap = max(0, math.ceil(float(model.support_z_gap) / model.layerHeight - 1e-9))
    xy_gap = float(model.support_xy_gap)
    shadow = _shadows(outlines, xy_gap) if model.support_build_plate_only else None
    cols = [[] for _ in range(count)]
    ifaces = [[] for _ in range(count)]
    carried = []
    for i in range(count - 1, -1, -1):
        top = i + gap + 1
        if top < count:
            carried = clipper_ops.merge_polygons(carried + over[top])
        carried = clipper_ops.difference_polygons(
            carried, _blockers(outlines, i, gap, xy_gap, shadow)
        )
        carried = [r for r in carried if clipper_ops.ring_area(r) >= width * width]
        cols[i] = carried
        src = []
        for t in range(1, int(model.support_interface_layers) + 1):
            if i + gap + t < count:
                src += over[i + gap + t]
        src = clipper_ops.merge_polygons(src)
        ifaces[i] = clipper_ops.intersect_polygons(carried, src)
    return cols, ifaces


def _fill(rings, z, spacing, angle, grid):
    if not rings:
        return []
    contours = [Contour.from_path(r, z) for r in rings]
    # simple_linear_infill steps scan rows along Y and rotates each about its own
    # midpoint, so the true line pitch is spacing*|cos(angle)| and angles near 90 collapse
    # onto one line. Stay near +-45 degrees and compensate.
    spacing /= abs(math.cos(math.radians(angle)))
    lines = simple_linear_infill(contours, z, spacing=spacing, min_extrude=1.0,
                                 angle=angle, name="support")
    if grid:
        lines += simple_linear_infill(contours, z, spacing=spacing, min_extrude=1.0,
                                      angle=angle + 90.0, name="support")
    return lines


def build_supports(layers, model):
    """Fill ``layer.support``, ``support_interface`` and ``support_region`` on every layer."""
    for layer in layers:
        layer.support, layer.support_interface, layer.support_region = [], [], []
    if not model.support_enable or not layers:
        return
    width = model.offset()
    reach = model.layerHeight * math.tan(math.radians(float(model.support_angle)))
    outlines = [_outline(layer, width) for layer in layers]
    over = [[]] + [
        find_overhangs(outlines[i], outlines[i - 1], reach, width,
                       float(model.support_bridge_length))
        for i in range(1, len(layers))
    ]
    cols, ifaces = project_columns(over, outlines, model, width)
    grid = model.support_pattern == "grid"
    base_spacing = width / float(model.support_density) * (2.0 if grid else 1.0)
    iface_spacing = width / INTERFACE_DENSITY
    for i, layer in enumerate(layers):
        if not cols[i]:
            continue
        layer.support_region = cols[i]
        angle = 45.0 if i % 2 else -45.0
        base = clipper_ops.difference_polygons(cols[i], ifaces[i])
        layer.support = _fill(base, layer.z, base_spacing, angle, grid)
        layer.support_interface = _fill(
            ifaces[i], layer.z, iface_spacing, -45.0 if i % 2 else 45.0, False
        )
