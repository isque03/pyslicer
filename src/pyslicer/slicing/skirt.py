"""Skirt and brim loops around the first layer."""

from pyslicer import clipper_ops
from pyslicer.geometry.contour import Contour
from pyslicer.mesh.placement import check_fits


def _bounds(rings):
    xs = [p[0] for r in rings for p in r]
    ys = [p[1] for r in rings for p in r]
    return min(xs), min(ys), max(xs), max(ys)


def build_skirt(layers, model):
    """Set ``layers[0].skirt`` to loops (outermost first): skirt, then brim.

    Loops are offsets of the union of the first layer's outer outlines. Raises
    BedFitError if the outermost loop leaves the usable bed.
    """
    first = layers[0] if layers else None
    if first is None:
        return
    first.skirt = []
    brim_w = float(model.brim_width or 0.0)
    loops = int(model.skirt_loops or 0)
    if (loops <= 0 and brim_w <= 0) or not first.perimeters or not first.perimeters[0]:
        return
    width = model.offset()
    # The outer perimeter's centreline sits half a bead inside the part outline.
    outline = clipper_ops.outer_rings(
        clipper_ops.offset_polygons(
            [c.to_path() for c in first.perimeters[0] if c.segments], width / 2.0
        )
    )
    if first.support_region:  # wrap supports that stick out past the part
        outline = clipper_ops.outer_rings(outline + first.support_region)
    brim_n = int(-(-brim_w // width)) if brim_w > 0 else 0
    skirt_start = brim_n * width + (float(model.skirt_distance) if loops > 0 else 0.0)
    # centreline offsets from the outline: skirt loops outermost first, then brim
    offsets = [skirt_start + (j + 0.5) * width for j in range(loops)][::-1]
    offsets += [(k + 0.5) * width for k in range(brim_n)][::-1]
    z = first.z
    for d in offsets:
        for ring in clipper_ops.outer_rings(clipper_ops.offset_polygons(outline, d)):
            first.skirt.append(Contour.from_path(ring, z))
    if first.skirt:
        outer = max(offsets)
        check_fits(_bounds(clipper_ops.offset_polygons(outline, outer + width / 2.0)),
                   model, what="Skirt/brim")
