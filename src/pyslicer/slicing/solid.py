"""Geometry-aware solid skins (top/bottom) and sparse infill, via pyclipper."""

from pyslicer import clipper_ops
from pyslicer.geometry.contour import Contour
from pyslicer.infill import simple_linear_infill


def _region(layer):
    """Infill region of a layer: its innermost perimeter as mm rings."""
    if not layer.perimeters or not layer.perimeters[-1]:
        return []
    return [c.to_path() for c in layer.perimeters[-1] if c.segments]


def _common(regions, indices):
    """Rings present in every listed layer; [] if any index is out of range."""
    if not indices or any(i < 0 or i >= len(regions) for i in indices):
        return []
    common = regions[indices[0]]
    for i in indices[1:]:
        common = clipper_ops.intersect_polygons(common, regions[i])
    return common


def _drop_slivers(rings, min_area):
    return [r for r in rings if clipper_ops.ring_area(r) >= min_area]


def classify_layer(regions, i, top, bottom, min_area):
    """Return (solid_rings, sparse_rings) for layer ``i``.

    top solid  = R_i minus the intersection of R over the next ``top`` layers
    bottom     = R_i minus the intersection of R over the previous ``bottom`` layers
    Layers within ``top``/``bottom`` of the ends see an empty neighbour, so they are
    solid throughout.
    """
    region = regions[i]
    if not region:
        return [], []
    above = _common(regions, list(range(i + 1, i + 1 + top)))
    below = _common(regions, list(range(i - bottom, i)))
    top_solid = clipper_ops.difference_polygons(region, above)
    bottom_solid = clipper_ops.difference_polygons(region, below)
    solid = clipper_ops.union_polygons(top_solid + bottom_solid)
    sparse = clipper_ops.difference_polygons(region, solid)
    return _drop_slivers(solid, min_area), _drop_slivers(sparse, min_area)


def _fill(rings, z, spacing, angle, name):
    contours = [Contour.from_path(r, z) for r in rings]
    return simple_linear_infill(
        contours, z, spacing=spacing, min_extrude=1.0, angle=angle, name=name
    )


def build_infill(layers, model):
    """Fill ``layer.infill`` for every layer: solid skins at full density, sparse inside."""
    for layer in layers:
        layer.infill = []
    if model.perimeters_only:
        return
    regions = [_region(layer) for layer in layers]
    width = model.offset()
    min_area = width * width
    density = min(max(float(model.infill_density), 0.0), 1.0)
    for i, layer in enumerate(layers):
        solid, sparse = classify_layer(
            regions,
            i,
            int(model.top_solid_layers),
            int(model.bottom_solid_layers),
            min_area,
        )
        angle = model.infill_angle if i % 2 else -model.infill_angle
        if sparse and density > 0.0:
            layer.infill.extend(_fill(sparse, layer.z, width / density, angle, "sparse"))
        if solid:
            layer.infill.extend(_fill(solid, layer.z, width, angle, "solid"))
