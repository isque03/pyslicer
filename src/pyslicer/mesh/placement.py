"""Place the model on the print bed: drop to Z=0, centre XY, check it fits."""

import logging

logger = logging.getLogger(__name__)


class BedFitError(ValueError):
    """Model (or skirt/brim) does not fit the configured bed."""


def _unique_vertices(model):
    seen = set()
    for facet in model.facets:
        for v in facet.verticies:
            if id(v) not in seen:
                seen.add(id(v))
                yield v


def xy_bounds(model):
    """(xmin, ymin, xmax, ymax) over all facet vertices."""
    xs = [v.x for v in _unique_vertices(model)]
    ys = [v.y for v in _unique_vertices(model)]
    return min(xs), min(ys), max(xs), max(ys)


def bed_limits(model):
    """((xlo, xhi), (ylo, yhi)) usable print area after bed_margin, or None."""
    if not (model.bed_x and model.bed_y):
        return None
    m = float(model.bed_margin or 0.0)
    if model.origin_center:
        hx, hy = model.bed_x / 2.0, model.bed_y / 2.0
        return (-hx + m, hx - m), (-hy + m, hy - m)
    return (m, model.bed_x - m), (m, model.bed_y - m)


def check_fits(bounds, model, what="Model"):
    """Raise BedFitError if (xmin, ymin, xmax, ymax) leaves the usable area."""
    limits = bed_limits(model)
    if limits is None:
        return
    (xlo, xhi), (ylo, yhi) = limits
    xmin, ymin, xmax, ymax = bounds
    eps = 1e-6
    if xmin < xlo - eps or xmax > xhi + eps or ymin < ylo - eps or ymax > yhi + eps:
        raise BedFitError(
            f"{what} spans X[{xmin:.1f}, {xmax:.1f}] Y[{ymin:.1f}, {ymax:.1f}] mm "
            f"but the usable bed is X[{xlo:.1f}, {xhi:.1f}] Y[{ylo:.1f}, {yhi:.1f}] mm "
            f"(bed {model.bed_x}x{model.bed_y}, margin {model.bed_margin})."
        )


def place_on_bed(model):
    """Translate the facets in place per the model's bed settings.

    Always drops the lowest point to Z=0 when ``place_on_bed`` is set, and centres
    XY on the bed when bed_x/bed_y are known. Always enforces the bed and max_z
    limits (even with place_on_bed off) so G-code never leaves the bed.
    """
    if model.place_on_bed:
        xmin, ymin, xmax, ymax = xy_bounds(model)
        dx = dy = 0.0
        if model.bed_x and model.bed_y:
            cx, cy = (0.0, 0.0) if model.origin_center else (
                model.bed_x / 2.0,
                model.bed_y / 2.0,
            )
            dx = cx - (xmin + xmax) / 2.0
            dy = cy - (ymin + ymax) / 2.0
        dz = -model.zmin
        for v in _unique_vertices(model):
            v.x += dx
            v.y += dy
            v.z += dz
        model.zmin += dz
        model.zmax += dz
        model.rebuild_facet_arrays()
        logger.info("placed model: shift (%.3f, %.3f, %.3f)", dx, dy, dz)
    check_fits(xy_bounds(model), model)
    if model.max_z and model.zmax > model.max_z + 1e-6:
        raise BedFitError(
            f"Model is {model.zmax:.1f} mm tall; printer max_z is {model.max_z} mm."
        )
    return model
