"""Structured slicing feedback: warnings an agent or a person can act on."""

import json
import math
from dataclasses import asdict, dataclass

import numpy as np

from pyslicer import clipper_ops

REPORT_VERSION = 1
OVERHANG_MIN_AREA_MM2 = 4.0  # smaller unsupported patches print fine
SMALL_CONTACT_MM2 = 20.0
TALL_MM = 20.0


@dataclass(frozen=True)
class SliceWarning:
    code: str
    severity: str  # "warning": likely print defect; "info": worth knowing
    cause: str
    fix: str
    count: int = 1
    where: str = ""  # e.g. "first at z=3.2 mm"


def _edge_counts(model):
    verts = model.facet_vertices
    if verts is None or len(verts) == 0:
        return np.empty(0, dtype=np.int64)
    _, ids = np.unique(np.round(verts.reshape(-1, 3), 5), axis=0, return_inverse=True)
    tri = ids.reshape(-1, 3)
    edges = np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1)
    return np.unique(edges, axis=0, return_counts=True)[1]


def check_mesh(model):
    counts = _edge_counts(model)
    open_edges, shared = int((counts == 1).sum()), int((counts > 2).sum())
    out = []
    if open_edges:
        out.append(SliceWarning(
            "MESH_NOT_WATERTIGHT", "warning",
            f"The model has {open_edges} open edges, so it is not a closed solid. Slices through the holes can print with gaps.",
            "Close the holes: make the part one solid body, then export again.", open_edges))
    if shared:
        out.append(SliceWarning(
            "MESH_NON_MANIFOLD", "warning",
            f"{shared} edges are shared by more than two faces, for example two solids touching along an edge.",
            "Union touching solids into one body, or move them apart.", shared))
    return out


def _outline(layer):
    return [c.to_path() for c in layer.perimeters[0]] if layer.perimeters and layer.perimeters[0] else []


def _area(paths):
    return sum(clipper_ops.ring_area(p) for p in paths)


def _where(zs):
    return f"first at z={zs[0]:.2f} mm" if zs else ""


def check_layers(layers, layer_height, supported=False):
    outlines = [_outline(layer) for layer in layers]
    out = []
    gaps = [layers[i].z for i in range(1, len(layers) - 1)
            if not outlines[i] and outlines[i - 1] and outlines[i + 1]]
    if gaps:
        out.append(SliceWarning(
            "LAYERS_WITHOUT_WALLS", "warning",
            "Some layers have no printable wall: a feature there is thinner than the nozzle line.",
            "Thicken the thin feature to at least two nozzle widths.", len(gaps), _where(gaps)))
    overhangs = []
    for i in range(1, len(layers)):
        if outlines[i] and outlines[i - 1]:
            # 45 degrees: a layer may grow outward by one layer height without support
            reach = clipper_ops.offset_polygons(outlines[i - 1], layer_height)
            if _area(clipper_ops.difference_polygons(outlines[i], reach)) > OVERHANG_MIN_AREA_MM2:
                overhangs.append(layers[i].z)
    if overhangs and not supported:
        out.append(SliceWarning(
            "OVERHANG_NEEDS_SUPPORT", "warning",
            "Parts of the model overhang by more than 45 degrees. The slicer adds no supports, so these areas sag or fail.",
            "Reorient the part, add chamfers in place of flat undersides, or split it so each piece prints without overhangs.",
            len(overhangs), _where(overhangs)))
    if outlines and outlines[0]:
        contact = _area(outlines[0])
        height = layers[-1].z if layers else 0.0
        if contact < SMALL_CONTACT_MM2 and height > TALL_MM:
            out.append(SliceWarning(
                "SMALL_BED_CONTACT", "warning",
                f"The first layer touches the bed over only {contact:.1f} mm2 and the part is {height:.0f} mm tall, so it can tip over or detach.",
                "Lay the part on a wider face, or add a brim.", 1, "first layer"))
    return out


def build_report(model, layers):
    supported = bool(getattr(model, "support_enable", False)) and any(
        layer.support or layer.support_interface for layer in layers
    )
    warnings = check_mesh(model) + check_layers(layers, model.layerHeight, supported)
    return {
        "version": REPORT_VERSION,
        "ok": not any(w.severity == "warning" for w in warnings),
        "summary": {"layers": len(layers), "facets": len(model.facets),
                    "heightMm": round(model.zmax - model.zmin, 3) if math.isfinite(model.zmax) else 0},
        "warnings": [asdict(w) for w in warnings],
    }


_ERRORS = (
    ("Open contours", "OPEN_CONTOURS",
     "The model is not a closed solid, so a slice through it does not form a complete outline.",
     "Close the holes and gaps (make it one watertight solid), then export again."),
    ("below the bed", "MODEL_BELOW_BED",
     "Part of the model sits below Z=0.",
     "Move the whole model up so its lowest point is at Z=0."),
    ("Model spans", "MODEL_DOES_NOT_FIT",
     "The model is larger than the printer bed or build height.",
     "Scale the model down, rotate it to a smaller footprint, or pick a printer with a bigger bed."),
)


def failure_report(model, exc):
    """The report for a slice that stopped: the mesh warnings plus the classified error."""
    text = str(exc)
    code, cause, fix = next(((c, why, how) for key, c, why, how in _ERRORS if key in text),
                            ("SLICE_REJECTED", text, "Check the model is a closed solid within the printer limits."))
    report = build_report(model, [])
    report.update(ok=False, error={"code": code, "cause": cause, "fix": fix, "detail": text[:300]})
    return report


def write_report(path, report):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
