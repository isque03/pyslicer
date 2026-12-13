"""Print-readiness report: structured warnings with a cause and a fix."""

import json
import struct

import numpy as np
import pytest

from pyslicer.cli import build_arg_parser, run
from pyslicer.report import SliceWarning, build_report, check_layers, failure_report, check_mesh


def box(x0, x1, y0, y1, z0, z1):
    v = [(x, y, z) for z in (z0, z1) for y in (y0, y1) for x in (x0, x1)]
    quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
    return [tri for a, b, c, d in quads for tri in ((v[a], v[b], v[c]), (v[a], v[c], v[d]))]


def write_stl(path, triangles):
    data = bytearray(80) + struct.pack("<I", len(triangles))
    for tri in triangles:
        data += struct.pack("<12fH", 0, 0, 0, *(c for p in tri for c in p), 0)
    path.write_bytes(bytes(data))


def slice_report(tmp_path, triangles, *extra):
    stl, out, rep = tmp_path / "m.stl", tmp_path / "m.gcode", tmp_path / "r.json"
    write_stl(stl, triangles)
    args = build_arg_parser().parse_args([str(stl), str(out), "--report", str(rep), "-l", "1.0", "-n", "1", *extra])
    try:
        run(args)
    except ValueError:
        pass  # the failure report is written before the error propagates
    return json.loads(rep.read_text())


def codes(report):
    return {w["code"] for w in report["warnings"]}


def test_clean_cube_has_no_warnings(tmp_path):
    report = slice_report(tmp_path, box(0, 10, 0, 10, 0, 10))
    assert report["ok"] is True and report["warnings"] == []
    assert report["version"] == 1 and report["summary"]["layers"] >= 10


def test_open_mesh_is_flagged_with_cause_and_fix(tmp_path):
    report = slice_report(tmp_path, box(0, 10, 0, 10, 0, 10)[:-1])
    (warning,) = [w for w in report["warnings"] if w["code"] == "MESH_NOT_WATERTIGHT"]
    assert warning["count"] > 0 and warning["cause"] and warning["fix"] and report["ok"] is False
    assert report["error"]["code"] == "OPEN_CONTOURS" and report["error"]["fix"]


def test_failure_report_classifies_known_and_unknown_errors():
    class M:
        facet_vertices, facets, layerHeight, zmin, zmax = None, [], 0.2, 0.0, 1.0

    assert failure_report(M(), ValueError("Model extends below the bed (zmin=-1)"))["error"]["code"] == "MODEL_BELOW_BED"
    assert failure_report(M(), ValueError("Model spans 300 mm"))["error"]["code"] == "MODEL_DOES_NOT_FIT"
    other = failure_report(M(), ValueError("boom"))["error"]
    assert other["code"] == "SLICE_REJECTED" and other["cause"] == "boom"


def test_non_manifold_edge_is_flagged():
    class M:
        facet_vertices = None

    m = M()
    m.facet_vertices = np.array(box(0, 10, 0, 10, 0, 10) + box(10, 20, 10, 20, 0, 10), dtype=float)
    assert [w.code for w in check_mesh(m)] == ["MESH_NON_MANIFOLD"]
    m.facet_vertices = np.empty((0, 3, 3))
    assert check_mesh(m) == []


def test_overhang_and_thin_pillar_are_flagged(tmp_path):
    t_shape = box(8, 12, 8, 12, 0, 12) + box(0, 20, 0, 20, 10, 14)
    report = slice_report(tmp_path, t_shape)
    assert "OVERHANG_NEEDS_SUPPORT" in codes(report)
    pillar = slice_report(tmp_path, box(0, 3, 0, 3, 0, 30))
    assert "SMALL_BED_CONTACT" in codes(pillar)


def test_layers_without_walls_between_two_solid_layers():
    class P:
        def __init__(self, perimeters, z):
            self.perimeters, self.z = perimeters, z

    class C:
        def to_path(self):
            return [(0, 0), (5, 0), (5, 5), (0, 5)]

    def solid(z):
        return P([[C()]], z)

    layers = [solid(0.2), P([], 0.4), solid(0.6)]
    (warning,) = check_layers(layers, 0.2)
    assert warning.code == "LAYERS_WITHOUT_WALLS" and warning.where == "first at z=0.40 mm"


def test_build_report_serialises_warning_fields():
    class M:
        facet_vertices, facets, layerHeight, zmin, zmax = None, [], 0.2, 0.0, 1.0

    report = build_report(M(), [])
    assert report["warnings"] == [] and report["summary"]["heightMm"] == 1.0
    assert SliceWarning("X", "info", "c", "f").count == 1


def test_report_path_must_differ_from_the_stl(tmp_path):
    stl = tmp_path / "m.stl"
    write_stl(stl, box(0, 10, 0, 10, 0, 10))
    with pytest.raises(Exception):
        run(build_arg_parser().parse_args([str(stl), str(tmp_path / "o.gcode"), "--report", str(stl)]))
