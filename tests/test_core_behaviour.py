"""Behavioural tests for geometry, plane cutting, seam, cooling and perimeters."""

import math

import pytest

from pyslicer.gcode.cooling import layer_speed_scales, print_speed_floor_mm_min
from pyslicer.gcode.seam import choose_seam_index, prepare_contour_segments, wipe_targets
from pyslicer.geometry.contour import Contour
from pyslicer.geometry.exceptions import CoincidentLines, NonIntersectingLines, ParallelLines
from pyslicer.geometry.facet import Facet
from pyslicer.geometry.line import Line
from pyslicer.geometry.vertex import Vertex
from pyslicer.mesh import Model
from pyslicer.slicing import plane
from pyslicer.slicing.perimeters import simplify_contour


def _line(x0, y0, x1, y1, z=0.0):
    return Line.withVerticies(Vertex(x0, y0, z), Vertex(x1, y1, z))


def _square_contour(size=10.0, z=0.0):
    return Contour.from_path([(0, 0), (size, 0), (size, size), (0, size)], z)


# --- geometry ----------------------------------------------------------------


def test_line_equality_ignores_direction_and_key_is_orientation_free():
    a, b = _line(0, 0, 1, 1), _line(1, 1, 0, 0)
    assert a == b and not (a != b)
    assert a.key() == b.key()
    assert a != _line(0, 0, 2, 2)
    assert _line(0, 0, 0, 1).key() == _line(0, 1, 0, 0).key()
    assert "[" in str(a)


def test_line_reverse_translate_copy_offset_rotate():
    ln = _line(0, 0, 4, 0)
    cp = ln.copy()
    ln.reverse()
    assert (ln.verticies[0].x, ln.verticies[1].x) == (4, 0)
    assert cp.verticies[0].x == 0  # copy is independent
    ln.translate(Vertex(1, 2, 3))
    assert (ln.verticies[0].x, ln.verticies[0].y, ln.verticies[0].z) == (5, 2, 3)
    flat = _line(0, 0, 4, 0)
    flat.offset(1.0)
    assert {abs(round(v.y, 6)) for v in flat.verticies} == {1.0}  # moved 1 mm sideways
    assert flat.verticies[0].x == 0 and flat.verticies[1].x == 4  # and not along itself
    rot = _line(1, 0, 2, 0)
    rot.rotate(90, Vertex(0, 0))
    assert rot.verticies[0].x == pytest.approx(0, abs=1e-9)
    assert rot.verticies[1].y == pytest.approx(2)
    unit = _line(0, 0, 3, 4).unitVector()
    assert unit.verticies[1].x == pytest.approx(0.6) and unit.verticies[1].y == pytest.approx(0.8)
    scaled = _line(1, 1, 2, 2)
    scaled.scale2D(2.0)
    assert scaled.verticies[1].x == 4.0
    assert _line(0, 0, 3, 4).normal().magnitude() == pytest.approx(10.0)  # both normal tips: 2*|v|


def test_line_intersections_and_exceptions():
    a, b = _line(0, 0, 2, 2), _line(0, 2, 2, 0)
    assert a.intersect2DU(b) == pytest.approx(0.5)
    with pytest.raises(ParallelLines):
        _line(0, 0, 1, 0).intersect2DUExtend(_line(0, 1, 1, 1))
    with pytest.raises(CoincidentLines):
        _line(0, 0, 1, 0).intersect2DUExtend(_line(0, 0, 2, 0))
    with pytest.raises(NonIntersectingLines):
        _line(0, 0, 1, 0).intersect2DU(_line(5, -1, 5, 1))
    for exc in (ParallelLines("p"), NonIntersectingLines("n"), CoincidentLines("c")):
        assert str(exc) == repr(exc.value)


def test_vertex_clipper_scale_equality_and_hash():
    v = Vertex(1.5, -2.25, 3)
    assert v.clipper_x() == 15_000_000 and v.clipper_y() == -22_500_000
    assert "1.5" in str(v)
    assert v == Vertex(1.5, -2.25, 3 + 1e-9)
    assert v != None  # noqa: E711 - exercising __eq__ with None
    assert hash(v) == hash(Vertex(1.5, -2.25, 3))
    assert v.isequal2(1.0, 1.0 + 1e-9)


def test_contour_helpers():
    sq = _square_contour(10)
    assert sq.is_closed() and sq.winding_area() == pytest.approx(100)
    assert not sq.clockwise()
    cw = Contour.from_path([(0, 0), (0, 10), (10, 10), (10, 0)], 0)
    assert cw.clockwise()
    box = sq.bounding_box()
    assert (box.verticies[0].x, box.verticies[1].y) == (0, 10)
    other = Contour.from_path([(5, -2), (12, 5), (5, 12), (-2, 5)], 0)  # diamond over the square
    assert sq.maybe_intersect(other)
    far = _square_contour(1)
    for seg in far.segments:
        seg.translate(Vertex(50, 50))
    assert not sq.maybe_intersect(far) and not far.maybe_intersect(sq)
    below = _square_contour(1)
    for seg in below.segments:
        seg.translate(Vertex(0, -20))
    assert not sq.maybe_intersect(below) and not below.maybe_intersect(sq)
    hits = sq.intersect_brute_force(other)
    assert len(hits) == 8  # each diamond edge crosses two square edges
    assert Contour().is_closed() is False
    assert Contour.from_path([], 1.0).segments == []
    assert "Contour" in str(sq)


def test_contour_from_clipper_scaled_points_and_disconnected_report(capsys):
    s = 10_000_000
    c = Contour.withClipperPolygon([(0, 0), (2 * s, 0), (2 * s, 2 * s)], 0.5)
    assert c.segments[1].verticies[1].x == pytest.approx(2.0) and c.zlevel == 0.5
    objs = Contour.withClipperPolygon([Vertex(0, 0), Vertex(s, 0), Vertex(s, s)], 0)
    assert len(objs.segments) == 3
    assert Contour.withClipperPolygon([], 0).segments == []
    broken = Contour()
    broken.segments = [_line(0, 0, 1, 0), _line(5, 5, 6, 5)]
    broken.has_disconnected_segments()
    out = capsys.readouterr().out
    assert "not closed" in out and "not within tolerance" in out
    sq = Contour.from_path([(0, 0), (4, 0), (4, 4), (0, 4)], 0)
    path = sq.clipper_points()
    assert path[0] == (0, 0) and len(path) == 5
    assert Contour().clipper_points() == []


# --- legacy plane helpers + segment cutting -------------------------------------


def _facet(*pts):
    f = Facet()
    f.verticies = [Vertex(*p) for p in pts]
    return f


def test_plane_facet_helpers():
    tri = _facet((0, 0, 0), (1, 0, 2), (0, 1, 2))
    assert plane.intersects(tri, 1.0) and not plane.intersects(tri, 3.0)
    with pytest.raises(Exception, match="3 verticies"):
        bad = Facet()
        bad.verticies = [Vertex(0, 0, 0)]
        plane.intersects(bad, 0)
    assert len(plane.find_intersecting_lines(tri, 1.0)) == 2
    on_plane_below = _facet((0, 0, 1), (1, 0, 1), (0, 1, 2))
    assert plane.find_intersecting_lines(on_plane_below, 1.0) == []  # face above, edge on plane
    for pts in (
        ((0, 0, 2), (1, 0, 1), (0, 1, 1)),
        ((0, 0, 1), (1, 0, 2), (0, 1, 1)),
    ):
        assert plane.find_intersecting_lines(_facet(*pts), 1.0) == []
    assert plane.get_intersecting_line(Vertex(0, 0, 1), Vertex(1, 0, 1), 1.0) is None
    assert plane.get_intersecting_line(Vertex(0, 0, 0), Vertex(1, 0, 2), 1.0) is not None
    assert plane.get_intersecting_line(Vertex(0, 0, 0), Vertex(1, 0, 0.5), 1.0) is None


def test_slice_at_and_segments_at_plane_on_a_cube():
    m = Model()
    cube = [
        ((0, 0, 0), (1, 0, 0), (1, 1, 0)), ((0, 0, 0), (1, 1, 0), (0, 1, 0)),
        ((0, 0, 1), (1, 1, 1), (1, 0, 1)), ((0, 0, 1), (0, 1, 1), (1, 1, 1)),
        ((0, 0, 0), (1, 0, 1), (1, 0, 0)), ((0, 0, 0), (0, 0, 1), (1, 0, 1)),
        ((1, 0, 0), (1, 1, 1), (1, 1, 0)), ((1, 0, 0), (1, 0, 1), (1, 1, 1)),
        ((1, 1, 0), (0, 1, 1), (0, 1, 0)), ((1, 1, 0), (1, 1, 1), (0, 1, 1)),
        ((0, 1, 0), (0, 0, 1), (0, 0, 0)), ((0, 1, 0), (0, 1, 1), (0, 0, 1)),
    ]
    m.facets = [_facet(*t) for t in cube]
    assert plane.slice_at(m, 0.5) != []  # builds the numpy cache lazily
    assert len(plane.slice_at(m, 0.5)) == 8 and plane.slice_at(m, 5.0) == []
    segs = plane.segments_at_plane(m, 0.5)
    assert len(segs) == 8
    assert sum(s.magnitude() for s in segs) == pytest.approx(4.0)
    assert plane.segments_at_plane(m, 5.0) == []
    assert plane.segments_at_plane(Model(), 0.5) == []  # empty mesh
    assert plane.slice_at(Model(), 0.5) == []


def test_segments_at_plane_dedups_vertex_touching_edges():
    m = Model()
    # plane passes exactly through one vertex: only a point, no segment
    m.facets = [_facet((0, 0, 0), (1, 0, 1), (0, 1, 1))]
    assert plane.segments_at_plane(m, 0.0) == []


# --- seam / wipe ----------------------------------------------------------------


def test_seam_modes_choose_expected_vertices():
    segs = _square_contour(10).segments
    assert choose_seam_index(segs, "none") == 0
    assert choose_seam_index(segs[:1], "aligned") == 0
    assert choose_seam_index(segs, "nearest", last_xy=(10, 10)) == 2
    assert choose_seam_index(segs, "nearest") == 0
    assert choose_seam_index(segs, "aligned", sticky_xy=(0, 10)) == 3
    assert choose_seam_index(segs, "bogus") == 0
    rear = choose_seam_index(segs, "rear")
    assert segs[rear].verticies[0].y == 0  # lowest Y, then lowest X


def test_prepare_contour_segments_rotates_open_and_none_unchanged():
    sq = _square_contour(10)
    segs, xy = prepare_contour_segments(sq, "nearest", last_xy=(10, 10))
    assert xy == (10.0, 10.0) and len(segs) == 4
    segs, xy = prepare_contour_segments(sq, "none")
    assert xy == (0.0, 0.0)
    open_c = Contour()
    open_c.segments = [_line(0, 0, 1, 0), _line(1, 0, 2, 5)]
    segs, xy = prepare_contour_segments(open_c, "aligned")
    assert xy == (0.0, 0.0) and segs[0] is open_c.segments[0]
    assert prepare_contour_segments(Contour(), "aligned") == ([], None)


def test_wipe_targets_tuck_and_backtrack():
    segs = _square_contour(10).segments
    pts = wipe_targets(segs, wipe_distance=1.0, wipe_on_loops=True)
    # tuck toward centroid first, then walk back along the last edge
    assert len(pts) == 2
    assert pts[0][0] > 0 and pts[0][1] < 10  # toward the centre from the end (0,0)
    assert pts[1][1] == pytest.approx(1.0) or pts[1][0] == pytest.approx(0.0)
    assert wipe_targets([], wipe_distance=1.0, wipe_on_loops=True) == []
    assert wipe_targets(segs, wipe_distance=0.0, wipe_on_loops=False) == []
    long_back = wipe_targets(segs, wipe_distance=15.0, wipe_on_loops=False)
    assert len(long_back) == 2  # spans two edges


# --- cooling --------------------------------------------------------------------


def _cooling_model(**kw):
    m = Model()
    m.min_layer_time = 10.0
    m.slow_down_min_speed = 600.0
    m.outer_perimeter_speed = m.inner_perimeter_speed = m.infill_speed = 3000
    for k, v in kw.items():
        setattr(m, k, v)
    return m


def test_cooling_floor_and_no_slowdown_cases():
    assert print_speed_floor_mm_min(_cooling_model()) == 600.0
    with pytest.raises(ValueError):
        print_speed_floor_mm_min(_cooling_model(slow_down_min_speed=0))
    assert layer_speed_scales(_cooling_model(min_layer_time=0), 1, 1, 1) == (1, 1, 1)
    assert layer_speed_scales(_cooling_model(), 5, 5, 5) == (1, 1, 1)  # already slow enough
    assert layer_speed_scales(_cooling_model(), 0, 0, 0) == (1, 1, 1)


def test_cooling_spares_outer_wall_until_internals_hit_floor():
    m = _cooling_model()
    outer, inner, infill = layer_speed_scales(m, 2.0, 2.0, 2.0)  # total 6 < 10
    assert outer == 1.0 and inner == pytest.approx(0.5) and infill == pytest.approx(0.5)
    # internals bottom out at the 600 mm/min floor (0.2 of 3000) and the outer wall slows too
    assert layer_speed_scales(m, 1.0, 0.1, 0.1) == pytest.approx((0.2, 0.2, 0.2))
    # internals at the floor already stretch the layer to min time: outer stays full speed
    assert layer_speed_scales(m, 5.0, 0.5, 0.5) == pytest.approx((1.0, 0.2, 0.2))
    outer, inner, infill = layer_speed_scales(m, 3.0, 0.0, 0.0)  # only outer wall exists
    assert inner == 1.0 and infill == 1.0 and outer == pytest.approx(0.3)


def test_cooling_uniform_when_outer_not_spared():
    m = _cooling_model(dont_slow_down_outer_wall=False)
    assert layer_speed_scales(m, 2.0, 2.0, 2.0) == pytest.approx((0.6, 0.6, 0.6))
    floor = layer_speed_scales(m, 0.1, 0.1, 0.1)
    assert floor == pytest.approx((0.2, 0.2, 0.2))


# --- perimeters -----------------------------------------------------------------


def test_simplify_contour_clipper_mode_and_collinear_merge():
    sq = _square_contour(10)
    out = simplify_contour(sq, slicer=True)
    assert out.winding_area() == pytest.approx(100)
    degenerate = Contour.from_path([(0, 0), (1, 1), (2, 2)], 0)
    assert simplify_contour(degenerate, slicer=True) is None
    straight = Contour()
    straight.segments = [_line(0, 0, 5, 0), _line(5, 0, 10, 0), _line(10, 0, 10, 10)]
    merged = simplify_contour(straight, tolerance=0.01)
    assert len(merged.segments) == 2
    assert merged.segments[0].magnitude() == pytest.approx(10)


def test_math_and_facet_misc():
    from pyslicer.geometry.math_utils import Math

    assert Math.float_eq(1, 1 + 1e-9) and not Math.float_eq(1, 1.1)
    assert math.isclose(_line(0, 0, 3, 4).magnitude(), 5)
