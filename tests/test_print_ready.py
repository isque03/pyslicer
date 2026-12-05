"""Print-readiness: bed placement, solid skins, skirt/brim, profiles, G-code safety."""

import math
import re
from pathlib import Path

import pyclipper
import pytest

from pyslicer import clipper_ops
from pyslicer.cli import build_arg_parser, configure_model, main, run
from pyslicer.config import ConfigError, validate_config
from pyslicer.gcode.parse import parse_gcode
from pyslicer.gcode.validate import validate_gcode
from pyslicer.mesh import Model, read_file
from pyslicer.mesh.placement import BedFitError, place_on_bed, xy_bounds
from pyslicer.printers import list_printers, load_printer_profile
from pyslicer.slicing import slice_model
from pyslicer.slicing.process import layer_plan
from pyslicer.slicing.skirt import build_skirt
from pyslicer.slicing.solid import build_infill, classify_layer

ROOT = Path(__file__).parent.parent
CUBE = ROOT / "tests" / "fixtures" / "cube_10mm.stl"
BENCHY = ROOT / "samples" / "3DBenchy.stl"
PRINTERS = {
    "ender3": (220, 220, 250),
    "ender5": (220, 220, 300),
    "bambu_p1s": (256, 256, 256),
    "bambu_p1p": (256, 256, 256),
    "bambu_x1c": (256, 256, 256),
}


def _sliced_cube(**settings):
    model = Model()
    model.layerHeight = settings.pop("layerHeight", 0.5)
    model.number_perimeters = 1
    model.perimeters_only = False
    for k, v in settings.items():
        setattr(model, k, v)
    read_file(str(CUBE), model)
    place_on_bed(model)
    layers = slice_model(model)
    return model, layers


def _net_area(rings):
    """Area with holes subtracted (signed ring areas cancel by orientation)."""
    return abs(sum(pyclipper.Area(pyclipper.scale_to_clipper(r, 1e7)) for r in rings)) / 1e14


def _square(x, y, size):
    return [(x, y), (x + size, y), (x + size, y + size), (x, y + size)]


# --- layer plan / first layer Z ---------------------------------------------


def test_layer_plan_prints_at_top_slices_at_middle():
    plan = layer_plan(0.0, 1.0, 0.2)
    assert len(plan) == 5
    assert plan[0] == pytest.approx((0.2, 0.1))
    assert plan[-1] == pytest.approx((1.0, 0.9))


def test_layer_plan_partial_last_layer_and_min_one():
    assert len(layer_plan(0.0, 1.05, 0.2)) == 6
    assert len(layer_plan(0.0, 0.01, 0.2)) == 1


def test_first_layer_z_is_layer_height():
    _, layers = _sliced_cube(layerHeight=0.5)
    zs = sorted(ly.z for ly in layers)
    assert zs[0] == pytest.approx(0.5)
    assert len(zs) == 20
    for ly in layers:
        for contour in ly.perimeters[0]:
            assert all(s.verticies[0].z == pytest.approx(ly.z) for s in contour.segments)


def test_slice_rejects_model_below_bed():
    model = Model()
    read_file(str(CUBE), model)
    model.zmin = -1.0
    with pytest.raises(ValueError, match="below the bed"):
        slice_model(model)


# --- placement ---------------------------------------------------------------


def _shift(model, dx, dy, dz):
    for facet in model.facets:
        for v in facet.verticies:
            v.x += dx
            v.y += dy
            v.z += dz
    model.zmin += dz
    model.zmax += dz
    model.rebuild_facet_arrays()


def test_place_centres_on_front_left_bed_and_drops_to_zero():
    model = Model()
    read_file(str(CUBE), model)
    _shift(model, 300, -40, 7)
    model.bed_x, model.bed_y = 220, 200
    place_on_bed(model)
    xmin, ymin, xmax, ymax = xy_bounds(model)
    assert (xmin + xmax) / 2 == pytest.approx(110, abs=0.1)
    assert (ymin + ymax) / 2 == pytest.approx(100, abs=0.1)
    assert model.zmin == pytest.approx(0.0)
    assert min(f.verticies[i].z for f in model.facets for i in range(3)) == pytest.approx(0.0)
    assert model.facet_zmin.min() == pytest.approx(0.0)


def test_place_centres_on_origin_center_bed():
    model = Model()
    read_file(str(CUBE), model)
    _shift(model, 50, 50, 0)
    model.bed_x = model.bed_y = 200
    model.origin_center = True
    place_on_bed(model)
    xmin, ymin, xmax, ymax = xy_bounds(model)
    assert (xmin + xmax) / 2 == pytest.approx(0, abs=0.1)
    assert (ymin + ymax) / 2 == pytest.approx(0, abs=0.1)


def test_place_without_bed_only_drops_z():
    model = Model()
    read_file(str(CUBE), model)
    _shift(model, 30, 30, -4)
    before = xy_bounds(model)
    place_on_bed(model)
    assert xy_bounds(model) == before
    assert model.zmin == pytest.approx(0.0)


def test_place_off_leaves_model_but_still_checks_bed():
    model = Model()
    read_file(str(CUBE), model)
    model.place_on_bed = False
    model.bed_x = model.bed_y = 220
    with pytest.raises(BedFitError):  # cube sits at 0..10: inside, ok with margin 0
        model.bed_margin = 5
        place_on_bed(model)
    assert model.zmin == pytest.approx(0.0)


def test_bed_overflow_xy_and_height_errors():
    model = Model()
    read_file(str(CUBE), model)
    model.bed_x = model.bed_y = 8
    with pytest.raises(BedFitError, match="usable bed"):
        place_on_bed(model)
    model = Model()
    read_file(str(CUBE), model)
    model.max_z = 5
    with pytest.raises(BedFitError, match="max_z"):
        place_on_bed(model)


def test_bed_margin_shrinks_usable_area():
    model = Model()
    read_file(str(CUBE), model)
    model.bed_x = model.bed_y = 20
    model.bed_margin = 6  # usable 8x8 < 10
    with pytest.raises(BedFitError):
        place_on_bed(model)


# --- solid skins ---------------------------------------------------------------


def test_classify_interior_layer_is_all_sparse_and_ends_all_solid():
    regions = [[_square(0, 0, 20)] for _ in range(10)]
    solid, sparse = classify_layer(regions, 5, 2, 2, 0.1)
    assert solid == [] and sum(map(clipper_ops.ring_area, sparse)) == pytest.approx(400)
    for i in (0, 1, 8, 9):  # within 2 of bed / top
        solid, sparse = classify_layer(regions, i, 2, 2, 0.1)
        assert sparse == []
        assert sum(map(clipper_ops.ring_area, solid)) == pytest.approx(400)


def test_classify_step_makes_only_exposed_area_solid():
    big, small = [_square(0, 0, 20)], [_square(5, 5, 10)]
    regions = [big] * 6 + [small] * 6
    solid, sparse = classify_layer(regions, 5, 2, 2, 0.1)  # top of the wide part
    assert _net_area(solid) == pytest.approx(400 - 100)
    assert _net_area(sparse) == pytest.approx(100)
    # two layers lower the small plateau no longer reaches 2 layers above
    solid, _ = classify_layer(regions, 3, 2, 2, 0.1)
    assert solid == [] or sum(map(clipper_ops.ring_area, solid)) == pytest.approx(0, abs=1)


def test_classify_drops_slivers_and_empty_layers():
    regions = [[_square(0, 0, 20)], [_square(0, 0, 20.1)]] + [[_square(0, 0, 20)]] * 6
    solid, sparse = classify_layer(regions, 0, 1, 1, 1.0)
    assert all(clipper_ops.ring_area(r) >= 1.0 for r in solid + sparse)
    assert classify_layer([[]], 0, 2, 2, 0.1) == ([], [])


def test_build_infill_solid_counts_and_density():
    model, layers = _sliced_cube(top_solid_layers=3, bottom_solid_layers=2, infill_density=0.2)
    build_infill(layers, model)
    layers.sort(key=lambda ly: ly.z)
    counts = [len(ly.infill) for ly in layers]
    n = len(layers)
    # solid skins print dense lines; sparse interior prints far fewer
    sparse_n = counts[n // 2]
    assert sparse_n > 0
    for i in (0, 1, n - 3, n - 2, n - 1):
        assert counts[i] > 2 * sparse_n
    assert counts[2] <= sparse_n + 1 and counts[n - 4] <= sparse_n + 1  # first non-solid layers
    # line pitch follows infill_density: width / density
    mid = layers[n // 2].infill
    ys = sorted({round(abs(s.verticies[0].x - s.verticies[1].x), 3) for s in mid})
    assert ys  # lines exist
    model2, layers2 = _sliced_cube(top_solid_layers=3, bottom_solid_layers=2, infill_density=0.4)
    build_infill(layers2, model2)
    layers2.sort(key=lambda ly: ly.z)
    assert len(layers2[n // 2].infill) > sparse_n


def test_build_infill_perimeters_only_and_zero_density():
    model, layers = _sliced_cube(perimeters_only=True)
    build_infill(layers, model)
    assert all(ly.infill == [] for ly in layers)
    model, layers = _sliced_cube(infill_density=0.0, top_solid_layers=1, bottom_solid_layers=1)
    build_infill(layers, model)
    layers.sort(key=lambda ly: ly.z)
    assert layers[len(layers) // 2].infill == []
    assert layers[0].infill


# --- skirt / brim ----------------------------------------------------------------


def _bbox(contours):
    pts = [(s.verticies[0].x, s.verticies[0].y) for c in contours for s in c.segments]
    xs, ys = zip(*pts)
    return min(xs), min(ys), max(xs), max(ys)


def test_skirt_loops_surround_part():
    model, layers = _sliced_cube(skirt_loops=2, skirt_distance=3.0)
    layers.sort(key=lambda ly: ly.z)
    build_skirt(layers, model)
    skirt = layers[0].skirt
    assert len(skirt) == 2
    part = _bbox(layers[0].perimeters[0])
    outer, inner = _bbox([skirt[0]]), _bbox([skirt[1]])
    w = model.offset()
    # outermost first, spaced one bead apart, first loop 3 mm clear of the part outline
    assert outer[2] - inner[2] == pytest.approx(w, abs=0.05)
    assert inner[2] - (part[2] + w / 2) == pytest.approx(3.0 + w / 2, abs=0.05)
    assert outer[0] < part[0] and outer[3] > part[3]
    assert all(c.zlevel == pytest.approx(layers[0].z) for c in skirt)


def test_brim_loops_touch_part_and_skirt_clears_brim():
    model, layers = _sliced_cube(skirt_loops=1, skirt_distance=2.0, brim_width=2.0)
    layers.sort(key=lambda ly: ly.z)
    build_skirt(layers, model)
    w = model.offset()
    brim_n = math.ceil(2.0 / w)
    assert len(layers[0].skirt) == 1 + brim_n
    part = _bbox(layers[0].perimeters[0])
    innermost = _bbox([layers[0].skirt[-1]])
    assert innermost[2] - part[2] == pytest.approx(w, abs=0.05)  # one bead outside the wall
    outer_skirt = _bbox([layers[0].skirt[0]])
    outer_brim = _bbox([layers[0].skirt[1]])
    assert outer_skirt[2] - outer_brim[2] == pytest.approx(2.0 + w, abs=0.05)


def test_skirt_off_and_bed_overflow():
    model, layers = _sliced_cube(skirt_loops=0, brim_width=0)
    build_skirt(layers, model)
    assert layers[0].skirt == []
    build_skirt([], model)  # no layers: no-op
    model, layers = _sliced_cube(skirt_loops=3, skirt_distance=10.0)
    model.bed_x = model.bed_y = 22  # part (10) fits, skirt (~40) does not
    with pytest.raises(BedFitError, match="Skirt"):
        build_skirt(sorted(layers, key=lambda ly: ly.z), model)


# --- profiles / config ------------------------------------------------------------


def test_all_profiles_listed_valid_and_marked_untested():
    assert set(PRINTERS) <= set(list_printers())
    for name, (bx, by, mz) in PRINTERS.items():
        s = load_printer_profile(name)
        assert (s["bed_x"], s["bed_y"], s["max_z"]) == (bx, by, mz)
        assert s["nozzle_diameter"] == 0.4 and s["layerHeight"] == 0.2
        assert s["print_temperature"] == 210 and s["bed_temperature"] == 60
        assert s["filament_diameter"] == 1.75 and s["origin_center"] is False
        assert "{bed_temperature}" in s["start_gcode"] and "G91" not in s["end_gcode"]
        text = (ROOT / "src/pyslicer/profiles" / f"{name}.yaml").read_text()
        assert "UNTESTED ON HARDWARE" in text
    assert load_printer_profile("ender3")["retract_amount"] == 5
    assert load_printer_profile("bambu_p1s")["retract_amount"] == 0.8


def test_unknown_printer_errors_and_list_flag(capsys):
    with pytest.raises(ConfigError, match="Unknown printer"):
        load_printer_profile("nope")
    with pytest.raises(SystemExit) as exc:
        build_arg_parser().parse_args(["--list-printers"])
    assert exc.value.code == 0
    assert "ender3" in capsys.readouterr().out.split()


def test_printer_then_config_then_cli_precedence(tmp_path):
    cfg = tmp_path / "c.yaml"
    cfg.write_text("print_temperature: 200\nlayer_height: 0.16\nbed_temperature: 55\n")
    args = build_arg_parser().parse_args(
        [str(CUBE), "o.gcode", "--printer", "ender3", "--config", str(cfg), "-l", "0.12"]
    )
    m = configure_model(args)
    assert m.bed_x == 220 and m.retract_amount == 5  # printer
    assert m.print_temperature == 200 and m.bed_temperature == 55  # config over printer
    assert m.layerHeight == 0.12  # CLI over both


def test_new_settings_validate_and_start_gcode_list_joined(tmp_path):
    with pytest.raises(ConfigError):
        validate_config({"fan_speed": 300})
    with pytest.raises(ConfigError):
        validate_config({"bed_x": 0})
    cfg = tmp_path / "c.yaml"
    cfg.write_text("start_gcode:\n  - G28\n  - M106 S0\nend_gcode: M84\n")
    args = build_arg_parser().parse_args([str(CUBE), "o", "--config", str(cfg)])
    m = configure_model(args)
    assert m.start_gcode == "G28\nM106 S0" and m.end_gcode == "M84"


# --- end-to-end G-code ----------------------------------------------------------------


def _slice(tmp_path, stl, printer=None, *extra):
    out = tmp_path / "o.gcode"
    argv = [str(stl), str(out)] + (["--printer", printer] if printer else []) + list(extra)
    run(build_arg_parser().parse_args(argv))
    return out.read_text()


def _extrusion_moves(text):
    """[(line_no, params)] for G1 moves with XY and positive E progress."""
    moves, e = [], 0.0
    for n, (cmd, p) in enumerate(parse_gcode(text)):
        if cmd == "G92" and "E" in p:
            e = p["E"]
        if cmd == "G1" and "E" in p:
            if p["E"] > e and ("X" in p or "Y" in p):
                moves.append((n, p))
            e = p["E"]
    return moves


def test_ender3_cube_gcode_properties(tmp_path):
    text = _slice(tmp_path, CUBE, "ender3", "-l", "0.3")
    cmds = parse_gcode(text)
    names = [c for c, _ in cmds]
    first_extrude = _extrusion_moves(text)[0][0]
    # bed + nozzle wait before any extrusion, bed first
    assert names.index("M190") < names.index("M109") < first_extrude
    assert dict(cmds[names.index("M190")][1])["S"] == 60
    # no unresolved placeholders, no relative moves, heaters off at the end
    assert "{" not in text and "G91" not in text
    assert names[-1] == "M84" and names[-5:-1].count("M104") + names[-5:-1].count("M140") >= 1
    tail = text[text.rindex("--- ender3: finish"):]
    assert "M104 S0" in tail and "M140 S0" in tail
    # first printed layer sits at exactly the layer height
    layer_zs = [float(z) for z in re.findall(r";; New Layer Z: ([0-9.]+)", text)]
    assert layer_zs[0] == pytest.approx(0.3)
    assert validate_gcode(text, 220, 220, 250, 0.3) == []
    # model (everything after the purge) centred on the 220 mm bed
    body = text[text.index(";; New Layer Z"):]
    xs = [p["X"] for _, p in _extrusion_moves(body) if "X" in p]
    ys = [p["Y"] for _, p in _extrusion_moves(body) if "Y" in p]
    assert (min(xs) + max(xs)) / 2 == pytest.approx(110, abs=0.1)
    assert (min(ys) + max(ys)) / 2 == pytest.approx(110, abs=0.1)
    # park Z is model top (10) + 10
    top = layer_zs[-1]
    assert f"G1 Z{top + 10:g} F600" in tail


def test_fan_off_first_layers_on_from_third(tmp_path):
    text = _slice(tmp_path, CUBE, "ender3", "-l", "0.5")
    lines = text.splitlines()
    fan_on = [i for i, ln in enumerate(lines) if ln.startswith("M106 S255")]
    layer_idx = [i for i, ln in enumerate(lines) if ln.startswith(";; New Layer Z")]
    assert len(fan_on) == 1
    assert layer_idx[2] < fan_on[0] < layer_idx[3]
    assert not any(ln.startswith("M106 S255") for ln in lines[: layer_idx[2]])


def test_first_layer_speed_caps_print_moves(tmp_path):
    cfg = tmp_path / "fast.yaml"
    cfg.write_text("min_layer_time: 0\n")  # tiny cube would otherwise slow every layer
    text = _slice(tmp_path, CUBE, "bambu_p1s", "-l", "0.5", "--config", str(cfg))
    marks = [m.start() for m in re.finditer(r";; New Layer Z", text)]
    bare = r"^G1 F([0-9.]+)$"  # the writer's cruise-speed lines
    first = [float(x) for x in re.findall(bare, text[marks[0]:marks[1]], re.M)]
    later = [float(x) for x in re.findall(bare, text[marks[3]:], re.M)]
    assert first and max(first) <= 30 * 60 + 1e-6
    assert max(later) > 30 * 60


def test_skirt_printed_before_first_layer_perimeters(tmp_path):
    text = _slice(tmp_path, CUBE, "ender3", "-l", "0.5")
    assert text.index(";; Skirt/brim") < text.index(";; Perimeter")
    assert text.index(";; New Layer Z") < text.index(";; Skirt/brim")


def test_cli_bed_overflow_exits_2(tmp_path, capsys):
    cfg = tmp_path / "small.yaml"
    cfg.write_text("bed_x: 8\nbed_y: 8\n")
    with pytest.raises(SystemExit) as exc:
        main([str(CUBE), str(tmp_path / "o.gcode"), "--config", str(cfg)])
    assert exc.value.code == 2
    assert "usable bed" in capsys.readouterr().err


def test_no_profile_defaults_keep_legacy_header_and_footer(tmp_path):
    text = _slice(tmp_path, CUBE, None, "-l", "2.0")
    assert "M109 S180" in text and "G28       ; Home all axes" in text
    assert "M190" not in text and "M106 S255" not in text
    assert text.rstrip().endswith("G90     ; Absolute")
    assert float(re.findall(r";; New Layer Z: ([0-9.]+)", text)[0]) == pytest.approx(2.0)


def test_bed_temperature_without_profile_heats_bed_first(tmp_path):
    cfg = tmp_path / "b.yaml"
    cfg.write_text("bed_temperature: 65\n")
    text = _slice(tmp_path, CUBE, None, "-l", "2.0", "--config", str(cfg))
    assert text.index("M190 S65") < text.index("M109 S180")


# --- validator -----------------------------------------------------------------------


def test_validate_gcode_flags_problems():
    bad = "G1 X300 Y10 Z0.2\nG1 X10 Y-1 Z0.2\nG1 Z999\nG91\nG1 Z0.05\nG1 X5 Y5 E1\n"
    problems = validate_gcode(bad, 220, 220, 250, 0.2)
    joined = " | ".join(problems)
    assert "X=300" in joined and "Y=-1" in joined and "Z=999" in joined
    assert "G91" in joined and "extruding at Z=0.05" in joined
    ok = "G1 X1 Y1 Z0.2\nG92 E0\nG1 X5 Y5 E1\n"
    assert validate_gcode(ok, 220, 220, 250, 0.2) == []
    assert validate_gcode("G1 X-100 Y-100", 220, 220, 250, 0.2, origin_center=True) == []
    assert validate_gcode("G1 X-111", 220, 220, 250, 0.2, origin_center=True)


@pytest.mark.parametrize("stl", [CUBE, BENCHY], ids=["cube", "benchy"])
@pytest.mark.parametrize("printer", sorted(PRINTERS))
def test_every_profile_slices_both_models_within_bed(tmp_path, printer, stl):
    bx, by, mz = PRINTERS[printer]
    text = _slice(tmp_path, stl, printer, "-l", "0.3")
    assert validate_gcode(text, bx, by, mz, 0.3) == []
    moves = _extrusion_moves(text)
    assert moves
    zs = [float(z) for z in re.findall(r"Z([0-9.]+)", text)]
    assert min(zs) > 0 and max(zs) <= mz
    assert "{" not in text
