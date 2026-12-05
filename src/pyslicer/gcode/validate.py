"""Static safety check of generated G-code against a bed volume."""

from pyslicer.gcode.parse import parse_gcode


def validate_gcode(text, bed_x, bed_y, max_z, layer_height, origin_center=False):
    """Return a list of problems (empty = ok).

    Checks every explicit X/Y/Z word on G0/G1 lies on the bed, that no relative
    positioning (G91) is used, and that every extruding move is at Z >= layer_height.
    """
    if origin_center:
        xr, yr = (-bed_x / 2.0, bed_x / 2.0), (-bed_y / 2.0, bed_y / 2.0)
    else:
        xr, yr = (0.0, bed_x), (0.0, bed_y)
    eps = 1e-6
    problems = []
    z = None
    e = 0.0
    for n, (cmd, p) in enumerate(parse_gcode(text), 1):
        if cmd == "G91":
            problems.append(f"cmd {n}: relative positioning (G91)")
        if cmd == "G92" and "E" in p:
            e = p["E"]
        if cmd not in ("G0", "G1"):
            continue
        for axis, (lo, hi) in (("X", xr), ("Y", yr), ("Z", (0.0, max_z))):
            if axis in p and not lo - eps <= p[axis] <= hi + eps:
                problems.append(f"cmd {n}: {axis}={p[axis]} outside [{lo}, {hi}]")
        if "Z" in p:
            z = p["Z"]
        if "E" in p:
            if p["E"] > e + eps and ("X" in p or "Y" in p):
                if z is None or z < layer_height - eps:
                    problems.append(f"cmd {n}: extruding at Z={z} < layer {layer_height}")
            e = p["E"]
    return problems
