# pyslicer

pyslicer turns a 3D model file (STL) into printer instructions (G-code) for a filament 3D printer.

It reads the model, cuts it into layers, and generates walls, infill, and a browser preview of the print paths. PySlicer is early-stage software. Before running its G-code, confirm that the model placement and fixed startup and shutdown commands suit your printer. Automatic support generation is unavailable.

![Simulated #3DBenchy print at 2×](https://raw.githubusercontent.com/isque03/pyslicer/master/docs/benchy_demo.gif)

## Requirements

- Python 3.10 or newer
- A working pip install

## Install

```bash
python -m pip install pyslicer
```

The `demo` extra adds Python-based GIF rendering on Python 3.11 or newer. Install it with `python -m pip install "pyslicer[demo]"`. Slicing and HTML previews work on Python 3.10 without Pillow.

## Use it

```bash
python -m pyslicer model.stl output.gcode
```

Or, after install:

```bash
pyslicer model.stl output.gcode
```

Replace `model.stl` with your model path and `output.gcode` with where you want the G-code saved.

### Common options

| Option | What it does | Default |
|--------|----------------|---------|
| `-l` / `--layer-height` | Thickness of each layer, in mm | `0.1` |
| `-n` / `--num-perimeters` | How many outer wall loops to print | `3` |
| `-d` / `--filament-diameter` | Filament width, in mm | `1.75` |
| `-o` / `--perimeter_overlap_percent` | How much wall loops overlap (smaller means more overlap) | `1.0` |
| `-p` / `--perimeters_only` | Walls only; skip fill | off |
| `-a` / `--append_perimeters` | Also keep the original outline from the STL | off |
| `-v` / `--verbose` | Print more detail while running | off |

Example with a thicker layer and two walls:

```bash
pyslicer model.stl output.gcode -l 0.2 -n 2
```

### YAML config files

You can put print settings in one or more YAML files and pass them with `--config`.
Files are layered left-to-right: later files override overlapping settings and add new ones.
Explicit CLI flags always win over config (including `--no-perimeters-only` /
`--no-append-perimeters` to force booleans off).

```yaml
# base.yaml
layer_height: 0.2
num_perimeters: 3
nozzle_diameter: 0.4
outer_speed: 50

# fine.yaml
outer_speed: 40
print_temperature: 205
```

```bash
pyslicer model.stl out.gcode --config base.yaml,fine.yaml -l 0.15
```

Precedence: CLI historical defaults → config layers → CLI flags.
Speeds that match CLI names (`outer_speed`, `inner_speed`, `infill_speed`,
`max_corner_speed`) are in mm/s. You may instead set `outer_perimeter_speed` /
`inner_perimeter_speed` in mm/min (not both forms for the same setting).
`infill_speed` and `max_corner_speed` have no mm/min YAML twin—they always mean mm/s.
Other Model print settings use Model attribute names and native units (for example
`print_temperature` in °C).

### Bed, solid layers, skirt and machine settings

Without a printer profile pyslicer still drops the model to Z=0, prints layer 1 at
Z = layer height (each layer is sliced at its middle and printed at its top) and adds a
one-loop skirt. These keys (YAML / profile) control the rest:

| Key | Role |
|-----|------|
| `bed_x` / `bed_y` / `max_z` | Bed size and height in mm. With a bed set, the model is centred and rejected if it (or the skirt/brim) does not fit |
| `bed_margin` | Keep-out from every bed edge for part, skirt and brim |
| `origin_center` | `true` when printer `0,0` is the bed centre (default front-left) |
| `place_on_bed` | `false` slices where the STL puts it (bounds are still checked) |
| `top_solid_layers` / `bottom_solid_layers` | Solid layers under/over every exposed surface (default 4 / 4); computed from the layer geometry |
| `infill_density` | Sparse infill, 0–1 (line pitch = line width / density); solid skins are always 100 % |
| `skirt_loops` / `skirt_distance` / `brim_width` | Default 1 loop, 3 mm gap, no brim |
| `bed_temperature` | Emits `M140`/`M190` before the nozzle heats |
| `fan_speed` | PWM 0–255; off for layers 1–2, on from layer 3 |
| `first_layer_speed` | mm/s cap for every feature on layer 1 |
| `start_gcode` / `end_gcode` | String or list of lines replacing the built-in header/footer. Placeholders: `{print_temperature}`, `{bed_temperature}`; end only: `{print_height}`, `{park_z}`, `{bed_x}`, `{bed_y}` |

`number_perimeters` counts shells beyond the first, so `2` prints three walls.

Safety check for any generated file:

```python
from pyslicer.gcode.validate import validate_gcode
problems = validate_gcode(open("out.gcode").read(), bed_x=220, bed_y=220, max_z=250, layer_height=0.2)
```

### Printer profiles

```bash
pyslicer --list-printers
pyslicer model.stl out.gcode --printer ender3
```

Profiles: `ender3`, `ender5`, `bambu_p1s`, `bambu_p1p`, `bambu_x1c`. Order of precedence:
profile, then `--config` files, then CLI flags. **Every profile is UNTESTED ON HARDWARE**;
each value's source is noted in the YAML under `src/pyslicer/profiles/`.

## Printing at a university MakerSpace

> Status: nothing here has been run on a MakerSpace printer. Treat it as a checklist, not a
> guarantee.

- **Normal flow:** MakerSpace users slice STL files in Orca Slicer and send the result from
  there. pyslicer is an alternative slicer, not a replacement for that workflow.
- **Printers:** Creality Ender 3 and Ender 5, Bambu Lab P1 and X1 series (exact models
  unconfirmed; all 256 × 256 × 256 mm). Heated beds, 1.75 mm filament, PLA.
- **Ender 3 / Ender 5:** plain `.gcode` copied to the SD card (or sent over USB) is what these
  printers expect. Use `--printer ender3` or `ender5`.
- **Bambu P1 / X1:** plain `.gcode` can be started from the SD card. Because it is not a Bambu
  project, the printer's own start routine (auto bed levelling, flow calibration, AMS filament
  mapping) is *not* run, only the Marlin-style start code in the profile. This is inferred from
  how Bambu embeds those steps in the slicer-generated start G-code; it was not verified on a
  printer. Network sending (Bambu Studio/Handy/LAN) wants a `.gcode.3mf` project; wrapping
  pyslicer output in one is **not implemented**.
- **No supports:** orient models so they print without overhangs (see
  [docs/minimal-support-policy.md](docs/minimal-support-policy.md) if present in your checkout).
- **Before a first real print:** have the Fab Tech review the start/end G-code, watch the whole
  first layer, and keep a hand on the stop button.

### Print quality settings

Defaults bias **outer walls slower than inner** (50 vs 80 mm/s) for surface finish.
Recover print time on inner walls and infill; keep the outer/inner gap modest if
pressure advance is not tuned (large flow drops can blob at the seam).

| Key | Role |
|-----|------|
| `firmware` | `none` / `klipper` / `marlin` / `rrf` — dialect for optional PA emit |
| `pressure_advance` | Firmware-native PA/LA value; emitted only when `firmware` ≠ `none` |
| `seam_position` | `aligned` / `nearest` / `rear` / `none` |
| `wipe_distance` / `wipe_on_loops` / `seam_gap` | Seam cleanup (portable `G1` moves) |
| `enable_dynamic_overhang_speeds` | Overlap % vs previous layer → lower `F` |
| `overhang_speed_0`…`_75` | Percent of outer cruise at 0/25/50/75% overlap |
| `min_layer_time` | Seconds; `0` disables cooling slowdown |
| `dont_slow_down_outer_wall` | Prefer slowing inner/infill (default true) |
| `slow_down_min_speed` | Floor in mm/s for cooling/overhang slowdowns |

Pressure advance is machine-side and **not** portable across firmwares:

- Klipper: `SET_PRESSURE_ADVANCE ADVANCE=…`
- Marlin: `M900 K…` (requires `LIN_ADVANCE` in the firmware build)
- RRF: `M572 D0 S…`

Values are not interchangeable. Default `firmware: none` emits nothing.
Do not use slicer coasting / “advanced pressure” hacks with Klipper.

Available keys and types are defined in
[`src/pyslicer/config.schema.json`](https://github.com/isque03/pyslicer/blob/master/src/pyslicer/config.schema.json)
(validated automatically when you pass `--config`).
In VS Code / yaml-language-server, point a file at the schema like this:

```yaml
# yaml-language-server: $schema=./src/pyslicer/config.schema.json
layer_height: 0.2
outer_speed: 50
inner_speed: 80
```

## Print-readiness report

`--report report.json` writes a machine-readable report next to the G-code, for people and AI agents:

```json
{"version": 1, "ok": false, "summary": {"layers": 100, "facets": 12, "heightMm": 20},
 "warnings": [{"code": "OVERHANG_NEEDS_SUPPORT", "severity": "warning", "cause": "...", "fix": "...", "count": 12, "where": "first at z=10.20 mm"}]}
```

Codes: `MESH_NOT_WATERTIGHT`, `MESH_NON_MANIFOLD`, `LAYERS_WITHOUT_WALLS`, `OVERHANG_NEEDS_SUPPORT`, `SMALL_BED_CONTACT`. When slicing stops, the report is still written, with `ok: false` and an `error` (`OPEN_CONTOURS`, `MODEL_BELOW_BED`, `MODEL_DOES_NOT_FIT` or `SLICE_REJECTED`) carrying `cause` and `fix`. In Python use `pyslicer.report.build_report(model, layers)`.

## Preview G-code in a browser

After you have a `.gcode` file:

```bash
python -m pyslicer.preview output.gcode preview.html
```

Or while slicing, write both at once:

```bash
pyslicer model.stl output.gcode --html-preview preview.html
```

Open the HTML file in any browser. You get a rotatable 3D view of the toolpaths
(drag to spin, scroll to zoom), per-layer 2D drawings, and the full G-code listing.

## Demo: slice #3DBenchy and open the viewer

Downloads the CC0 [#3DBenchy](https://www.3dbenchy.com/) model (if needed),
slices it, writes an HTML preview, and opens it in your default browser
(macOS, Windows, and Linux):

```bash
python -m pyslicer.demo
```

Or, after install:

```bash
pyslicer-demo
```

Useful flags: `--no-open`, `--force-download`, `-l 0.4`, `-n 2`,
`--write-readme-gif` (writes `docs/benchy_demo.gif` at 2×; needs Python 3.11 or newer and Pillow 13.0.0 or newer).

In the HTML viewer you can **Record movie** (WebM) or **Export GIF** of the simulation.

## Processing customer files

See [Hosted slicing and previews](https://github.com/isque03/pyslicer/blob/master/docs/HOSTED_FILES.md) for local input limits and how to run PySlicer in an isolated worker.

## Tests

From the repository checkout:

```bash
python -m pip install -e ".[dev]"
pytest
```

To also check that most of the code is covered by tests:

```bash
pytest --cov=pyslicer
```


## Project layout

- `src/pyslicer/` — the slicer code (geometry, slicing, fill, G-code)
- `tests/` — unit tests, including checks that G-code numbers and commands are correct
- `pyproject.toml` — package and dependency settings
- [Release procedure](https://github.com/isque03/pyslicer/blob/master/docs/PUBLISHING.md)

## License

MIT. See [LICENSE](https://github.com/isque03/pyslicer/blob/master/LICENSE).
