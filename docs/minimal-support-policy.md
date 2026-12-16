# Minimal overhang-support policy (research)

Research notes for a future support feature. Goal: use physical supports only where slow printing still fails; prefer easy removal and low filament.

pyslicer has overhang speed caps (`src/pyslicer/gcode/overhang.py`) and, since 0.4.0, optional columnar supports (`src/pyslicer/slicing/support.py`, README “Supports”). Implemented from this policy: default off, 60° default threshold, islands always supported, short bridges exempt, ignore tiny patches, Z gap 0.2 mm, interface layers, build-plate-only. Not yet: tree/organic style and bridge speed/flow/fan.

## Decision ladder (prefer earlier steps)

```mermaid
flowchart TD
  orient[Reorient or redesign] --> slow[Overhang slowdown plus cooling]
  slow --> bridge[Treat short horizontals as bridges]
  bridge --> need{Still fails?}
  need -->|No| nosupport[No supports]
  need -->|Yes| support[Sparse organic support only there]
```

1. **Orientation / design first** — [Prusa](https://help.prusa3d.com/article/modeling-with-3d-printing-in-mind_164135): chamfers over downward fillets; split parts; teardrop horizontal holes. Best “support” is none.
2. **Overhang slowdown + cooling** (already partially shipped) — [Bambu](https://wiki.bambulab.com/en/filament-acc/filament/print-quality/overhang): ~10–60 mm/s on overhangs, lower temp slightly, max fan for PLA. Geometric ceiling ≈ `atan(line_width × (1 − min_overlap) / layer_height)` (~53° from vertical at 0.4×0.2 with ~33% overlap) per [3DPrintCalcs](https://3dprintcalcs.uk/design/overhang-angle-calculator/).
3. **Bridges instead of supports** for short horizontal spans — separate problem from angled overhangs. Typical clean PLA spans ~15–20 mm; ~20–50 mm with tuned bridge speed/fan/flow; beyond ~50–80 mm often needs a mid-span pillar ([Qidi / Rigid Prints](https://www.rigidprints.co.uk/design-guide/overhangs-and-supports)).
4. **Supports only for “must fail” cases** — floating islands, near-horizontal shelves that are not short bridges, and angles past the printer’s calibrated overhang test **with** slowdown enabled.

## When supports are *not* required (do not generate)

| Situation | Why skip support |
|---|---|
| ≤ ~45° from vertical (conservative) | Classic overlap rule; most FDM handles this |
| ~45–60° from vertical on PLA + good cooling + overhang F caps | Common tuned range ([Rigid Prints](https://www.rigidprints.co.uk/design-guide/overhangs-and-supports), Prusa up to ~75° on strong cooling printers) |
| Short bridges (PLA ~≤20 mm; PETG shorter) | Bridging settings beat support scars |
| Tiny local overhangs | Orca `support_remove_small_overhang` / ignore-small — scar + waste for little gain |
| Cosmetic droop that next solid layers hide | Prefer quality settings over support |

**Material ceilings (from vertical, working maxima ~0.2 mm):** PLA ~55–60°, PETG ~45–50°, ABS/ASA ~40–45°, TPU/Nylon lower. Enclosure + weak cooling → lower the “no support” bar.

## When supports *are* required

- **Islands** — regions with no continuous path from bed through previous layers.
- **Past calibrated fail angle** — print an overhang test at the **same** layer height, speeds, and cooling as production; take the last clean step; only support steeper than that (with margin). Do not use a generic 45° if the machine clears 60° with slowdown.
- **Long horizontal shelves / bridges** beyond reliable bridge length for that material.
- **Heavy unsupported area** where even slow extrusion can’t stick (large 0% overlap patches over many layers)—not every outer segment that merely *benefits* from being slower.

## Angle convention (important)

Slicers disagree on wording:

- **From vertical** (design guides): 0° = wall, 45° = classic, 90° = ceiling.
- **Prusa “Overhang threshold”** ([docs](https://help.prusa3d.com/article/support-material_1698)): measured **from horizontal**; lower value → **fewer** supports. Example: if overhang test is clean to **60° from vertical**, set Prusa-style threshold ≈ **30°** (`90 − 60`).

For pyslicer config, prefer one explicit convention in schema docs (recommend: **degrees from vertical**, plus “support when steeper than X”).

## If support must be emitted: minimize waste + maximize removability

Industry consensus for **sparse / easy peel** ([Prusa Organic](https://help.prusa3d.com/article/organic-supports_480131), [Orca tree/organic](https://www.orcaslicer.com/wiki/print_settings/support/support_settings_support)):

| Knob | Minimal-waste / easy-remove default |
|---|---|
| Style | **Organic / tree** for organic & scattered overhangs (often 30–70% less material than grid). **Snug/normal or tree-hybrid** only for large flat mechanical shelves |
| Threshold | Calibrated high (few supports); ignore small overhangs **on** |
| Contact | Small tip (~0.5–0.8 mm); prefer interface layers over high tip density |
| Top Z gap | ~0.2 mm PLA; ~0.25–0.3 mm PETG/sticky (easier peel, slightly worse underside) |
| XY / branch spacing | Prefer fewer contact points; denser only if underside quality fails |
| Bed-only | Prefer when it still holds the part (fewer mid-air trees, easier cleanup) |
| Pattern density | Low body density; rely on thin interface under the part |

**Do not** default to dense grid under every >45° face—that fights the goal.

## How this maps onto pyslicer today

Already aligned with “slow before support”:

- `enable_dynamic_overhang_speeds` + `overhang_speed_*` (% of outer cruise by previous-layer overlap)
- `min_layer_time` / `dont_slow_down_outer_wall` / `slow_down_min_speed`

Gaps before any support feature:

- No bridge feature (speed/flow/fan) → risk of supporting things that should bridge
- `Layer.overhang` polygons computed in CLI then **unused**—not yet a support decision
- No support config keys (schema is `additionalProperties: false`)

## Recommended product policy (concrete defaults when we implement)

1. **Supports default OFF.**
2. Document: enable overhang slowdown before enabling supports.
3. When supports ON, default style **organic/tree**, **ignore small overhangs**, Z gap **0.2 mm**, tip **~0.8 mm** (tighten to 0.5 for easier peel if underside OK).
4. Default threshold: support only steeper than **~60° from vertical** for PLA-oriented defaults (aggressive “only when required”); expose a lower threshold for PETG/ABS profiles—not a single 45° that over-supports PLA.
5. **Bridge first**: classify short horizontal spans and print as bridges up to a configurable max length before placing support under them.
6. Detect **islands** as always-supported regardless of angle.

## Sources (primary)

- [Prusa — modeling / supports / organic](https://help.prusa3d.com/article/modeling-with-3d-printing-in-mind_164135)
- [Bambu — overhang + slowing](https://wiki.bambulab.com/en/filament-acc/filament/print-quality/overhang)
- [Orca — support styles / threshold / ignore small](https://www.orcaslicer.com/wiki/print_settings/support/support_settings_support)
- [3DPrintCalcs — geometric angle ceiling](https://3dprintcalcs.uk/design/overhang-angle-calculator/)
- [Rigid Prints — material tables + bridges](https://www.rigidprints.co.uk/design-guide/overhangs-and-supports)
