# Changelog

## 0.4.0

- Automatic supports (off by default): overhang and island detection, short-bridge exemption,
  columnar `lines`/`grid` supports with interface layers, Z and XY gaps, build-plate-only mode,
  skirt/brim that wraps supports. CLI `--supports` and `--support-*`, YAML `support_*` keys.
- `pyslicer.slice_file(stl, gcode, supports=True, **settings)` Python entry point.
- The print-readiness report no longer warns `OVERHANG_NEEDS_SUPPORT` when supports are on.
- `clipper_ops.merge_polygons`: non-zero-fill union for combining region sets.

## 0.3.1

- `--report`: structured print-readiness warnings with cause and fix.

## 0.3.0

- Bed placement, solid skins, skirt/brim, printer profiles, G-code validator.
