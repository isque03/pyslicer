"""Layered YAML configuration for pyslicer print settings."""

from __future__ import annotations

import json
import math
from functools import lru_cache
from importlib import resources
from pathlib import Path
from typing import Any, Mapping

import yaml
from jsonschema import Draft202012Validator

from pyslicer.limits import InputError, MAX_CONFIG_BYTES, MAX_CONFIG_FILES, read_text_input

# CLI-facing mm/s keys → Model attribute (stored as mm/min).
# Values are converted (*60) during canonicalize; merged dict is Model-native.
_SPEED_MM_S_TO_ATTR = {
    "outer_speed": "outer_perimeter_speed",
    "inner_speed": "inner_perimeter_speed",
    "infill_speed": "infill_speed",
    "max_corner_speed": "max_corner_speed",
    "slow_down_min_speed": "slow_down_min_speed",
    "first_layer_speed": "first_layer_speed",
}

# Model-native mm/min speed keys that share an attribute with an mm/s alias.
_SPEED_MM_MIN_ATTRS = frozenset(
    {
        "outer_perimeter_speed",
        "inner_perimeter_speed",
    }
)

# Non-speed aliases → Model attribute (same units).
_KEY_ALIASES = {
    "layer_height": "layerHeight",
    "num_perimeters": "number_perimeters",
}

# Groups of YAML keys that target the same Model attribute (mutually exclusive).
_MUTUAL_EXCLUSION_GROUPS = (
    frozenset({"outer_speed", "outer_perimeter_speed"}),
    frozenset({"inner_speed", "inner_perimeter_speed"}),
    frozenset({"layer_height", "layerHeight"}),
    frozenset({"num_perimeters", "number_perimeters"}),
)

# Print settings that may appear in YAML (Model attribute names).
_MODEL_SETTING_KEYS = frozenset(
    {
        "nozzle_diameter",
        "layerHeight",
        "retract_amount",
        "retract_speed",
        "unretract_speed",
        "default_print_speed",
        "outer_perimeter_speed",
        "inner_perimeter_speed",
        "infill_speed",
        "default_travel_speed",
        "default_z_speed",
        "max_corner_speed",
        "max_accel",
        "max_jerk",
        "min_corner_angle",
        "filament_diameter",
        "number_perimeters",
        "processing_threads",
        "infill_density",
        "infill_angle",
        "width_over_height",
        "perimeters_only",
        "append_perimeters",
        "perimeter_overlap_percent",
        "minimum_retract_travel",
        "print_temperature",
        "simplification_factor",
        "min_contour_area",
        "min_extrude",
        "firmware",
        "pressure_advance",
        "enable_dynamic_overhang_speeds",
        "overhang_speed_0",
        "overhang_speed_25",
        "overhang_speed_50",
        "overhang_speed_75",
        "min_layer_time",
        "slow_down_min_speed",
        "dont_slow_down_outer_wall",
        "seam_position",
        "wipe_distance",
        "wipe_on_loops",
        "seam_gap",
        "support_enable",
        "support_angle",
        "support_pattern",
        "support_density",
        "support_interface_layers",
        "support_z_gap",
        "support_xy_gap",
        "support_build_plate_only",
        "support_bridge_length",
        "bed_x",
        "bed_y",
        "max_z",
        "bed_margin",
        "origin_center",
        "place_on_bed",
        "bed_temperature",
        "fan_speed",
        "start_gcode",
        "end_gcode",
        "top_solid_layers",
        "bottom_solid_layers",
        "skirt_loops",
        "skirt_distance",
        "brim_width",
    }
)

_ALLOWED_YAML_KEYS = (
    _MODEL_SETTING_KEYS | frozenset(_KEY_ALIASES) | frozenset(_SPEED_MM_S_TO_ATTR)
)
_INTEGER_SETTINGS = frozenset({"number_perimeters", "num_perimeters", "processing_threads"})


class ConfigError(ValueError):
    """Invalid YAML config content or unknown keys."""


def _shallow_merge(base: dict[str, Any], overlay: Mapping[str, Any]) -> dict[str, Any]:
    merged = dict(base)
    merged.update(overlay)
    return merged


@lru_cache(maxsize=1)
def load_config_schema() -> dict[str, Any]:
    """Load the packaged JSON Schema for pyslicer YAML configs."""
    text = resources.files("pyslicer").joinpath("config.schema.json").read_text(
        encoding="utf-8"
    )
    return json.loads(text)


def validate_config(data: Mapping[str, Any], *, source: str | Path | None = None) -> None:
    """Validate config data against the JSON Schema. Raises ConfigError on failure."""
    where = f" in {source}" if source is not None else ""
    if any(not isinstance(key, str) for key in data):
        raise ConfigError(f"Invalid config{where}: setting names must be strings")
    for key, value in data.items():
        if key in _INTEGER_SETTINGS and type(value) is not int:
            raise ConfigError(f"Invalid config{where}: {key} must be an integer")
        if isinstance(value, (int, float)) and not _is_finite(value):
            raise ConfigError(f"Invalid config{where}: {key} must be finite")

    validator = Draft202012Validator(load_config_schema())
    messages = []
    for err in sorted(validator.iter_errors(data), key=lambda error: list(error.path)):
        path = ".".join(str(p) for p in err.path) or "(root)"
        messages.append(f"{path}: {err.message}")
    if messages:
        raise ConfigError(f"Invalid config{where}: " + "; ".join(messages))


def _is_finite(value):
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def validate_model_settings(model):
    """Validate the final effective settings, mapped back to the schema's units."""
    settings = {key: getattr(model, key) for key in _MODEL_SETTING_KEYS}
    # None means "unset" for optional settings (e.g. no bed, no start G-code).
    settings = {k: v for k, v in settings.items() if v is not None}
    # Outer and inner speeds already have separate native-unit schema keys.
    for key in _SPEED_MM_S_TO_ATTR.keys() & _MODEL_SETTING_KEYS:
        value = settings[key]
        if type(value) in (int, float) and _is_finite(value):
            settings[key] = value / 60.0
    validate_config(settings, source="effective settings")


def canonicalize_config(
    data: Mapping[str, Any], *, source: str | Path | None = None
) -> dict[str, Any]:
    """Map YAML keys to Model attributes with Model-native units.

    CLI-style speed keys (outer_speed, inner_speed, infill_speed, max_corner_speed,
    slow_down_min_speed) are mm/s and converted to mm/min.
    outer_perimeter_speed / inner_perimeter_speed are already mm/min.
    Dual keys that target the same attribute raise ConfigError.

    Note: YAML has no separate mm/min twin for infill_speed / max_corner_speed /
    slow_down_min_speed; those keys always mean mm/s (matching the CLI flags).
    """
    where = f" in {source}" if source is not None else ""
    for group in _MUTUAL_EXCLUSION_GROUPS:
        present = group & data.keys()
        if len(present) > 1:
            keys = ", ".join(sorted(present))
            raise ConfigError(
                f"Conflicting config keys{where}: {keys} set the same setting"
            )

    canonical: dict[str, Any] = {}
    for key, value in data.items():
        if key in _SPEED_MM_S_TO_ATTR:
            attr = _SPEED_MM_S_TO_ATTR[key]
            speed = float(value) * 60.0
            if not math.isfinite(speed):
                raise ConfigError(f"Invalid config{where}: {key} must be finite in mm/min")
            canonical[attr] = speed
        elif key in _SPEED_MM_MIN_ATTRS:
            canonical[key] = float(value)
        elif key in _KEY_ALIASES:
            canonical[_KEY_ALIASES[key]] = value
        else:
            canonical[key] = value
    for key in ("start_gcode", "end_gcode"):
        if isinstance(canonical.get(key), list):
            canonical[key] = "\n".join(canonical[key])
    return canonical


def load_config_file(path: str | Path) -> dict[str, Any]:
    """Load one YAML file and return Model-native canonical settings."""
    path = Path(path)
    try:
        text = read_text_input(path, MAX_CONFIG_BYTES, "Config file")
        data = yaml.safe_load(text)
    except (OSError, InputError, UnicodeError, yaml.YAMLError, RecursionError) as exc:
        raise ConfigError(f"Cannot read config {path}: {exc}") from exc
    if data is None:
        return {}
    if not isinstance(data, dict):
        raise ConfigError(f"Config root must be a mapping: {path}")
    validate_config(data, source=path)
    return canonicalize_config(data, source=path)


def load_layered_config(paths: list[str | Path]) -> dict[str, Any]:
    """Load YAML files in order; later layers replace overlapping Model settings."""
    if not paths:
        raise ConfigError("No config paths provided")
    if len(paths) > MAX_CONFIG_FILES:
        raise ConfigError(f"At most {MAX_CONFIG_FILES} config files are supported")
    merged: dict[str, Any] = {}
    for path in paths:
        layer = load_config_file(path)
        merged = _shallow_merge(merged, layer)
    return merged


def parse_config_paths(value: str) -> list[str]:
    """Split a comma-separated --config value into path strings."""
    paths = [p.strip() for p in value.split(",") if p.strip()]
    if not paths:
        raise ConfigError("No config paths provided")
    return paths


def apply_settings_to_model(model: Any, settings: Mapping[str, Any]) -> None:
    """Apply Model-native settings (already canonicalized) onto a Model."""
    for key, value in settings.items():
        setattr(model, key, value)


def apply_config_to_model(model: Any, config: Mapping[str, Any]) -> None:
    """Validate raw YAML keys, canonicalize to Model-native units, and apply.

    For already-canonical settings from load_layered_config, use
    apply_settings_to_model instead (avoids double-converting speeds).
    """
    validate_config(config)
    apply_settings_to_model(model, canonicalize_config(config))
