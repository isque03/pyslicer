"""Built-in printer profiles (YAML files in pyslicer/profiles/)."""

from importlib import resources

import yaml

from pyslicer.config import ConfigError, canonicalize_config, validate_config


def _dir():
    return resources.files("pyslicer").joinpath("profiles")


def list_printers():
    """Sorted profile names."""
    return sorted(p.name[: -len(".yaml")] for p in _dir().iterdir() if p.name.endswith(".yaml"))


def load_printer_profile(name):
    """Model-native settings for a built-in printer; ConfigError if unknown."""
    if name not in list_printers():
        raise ConfigError(
            f"Unknown printer '{name}'. Available: {', '.join(list_printers())}"
        )
    data = yaml.safe_load(_dir().joinpath(f"{name}.yaml").read_text(encoding="utf-8"))
    validate_config(data, source=f"profile {name}")
    return canonicalize_config(data, source=f"profile {name}")
