"""Programmatic entry point: slice an STL to G-code without building CLI args by hand."""

from pyslicer.cli import _CLI_SETTING_DESTS, build_arg_parser, run
from pyslicer.config import ConfigError


def slice_file(stl, output, *, supports=None, config=None, printer=None,
               report=None, html_preview=None, **settings):
    """Slice ``stl`` to ``output`` G-code.

    ``supports`` turns automatic supports on or off (default: the config/profile
    value, normally off). ``settings`` are the YAML/CLI setting names, e.g.
    ``layer_height=0.2, support_angle=50, support_pattern="grid"``. Raises
    ConfigError for unknown settings; slicing errors surface as ValueError.
    """
    unknown = set(settings) - _CLI_SETTING_DESTS
    if unknown:
        raise ConfigError(f"Unknown settings: {', '.join(sorted(unknown))}")
    args = build_arg_parser().parse_args([str(stl), str(output)])
    args.config, args.printer = config, printer
    args.report, args.html_preview = report, html_preview
    for key, value in settings.items():
        setattr(args, key, value)
    if supports is not None:
        args.support_enable = bool(supports)
    run(args)
