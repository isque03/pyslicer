"""pyslicer — STL slicer and GCode generator."""

__version__ = "0.4.0"


def slice_file(*args, **kwargs):
    """Slice an STL to G-code; see :func:`pyslicer.api.slice_file`."""
    from pyslicer.api import slice_file as _slice_file

    return _slice_file(*args, **kwargs)
