"""Standalone SPIMprep: Blaze lightsheet tiles to a stitched OME-Zarr."""

try:  # written at build/install time from the git tag (hatch-vcs)
    from ._version import __version__
except ImportError:  # e.g. the source folder on PYTHONPATH
    try:
        from importlib.metadata import version as _version

        __version__ = _version("spimprep-core")
    except Exception:  # noqa: BLE001
        __version__ = "0.0.0+unknown"
