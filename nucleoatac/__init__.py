"""Version is read from the installed package metadata (falls back for source checkouts)."""
try:
    from importlib.metadata import version as _version, PackageNotFoundError
    __version__ = _version("NucleoATAC")
except Exception:  # running from a source tree without installation
    __version__ = "0.4.0.dev0"
