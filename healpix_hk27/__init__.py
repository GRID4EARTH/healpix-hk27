"""Tools and validation for the HK27 data on HEALPix.

- :mod:`healpix_hk27.spectra`: source, cross and residual spectra of a field
  and of its HEALPix version, on the same harmonic basis.
- :mod:`healpix_hk27.store`: full-sphere maps from the tiled stores.
- :mod:`healpix_hk27.era5`: the check of the ERA5 HK27 fields against their
  ERA5 source (extra ``era5``).
- :mod:`healpix_hk27.cams`: the same check for CAMS EAC4 HK27.
- :mod:`healpix_hk27.validate`: the check of every variable, as a report.
"""

from importlib.metadata import PackageNotFoundError, version

from healpix_hk27.spectra import Spectra, compare, cross_cl, summary

try:
    __version__ = version("healpix-hk27")
except PackageNotFoundError:  # not installed
    __version__ = "unknown"

__all__ = ["Spectra", "compare", "cross_cl", "summary", "__version__"]
