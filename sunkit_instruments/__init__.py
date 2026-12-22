"""
sunkit-instruments
==================

A SunPy Affiliated Package for solar instrument-specific tools.

* Homepage: https://sunpy.org
* Documentation: https://docs.sunpy.org/projects/sunkit-instruments/en/latest/
* Source code: https://github.com/sunpy/sunkit-instruments
"""
from .utils import convolve_map
from .version import version as __version__

__all__ = ["__version__", "convolve_map"]
