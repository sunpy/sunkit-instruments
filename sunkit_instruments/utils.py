"""
This module provides general utility functions.
"""

from astropy.convolution import convolve

import sunpy.map

__all__ = ["convolve_map"]


def convolve_map(smap, kernel, **kwargs):
    """
    Convolve a map with a kernel and return a new map.

    Parameters
    ----------
    smap : `sunpy.map.GenericMap`
        The map to convolve.
    kernel : array-like, `astropy.convolution.Kernel`, or callable
        The convolution kernel. If a callable is given, it is called with
        ``smap`` and must return the kernel.
    **kwargs
        Additional keyword arguments are passed to
        `astropy.convolution.convolve`.

    Returns
    -------
    `sunpy.map.GenericMap`
        A new map with the convolved data and the metadata and plot settings
        of the input map.

    Raises
    ------
    TypeError
        If ``smap`` is not a `sunpy.map.GenericMap`.
    """
    if not isinstance(smap, sunpy.map.GenericMap):
        raise TypeError("smap must be a sunpy.map.GenericMap")

    if callable(kernel):
        kernel = kernel(smap)

    convolved_data = convolve(smap.data, kernel, **kwargs)
    return sunpy.map.Map(
        convolved_data,
        smap.meta,
        plot_settings=smap.plot_settings,
    )
