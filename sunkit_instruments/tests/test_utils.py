import numpy as np
import pytest

from astropy.io import fits

import sunpy.map

from sunkit_instruments import convolve_map


def make_map():
    data = np.zeros((5, 5))
    data[2, 2] = 1

    header = fits.Header()
    header["CTYPE1"] = "HPLN-TAN"
    header["CTYPE2"] = "HPLT-TAN"
    header["CDELT1"] = 1
    header["CDELT2"] = 1
    header["CRPIX1"] = 3
    header["CRPIX2"] = 3
    header["CRVAL1"] = 0
    header["CRVAL2"] = 0
    header["CUNIT1"] = "arcsec"
    header["CUNIT2"] = "arcsec"
    header["BUNIT"] = "W / m2"
    header["DATE-OBS"] = "2020-01-01T00:00:00"
    header["DSUN_OBS"] = 1.496e11
    header["RSUN_OBS"] = 960
    header["HGLN_OBS"] = 0
    header["HGLT_OBS"] = 0
    header["CRLN_OBS"] = 0
    header["CRLT_OBS"] = 0

    return sunpy.map.Map(data, header)


def test_convolve_map():
    smap = make_map()
    smap.plot_settings["cmap"] = "viridis"

    result = convolve_map(smap, np.ones((3, 3)))

    assert isinstance(result, sunpy.map.GenericMap)
    assert result is not smap
    assert result.data[2, 2] == pytest.approx(1 / 9)
    assert result.meta["CTYPE1"] == smap.meta["CTYPE1"]
    assert result.unit == smap.unit
    assert result.plot_settings["cmap"] == "viridis"


def test_convolve_map_callable_kernel():
    smap = make_map()
    seen = []

    def kernel(the_map):
        seen.append(the_map)
        return np.ones((3, 3))

    result = convolve_map(smap, kernel)

    assert seen[0] is smap
    assert result.data[2, 2] == pytest.approx(1 / 9)


def test_convolve_map_passes_kwargs():
    smap = make_map()

    result = convolve_map(smap, np.ones((3, 3)), normalize_kernel=False)

    assert result.data.sum() == pytest.approx(9)


def test_convolve_map_requires_a_map():
    with pytest.raises(TypeError, match="smap must be a sunpy.map.GenericMap"):
        convolve_map(np.zeros((3, 3)), np.ones((3, 3)))
