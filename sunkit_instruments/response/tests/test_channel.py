import numpy as np
import pytest

import astropy.units as u

from sunkit_instruments.response import SourceSpectra
from sunkit_instruments.response.abstractions import AbstractChannel


class TestChannel(AbstractChannel):
    wavelength_dtype = np.float64

    @property
    @u.quantity_input
    def wavelength(self) -> u.Angstrom:
        return np.linspace(100, 200, 100, dtype=self.wavelength_dtype) * u.AA

    @u.quantity_input
    def degradation(self, obstime=None) -> u.dimensionless_unscaled:
        return 1.0

    @property
    @u.quantity_input
    def geometrical_area(self) -> u.cm**2:
        return 10 * u.cm**2

    @property
    @u.quantity_input
    def mirror_reflectance(self) -> u.dimensionless_unscaled:
        return np.exp(
            -((self.wavelength - self.wavelength[0]) / self.wavelength[0]).decompose()
        )

    @property
    @u.quantity_input
    def filter_transmittance(self) -> u.dimensionless_unscaled:
        return np.exp(
            -((self.wavelength - 150 * u.AA) ** 2 / (1 * u.AA) ** 2).decompose()
        )

    @property
    @u.quantity_input
    def effective_quantum_efficiency(self) -> u.dimensionless_unscaled:
        return np.ones(self.wavelength.shape)

    @property
    @u.quantity_input
    def camera_gain(self) -> u.DN / u.electron:
        return 2 * u.DN / u.electron

    @property
    @u.quantity_input
    def energy_per_electron(self) -> u.eV / u.electron:
        return 3.65 * u.eV / u.electron

    @property
    @u.quantity_input
    def pixel_solid_angle(self) -> u.steradian / u.pixel:
        return (1 * u.arcsec) ** 2 / u.pixel


@pytest.fixture
def fake_channel():
    return TestChannel()


def test_effective_area(fake_channel):
    assert isinstance(fake_channel.effective_area(), u.Quantity)


def test_wavelength_response(fake_channel):
    assert isinstance(fake_channel.wavelength_response(), u.Quantity)


@pytest.fixture
def fake_spectra():
    temperature = np.logspace(5, 8, 100) * u.K
    density = 1e15 * u.cm ** (-3) * u.K / temperature
    wavelength = np.linspace(50, 250, 1000) * u.AA
    data = np.random.rand(*temperature.shape + wavelength.shape) * u.Unit(
        "photon cm3 s-1 sr-1 Angstrom-1"
    )
    return SourceSpectra(temperature, wavelength, data, density=density)


def test_spectra_repr(fake_spectra):
    assert isinstance(fake_spectra.__repr__(), str)


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_temperature_response_wavelength_unit(fake_channel, fake_spectra, dtype):
    fake_channel.wavelength_dtype = dtype
    spectra_nm = SourceSpectra(
        fake_spectra.temperature,
        fake_spectra.wavelength.to("nm"),
        fake_spectra.data.to("photon cm3 s-1 sr-1 nm-1"),
    )
    assert u.allclose(
        spectra_nm.temperature_response(fake_channel), fake_spectra.temperature_response(fake_channel), rtol=1e-10
    )


@pytest.mark.parametrize('obstime', [None, '2020-01-01'])
def test_temperature_response(fake_channel, fake_spectra, obstime):
    temp_response = fake_spectra.temperature_response(fake_channel, obstime=obstime)
    assert isinstance(temp_response, u.Quantity)
    assert temp_response.shape == fake_spectra.temperature.shape
