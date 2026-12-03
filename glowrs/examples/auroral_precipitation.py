"""Modifications to `PrecipitationInput`: spatial noise and an added auroral oval."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from glowrs.examples import PrecipitationInput
from scipy.interpolate import RegularGridInterpolator
from whenever import Instant


def spectral_noise(
    rng: np.random.Generator, shape: tuple[int, ...], beta: float
) -> np.ndarray:
    """Multi-scale noise in `[0, 1]` by spectral synthesis: white noise is scaled in
    Fourier space by a `1/f**beta` amplitude falloff (`f` the radial
    spatial frequency) and transformed back. `beta=0` is white noise;
    higher `beta` shifts weight toward large-scale structure.
    """
    white = rng.normal(size=shape)
    spectrum = np.fft.fftn(white)
    freq_axes = [np.fft.fftfreq(n) for n in shape]
    radial_freq = np.sqrt(
        sum(axis**2 for axis in np.meshgrid(*freq_axes, indexing="ij"))
    )
    radial_freq[(0,) * len(shape)] = np.inf  # drop the DC term
    spectrum *= radial_freq ** (-beta / 2.0)
    field = np.real(np.fft.ifftn(spectrum))
    field -= field.min()
    return field / max(field.max(), 1.0e-300)


def apply_spatial_noise(
    rng: np.random.Generator,
    grid,
    precipitation: PrecipitationInput,
    channels: tuple[str, ...],
    beta: float,
    *,
    resolution_deg: float | None = None,
    strength: float = 1.0,
) -> None:
    """Multiplies each of `channels` in `precipitation.dataset` in place
    by an independent `spectral_noise` draw sampled at `grid`'s columns.

    `strength` blends between no noise (0) and the noise field applied
    directly (1). A footprint grid's scattered columns sample a regular
    field at `resolution_deg` spacing spanning their footprint, so it is
    required for those grids.
    """
    if "column" not in grid.dataset.dims:
        for channel in channels:
            noise = spectral_noise(rng, precipitation.dataset[channel].shape, beta)
            precipitation.dataset[channel] *= 1.0 - strength * (1.0 - noise)
        return

    if resolution_deg is None:
        raise ValueError("resolution_deg is required for a footprint grid")
    lat = grid.dataset.coords["lat"].values.astype(np.float64)
    lon = grid.dataset.coords["lon"].values.astype(np.float64)
    n_lat = max(round((lat.max() - lat.min()) / resolution_deg) + 1, 2)
    n_lon = max(round((lon.max() - lon.min()) / resolution_deg) + 1, 2)
    lat_axis = np.linspace(lat.min(), lat.max(), n_lat)
    lon_axis = np.linspace(lon.min(), lon.max(), n_lon)
    points = np.stack([lat, lon], axis=-1)
    for channel in channels:
        noise_field = spectral_noise(rng, (n_lat, n_lon), beta)
        sampler = RegularGridInterpolator((lat_axis, lon_axis), noise_field)
        precipitation.dataset[channel] *= 1.0 - strength * (1.0 - sampler(points))


@dataclass(frozen=True)
class Oval:
    """A Gaussian ring of electron precipitation about the geomagnetic poles, strongest at local midnight."""

    #: Geomagnetic latitude of the ring in each hemisphere, degrees.
    latitude: float
    #: Gaussian half-width of the ring, degrees.
    width: float
    #: Energy flux at the ring's peak at midnight, erg cm^-2 s^-1.
    flux: float
    #: Characteristic energy, keV.
    energy: float


#: Local-time half-width (hours) of the oval's midnight peak.
OVAL_LOCAL_TIME_WIDTH_HR = 4.0
#: Geomagnetic north pole, IGRF-14 at 2024, for the dipole latitude.
GEOMAGNETIC_POLE = (80.7, -72.7)


def dipole_latitude(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Geomagnetic latitude (degrees) in a centred dipole."""
    pole_lat, pole_lon = (
        np.radians(GEOMAGNETIC_POLE[0]),
        np.radians(GEOMAGNETIC_POLE[1]),
    )
    lat, lon = np.radians(lat_deg), np.radians(lon_deg)
    return np.degrees(
        np.arcsin(
            np.sin(lat) * np.sin(pole_lat)
            + np.cos(lat) * np.cos(pole_lat) * np.cos(lon - pole_lon)
        )
    )


def add_oval(
    precipitation: PrecipitationInput, grid, when: Instant, oval: Oval
) -> None:
    """Replaces the precipitation wherever the oval's flux exceeds it."""
    lat, lon = np.meshgrid(
        grid.dataset["lat"].values, grid.dataset["lon"].values, indexing="ij"
    )
    ut_hours = when.to_fixed_offset().hour + when.to_fixed_offset().minute / 60.0
    local_time_offset = (ut_hours + lon / 15.0 - 24.0 + 12.0) % 24.0 - 12.0
    weight = np.exp(-0.5 * (local_time_offset / OVAL_LOCAL_TIME_WIDTH_HR) ** 2)
    ring = np.exp(
        -0.5 * ((np.abs(dipole_latitude(lat, lon)) - oval.latitude) / oval.width) ** 2
    )
    flux = oval.flux * weight * ring
    data = precipitation.dataset
    stronger = flux > data["Q"].values
    for name, stronger_value in (("Q", flux), ("Echar", oval.energy * 1.0e3)):
        variable = data[name]
        data[name] = (
            variable.dims,
            np.where(stronger, stronger_value, variable.values),
            dict(variable.attrs),
        )
