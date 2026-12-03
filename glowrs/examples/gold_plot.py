"""All-sky camera images: aperture pixels to an image grid, line-ratio diagnostics and figures."""

from __future__ import annotations

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from backend.plotting import DPI, FIGSIZE
from glowrs.examples import CircularAperture

_APERTURE_IMAGE_GEOMETRY_CACHE: dict[int, tuple[np.ndarray, np.ndarray, int]] = {}


def _aperture_image_geometry(
    aperture: CircularAperture,
) -> tuple[np.ndarray, np.ndarray, int]:
    """`aperture.pixel_offsets()` converted into output-image `(row,
    col)` indices and edge length, cached per aperture object.
    """
    cached = _APERTURE_IMAGE_GEOMETRY_CACHE.get(id(aperture))
    if cached is not None:
        return cached
    d_azimuth, d_elevation = aperture.pixel_offsets()
    pixel_deg = aperture.pixel_size.to_value(u.deg)
    col = np.round(d_azimuth.to_value(u.deg) / pixel_deg).astype(int)
    row = np.round(d_elevation.to_value(u.deg) / pixel_deg).astype(int)
    size = 2 * int(np.round(aperture.half_angle.to_value(u.deg) / pixel_deg)) + 1
    geometry = (row - row.min(), col - col.min(), size)
    _APERTURE_IMAGE_GEOMETRY_CACHE[id(aperture)] = geometry
    return geometry


def image_from_aperture(aperture: CircularAperture, values: np.ndarray) -> np.ndarray:
    """Scatters `CircularAperture`'s flat pixel values into the square
    `(row, col)` grid they were clipped from, `np.nan` outside the circle.
    """
    row, col, size = _aperture_image_geometry(aperture)
    image = np.full((size, size), np.nan, dtype=np.float64)
    image[row, col] = values
    return image


def cross_correlation_maps(
    channels: dict[str, np.ndarray],
) -> tuple[dict[str, np.ndarray], dict[str, float]]:
    """Pixel-wise 6300/5577 (red/green) and 4278/5577 (blue/green) ratio
    maps, with each pair's Pearson correlation coefficient across every
    pixel where both lines are finite and green is positive.

    A high correlation means the lines brighten together wherever
    precipitation is stronger, changing brightness but not color, which
    points at a fixed production ratio in the chemistry.
    """
    green = channels["5577"]
    valid_green = np.isfinite(green) & (green > 0.0)
    ratio_maps: dict[str, np.ndarray] = {}
    correlations: dict[str, float] = {}
    for name, wavelength in (("red", "6300"), ("blue", "4278")):
        other = channels[wavelength]
        valid = valid_green & np.isfinite(other)
        ratio = np.full_like(green, np.nan)
        ratio[valid] = other[valid] / green[valid]
        ratio_maps[name] = ratio
        correlations[name] = float(np.corrcoef(other[valid], green[valid])[0, 1])
    return ratio_maps, correlations


def _fov_extent(fov: u.Quantity) -> tuple[float, float, float, float]:
    half = fov.value / 2
    return (-half, half, -half, half)


def save_correlation_figure(
    ratio_maps: dict[str, np.ndarray],
    correlations: dict[str, float],
    fov: u.Quantity,
    title: str,
    path: str,
) -> None:
    """Writes the red/green and blue/green ratio maps side by side to `path`."""
    fig, axes = plt.subplots(1, 2, figsize=(FIGSIZE[0] * 2, FIGSIZE[1]), dpi=DPI)
    for ax, name, wavelength in zip(axes, ("red", "blue"), ("6300", "4278")):
        image = ax.imshow(ratio_maps[name], origin="lower", extent=_fov_extent(fov))
        ax.set_xlabel("Azimuth offset from boresight [deg]")
        ax.set_ylabel("Elevation offset from boresight [deg]")
        ax.set_title(f"{wavelength}/5577 ratio (r={correlations[name]:.3f})")
        fig.colorbar(image, ax=ax, label="intensity ratio")
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=DPI)


def save_composite_figure(
    rgb: np.ndarray, fov: u.Quantity, title: str, path: str
) -> None:
    """Writes the true-color all-sky image `rgb` to `path`."""
    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    ax.imshow(rgb, origin="lower", extent=_fov_extent(fov))
    ax.set_xlabel("Azimuth offset from boresight [deg]")
    ax.set_ylabel("Elevation offset from boresight [deg]")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=DPI)
