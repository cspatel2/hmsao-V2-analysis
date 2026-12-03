"""True-color compositing of auroral emission lines."""

from __future__ import annotations

from functools import cache

import numpy as np

#: GLOW's emission-line labels (Angstrom), as wavelengths in nm.
WAVELENGTHS_NM = {"5577": 557.7, "6300": 630.0, "4278": 427.8}

#: For converting a photon count to radiant energy (`E = hc/lambda`).
PLANCK_CONSTANT_EV_S = 4.135667696e-15
SPEED_OF_LIGHT_NM_S = 2.99792458e17


def _asymmetric_gaussian(
    x: np.ndarray, mu: float, sigma1: float, sigma2: float
) -> np.ndarray:
    """Piecewise Gaussian with peak 1 at `mu` and width `sigma1` below and `sigma2` above it."""
    sigma = np.where(x < mu, sigma1, sigma2)
    return np.exp(-0.5 * ((x - mu) / sigma) ** 2)


def _cie_1931_xyz(wavelength_nm: float) -> tuple[float, float, float]:
    """CIE 1931 XYZ color-matching functions at `wavelength_nm`, from the
    multi-Gaussian analytic fit of Wyman, Sloan & Shirley (2013).
    """
    w = np.asarray(wavelength_nm, dtype=np.float64)
    x = (
        1.056 * _asymmetric_gaussian(w, 599.8, 37.9, 31.0)
        + 0.362 * _asymmetric_gaussian(w, 442.0, 16.0, 26.7)
        - 0.065 * _asymmetric_gaussian(w, 501.1, 20.4, 26.2)
    )
    y = 0.821 * _asymmetric_gaussian(
        w, 568.8, 46.9, 40.5
    ) + 0.286 * _asymmetric_gaussian(w, 530.9, 16.3, 31.1)
    z = 1.217 * _asymmetric_gaussian(
        w, 437.0, 11.8, 36.0
    ) + 0.681 * _asymmetric_gaussian(w, 459.0, 26.0, 13.8)
    return x, y, z


def _xyz_to_srgb(x: np.ndarray, y: np.ndarray, z: np.ndarray) -> np.ndarray:
    """CIE 1931 XYZ (same shape for all three) -> sRGB, via the linear-sRGB
    matrix (IEC 61966-2-1) and gamma companding. Inputs must already be
    display-normalized (Y roughly `[0, 1]`).
    """
    r = 3.2406 * x - 1.5372 * y - 0.4986 * z
    g = -0.9689 * x + 1.8758 * y + 0.0415 * z
    b = 0.0557 * x - 0.2040 * y + 1.0570 * z
    linear = np.clip(np.stack([r, g, b], axis=-1), 0.0, None)
    srgb = np.where(
        linear <= 0.0031308, 12.92 * linear, 1.055 * linear ** (1.0 / 2.4) - 0.055
    )
    return np.clip(srgb, 0.0, 1.0)


@cache
def wavelength_to_rgb(wavelength_nm: float) -> np.ndarray:
    """The sRGB color of monochromatic light at `wavelength_nm`, at unit
    relative intensity, from the CIE 1931 color-matching functions: 5577 A
    comes out yellow-green, 6300 A a deep red, 4278 A a blue-violet.
    """
    x, y, z = _cie_1931_xyz(wavelength_nm)
    return _xyz_to_srgb(np.asarray(x), np.asarray(y), np.asarray(z))


def composite_naive(channels: dict[str, np.ndarray]) -> np.ndarray:
    """Each line normalized to its black/white point (2nd/99.5th
    percentile), tinted by `wavelength_to_rgb`, then summed. Every line
    gets equal weight once stretched to fill `[0, 1]`, which discards the
    eye's relative sensitivity between lines (for the same photon flux, CIE Y
    at 4278 A is a small fraction of its value at 5577 A).
    """
    image_shape = next(iter(channels.values())).shape
    rgb = np.zeros((*image_shape, 3), dtype=np.float64)
    for wavelength, wavelength_nm in WAVELENGTHS_NM.items():
        image = channels[wavelength]
        finite = image[np.isfinite(image)]
        lo, hi = np.percentile(finite, [2.0, 99.5])
        stretched = np.clip((image - lo) / max(hi - lo, 1.0e-300), 0.0, 1.0)
        rgb += np.nan_to_num(stretched, nan=0.0)[..., np.newaxis] * wavelength_to_rgb(
            wavelength_nm
        )
    return np.clip(rgb, 0.0, 1.0)


def composite_cie(channels: dict[str, np.ndarray]) -> np.ndarray:
    """Sums each line's CIE XYZ contribution before converting to sRGB.
    Each photon is weighted by its energy, since the color-matching
    functions integrate against spectral radiant power (a 4278 A photon
    carries ~47% more energy than a 6300 A one).

    Tone-mapped on luminance (Y) alone, with every pixel's XYZ scaled by
    the same per-pixel factor, so hue and saturation are unchanged. Uses
    a black point and a white point: dayglow or nightglow gives even the
    darkest sky in frame nonzero brightness, often within a factor of ~2
    of the auroral peak, so a white point alone would leave that floor
    at a high display brightness.
    """
    image_shape = next(iter(channels.values())).shape
    xyz = np.zeros((*image_shape, 3), dtype=np.float64)
    for wavelength, wavelength_nm in WAVELENGTHS_NM.items():
        photon_energy_ev = (PLANCK_CONSTANT_EV_S * SPEED_OF_LIGHT_NM_S) / wavelength_nm
        energy_flux = channels[wavelength] * photon_energy_ev
        xyz += energy_flux[..., np.newaxis] * np.asarray(_cie_1931_xyz(wavelength_nm))

    y = xyz[..., 1]
    finite_y = y[np.isfinite(y)]
    y_min, y_max = np.percentile(finite_y, [2.0, 99.5])
    y_stretched = np.clip((y - y_min) / max(y_max - y_min, 1.0e-300), 0.0, None)
    brightness_scale = np.divide(
        y_stretched, y, out=np.zeros_like(y), where=np.isfinite(y) & (y > 1.0e-300)
    )
    xyz_scaled = np.nan_to_num(xyz * brightness_scale[..., np.newaxis], nan=0.0)
    return _xyz_to_srgb(xyz_scaled[..., 0], xyz_scaled[..., 1], xyz_scaled[..., 2])


COMPOSITES = {"cie": composite_cie, "naive": composite_naive}
