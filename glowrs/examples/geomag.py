"""Shared matplotlib style for these examples: Computer Modern mathtext,
Times New Roman serif, no LaTeX rendering.

Each example calls `setup_style()` once, then uses
`matplotlib.pyplot`/`FIGSIZE`/`DPI` directly.
"""

from __future__ import annotations

import cartopy.crs as ccrs
import matplotlib
import numpy as np
from astropy import units as u
from astropy.coordinates import ITRS, get_sun
from astropy.time import Time

FIGSIZE = (6.4, 4.8)
DPI = 300
#: Width of the full-globe figures (`full_globe_disk_composite.py`, `full_globe_1356.py`), so they stack at one size.
GLOBE_FIGURE_WIDTH = 2.0 * FIGSIZE[1] * 0.9
#: Diameter of the Earth's limb in those figures, in inches.
GLOBE_DIAMETER = 3.4


def setup_style() -> None:
    """Sets the matplotlib font and mathtext parameters globally."""
    matplotlib.rcParams.update({"mathtext.fontset": "cm"})
    matplotlib.rc("font", family="serif", serif=["Times New Roman"])
    matplotlib.rc("text", usetex=False)


def scientific_notation(value: float, precision: int = 2) -> str:
    """Formats `value` in scientific notation as mathtext, for plot text: `2.62e+08` becomes `$2.62 \\times 10^{8}$`."""
    mantissa, exponent = f"{value:.{precision}e}".split("e")
    return rf"${mantissa} \times 10^{{{int(exponent)}}}$"


def format_location(lat, lon, precision: int = 1) -> str:
    """Formats a latitude and longitude as `42.6°N, 71.2°W`; each is an angular `Quantity` or a float in degrees."""
    lat, lon = (float(getattr(x, "to_value", lambda _: x)(u.deg)) for x in (lat, lon))
    return (
        f"{abs(lat):.{precision}f}°{'N' if lat >= 0 else 'S'}, "
        f"{abs(lon):.{precision}f}°{'E' if lon >= 0 else 'W'}"
    )


def mark_subsolar_meridian(axis, when) -> None:
    """Draws the meridian through the subsolar point (cyan dashed) and the point itself (star) on a cartopy `axis`.

    `when` is a `whenever.Instant`.
    """
    time = Time(when.format_iso(), scale="utc")
    subsolar = get_sun(time).transform_to(ITRS(obstime=time)).earth_location.geodetic
    longitude, latitude = float(subsolar.lon.deg), float(subsolar.lat.deg)
    axis.plot(
        np.full(181, longitude),
        np.linspace(-90.0, 90.0, 181),
        transform=ccrs.PlateCarree(),
        color="cyan",
        linestyle="--",
        linewidth=0.75,
    )
    axis.plot(
        longitude,
        latitude,
        "*",
        transform=ccrs.PlateCarree(),
        color="cyan",
        markersize=9,
    )


def image_plane_xy(
    d_azimuth_deg: np.ndarray,
    d_elevation_deg: np.ndarray,
    boresight_azimuth_deg: float,
    observer_height_m: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Position (m) of each nadir-pointing aperture pixel `(d_azimuth, d_elevation)`
    in the `ccrs.NearsidePerspective` plane (east, north), the tangent
    plane under the observer: a pixel at off-nadir angle `theta` lands at
    `observer_height * tan(theta)`.

    Placing pixels by viewing direction keeps rays that pass above the
    limb, so emission high in the atmosphere shows past the surface edge.
    """
    theta_rad = np.radians(np.hypot(d_azimuth_deg, d_elevation_deg))
    bearing_rad = np.radians(
        boresight_azimuth_deg + np.degrees(np.arctan2(d_azimuth_deg, d_elevation_deg))
    )
    radius_m = observer_height_m * np.tan(theta_rad)
    return radius_m * np.sin(bearing_rad), radius_m * np.cos(bearing_rad)
