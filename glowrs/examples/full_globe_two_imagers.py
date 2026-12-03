#!/usr/bin/env python3
"""A full-globe proton-aurora run, observed as a disk from space.

1. `AtmosphereBuilder.generate_grid()` builds the neutral atmosphere and the
   magnetic field of the whole globe.
2. `ProtonPrecipitation.from_ovation_prime` takes Ovation Prime's diffuse-ion
   flux (the 2024-03-23 21 UT storm of `full_globe_disk_composite.py`) as a
   Maxwellian proton flux per column.
3. `run_proton_transport` follows the protons and the fast hydrogen atoms they
   become through charge exchange and stripping. Every test particle reads the
   atmosphere and field of its column, so each beam spreads horizontally
   across the grid. The result is the Lyman-alpha, H-alpha, and H-beta
   emission rate on `(lat, lon, alt_km)`.
4. A nadir-pointing imager one Earth radius above Scandinavia integrates that
   field along each line of sight, and `cartopy` draws the disk with coastlines.
   Both lines use the plain volume-emission integral, which models H-beta
   well and ignores resonant scattering and geocoronal absorption of
   Lyman-alpha.

The transport is a Monte Carlo, so the images carry statistical noise that falls
as the inverse square root of `--particles`. The default takes several minutes.
Needs `cartopy`.

Run manually after `maturin develop --release --features python`:

    source .venv/bin/activate
    maturin develop --release --features python
    pip install cartopy
    python examples/proton_aurora_disk.py [--particles N] [--seed S]
        [--lat-resolution DEG] [--lon-resolution DEG]
"""

from __future__ import annotations

import argparse
import time

import astropy.units as u
import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from backend.plotting import DPI, FIGSIZE, image_plane_xy, mark_subsolar_meridian, setup_style
from backend.progress import with_progress
from glowrs.examples import (
    AtmosphereBuilder,
    CircularAperture,
    ObservationPlan,
    Observer,
    ProtonPrecipitation,
    VerField,
    run_proton_transport,
)
from glowrs.itm.ovation_prime import OvationPrimeBuilder, historical_coupling_function
from whenever import Instant

WHEN = Instant.from_utc(2024, 3, 23, hour=21)
GEOMAG_PARAMS = {"f107a": 160.0, "f107": 209.3, "f107p": 196.2, "Ap": 67.0}

LAT_RESOLUTION = 2.0 * u.deg
LON_RESOLUTION = 2.0 * u.deg
#: Altitude levels of the default grid: 0.5 km spacing at 60 km growing to 4 km, reaching 962 km.
N_ALT_LEVELS = 250
PARTICLES = 600_000
SEED = 1

#: Nadir imager one Earth radius up, so the limb is 30 degrees from the boresight.
OBSERVER = {"lat": 66.0 * u.deg, "lon": 15.0 * u.deg, "label": "Scandinavia"}
EARTH_RADIUS = 6371.0 * u.km
OBSERVER_HEIGHT = EARTH_RADIUS
FOV = 65.0 * u.deg
N_PIXELS = 256

LINES = {"4861": "H$\\beta$ 486.1 nm", "1216": "Ly$\\alpha$ 121.6 nm"}


def main(
    lat_resolution: u.Quantity = LAT_RESOLUTION,
    lon_resolution: u.Quantity = LON_RESOLUTION,
    particles: int = PARTICLES,
    seed: int = SEED,
) -> None:
    setup_style()
    start = time.perf_counter()
    print(
        f"Grid resolution: {lat_resolution} lat x {lon_resolution} lon, {particles} test particles"
    )

    # --- 1. Atmosphere and field of the whole globe. The longitude range stops
    # --- one step short of 360 degrees so the grid wraps without a duplicated column.
    print("Building the global atmosphere...")
    grid = with_progress(
        "MSIS/IGRF columns",
        lambda progress: AtmosphereBuilder().generate_grid(
            N_ALT_LEVELS,
            WHEN,
            lat_resolution=lat_resolution,
            lon_resolution=lon_resolution,
            lon_bounds=(-180.0 * u.deg, (180.0 * u.deg - lon_resolution)),
            geomag_params=GEOMAG_PARAMS,
            progress=progress,
        ),
    )
    print(
        f"Grid: {grid.dataset.sizes['lat']} x {grid.dataset.sizes['lon']} columns, {grid.dataset.sizes['alt_km']} levels"
    )

    # --- 2. Proton precipitation from Ovation Prime's diffuse-ion output.
    dfdt = historical_coupling_function(WHEN)
    if dfdt is None:
        raise RuntimeError("OMNI2 data incomplete for this hour")
    print(f"Newell coupling function dFdt = {dfdt:.0f}")
    ovation = OvationPrimeBuilder(interpolate_geographic=True).build()
    precipitation = ProtonPrecipitation.from_ovation_prime(grid, ovation, dfdt)
    active = precipitation.number_flux > 0.0
    mean_energy_kev = (
        2.0
        * np.sum(precipitation.number_flux * precipitation.characteristic_energy)
        / np.sum(precipitation.number_flux)
        / 1000.0
    )
    print(
        f"Proton precipitation in {int(active.sum())} columns, flux-weighted mean energy {mean_energy_kev:.1f} keV"
    )

    # --- 3. Proton and hydrogen-atom transport over the whole globe.
    print("Running the proton transport (this is the expensive step)...")
    t0 = time.perf_counter()
    proton = run_proton_transport(grid, precipitation, particles=particles, seed=seed)
    print(
        f"Done in {time.perf_counter() - t0:.0f} s: "
        f"{proton.attrs['lost_laterally_fraction']:.1%} of the particles left the grid sideways, "
        f"{proton.attrs['escaped_upward_fraction']:.1%} escaped upward"
    )

    # --- 4. One nadir imager. The pixel grid lives in aperture offset space and
    # --- is projected to geography afterward.
    boresight_azimuth = 0.0 * u.deg
    aperture = CircularAperture(half_angle=FOV / 2.0, pixel_size=FOV / N_PIXELS)
    d_azimuth, d_elevation = aperture.pixel_offsets()
    pixel_x, pixel_y = image_plane_xy(
        d_azimuth.to_value(u.deg),
        d_elevation.to_value(u.deg),
        boresight_azimuth.to_value(u.deg),
        OBSERVER_HEIGHT.to_value(u.m),
    )
    observer = Observer(
        lat=OBSERVER["lat"],
        lon=OBSERVER["lon"],
        height=OBSERVER_HEIGHT,
        aperture=aperture,
        boresight_azimuth=boresight_azimuth,
        boresight_elevation=-90.0 * u.deg,
    )
    plan = ObservationPlan.build(
        observer,
        WHEN,
        magmodel="IGRF14",
        max_altitude=float(proton.alt_km[-1]) * u.km,
        resolution=lat_resolution,
        n_alt_levels=N_ALT_LEVELS,
    )
    brightness = {}
    for wavelength in LINES:
        brightness[wavelength] = (
            VerField.build(proton, wavelength).observe_aperture(plan).values
        )
        print(
            f"{LINES[wavelength]}: peak {np.nanmax(brightness[wavelength]):.2e} ph cm^-2 s^-1"
        )

    # --- 5. The disk in each line, and a meridian cross-section of the H-beta emission.
    projection = ccrs.NearsidePerspective(
        central_longitude=OBSERVER["lon"].to_value(u.deg),
        central_latitude=OBSERVER["lat"].to_value(u.deg),
        satellite_height=OBSERVER_HEIGHT.to_value(u.m),
    )
    limb_radius_m = OBSERVER_HEIGHT.to_value(u.m) * np.tan(
        np.arcsin(EARTH_RADIUS / (EARTH_RADIUS + OBSERVER_HEIGHT))
    )
    margin = np.tan(np.radians(FOV.to_value(u.deg) / 2.0)) / np.tan(np.radians(30.0))
    figure = plt.figure(figsize=(FIGSIZE[0] * 3.0, FIGSIZE[1]), dpi=DPI)
    for index, wavelength in enumerate(LINES):
        axis = figure.add_subplot(1, 3, index + 1, projection=projection)
        values = brightness[wavelength]
        finite = np.isfinite(values)
        # The scale is set by the disk, so the much brighter limb halo saturates.
        on_disk = values[finite & (np.hypot(pixel_x, pixel_y) <= limb_radius_m)]
        image = axis.tripcolor(
            pixel_x[finite],
            pixel_y[finite],
            values[finite],
            vmin=0.0,
            vmax=float(np.percentile(on_disk, 99.5)) if on_disk.size else 1.0,
            cmap="plasma",
        )
        # Emission above the limb extends past the globe's outline.
        image.set_clip_on(False)
        axis.coastlines(resolution="110m", color="white", linewidth=0.6)
        mark_subsolar_meridian(axis, WHEN)
        axis.gridlines(color="white", alpha=0.3, linewidth=0.5)
        axis.set_xlim(np.array(projection.x_limits) * margin)
        axis.set_ylim(np.array(projection.y_limits) * margin)
        axis.set_title(LINES[wavelength])
        figure.colorbar(
            image, ax=axis, shrink=0.75, label="brightness [ph cm$^{-2}$ s$^{-1}$]"
        )

    section = figure.add_subplot(1, 3, 3)
    meridian = int(
        np.argmin(np.abs(proton.lon.values - OBSERVER["lon"].to_value(u.deg)))
    )
    emission = (
        proton["ver"].sel(wavelength="4861").isel(lon=meridian).clip(min=1e-9)
    )  # (lat, alt_km)
    north = proton.lat.values >= 50.0
    mesh = section.pcolormesh(
        proton.lat.values[north],
        proton.alt_km.values,
        np.where(emission.values[north] > 0.0, emission.values[north], np.nan).T,
        norm=plt.matplotlib.colors.LogNorm(
            vmin=max(float(emission.max().values), 1.0) * 1e-5,
            vmax=max(float(emission.max().values), 1.0),
        ),
        cmap="plasma",
        shading="auto",
    )
    section.set_ylim(80.0, 400.0)
    section.set_xlabel("latitude [deg]")
    section.set_ylabel("altitude [km]")
    section.set_title(
        f"H$\\beta$ volume emission rate along {OBSERVER['lon'].to_value(u.deg):.0f}°E"
    )
    figure.colorbar(mesh, ax=section, shrink=0.75, label="[ph cm$^{-3}$ s$^{-1}$]")
    figure.suptitle(
        f"Proton aurora, {OBSERVER_HEIGHT} above {OBSERVER['label']} -- {WHEN}"
    )
    figure.tight_layout()
    figure.savefig("proton_aurora_disk.png", dpi=DPI)
    print("Wrote proton_aurora_disk.png")
    print(f"Total: {time.perf_counter() - start:.1f} s")
    plt.show()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--lat-resolution",
        type=float,
        default=LAT_RESOLUTION.to_value(u.deg),
        help=f"Grid latitude spacing (degrees). Default {LAT_RESOLUTION.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--lon-resolution",
        type=float,
        default=LON_RESOLUTION.to_value(u.deg),
        help=f"Grid longitude spacing (degrees). Default {LON_RESOLUTION.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--particles",
        type=int,
        default=PARTICLES,
        help=f"Test particles. Default {PARTICLES}.",
    )
    parser.add_argument(
        "--seed", type=int, default=SEED, help=f"Random seed. Default {SEED}."
    )
    args = parser.parse_args()
    main(
        args.lat_resolution * u.deg,
        args.lon_resolution * u.deg,
        args.particles,
        args.seed,
    )
