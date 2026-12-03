#!/usr/bin/env python3
"""One full-globe GLOW run observed by two all-sky imagers 20 km apart.

Workflow (`main`):

1. `AtmosphereBuilder.generate_grid` builds a global MSIS-2.1/IRI-2026/IGRF-14 atmosphere, built twice so
   IONEX TEC (`TecInput.from_ionex`) can set the electron densities (`target_tec`).
2. `PrecipitationInput.from_ovation_prime` gives auroral precipitation for the storm (`--event`), with
   spatial noise added since Ovation Prime is smoother than real aurora.
3. `grid.run` runs GLOW over the whole globe once, ray traced so twilight columns see slant-path
   illumination from their neighbors.
4. Two ground all-sky `Observer`s, Fairbanks and a second site `--separation` km east, boresight straight
   up. Both read the one 5577 A `VerField`, so the second imager costs one more `observe_aperture` call
   and not another GLOW run. Pixels are mapped at an assumed 110 km emission altitude.

Maps are in `backend/globe.py`. The run takes several minutes. Needs `cartopy`.

Run manually after `maturin develop --release --features python`:

    source .venv/bin/activate
    maturin develop --release --features python
    pip install cartopy
    python examples/full_globe_two_imagers.py [--separation KM]
        [--lat-resolution DEG] [--lon-resolution DEG]
        [--noise-beta BETA] [--noise-strength STRENGTH]
        [--event {march2024,gannon}] [--when RFC3339_TIMESTAMP]
"""

from __future__ import annotations

import argparse
import time
import warnings

import astropy.units as u
import numpy as np
from backend.cli import parse_timestamp
from backend.globe import (
        GroundView,
    destination_point,
    save_ground_views,
)
from backend.plotting import setup_style
from backend.precipitation import apply_spatial_noise
from backend.progress import with_progress
from glowrs.examples import (
    AtmosphereBuilder,
    CircularAperture,
    GlowContext,
    GlowRunnerBuilder,
    ObservationPlan,
    Observer,
    PrecipitationInput,
    RayTraceConfig,
    TecInput,
    VerField,
)
from glowrs.itm.ovation_prime import OvationPrimeBuilder, historical_coupling_function
from whenever import Instant

warnings.filterwarnings("ignore")

#: Storms selectable with `--event`: time and geomagnetic parameters
#: (`None` fetches them from `geomagdata`).
EVENTS = {
    "march2024": (
        Instant.from_utc(2024, 3, 23, hour=21),
        {"f107a": 160.0, "f107": 209.3, "f107p": 196.2, "Ap": 67.0},
    ),
    # Gannon storm, at a time when the contiguous United States is in darkness.
    "gannon": (Instant.from_utc(2024, 5, 11, hour=4), None),
}
DEFAULT_EVENT = "march2024"

# --- Full-globe grid, ~90x180 columns.
LAT_RESOLUTION = 2.0 * u.deg
LON_RESOLUTION = 2.0 * u.deg
N_ALT_LEVELS = 150
MAX_ALTITUDE = 500.0 * u.km

# --- Two all-sky imagers.
SITE_1 = {"lat": 64.84 * u.deg, "lon": -147.72 * u.deg, "label": "Fairbanks, AK"}
SEPARATION = 20.0 * u.km
BEARING = 90.0 * u.deg  # due east

FOV = 150.0 * u.deg
N_PIXELS = 128
#: Assumed altitude of the 557.7 nm (green line) emission layer, for
#: projecting each all-sky camera pixel onto a map.
GREEN_LINE_ALTITUDE_KM = 110.0

WAVELENGTH = "5577"

# --- Local noise on top of OVATION Prime's smooth regression output.
# --- The seed is `aurora_composite.py`'s "moderate" storm seed.
NOISE_SEED = 20240323
#: Power-law exponent (`beta`) for the spectral-synthesis noise: 0 is
#: white noise, higher values shift weight toward larger-scale structure.
NOISE_SPECTRAL_EXPONENT = 2.5
#: Blends between no noise (0.0) and `aurora_composite.py`'s multiplicative
#: effect (1.0, the noise field's [0, 1] range applied directly).
NOISE_STRENGTH = 1.0




def main(
    separation: u.Quantity = SEPARATION,
    lat_resolution: u.Quantity = LAT_RESOLUTION,
    lon_resolution: u.Quantity = LON_RESOLUTION,
    noise_beta: float = NOISE_SPECTRAL_EXPONENT,
    noise_strength: float = NOISE_STRENGTH,
    event: str = DEFAULT_EVENT,
    when_override: Instant | None = None,
) -> None:
    setup_style()
    when, geomag_params = EVENTS[event]
    suffix = "" if event == DEFAULT_EVENT else f"_{event}"
    if when_override is not None:
        # The event's geomagnetic parameters belong to its own time, so fetch them for this one.
        when, geomag_params = when_override, None
        suffix = "_" + when.format_iso(unit="second", basic=True)
    start = time.perf_counter()
    print(f"Separation: {separation}")
    print(f"Grid resolution: {lat_resolution} lat x {lon_resolution} lon")
    print(f"Noise: beta={noise_beta}, strength={noise_strength}")

    # --- 1. Full-globe atmosphere, built twice (the TEC lookup needs the grid's lat/lon) ---
    builder = AtmosphereBuilder(
        magmodel="IGRF14", msis_version="MSIS21", iri_version="IRI2026"
    )
    print("Building full-globe atmosphere (first pass, for TEC lookup)...")
    grid = with_progress(
        "MSIS/IRI/IGRF columns",
        lambda progress: builder.generate_grid(
            N_ALT_LEVELS,
            when,
            lat_resolution=lat_resolution,
            lon_resolution=lon_resolution,
            geomag_params=geomag_params,
            progress=progress,
        ),
    )
    print(f"Grid: {grid.dataset.sizes['lat']} x {grid.dataset.sizes['lon']} columns")
    tec_input = TecInput.from_ionex(grid)
    print(f"TEC: {tec_input.tec.min():.1f} - {tec_input.tec.max():.1f} TECU")
    print("Rebuilding atmosphere with TEC matched in...")
    grid = with_progress(
        "MSIS/IRI/IGRF columns (TEC-matched)",
        lambda progress: builder.generate_grid(
            N_ALT_LEVELS,
            when,
            lat_resolution=lat_resolution,
            lon_resolution=lon_resolution,
            geomag_params=geomag_params,
            target_tec=tec_input,
            progress=progress,
        ),
    )

    # --- 2. Global auroral precipitation with local noise ---
    dfdt = historical_coupling_function(when)
    if dfdt is None:
        raise RuntimeError("OMNI2 data incomplete for this hour")
    print(f"Newell coupling function dFdt = {dfdt:.0f}")
    ovation = OvationPrimeBuilder(interpolate_geographic=True).build()
    precipitation = PrecipitationInput.from_ovation_prime(grid, ovation, dfdt)
    if noise_strength > 0.0:
        apply_spatial_noise(
            np.random.default_rng(NOISE_SEED),
            grid,
            precipitation,
            ("Q", "Echar", "fmono", "emono"),
            noise_beta,
            strength=noise_strength,
        )

    # --- 3. One GLOW run over the whole globe, with ray-traced slant columns ---
    print("Running GLOW over the whole globe (this is the expensive step)...")
    runner_builder = GlowRunnerBuilder(
        energy=200,
        ray_trace=RayTraceConfig(),
        context=GlowContext(layers=["barth_5577"]),
    )
    physics = with_progress(
        "GLOW columns",
        lambda progress: grid.run(
            runner_builder, precipitation=precipitation, progress=progress
        ),
    )
    print(f"Done in {time.perf_counter() - start:.1f} s so far.")

    def observation_plan(observer: Observer) -> ObservationPlan:
        return ObservationPlan.build(
            observer,
            when,
            magmodel="IGRF14",
            max_altitude=MAX_ALTITUDE,
            resolution=lat_resolution,
            n_alt_levels=N_ALT_LEVELS,
        )

    boresight_azimuth = 0 * u.deg
    field = VerField.build(physics, WAVELENGTH)  # built once, shared below

    # --- 4a. Two ground all-sky cameras, boresight straight up ---
    lat_2, lon_2 = destination_point(SITE_1["lat"], SITE_1["lon"], BEARING, separation)
    ground_aperture = CircularAperture(half_angle=FOV / 2.0, pixel_size=FOV / N_PIXELS)
    ground_views = []
    for label, lat, lon in (
        (SITE_1["label"], SITE_1["lat"], SITE_1["lon"]),
        (f"{separation} east of {SITE_1['label']}", lat_2, lon_2),
    ):
        plan = observation_plan(
            Observer(
                lat=lat,
                lon=lon,
                height=0 * u.m,
                aperture=ground_aperture,
                boresight_azimuth=boresight_azimuth,
                boresight_elevation=90 * u.deg,
            )
        )
        ground_views.append(
            GroundView(label, lat, lon, field.observe_aperture(plan).values)
        )
    asi_file = f"full_globe_two_imagers_asi{suffix}.png"
    save_ground_views(
        ground_views,
        ground_aperture,
        boresight_azimuth,
        GREEN_LINE_ALTITUDE_KM,
        f"Two all-sky imagers, {separation} apart - {when}",
        asi_file,
    )
    print(f"Wrote {asi_file}")

    print(f"Total: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--separation",
        type=float,
        default=SEPARATION.to_value(u.km),
        help=f"Distance (km) between the two all-sky imagers, due east of the first site. "
        f"Default {SEPARATION.to_value(u.km)}.",
    )
    parser.add_argument(
        "--lat-resolution",
        type=float,
        default=LAT_RESOLUTION.to_value(u.deg),
        help=f"Full-globe grid latitude spacing (degrees). Default {LAT_RESOLUTION.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--lon-resolution",
        type=float,
        default=LON_RESOLUTION.to_value(u.deg),
        help=f"Full-globe grid longitude spacing (degrees). Default {LON_RESOLUTION.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--noise-beta",
        type=float,
        default=NOISE_SPECTRAL_EXPONENT,
        help="Power-law exponent for the spectral-synthesis precipitation noise: 0 is white "
        f"noise, higher values shift weight toward larger-scale structure. Default {NOISE_SPECTRAL_EXPONENT}.",
    )
    parser.add_argument(
        "--noise-strength",
        type=float,
        default=NOISE_STRENGTH,
        help="Blends between no noise (0.0) and aurora_composite.py's multiplicative "
        f"effect (1.0). Default {NOISE_STRENGTH}.",
    )
    parser.add_argument(
        "--event",
        choices=sorted(EVENTS),
        default=DEFAULT_EVENT,
        help=f"Storm to simulate. Default {DEFAULT_EVENT}.",
    )
    parser.add_argument(
        "--when",
        type=parse_timestamp,
        help="RFC 3339 timestamp, for example 2024-05-11T04:00:00Z. Overrides the event's time "
        "and fetches the geomagnetic parameters for it.",
    )
    args = parser.parse_args()
    main(
        args.separation * u.km,
        args.lat_resolution * u.deg,
        args.lon_resolution * u.deg,
        args.noise_beta,
        args.noise_strength,
        args.event,
        args.when,
    )
