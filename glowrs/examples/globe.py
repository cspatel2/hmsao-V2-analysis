#!/usr/bin/env python3
"""Renders a full-sky auroral composite from an all-sky camera, driven by a GLOW run.

Workflow (`main`):

1. `CircularAperture` and `Observer`: an all-sky camera at an auroral-zone site (`--site`) looking at zenith.
   `ObservationPlan.build` finds the swath of atmosphere its rays cross. `--field-aligned [KM]` places
   precipitation along the tilted magnetic field instead of in vertical columns.
2. `TecInput.from_ionex`: observed per-column TEC for the storm date (needs an Earthdata token).
3. `plan.atmosphere_grid`: MSIS-2.1/IRI-2026/IGRF-14 columns for that swath, with `Ne` matched to the TEC.
4. `PrecipitationInput.from_ovation_prime` for the storm (`--storm`), with spatial noise added since
   Ovation Prime is smoother than real aurora.
5. `grid.run` with a `GlowRunnerBuilder`: Barth (1961) green-line mechanism, tabulated cross sections and
   the Lednyts'kyy et al. (2015) O(1S) quenching patch.
6. `VerField.observe_aperture` for 5577, 6300 and 4278 A through the camera's aperture, as photons per
   second into a 1 cm collecting aperture. `--lowtran` adds atmospheric transmittance and `--gpu` runs
   the ray sampling on the GPU. Red/green and blue/green ratio maps are saved as `..._correlation.png`.
7. A true-color composite (`--composite cie|naive`, see `backend/color.py`) of the three lines, after an
   empirical red/blue scaling (`--red-correction`/`--blue-correction`) that offsets the model's 6300 and 4278
   overproduction relative to photographs.

Plotting, color, noise and progress code are in `backend/`. The run takes several minutes.

Run manually after `maturin develop --release --features python`:

    source .venv/bin/activate
    maturin develop --release --features python
    python examples/aurora_composite.py [--site fairbanks|rankin_inlet|kiruna] [--storm ...] [--composite cie|naive]
"""

from __future__ import annotations

from pathlib import Path

import astropy.units as u
import numpy as np
from backend.allsky import (
    cross_correlation_maps,
    image_from_aperture,
    save_composite_figure,
    save_correlation_figure,
)
from backend.color import COMPOSITES, WAVELENGTHS_NM
from backend.plotting import setup_style
from backend.precipitation import apply_spatial_noise
from backend.progress import StepTimer, with_progress
from glowrs.examples import (
    CircularAperture,
    GlowContext,
    GlowRunnerBuilder,
    LowtranSettings,
    ObservationPlan,
    Observer,
    PrecipitationInput,
    Progress,
    TecInput,
    VerField,
    cubecl_available,
    gpu_backend,
)
from glowrs.itm.ovation_prime import (
    OvationPrimeBuilder,
    historical_coupling_function,
)
from whenever import Instant

# --- All-sky camera at a selectable site
SITES = {
    "fairbanks": {
        "lat": 64.84 * u.deg,
        "lon": -147.72 * u.deg,
        "label": "Fairbanks, AK",
    },
    "rankin_inlet": {
        "lat": 62.82 * u.deg,
        "lon": -92.08 * u.deg,
        "label": "Rankin Inlet, NU",
    },
    "kiruna": {"lat": 67.86 * u.deg, "lon": 20.22 * u.deg, "label": "Kiruna, Sweden"},
}
#: Circular FOV diameter. Overridable via `--fov`.
FOV = 120.0 * u.deg
#: Pixels across the FOV diameter. Overridable via `--npixel`.
N_PIXELS = 256
FOV_RANGE_DEG = (10.0, 180.0)
N_PIXELS_RANGE = (16, 512)

# --- The storm
# Historical values (`geomagdata`/OMNI2). `seed` fixes the local-noise
# draw (step 4) so re-running a `--storm` reproduces the same image.
STORMS = {
    "moderate": {
        "when": Instant.from_utc(2024, 3, 23, hour=21),
        "geomag_params": {"f107a": 160.0, "f107": 209.3, "f107p": 196.2, "Ap": 67.0},
        "seed": 20240323,
        "label": "G2-class storm, Ap=67",
    },
    "extreme": {
        "when": Instant.from_utc(2024, 10, 11, hour=3),
        "geomag_params": {"f107a": 150.0, "f107": 180.0, "f107p": 150.0, "Ap": 200.0},
        "seed": 20241011,
        "label": "G4/G5 superstorm, Ap=200",
    },
    "extreme_evening": {
        "when": Instant.from_utc(2024, 10, 11, hour=20, minute=33),
        "geomag_params": {"f107a": 206.0, "f107": 213.1, "f107p": 215.6, "Ap": 15.0},
        "seed": 2024101120,
        "label": "same superstorm, calmer evening window (Ap=15) -- the IRF Kiruna "
        "all-sky camera recorded pure green at this exact time",
    },
    "moderate_daytime": {
        "when": Instant.from_utc(2023, 2, 27, hour=18),
        "geomag_params": {"f107a": 162.1, "f107": 158.1, "f107p": 155.9, "Ap": 94.0},
        "seed": 2023022718,
        "label": "Ap=94 storm, but daytime at every site tried -- solar dayglow "
        "dominates over precipitation",
    },
    "soft_local": {
        "when": Instant.from_utc(2023, 11, 5, hour=12),
        "geomag_params": {"f107a": 145.4, "f107": 152.2, "f107p": 152.7, "Ap": 94.0},
        "seed": 2023110512,
        "label": "Ap=94 storm with an unusually soft local Ovation Prime spectrum "
        "(Echar~350 eV at Rankin Inlet)",
    },
}

MAX_ALTITUDE = 500.0 * u.km
#: 0.1 deg lat/lon, roughly 170x180 columns.
GRID_RESOLUTION = 0.1 * u.deg
N_ALT_LEVELS = 150

#: Power-law exponent (`beta`) of the precipitation noise added in step 4.
#: `beta=0` is white noise; aurora-like imagery is typically `beta~2-3`.
NOISE_SPECTRAL_EXPONENT = 2.5

#: `VerField.observe_aperture` returns a surface flux density (ph
#: cm^-2 s^-1); this collecting area turns it into a count rate.
APERTURE_DIAMETER_CM = 1.0
APERTURE_AREA_CM2 = np.pi * (APERTURE_DIAMETER_CM / 2.0) ** 2

#: Clear atmosphere and straight paths, transmittance only. The image uses
#: `transmitted_brightness` in ph cm^-2 s^-1; enabling sky radiance adds a
#: separate `sky_radiance` variable in W cm^-2 sr^-1 um^-1.
LOWTRAN_SETTINGS = LowtranSettings()


PATCH_FILE = (
    Path(__file__).resolve().parent.parent
    / "patches"
    / "barth_lednytskyy_quenching.patch"
)


#: Empirical per-line multiplier applied before compositing, correcting
#: the chemistry model's 6300/5577 and 4278/5577 overproduction. Chosen to
#: roughly cancel the ~2.2-2.6x (6300) and ~1.3-1.8x (4278) overproduction
#: measured against photographs.
LINE_CORRECTION_FACTORS = {"5577": 1.0, "6300": 0.45, "4278": 0.6}



def main(
    storm: str,
    composite: str,
    site: str,
    fov: u.Quantity = FOV,
    n_pixels: int = N_PIXELS,
    red_correction: float = LINE_CORRECTION_FACTORS["6300"],
    blue_correction: float = LINE_CORRECTION_FACTORS["4278"],
    noise_beta: float = NOISE_SPECTRAL_EXPONENT,
    grid_resolution: u.Quantity = GRID_RESOLUTION,
    lowtran: bool = False,
    gpu: bool = False,
    field_line_reference_altitude: u.Quantity | None = None,
) -> None:
    """Renders the composite and the correlation figure for `site` and `storm` and writes them as PNG files to the working directory.

    `fov` is the camera field-of-view diameter, between 10 and 180 deg
    (exclusive), and `n_pixels` the pixel count across it, between 16 and 512
    (exclusive). `red_correction` and `blue_correction` scale the 6300 and
    4278 A channels, `noise_beta` is the precipitation noise exponent and
    `grid_resolution` the latitude and longitude spacing of the atmosphere
    grid. `lowtran` applies the LOWTRAN7 transmittance, `gpu` selects the GPU
    ray sampling backend and `field_line_reference_altitude` enables
    field-aligned precipitation referenced at that altitude.

    Raises:
        SystemExit: `gpu` is set and the extension has no GPU backend.
        ValueError: `fov` or `n_pixels` is outside its range.
    """
    if gpu and not cubecl_available():
        raise SystemExit(
            "--gpu needs an extension built with a GPU backend "
            "(`maturin develop --release --features python,wgpu`, or cuda/hip)"
        )
    fov_deg = fov.to_value(u.deg)
    fov_min, fov_max = FOV_RANGE_DEG
    if not (fov_min < fov_deg < fov_max):
        raise ValueError(
            f"fov must be between {fov_min} and {fov_max} deg (exclusive), got {fov_deg}"
        )
    n_pixels_min, n_pixels_max = N_PIXELS_RANGE
    if not (n_pixels_min < n_pixels < n_pixels_max):
        raise ValueError(
            f"n_pixels must be between {n_pixels_min} and {n_pixels_max} (exclusive), got {n_pixels}"
        )


    setup_style()
    scenario = STORMS[storm]
    site_info = SITES[site]
    when = scenario["when"]
    geomag_params = scenario["geomag_params"]
    rng = np.random.default_rng(scenario["seed"])
    correction_factors = {"5577": 1.0, "6300": red_correction, "4278": blue_correction}
    timer = StepTimer()
    print(f"Site: {site} ({site_info['label']})")
    print(f"Storm: {storm} ({scenario['label']})")
    print(f"Composite: {composite}")

    # --- 1. All-sky camera and the swath of atmosphere its rays cross ----
    aperture = CircularAperture(half_angle=fov / 2.0, pixel_size=fov / n_pixels)
    print(f"All-sky aperture: {aperture.shape[0]} pixels within {fov} FOV")
    observer = Observer(
        lat=site_info["lat"],
        lon=site_info["lon"],
        height=0 * u.m,
        aperture=aperture,
        boresight_azimuth=0 * u.deg,
        boresight_elevation=90 * u.deg,
    )
    print(f"Grid resolution: {grid_resolution}")
    print(
        "Field-aligned precipitation: "
        + ("off" if field_line_reference_altitude is None else f"on, referenced at {field_line_reference_altitude}")
    )
    plan = with_progress(
        "field lines",
        lambda progress: ObservationPlan.build(
            observer,
            when,
            magmodel="IGRF14",
            field_line_reference_altitude=field_line_reference_altitude,
            max_altitude=MAX_ALTITUDE,
            resolution=grid_resolution,
            n_alt_levels=N_ALT_LEVELS,
            progress=progress,
        ),
    )
    timer.mark("all-sky camera + swath bounding")

    # --- 2. TEC (IONEX; this date predates GloTEC's archive) -------------
    tec_input = TecInput.from_ionex(plan)
    print(f"TEC: {tec_input.tec.min():.1f} - {tec_input.tec.max():.1f} TECU")
    timer.mark("TEC (IONEX)")

    # --- 3. Atmosphere grid, IRI-2026/MSIS-2.1/IGRF-14, TEC-matched ------
    # Circular footprint, except with field-aligned placement (unsupported together).
    grid = with_progress(
        "MSIS/IRI/IGRF columns",
        lambda progress: plan.atmosphere_grid(
            footprint=field_line_reference_altitude is None,
            resolution=grid_resolution,
            msis_version="MSIS21",
            iri_version="IRI2026",
            geomag_params=geomag_params,
            target_tec=tec_input,
            progress=progress,
        ),
    )
    if "column" in grid.dataset.dims:
        print(f"Grid: {grid.dataset.sizes['column']} columns, {grid.dataset.sizes['alt_km']} altitude levels")
    else:
        print(
            f"Grid: {grid.dataset.sizes['lat']} x {grid.dataset.sizes['lon']} columns, "
            f"{grid.dataset.sizes['alt_km']} altitude levels"
        )
    timer.mark("atmosphere grid (MSIS-2.1/IRI-2026/IGRF-14, TEC-matched)")

    # --- 4. Auroral precipitation with local noise -----------------------
    dfdt = historical_coupling_function(when)
    if dfdt is None:
        raise RuntimeError("OMNI2 data incomplete for this hour")
    print(f"Newell coupling function dFdt = {dfdt:.0f}")
    # Without `interpolate_geographic`, adjacent columns in different Ovation
    # bins give rectangular step edges in the composite.
    ovation = OvationPrimeBuilder(interpolate_geographic=True).build()
    precipitation = PrecipitationInput.from_ovation_prime(grid, ovation, dfdt)
    print(f"Noise spectral exponent (beta): {noise_beta}")
    apply_spatial_noise(
        rng,
        grid,
        precipitation,
        ("Q", "Echar", "fmono", "emono"),
        noise_beta,
        resolution_deg=grid_resolution.to_value(u.deg),
    )
    timer.mark("Ovation Prime precipitation + noise")

    # --- 5. GLOW: Barth mechanism, tabulated cross sections, quenching patch
    runner_builder = GlowRunnerBuilder(
        energy=200,
        context=GlowContext(layers=["barth_5577"], patches=PATCH_FILE, legacy_exsect=False),
    )
    physics = with_progress(
        "GLOW columns",
        lambda progress: grid.run(
            runner_builder, precipitation=precipitation, progress=progress
        ),
    )
    timer.mark("GLOW run")

    # --- 6. Observed brightness at 5577/6300/4278 ------------------------
    lowtran_settings = LOWTRAN_SETTINGS if lowtran else None
    backend = "gpu" if gpu else "cpu"
    print(f"LOWTRAN ground-60 km transmittance: {'on' if lowtran else 'off'}")
    print(f"Ray sampling backend: {backend}" + (f" ({gpu_backend()})" if gpu else ""))
    raw_channels: dict[str, np.ndarray] = {}

    def observe_all_wavelengths(progress: Progress) -> None:
        for wavelength in WAVELENGTHS_NM:
            field = VerField.build(physics, wavelength)
            observed = field.observe_aperture(
                plan, backend=backend, lowtran=lowtran_settings, progress=progress
            )
            if lowtran_settings is not None:
                observed = observed["transmitted_brightness"]
            photons_per_second = observed.values * APERTURE_AREA_CM2
            raw_channels[wavelength] = image_from_aperture(aperture, photons_per_second)
            finite = raw_channels[wavelength][np.isfinite(raw_channels[wavelength])]
            print(
                f"{wavelength} A: {finite.min():.3e} - {finite.max():.3e} ph/s "
                f"(1 cm aperture, before x{correction_factors[wavelength]:.2f} correction)"
            )

    with_progress("observe_aperture rays", observe_all_wavelengths)

    # Cross-correlation diagnostic on the raw (pre-correction) output.
    ratio_maps, correlations = cross_correlation_maps(raw_channels)
    print(f"6300/5577 pixel-wise correlation: r={correlations['red']:.3f}")
    print(f"4278/5577 pixel-wise correlation: r={correlations['blue']:.3f}")
    corr_file = f"aurora_composite_{site}_{storm}_correlation.png"
    save_correlation_figure(
        ratio_maps,
        correlations,
        fov,
        f"Line intensity cross-correlation -- {site_info['label']}, {when}",
        corr_file,
    )
    print(f"Wrote {corr_file}")
    timer.mark("observe_aperture (3 wavelengths) + cross-correlation")

    # --- 7. True-color composite -----------------------------------------
    channels = {w: raw_channels[w] * correction_factors[w] for w in WAVELENGTHS_NM}
    rgb = COMPOSITES[composite](channels)
    out_file = f"aurora_composite_{site}_{storm}_{composite}.png"
    save_composite_figure(
        rgb,
        fov,
        f"All-sky aurora composite -- {site_info['label']}, {when}\n(5577/6300/4278 Å, {composite} composite)",
        out_file,
    )
    print(f"Wrote {out_file}")
    timer.mark("composite + save")
    timer.report()


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "--site",
        choices=sorted(SITES),
        default="fairbanks",
        help="Which observing site to render from.",
    )
    parser.add_argument(
        "--storm",
        choices=sorted(STORMS),
        default="moderate",
        help="Which storm/time to render.",
    )
    parser.add_argument(
        "--composite",
        choices=sorted(COMPOSITES),
        default="cie",
        help="cie: sums each line's XYZ before one sRGB conversion. naive: each line "
        "normalized/colored independently, then blended -- kept for comparison.",
    )
    parser.add_argument(
        "--fov",
        type=float,
        default=FOV.to_value(u.deg),
        help=f"Circular field-of-view diameter (degrees), must be between {FOV_RANGE_DEG[0]} and "
        f"{FOV_RANGE_DEG[1]} (exclusive). Default {FOV.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--npixel",
        type=int,
        default=N_PIXELS,
        help=f"Pixels tiled across --fov's diameter, must be between {N_PIXELS_RANGE[0]} and "
        f"{N_PIXELS_RANGE[1]} (exclusive). Default {N_PIXELS}.",
    )
    parser.add_argument(
        "--red-correction",
        type=float,
        default=LINE_CORRECTION_FACTORS["6300"],
        help="Multiplier applied to the 6300 A (red) channel before compositing. "
        f"Default {LINE_CORRECTION_FACTORS['6300']}.",
    )
    parser.add_argument(
        "--blue-correction",
        type=float,
        default=LINE_CORRECTION_FACTORS["4278"],
        help="Multiplier applied to the 4278 A (blue) channel before compositing. "
        f"Default {LINE_CORRECTION_FACTORS['4278']}.",
    )
    parser.add_argument(
        "--noise-beta",
        type=float,
        default=NOISE_SPECTRAL_EXPONENT,
        help="Power-law exponent for the spectral-synthesis precipitation noise added in step 4. "
        f"0 is white noise, higher values shift weight toward large-scale structure. "
        f"Default {NOISE_SPECTRAL_EXPONENT}.",
    )
    parser.add_argument(
        "--grid-resolution",
        type=float,
        default=GRID_RESOLUTION.to_value(u.deg),
        help="Atmosphere/camera-swath grid resolution (degrees, both lat and lon). Finer values "
        f"give sharper structure at the cost of a much larger column count. "
        f"Default {GRID_RESOLUTION.to_value(u.deg)}.",
    )
    parser.add_argument(
        "--lowtran",
        action="store_true",
        help="Apply LOWTRAN7 ground-60 km transmittance to the observed brightness "
        "(Rayleigh scattering and O2/O3 absorption; no aerosol model). Off by default.",
    )
    parser.add_argument(
        "--gpu",
        action="store_true",
        help="Run the line-of-sight ray sampling on the GPU backend this glowrs build was "
        "compiled with (wgpu/cuda/hip; see `glowrs.gpu_backend()`). Off by default (CPU, "
        "rayon-parallel).",
    )
    parser.add_argument(
        "--field-aligned",
        type=float,
        nargs="?",
        const=110.0,
        default=None,
        metavar="KM",
        help="Place precipitation along the magnetic field instead of in vertical columns, "
        "with each column's (lat, lon) meaning where its field line crosses KM km (default "
        "110). Pads the grid to cover the shifted emission. Off by default.",
    )
    args = parser.parse_args()
    main(
        args.storm,
        args.composite,
        args.site,
        args.fov * u.deg,
        args.npixel,
        args.red_correction,
        args.blue_correction,
        args.noise_beta,
        args.grid_resolution * u.deg,
        args.lowtran,
        args.gpu,
        None if args.field_aligned is None else args.field_aligned * u.km,
    )
