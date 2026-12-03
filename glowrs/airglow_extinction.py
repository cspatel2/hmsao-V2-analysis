#!/usr/bin/env python3
"""Green (5577 A) and red (6300 A) airglow at 2025-11-17T17:47Z over the
observer, and the share of it lost to atmospheric extinction.

GLOW gives the volume emission rate; `VerField.observe_aperture` integrates it
along each line of sight. Run once without LOWTRAN (brightness at the top of
the lower atmosphere, i.e. no extinction) and once with
`lowtran=LowtranSettings(...)`, which multiplies that by the LOWTRAN7
ground-60 km transmittance T (Rayleigh scattering + H2O/O2/O3 absorption,
plus aerosol if configured). Then

    extinguished = B_toa - B_ground = B_toa * (1 - T)

Usage:
    python airglow_extinction.py [--elevations 90 60 45 30 20] [--aerosol]
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone

import astropy.units as u
import numpy as np
from glowrs import (
    Haze,
    LowtranAerosol,
    LowtranSettings,
    ObservationPlan,
    Observer,
    RayListAperture,
    VerField,
    GlowContext,
    GlowRunnerBuilder,
)
from whenever import Instant

WHEN = Instant.from_utc(2025, 11, 17, hour=17, minute=47)
GLAT, GLON, HEIGHT = 67.8 * u.deg, 20.4 * u.deg, 420 * u.m  # observer site
AZIMUTH = 0 * u.deg  # look direction azimuth (north) for non-zenith rays
LINES = {"5577": "green", "6300": "red"}

#: Rayleigh = 1e6 ph cm^-2 s^-1 (column brightness, 4pi convention).
RAYLEIGH = 1.0e6


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--elevations",
        type=float,
        nargs="+",
        default=[90.0, 60.0, 45.0, 30.0, 20.0, 10.0],
        help="look elevations in degrees (default: %(default)s)",
    )
    parser.add_argument(
        "--aerosol",
        action="store_true",
        help="include a rural 23 km visibility boundary-layer aerosol (default: clear sky, no aerosol)",
    )
    parser.add_argument(
        "--f107", type=float, default=None,
        help="override geomag params with F10.7 (also used for f107a/f107p); needs --ap. "
        "Default: fetched from geomagdata (network).",
    )
    parser.add_argument("--ap", type=float, default=None, help="Ap index for the override")
    return parser.parse_args()


def rural_aerosol() -> LowtranAerosol:
    """Simple exponential boundary-layer aerosol, ~0.15 km^-1 at the ground
    (roughly 23 km visibility at 550 nm), 1.2 km scale height."""
    alt = np.arange(0.0, 60.01, 1.0)
    return LowtranAerosol(
        altitude=alt * u.km,
        extinction=0.15 * np.exp(-alt / 1.2) / u.km,
        single_scatter_albedo=np.full(alt.shape, 0.95),
        haze=Haze.RURAL_23KM,
    )


def main() -> None:
    args = parse_args()
    geomag_params = None
    if args.f107 is not None:
        if args.ap is None:
            raise SystemExit("--f107 needs --ap")
        geomag_params = {"f107a": args.f107, "f107": args.f107, "f107p": args.f107, "Ap": args.ap}

    elevations = np.asarray(args.elevations, dtype=float)
    aperture = RayListAperture.from_pairs([(AZIMUTH, el * u.deg) for el in elevations])
    observer = Observer(
        lat=GLAT, lon=GLON, height=HEIGHT, aperture=aperture,
        boresight_azimuth=0 * u.deg, boresight_elevation=0 * u.deg,
    )

    print(f"Observer {GLAT:.2f} N, {GLON:.2f} E, {HEIGHT}; time {WHEN.format_iso()}")
    plan = ObservationPlan.build(observer, WHEN)
    # footprint=False: a regular (lat, lon) grid over the rays' bounding box.
    # The footprint grid fails when every ray lies in one azimuth plane
    # (collinear columns can't be triangulated).
    grid = plan.atmosphere_grid(footprint=False, geomag_params=geomag_params)
    # No precipitation: quiet-time airglow (nightglow) only.
    physics = grid.run(GlowRunnerBuilder(energy=200, context=GlowContext()))

    lowtran = LowtranSettings(aerosol=rural_aerosol() if args.aerosol else None)
    print(f"LOWTRAN: {'rural aerosol' if args.aerosol else 'clear sky (no aerosol)'}, straight paths\n")

    header = f"{'line':>10} {'elev':>5} {'B_toa [R]':>11} {'B_ground [R]':>13} {'extinct [R]':>12} {'T':>7} {'extinct %':>9}"
    for wavelength, colour in LINES.items():
        field = VerField.build(physics, wavelength)
        b_toa = np.atleast_1d(field.observe_aperture(plan).values).astype(float)
        b_gnd = np.atleast_1d(
            field.observe_aperture(plan, lowtran=lowtran)["transmitted_brightness"].values
        ).astype(float)
        extinct = b_toa - b_gnd
        transmittance = np.divide(b_gnd, b_toa, out=np.full_like(b_toa, np.nan), where=b_toa > 0)

        print(header)
        for el, top, gnd, ext, t in zip(elevations, b_toa, b_gnd, extinct, transmittance):
            print(
                f"{wavelength + ' ' + colour:>10} {el:5.1f} {top / RAYLEIGH:11.2f} {gnd / RAYLEIGH:13.2f} "
                f"{ext / RAYLEIGH:12.2f} {t:7.4f} {100 * (1 - t):9.2f}"
            )
        print()


if __name__ == "__main__":
    main()
