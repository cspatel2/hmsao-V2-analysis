#!/usr/bin/env python3
"""Fit a Maxwellian auroral electron precipitation (energy flux Q, characteristic
energy E0) so that GLOW + LOWTRAN reproduce the HiT&MIS ground brightness of
5577 A and 6300 A, then report how much of each line extinction removes.

Measured (HiT&MIS, 2025-11-17T17:46Z): 5577 = 1207 R, 6300 = 349 R.
These are ground values, i.e. already after extinction, so the model's
`transmitted_brightness` is what gets compared with them.

Two unknowns, two observables: Q sets the overall brightness, E0 sets the
green/red ratio (harder electrons deposit deeper, where O(1D) is quenched).

Usage:
    python aurora_fit_extinction.py [--elevation 90] [--green 1207] [--red 349]
"""

from __future__ import annotations

import argparse

import astropy.units as u
import numpy as np
from glowrs import (
    GlowContext,
    GlowRunnerBuilder,
    LowtranSettings,
    ObservationPlan,
    Observer,
    PrecipitationInput,
    RayListAperture,
    VerField,
)
from whenever import Instant

WHEN = Instant.from_utc(2025, 11, 17, hour=17, minute=46)
GLAT, GLON, HEIGHT = 67.8 * u.deg, 20.4 * u.deg, 420 * u.m
RAYLEIGH = 1.0e6  # ph cm^-2 s^-1
LINES = ("5577", "6300")


class Model:
    """GLOW + LOWTRAN for one line of sight, with uniform precipitation."""

    def __init__(self, elevation_deg: float, geomag_params: dict | None):
        aperture = RayListAperture.from_pairs([(0 * u.deg, elevation_deg * u.deg)])
        observer = Observer(
            lat=GLAT, lon=GLON, height=HEIGHT, aperture=aperture,
            boresight_azimuth=0 * u.deg, boresight_elevation=0 * u.deg,
        )
        self.plan = ObservationPlan.build(observer, WHEN)
        self.grid = self.plan.atmosphere_grid(footprint=False, geomag_params=geomag_params)
        self.builder = GlowRunnerBuilder(energy=200, context=GlowContext())
        self.lowtran = LowtranSettings()
        self.n_calls = 0

    def run(self, q_erg: float, e0_kev: float) -> dict[str, tuple[float, float]]:
        """`{line: (B_toa, B_ground)}` in rayleigh."""
        self.n_calls += 1
        precip = (
            None if q_erg <= 0
            else PrecipitationInput.for_grid(
                self.grid, Q=q_erg * u.erg / u.cm**2 / u.s, Echar=e0_kev * u.keV
            )
        )
        physics = self.grid.run(self.builder, precipitation=precip)
        out = {}
        for line in LINES:
            field = VerField.build(physics, line)
            toa = float(np.ravel(field.observe_aperture(self.plan).values)[0])
            gnd = float(np.ravel(
                field.observe_aperture(self.plan, lowtran=self.lowtran)["transmitted_brightness"].values
            )[0])
            out[line] = (toa / RAYLEIGH, gnd / RAYLEIGH)
        return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--elevation", type=float, default=90.0, help="look elevation, deg (default 90 = zenith)")
    parser.add_argument("--green", type=float, default=1207.0, help="measured 5577 at ground, R")
    parser.add_argument("--red", type=float, default=349.0, help="measured 6300 at ground, R")
    parser.add_argument("--f107", type=float, default=None, help="override F10.7 (needs --ap); default: fetched online")
    parser.add_argument("--ap", type=float, default=None)
    args = parser.parse_args()

    geomag = None
    if args.f107 is not None:
        geomag = {"f107a": args.f107, "f107": args.f107, "f107p": args.f107, "Ap": args.ap}
    measured = {"5577": args.green, "6300": args.red}

    model = Model(args.elevation, geomag)
    print(f"HiT&MIS {WHEN.format_iso()}  elevation {args.elevation:.1f} deg")
    print(f"Measured (ground): 5577 = {args.green:.0f} R, 6300 = {args.red:.0f} R, "
          f"green/red = {args.green / args.red:.2f}\n")

    # --- 1. Airglow only: how far short does quiet nightglow fall? -----------
    quiet = model.run(0.0, 1.0)
    print("Airglow only (no precipitation):")
    for line in LINES:
        toa, gnd = quiet[line]
        print(f"  {line}: TOA {toa:7.1f} R  ground {gnd:7.1f} R  "
              f"({100 * gnd / measured[line]:.0f}% of measured)")

    # --- 2. Coarse E0 scan at Q = 1 erg: green/red ratio vs. E0 -------------
    print("\nE0 scan at Q = 1 erg cm^-2 s^-1 (ground brightness):")
    print(f"  {'E0 [keV]':>8} {'5577 [R]':>9} {'6300 [R]':>9} {'G/R':>6}")
    scan = []
    for e0 in (0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0):
        b = model.run(1.0, e0)
        g, r = b["5577"][1], b["6300"][1]
        scan.append((e0, g, r))
        print(f"  {e0:8.1f} {g:9.1f} {r:9.1f} {g / r:6.2f}")

    # Start the fit from the scan point whose ratio is closest to the measured one,
    # with Q scaled to match the green brightness.
    target_ratio = args.green / args.red
    e0_0, g0, _ = min(scan, key=lambda s: abs(np.log(s[1] / s[2] / target_ratio)))
    q_0 = max(args.green / g0, 1e-3)

    # --- 3. Fit log Q, log E0 to both measured lines ------------------------
    # Newton iteration in (log Q, log E0) with a finite-difference Jacobian;
    # residuals are log(model / measured) for both lines.
    def residual(p):
        b = model.run(np.exp(p[0]), np.exp(p[1]))
        return np.array([np.log(b[line][1] / measured[line]) for line in LINES])

    p = np.array([np.log(q_0), np.log(e0_0)])
    step = 0.03
    r = residual(p)
    for _ in range(10):
        if np.abs(r).max() < 1e-3:
            break
        jac = np.column_stack([(residual(p + step * np.eye(2)[k]) - r) / step for k in range(2)])
        p = p - np.linalg.solve(jac, r)
        p[1] = np.clip(p[1], np.log(0.05), np.log(30.0))  # keep E0 in a sane range
        r = residual(p)
    q_fit, e0_fit = np.exp(p)
    best = model.run(q_fit, e0_fit)

    print(f"\nBest fit ({model.n_calls} GLOW runs): Q = {q_fit:.3f} erg cm^-2 s^-1, "
          f"E0 = {e0_fit:.3f} keV  (max residual {100 * np.abs(r).max():.2f}%)")

    # --- 4. Extinction ------------------------------------------------------
    print(f"\n{'line':>5} {'measured':>9} {'model gnd':>10} {'model TOA':>10} "
          f"{'T':>7} {'extinct [R]':>12} {'extinct %':>9}")
    for line in LINES:
        toa, gnd = best[line]
        t = gnd / toa
        # Extinction applied to the *measurement*: the sky above the lower
        # atmosphere was brighter by 1/T. T depends only on wavelength and
        # path, so this does not rely on the aurora fit being right.
        meas_toa = measured[line] / t
        print(f"{line:>5} {measured[line]:9.1f} {gnd:10.1f} {toa:10.1f} {t:7.4f} "
              f"{meas_toa - measured[line]:12.1f} {100 * (1 - t):9.2f}")
    print("\n'extinct [R]' = measured/T - measured: brightness lost between ~60 km and the instrument.")


if __name__ == "__main__":
    main()
