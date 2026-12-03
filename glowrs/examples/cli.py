#!/usr/bin/env python3
"""Worked example of a `glowrs.GlowContext` patch: overrides the default
mechanism's O(1S) quenching rates (`k11`/`k36`) with the refined
O(1S)+O(3P)/O(1S)+O2 values of Lednyts'kyy et al. (2015)
(`^1kappa5`/`^3kappa5`). Compares three scenarios for the same nighttime
column:

  1. No Barth mechanism (the default mechanism's O(1S) sources only).
  2. Barth mechanism enabled, k11/k36 at their original values.
  3. Barth mechanism enabled, k11/k36 patched to the central values of
     Lednyts'kyy et al. (2015).

Faster O(1S) quenching in scenario 3 should suppress the 5577A green line
the Barth mechanism produces relative to scenario 2.

Usage:
    python examples/compare_barth_lednytskyy_quenching_patch.py [--plot out.png]
"""

import argparse

import astropy.units as u
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from backend.geomag import geomag_params_for
from glowrs.examples import (
    GlowContext,
    AtmosphereBuilder,
    GlowRunnerBuilder,
)
from whenever import Instant

try:
    from numpy import trapezoid  # type: ignore
except ImportError:  # numpy < 2.0
    from numpy import trapz as trapezoid  # type: ignore

parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
)
parser.add_argument(
    "--plot",
    metavar="PATH",
    default="barth_lednytskyy_quenching_comparison.png",
    help="save the comparison figure to PATH (default: %(default)s)",
)
args = parser.parse_args()

# Boulder, CO, local midnight in northern-hemisphere winter.
GLAT, GLON = 40.0 * u.deg, -105.0 * u.deg
WHEN = Instant.from_utc(2015, 12, 13, hour=7)
GEOMAG = geomag_params_for(WHEN)

# Overrides k11 ("O(1S) + O") and k36 ("O(1S) + O2") in the default reaction
# set with the central ^1kappa5/^3kappa5 values of Lednyts'kyy et al. (2015).
# Bundled with the package; see glowrs.list_data_patches().
LEDNYTSKYY_QUENCHING_PATCH = "barth_lednytskyy_quenching"


def run(atmo, barth_5577: bool, patches=()):
    """GLOW result for `atmo` with the `barth_5577` layer enabled or disabled and the data `patches` applied.

    The column is nighttime, so only photochemistry and recombination act.
    """
    runner = GlowRunnerBuilder(
        ephemeris="J2000",
        energy=100,
        context=GlowContext(layers=["barth_5577"] if barth_5577 else [], patches=patches),
    ).build()
    runner.load_atmosphere(atmo)
    return runner.run(chemistry_mode="ElectronDensityCalculated")


def vcb_5577(ds) -> float:
    """Vertical column brightness (VCB) of the 5577 A line, in photons cm^-2 s^-1."""
    ver = ds["ver"].sel(wavelength="5577").values
    return float(trapezoid(ver, ds["alt_km"].values * 1e5))   # photons cm^-2 s^-1


def main() -> None:
    """Runs the three scenarios, checks the expected ordering of their VCB and saves the VER profile plot."""
    atmo = AtmosphereBuilder(magmodel="POGO68").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG
    )

    print("--- Step 1: no Barth mechanism (the default mechanism's O(1S) sources only) ---")
    ds_no_barth = run(atmo, barth_5577=False)

    print("--- Step 2: Barth mechanism, k11/k36 at their original values ---")
    ds_barth_old = run(atmo, barth_5577=True)

    print(
        "--- Step 3: Barth mechanism, k11/k36 patched to the values of Lednyts'kyy et al. (2015) ---"
    )
    ds_barth_new = run(atmo, barth_5577=True, patches=LEDNYTSKYY_QUENCHING_PATCH)

    sza = ds_no_barth.attrs["solar_zenith_angle_rad"]
    print(f"\nSolar zenith angle: {sza:.3f} rad ({np.degrees(sza):.1f} deg)")
    assert sza >= 1.85, (
        f"Scenario isn't deep-night enough (sza={sza:.3f} rad < 1.85 rad) -- "
        "transport and photoionization wouldn't be fully skipped, so this wouldn't isolate the "
        "Barth mechanism/quenching-rate effects cleanly. Adjust WHEN/GLAT/GLON."
    )

    ver_no_barth = ds_no_barth["ver"].sel(wavelength="5577").values
    ver_barth_old = ds_barth_old["ver"].sel(wavelength="5577").values
    ver_barth_new = ds_barth_new["ver"].sel(wavelength="5577").values
    alt = ds_no_barth["alt_km"].values

    vcb_no_barth = vcb_5577(ds_no_barth)
    vcb_barth_old = vcb_5577(ds_barth_old)
    vcb_barth_new = vcb_5577(ds_barth_new)

    print(f"\n{'':>10} {'no Barth':>14} {'Barth+old k':>14} {'Barth+new k':>14}")
    print(
        f"{'VCB':>10} {vcb_no_barth:14.4g} {vcb_barth_old:14.4g} {vcb_barth_new:14.4g}"
    )
    print(f"\n{'alt_km':>8} {'no Barth':>14} {'Barth+old k':>14} {'Barth+new k':>14}")
    for a, n0, o, nw in zip(alt, ver_no_barth, ver_barth_old, ver_barth_new):
        if a <= 150.0 and (n0 > 0 or o > 0 or nw > 0):
            print(f"{a:8.1f} {n0:14.6e} {o:14.6e} {nw:14.6e}")

    assert vcb_barth_old > vcb_no_barth, (
        "the Barth mechanism should add a nighttime green-line source over the baseline"
    )
    # The Lednyts'kyy rates quench faster than the original k11/k36 at
    # mesopause temperatures; faster loss for the same production should keep
    # VCB at or below the old-coefficient case.
    assert vcb_barth_new < vcb_barth_old, (
        f"expected faster O(1S) quenching (new k) to suppress VCB relative to old k: "
        f"old={vcb_barth_old:.4g}, new={vcb_barth_new:.4g}"
    )

    fig, ax = plt.subplots(figsize=(7, 7))
    ax.plot(
        ver_no_barth,
        alt,
        label=f"no Barth (VCB={vcb_no_barth:.3g})",
        color="tab:blue",
    )
    ax.plot(
        ver_barth_old,
        alt,
        label=f"Barth, old k11/k36 (VCB={vcb_barth_old:.3g})",
        color="tab:red",
    )
    ax.plot(
        ver_barth_new,
        alt,
        label=f"Barth, Lednyts'kyy k11/k36 (VCB={vcb_barth_new:.3g})",
        color="tab:green",
        linestyle="--",
    )
    ax.set_xscale("log")
    ax.set_xlim(1e-6, 1e3)
    ax.set_xlabel("5577 Å volume emission rate (cm$^{-3}$ s$^{-1}$)")
    ax.set_ylabel("Altitude (km)")
    ax.set_ylim(60, 150)
    ax.set_title(
        f"Nighttime O(1S) 5577Å: Barth + quenching-rate patch\n"
        f"{GLAT}N, {abs(GLON)}W, {WHEN.format_iso()}, sza={np.degrees(sza):.0f}°"
    )
    ax.legend(loc="upper left")
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig(args.plot, dpi=150)
    print(f"\nSaved plot to {args.plot}")


if __name__ == "__main__":
    main()
