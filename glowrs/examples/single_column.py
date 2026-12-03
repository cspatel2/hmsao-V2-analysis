#!/usr/bin/env python3
"""Worked example of a patched `glowrs.GlowContext`: overrides 18 of the default
mechanism's ion-neutral/ion-electron reaction rates (`k1`-`k40`) with
the values of Richards, Bilitza & Voglozin
(2010) and Richards (2011), transcribed from the maintained `flipchem.f`
(github.com/amisr/flipchem).

Compares the resulting O+/O2+/NO+/N2+ ion densities for the same daytime,
elevated-activity column, with and without the patch. Most patched rates
run faster than the originals across the thermosphere, shifting the
F1/E-region ion partition without changing the total electron density IRI
supplies.

Usage:
    python examples/compare_richards_2011_ion_chemistry_patch.py [--plot out.png]
"""

import argparse
from typing import SupportsFloat

import astropy.units as u
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from glowrs.examples import (
    AtmosphereBuilder,
    GlowContext,
    GlowRunnerBuilder,
)
from whenever import Instant

parser = argparse.ArgumentParser(
    description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
)
parser.add_argument(
    "--plot",
    metavar="PATH",
    default="richards_2011_ion_chemistry_comparison.png",
    help="save the comparison figure to PATH (default: %(default)s)",
)
args = parser.parse_args()

# Boulder, CO, daytime, elevated activity: several patched rates (e.g.
# O+(4S)+N2, O+(4S)+O2) diverge most from the originals at the 1000-2000 K
# ion temperatures a storm reaches.
GLAT, GLON = 40.0 * u.deg, -105.0 * u.deg
WHEN = Instant.from_utc(2015, 12, 13, hour=18)
GEOMAG: dict[str, SupportsFloat] = {
    "f107a": 150.0,
    "f107": 180.0,
    "f107p": 150.0,
    "Ap": 15.0,
}

RICHARDS_ION_CHEMISTRY_PATCH = "richards_2011_ion_chemistry"


def run(atmosphere, context=None):
    """GLOW result for `atmosphere` with the calculated electron density chemistry mode and the optional `context`."""
    runner = GlowRunnerBuilder(energy=200, context=context).build()
    runner.load_atmosphere(atmosphere)
    return runner.run(chemistry_mode="ElectronDensityCalculated")


def main() -> None:
    """Runs the column with and without the patch, checks that the NO+ density changes and saves the ion density plot."""
    atmosphere = AtmosphereBuilder(magmodel="POGO68").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG
    )

    print("--- Step 1: gchem.f90's original ion chemistry ---")
    ds_before = run(atmosphere)

    print(
        "--- Step 2: 18 reactions patched to Richards, Bilitza & Voglozin (2010)/Richards (2011) ---"
    )
    ds_after = run(atmosphere, GlowContext(patches=RICHARDS_ION_CHEMISTRY_PATCH))

    alt = ds_before["alt_km"].values
    ti = ds_before["Ti"].values
    print(f"\nIon temperature range: {ti.min():.0f}-{ti.max():.0f} K")

    peak = int(np.argmax(ds_before["NO+"].values))
    print(f"\nNO+/O2+ peak altitude: {alt[peak]:.0f} km (Ti={ti[peak]:.0f} K)")
    print(f"{'species':>8} {'before':>14} {'after':>14} {'ratio':>8}")
    for label in ["O+", "O2+", "NO+", "NeOut"]:
        before = float(ds_before[label].values[peak])
        after = float(ds_after[label].values[peak])
        print(f"{label:>8} {before:14.4e} {after:14.4e} {after / before:8.4f}")

    no_plus_ratio = float(ds_after["NO+"].values[peak]) / float(ds_before["NO+"].values[peak])
    assert abs(no_plus_ratio - 1.0) > 0.02, (
        f"expected the patch to materially change the F1/E-region ion partition, "
        f"got NO+ ratio={no_plus_ratio:.4f}"
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 6), sharey=True)
    window = (alt >= 100) & (alt <= 250)
    for label, color in [
        ("O+", "tab:blue"),
        ("O2+", "tab:orange"),
        ("NO+", "tab:green"),
    ]:
        axes[0].plot(
            ds_before[label].values[window],
            alt[window],
            color=color,
            label=f"{label} (gchem.f90)",
        )
        axes[0].plot(
            ds_after[label].values[window],
            alt[window],
            color=color,
            linestyle="--",
            label=f"{label} (Richards)",
        )
    axes[0].set_xscale("log")
    axes[0].set_xlabel("Ion density (cm$^{-3}$)")
    axes[0].set_ylabel("Altitude (km)")
    axes[0].legend(loc="upper left", fontsize=8)
    axes[0].grid(alpha=0.3, which="both")

    axes[1].plot(ti[window], alt[window], color="tab:red")
    axes[1].set_xlabel("Ion temperature (K)")
    axes[1].grid(alpha=0.3)

    fig.suptitle(
        f"Ion chemistry re-examination: gchem.f90 vs. Richards (2011)\n"
        f"{GLAT}N, {abs(GLON)}W, {WHEN.format_iso()}"
    )
    fig.tight_layout()
    fig.savefig(args.plot, dpi=150)
    print(f"\nSaved plot to {args.plot}")


if __name__ == "__main__":
    main()
