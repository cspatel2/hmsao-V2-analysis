#!/usr/bin/env python3
"""A `glowrs.GlowContext` patch overriding the default mechanism's O(1S)
quenching rates (`k11`/`k36`) with the refined O(1S)+O(3P)/O(1S)+O2
values of Lednyts'kyy et al. (2015). Three scenarios for the same
nighttime column: no Barth (1961) green-line mechanism, Barth enabled at
the original k11/k36, and Barth enabled with k11/k36 patched.

Plots the 5577 Å volume emission rate profile. The faster O(1S) quenching
suppresses the green line the Barth mechanism adds.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/barth_quenching_comparison.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, scientific_notation, setup_style
from glowrs.examples import (
    AtmosphereBuilder,
    GlowContext,
    GlowRunnerBuilder,
)
from whenever import Instant

try:
    from numpy import trapezoid
except ImportError:  # numpy < 2.0
    from numpy import trapz as trapezoid

GLAT, GLON = 40.0 * u.deg, -105.0 * u.deg  # Boulder, CO
WHEN = Instant.from_utc(2015, 12, 13, hour=7)  # local midnight
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

LEDNYTSKYY_QUENCHING_PATCH = "barth_lednytskyy_quenching"


def run(atmosphere, context):
    """Runs the 100-bin electron-energy GLOW column on `atmosphere` with `context` and the calculated electron density chemistry mode."""
    runner = GlowRunnerBuilder(energy=100, context=context).build()
    runner.load_atmosphere(atmosphere)
    return runner.run(chemistry_mode="ElectronDensityCalculated")


def vertical_column_brightness(ds) -> float:
    """Vertical column brightness of the 5577 A line, in photons cm^-2 s^-1."""
    ver = ds["ver"].sel(wavelength="5577").values
    return float(trapezoid(ver, ds["alt_km"].values * 1e5))  # photons cm^-2 s^-1


def main() -> None:
    """Runs the three scenarios and plots the 5577 A VER profiles."""
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="POGO68").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG_PARAMS
    )

    ds_no_barth = run(atmosphere, GlowContext())
    ds_barth_old = run(atmosphere, GlowContext(layers=["barth_5577"]))
    patched = GlowContext(layers=["barth_5577"], patches=LEDNYTSKYY_QUENCHING_PATCH)
    ds_barth_new = run(atmosphere, patched)

    alt = ds_no_barth["alt_km"].values
    window = (alt >= 60) & (alt <= 150)

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    for label, ds, color, style in (
        ("No Barth mechanism", ds_no_barth, "tab:blue", "-"),
        ("Barth, Stock k11/k36", ds_barth_old, "tab:red", "-"),
        ("Barth, Lednyts'kyy k11/k36", ds_barth_new, "tab:green", "--"),
    ):
        ver = ds["ver"].sel(wavelength="5577").values[window]
        vcb = vertical_column_brightness(ds)
        ax.plot(
            ver,
            alt[window],
            color=color,
            ls=style,
            label=f"{label} ({scientific_notation(vcb)})",
        )

    ax.set_xscale("log")
    ax.set_xlim(1e-6, 1e3)
    ax.set_xlabel("5577 Å volume emission rate (cm$^{-3}$ s$^{-1}$)")
    ax.set_ylabel("Altitude (km)")
    ax.set_title(
        f"Nighttime O(1S) 5577 Å: Barth mechanism + quenching-rate patch\n"
        f"{format_location(GLAT, GLON)}, {WHEN.format_iso()}"
    )
    ax.legend(
        loc="upper left",
        fontsize="small",
        title="Column brightness (photons cm$^{-2}$ s$^{-1}$)",
    )
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("barth_quenching_comparison.png", dpi=DPI)
    print("Wrote barth_quenching_comparison.png")
    plt.show()


if __name__ == "__main__":
    main()
