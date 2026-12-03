#!/usr/bin/env python3
"""Three ways to run the ion chemistry: the default rates, ModGLOW's
replacement reaction network (provided by Guy Grubbs), and the default
with the Richards (2011) ion-chemistry patch applied, which revises 18
reactions individually.

Plots the electron density profile for a daytime, elevated-activity
column, where the ion partition Richards (2011) revises shifts the most.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/mechanism_comparison.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, setup_style
from glowrs.examples import (
    AtmosphereBuilder,
    GlowContext,
    GlowRunnerBuilder,
)
from whenever import Instant

GLAT, GLON = 40.0 * u.deg, -105.0 * u.deg
WHEN = Instant.from_utc(2015, 12, 13, hour=18)
GEOMAG_PARAMS = {"f107a": 150.0, "f107": 180.0, "f107p": 150.0, "Ap": 15.0}


def run(atmosphere, context):
    runner = GlowRunnerBuilder(energy=200, context=context).build()
    runner.load_atmosphere(atmosphere)
    return runner.run(chemistry_mode="ElectronDensityCalculated")


def main() -> None:
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="POGO68").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG_PARAMS
    )

    ds_default = run(atmosphere, GlowContext())
    ds_modglow = run(atmosphere, GlowContext("modglow"))
    richards = GlowContext(patches="richards_2011_ion_chemistry")
    ds_richards = run(atmosphere, richards)

    alt = ds_default["alt_km"].values
    window = (alt >= 100) & (alt <= 250)

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    for label, ds, color, style in (
        ("Default", ds_default, "tab:blue", "-"),
        ("ModGLOW", ds_modglow, "tab:green", "-"),
        ("Default + Richards (2011) ", ds_richards, "tab:red", "--"),
    ):
        ax.plot(
            ds["NeOut"].values[window], alt[window], color=color, ls=style, label=label
        )

    ax.set_xscale("log")
    ax.set_xlabel("Electron density (cm$^{-3}$)")
    ax.set_ylabel("Altitude (km)")
    ax.set_title(
        f"Ion chemistry comparison\n{format_location(GLAT, GLON)}, {WHEN.format_iso()}"
    )
    ax.legend(loc="upper left", fontsize="small")
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("mechanism_comparison.png", dpi=DPI)
    print("Wrote mechanism_comparison.png")
    plt.show()


if __name__ == "__main__":
    main()
