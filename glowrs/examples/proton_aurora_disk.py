#!/usr/bin/env python3
"""Pedersen/Hall ionospheric conductivity: any `GlowRunner.run()` result
carries `pedersen`/`hall` alongside the densities and VER.

Plots both against altitude for a column, with a twin x-axis for
electron density.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/ionospheric_conductivity.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, setup_style
from glowrs.examples import AtmosphereBuilder, GlowContext, GlowRunnerBuilder
from whenever import Instant

WHEN = Instant.from_utc(2015, 12, 13, hour=18)  # daytime at this longitude
LAT, LON = 65.0 * u.deg, -147.0 * u.deg  # Fairbanks, AK
GEOMAG_PARAMS = {"f107a": 150.0, "f107": 150.0, "f107p": 150.0, "Ap": 15.0}


def main() -> None:
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="IGRF14").generate(
        250, WHEN, LAT, LON, geomag_params=GEOMAG_PARAMS,
    )
    runner = GlowRunnerBuilder(energy=200, context=GlowContext()).build()
    runner.load_atmosphere(atmosphere)
    runner.set_precipitation(Q=2.0 * u.erg / u.cm**2 / u.s, Echar=3.0 * u.keV)
    result = runner.run()

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    tax = ax.twiny()

    (l1,) = result["pedersen"].plot(y="alt_km", ax=ax, color="r", lw=1.0)  # type: ignore[union-attr]
    (l2,) = result["hall"].plot(y="alt_km", ax=ax, color="b", lw=1.0)  # type: ignore[union-attr]
    (l3,) = result["NeOut"].plot(y="alt_km", ax=tax, color="k", lw=0.75, alpha=0.7)  # type: ignore[union-attr]

    ax.set_xscale("log")
    tax.set_xscale("log")
    ax.set_xlabel("Conductivity [S m$^{-1}$]")
    tax.set_xlabel("Electron density [cm$^{-3}$]")
    ax.set_ylabel("Altitude [km]")
    ax.set_ylim(60, 400)
    ax.set_title(f"Ionospheric conductivity -- {format_location(LAT, LON)}, {WHEN}")
    ax.legend([l1, l2, l3], ["Pedersen", "Hall", "$N_e$"], loc="upper right", fontsize="small")
    fig.tight_layout()
    fig.savefig("ionospheric_conductivity.png", dpi=DPI)
    print("Wrote ionospheric_conductivity.png")
    plt.show()


if __name__ == "__main__":
    main()
