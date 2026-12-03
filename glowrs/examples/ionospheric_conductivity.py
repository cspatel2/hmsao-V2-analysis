#!/usr/bin/env python3
"""Generate one atmosphere column (MSIS/IRI/IGRF) and run GLOW over it.

Plots the volume emission rate (VER) profile of three airglow lines
against altitude.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/single_column.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, setup_style
from glowrs.examples import AtmosphereBuilder, GlowContext, GlowRunnerBuilder
from whenever import Instant

# Lowell, MA, 2015-12-13 10:00 UTC.
WHEN = Instant.from_utc(2015, 12, 13, hour=10)
LAT, LON = 42.6 * u.deg, -71.2 * u.deg
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

#: (wavelength label, display name, color)
LINES = [
    ("5577", "O($^1$S) 5577 Å (green line)", "g"),
    ("6300", "O($^1$D) 6300 Å (red line)", "r"),
    ("4278", "N$_2^+$ 4278 Å", "b"),
]


def main() -> None:
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="IGRF14").generate(
        250, WHEN, LAT, LON, geomag_params=GEOMAG_PARAMS,
    )
    runner = GlowRunnerBuilder(energy=200, context=GlowContext()).build()
    runner.load_atmosphere(atmosphere)
    result = runner.run()

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    for wavelength, label, color in LINES:
        result["ver"].sel(wavelength=wavelength).plot(
            y="alt_km", ax=ax, color=color, lw=1.0, label=label,
        )
    ax.set_xscale("log")
    ax.set_xlabel("Volume emission rate [ph cm$^{-3}$ s$^{-1}$]")
    ax.set_ylabel("Altitude [km]")
    ax.set_title(f"GLOW single column -- {format_location(LAT, LON)}, {WHEN}")
    ax.legend(loc="upper right", fontsize="small")
    fig.tight_layout()
    fig.savefig("single_column.png", dpi=DPI)
    print("Wrote single_column.png")
    plt.show()


if __name__ == "__main__":
    main()
