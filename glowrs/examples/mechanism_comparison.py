#!/usr/bin/env python3
"""GLOW's bundled photoionization cross-section tables
(`photoionization_source="GlowNative"`) against the SPEAH-RIT source
(Soto et al. 2024 EUV/soft-X-ray tables and NIST XCOM, `"SpeahRit"`),
with the transport solver fixed at `"Sequential"`;
`transport_solver_comparison.py` changes the solver too. Needs a daytime
column.

Plots the ionization rate profile.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/photoionization_source_comparison.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, setup_style
from glowrs.examples import AtmosphereBuilder, GlowRunnerBuilder
from whenever import Instant

GLAT, GLON = 42.6 * u.deg, -71.2 * u.deg  # Lowell, MA
WHEN = Instant.from_utc(2015, 12, 13, hour=17)  # local noon
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}


def run(atmosphere, *, photoionization_source):
    runner = GlowRunnerBuilder(energy=200).build()
    runner.load_atmosphere(atmosphere)
    return runner.run(
        transport_solver="Sequential", photoionization_source=photoionization_source
    )


def main() -> None:
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="IGRF14").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG_PARAMS
    )
    ds_native = run(atmosphere, photoionization_source="GlowNative")
    ds_speah = run(atmosphere, photoionization_source="SpeahRit")
    alt = ds_native["alt_km"].values

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    window = (alt >= 90) & (alt <= 300)
    ax.plot(
        ds_native["ionrate"].values[window],
        alt[window],
        color="tab:blue",
        lw=1.2,
        label="GlowNative (default)",
    )
    ax.plot(
        ds_speah["ionrate"].values[window],
        alt[window],
        color="tab:red",
        lw=1.2,
        ls="--",
        label="SPEAH-RIT",
    )

    ax.set_xscale("log")
    ax.set_xlabel("Total ionization rate (cm$^{-3}$ s$^{-1}$)")
    ax.set_ylabel("Altitude (km)")
    ax.set_title(
        f"Photoionization source comparison\n{format_location(GLAT, GLON)}, {WHEN.format_iso()}"
    )
    ax.legend(loc="upper left", fontsize="small")
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("photoionization_source_comparison.png", dpi=DPI)
    print("Wrote photoionization_source_comparison.png")
    plt.show()


if __name__ == "__main__":
    main()
