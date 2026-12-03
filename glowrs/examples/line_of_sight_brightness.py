#!/usr/bin/env python3
"""Full-grid batch evaluation: `AtmosphereBuilder.generate_grid` and
`GlobalAtmosphereGrid.run()` evaluate MSIS/IRI/IGRF and GLOW over every
`(lat, lon)` point in one batched, `rayon`-parallel call.

Plots peak F-region electron density over a regional grid at a fixed
time, showing day/night structure.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/full_globe_grid.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import AtmosphereBuilder, GlowContext, GlowRunnerBuilder
from matplotlib.colors import LogNorm
from whenever import Instant

WHEN = Instant.from_utc(2015, 12, 13, hour=18)
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}


def main() -> None:
    setup_style()

    # North America, dawn to dusk at this UT hour.
    grid = AtmosphereBuilder().generate_grid(
        150, WHEN,
        lat_bounds=(20.0 * u.deg, 60.0 * u.deg),
        lon_bounds=(-130.0 * u.deg, -60.0 * u.deg),
        lat_resolution=2.0 * u.deg,
        lon_resolution=3.0 * u.deg,
        geomag_params=GEOMAG_PARAMS,
    )
    print(f"Grid: {grid.dataset.sizes['lat']} x {grid.dataset.sizes['lon']} columns")

    physics = grid.run(GlowRunnerBuilder(energy=200, context=GlowContext()))

    peak_ne = physics["NeOut"].max("alt_km")

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    peak_ne.plot(
        ax=ax, x="lon", y="lat", cmap="inferno",
        norm=LogNorm(), cbar_kwargs={"label": "Peak $N_e$ [cm$^{-3}$]"},
    )
    ax.set_xlabel("Longitude [°]")
    ax.set_ylabel("Latitude [°]")
    ax.set_title(f"Peak F-region electron density -- {WHEN}")
    fig.tight_layout()
    fig.savefig("full_globe_grid.png", dpi=DPI)
    print("Wrote full_globe_grid.png")
    plt.show()


if __name__ == "__main__":
    main()
