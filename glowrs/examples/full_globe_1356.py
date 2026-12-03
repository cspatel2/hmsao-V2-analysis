#!/usr/bin/env python3
"""Auroral precipitation driven by Ovation Prime (Newell et al. 2010).
`PrecipitationInput.from_ovation_prime` derives per-column precipitation
from the diffuse/monoenergetic flux output, mapped onto a
`GlobalAtmosphereGrid`.

The solar-wind coupling function comes from NASA OMNI2 (fetched and
cached automatically) for 2011-10-24, a date with complete data.

Plots the 5577 A volume emission rate over the grid at its peak altitude.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/auroral_precipitation.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import AtmosphereBuilder, GlowContext, GlowRunnerBuilder, PrecipitationInput
from glowrs.itm.ovation_prime import (
    OvationPrimeBuilder,
    historical_coupling_function,
)
from whenever import Instant

WHEN = Instant.from_utc(2011, 10, 24, hour=14)
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 30.0}


def main() -> None:
    """Runs GLOW over the grid with Ovation Prime precipitation and plots the 5577 A VER slice."""
    setup_style()

    dfdt = historical_coupling_function(WHEN)
    if dfdt is None:
        raise RuntimeError(
            "OMNI2 data incomplete for this hour -- try a different time"
        )
    print(f"Newell coupling function dFdt = {dfdt:.1f} (resolved from OMNI2 data)")

    # Small grid over the auroral oval (northern Canada/Alaska).
    grid = AtmosphereBuilder().generate_grid(
        150,
        WHEN,
        lat_bounds=(60.0 * u.deg, 70.0 * u.deg),
        lon_bounds=(-150.0 * u.deg, -130.0 * u.deg),
        lat_resolution=1.0 * u.deg,
        lon_resolution=2.0 * u.deg,
        geomag_params=GEOMAG_PARAMS,
    )

    ovation = OvationPrimeBuilder().build()
    precipitation = PrecipitationInput.from_ovation_prime(grid, ovation, dfdt)

    physics = grid.run(
        GlowRunnerBuilder(energy=200, context=GlowContext()), precipitation=precipitation
    )

    ver_5577 = physics["ver"].sel(wavelength="5577")
    peak_alt_km = float(ver_5577.mean(("lat", "lon")).idxmax("alt_km").values)
    slice_at_peak = ver_5577.sel(alt_km=peak_alt_km)
    print(
        f"Plotting the 5577 A VER slice at {peak_alt_km:.0f} km (its column-mean peak altitude)"
    )

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    slice_at_peak.plot(
        ax=ax,
        x="lon",
        y="lat",
        cmap="viridis",
        cbar_kwargs={"label": "VER [ph cm$^{-3}$ s$^{-1}$]"},
    )
    ax.set_xlabel("Longitude [deg]")
    ax.set_ylabel("Latitude [deg]")
    ax.set_title(
        f"5577 Å VER at {peak_alt_km:.0f} km, {WHEN}\nOvation Prime precipitation, dFdt={dfdt:.0f}",
        fontsize="medium",
    )
    fig.tight_layout()
    fig.savefig("auroral_precipitation.png", dpi=DPI)
    print("Wrote auroral_precipitation.png")
    plt.show()


if __name__ == "__main__":
    main()
