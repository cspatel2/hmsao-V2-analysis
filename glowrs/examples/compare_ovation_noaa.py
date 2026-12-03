#!/usr/bin/env python3
"""OI 1304 A is optically thick: a plain volume emission rate (VER) line-of-sight integral omits
photon trapping, frequency redistribution, and solar resonance
scattering, which determine the emergent intensity. `VerField` runs the
Feautrier/two-level-atom radiative-transfer solve for
`"1304"`/`"1356"`/`"834"` through the same `observe_aperture` call as any
other wavelength.

Same HiT&MIS geometry as `line_of_sight_brightness.py`, at a coarser
pixel scale since each ray is a full radiative-transfer solve.

Plots brightness vs. elevation angle for the default `RadTransSettings()`
against a loosened tolerance. `tolerance=1e-3` gives a brightness
roughly 4-5 times lower than the default `1e-6` across the whole sweep.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/resonance_line_radiative_transfer.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import (
    GlowContext,
    GlowRunnerBuilder,
    ObservationPlan,
    Observer,
    RadTransSettings,
    RectangularAperture,
    VerField,
)
from whenever import Instant

WHEN = Instant.from_utc(2015, 12, 13, hour=10)
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

OBSERVER_LAT = 42.64981361744372 * u.deg
OBSERVER_LON = -71.31681056737486 * u.deg
BEARING = 40.0 * u.deg
ELEVATION = 35.0 * u.deg
FOV_ELEVATION = 16.0 * u.deg
FOV_AZIMUTH = 0.1 * u.deg
#: Coarser than `line_of_sight_brightness.py`'s 0.16 deg pixels.
PIXEL_SIZE = 0.4 * u.deg


def main() -> None:
    setup_style()

    aperture = RectangularAperture(width=FOV_AZIMUTH, height=FOV_ELEVATION, pixel_size=PIXEL_SIZE)
    observer = Observer(
        lat=OBSERVER_LAT, lon=OBSERVER_LON, height=0 * u.m,
        aperture=aperture, boresight_azimuth=BEARING, boresight_elevation=ELEVATION,
    )
    plan = ObservationPlan.build(observer, WHEN)
    grid = plan.atmosphere_grid(geomag_params=GEOMAG_PARAMS)
    physics = grid.run(GlowRunnerBuilder(energy=200, context=GlowContext()))

    _, d_elevation = aperture.pixel_offsets()
    elevation_deg = (ELEVATION + d_elevation[:, 0]).to_value(u.deg)

    settings_to_compare = [
        ("default", RadTransSettings()),
        ("loose tolerance (1e-3)", RadTransSettings(tolerance=1.0e-3)),
    ]

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    for label, settings in settings_to_compare:
        field = VerField.build(physics, "1304", settings=settings)
        brightness = field.observe_aperture(plan).values[:, 0]
        ax.plot(brightness, elevation_deg, lw=1.0, marker="o", markersize=3, label=label)
        print(f"{label}: brightness range {brightness.min():.4e} - {brightness.max():.4e} ph/cm^2/s")

    ax.set_xlabel("Brightness [ph cm$^{-2}$ s$^{-1}$]")
    ax.set_ylabel("Elevation angle [°]")
    ax.set_xscale("log")
    ax.set_title(f"OI 1304 Å Tier-2 radiative transfer -- {WHEN}")
    ax.legend(loc="best", fontsize="small", title="RadTransSettings")
    fig.tight_layout()
    fig.savefig("resonance_line_radiative_transfer.png", dpi=DPI)
    print("Wrote resonance_line_radiative_transfer.png")
    plt.show()


if __name__ == "__main__":
    main()
