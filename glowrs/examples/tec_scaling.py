#!/usr/bin/env python3
"""The 5577/6300 Å intensity ratio: line-of-sight brightness from
`VerField` ray tracing through a 3-D volume emission rate (VER) field, at four times of day.

HiT&MIS-like geometry: ground-based at 42.65N 71.32W, bearing 40 degrees
(NE), a 16x0.1 degree slit field of view (elevation x azimuth) centered on
35 degrees elevation, 0.16x0.1 degree pixels (100 elevation-resolved
pixels, 1 pixel wide). Twilight ray tracing (`ray_trace`) covers dawn and
dusk and the Barth (1961) green-line source (`barth_5577`) covers
midnight, so every time has a nonzero signal.

Plots the ratio against elevation angle for dawn, noon, dusk, and
midnight.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/line_of_sight_brightness.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import (
    GlowContext,
    GlowRunnerBuilder,
    ObservationPlan,
    Observer,
    RayTraceConfig,
    RectangularAperture,
    VerField,
)
from whenever import Instant

DAY = (2015, 12, 13)
TIMES = {
    "Dawn": Instant.from_utc(*DAY, hour=12),  # 07:00 EST
    "Noon": Instant.from_utc(*DAY, hour=17),  # 12:00 EST
    "Dusk": Instant.from_utc(
        *DAY, hour=21, minute=15
    ),  # 16:15 EST
    "Midnight": Instant.from_utc(*DAY, hour=5),  # 00:00 EST
}
COLORS = {"Dawn": "tab:orange", "Noon": "tab:red", "Dusk": "tab:blue", "Midnight": "k"}
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

OBSERVER_LAT = 42.64981361744372 * u.deg
OBSERVER_LON = -71.31681056737486 * u.deg
BEARING = 40.0 * u.deg
ELEVATION = 35.0 * u.deg
FOV_ELEVATION = 16.0 * u.deg
FOV_AZIMUTH = 0.1 * u.deg
PIXEL_SIZE = 0.16 * u.deg


def main() -> None:
    setup_style()

    aperture = RectangularAperture(
        width=FOV_AZIMUTH, height=FOV_ELEVATION, pixel_size=PIXEL_SIZE
    )
    observer = Observer(
        lat=OBSERVER_LAT,
        lon=OBSERVER_LON,
        height=0 * u.m,
        aperture=aperture,
        boresight_azimuth=BEARING,
        boresight_elevation=ELEVATION,
    )
    runner_builder = GlowRunnerBuilder(
        energy=200,
        ray_trace=RayTraceConfig(),
        context=GlowContext(layers=["barth_5577"]),
    )

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    for label, when in TIMES.items():
        plan = ObservationPlan.build(observer, when)
        grid = plan.atmosphere_grid(geomag_params=GEOMAG_PARAMS)
        physics = grid.run(runner_builder)

        _, d_elevation = aperture.pixel_offsets()
        elevation_deg = (ELEVATION + d_elevation[:, 0]).to_value(u.deg)
        sza_deg = np.degrees(float(physics["solar_zenith_angle_rad"].mean()))

        ver_5577 = VerField.build(physics, "5577").observe_aperture(plan).values[:, 0]
        ver_6300 = VerField.build(physics, "6300").observe_aperture(plan).values[:, 0]
        ratio = ver_5577 / ver_6300

        ax.plot(
            ratio,
            elevation_deg,
            color=COLORS[label],
            lw=1.0,
            label=f"{label} (SZA {sza_deg:.0f}°)",
        )

    ax.set_ylabel("Elevation angle [°]")
    ax.set_xlabel("5577 Å / 6300 Å brightness ratio")
    ax.set_xscale("log")
    ax.set_title(
        f"HiT&MIS-geometry green/red ratio -- {DAY[0]}-{DAY[1]:02d}-{DAY[2]:02d}"
    )
    ax.legend(loc="best", fontsize="small")
    fig.tight_layout()
    fig.savefig("line_of_sight_brightness.png", dpi=DPI)
    print("Wrote line_of_sight_brightness.png")
    plt.show()


if __name__ == "__main__":
    main()
