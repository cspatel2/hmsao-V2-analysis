#!/usr/bin/env python3
"""Run `glow` on a customized copy of its reference data:
`GlowContext.export` copies the data directory out, a file in that copy gets
edited, then a `GlowContext` on the copy builds the runner.

Scales `photochemistry/ephoto_xo.csv`'s atomic oxygen photoionization and
photoabsorption cross sections by 1.5x and plots the change in dayglow
VER against the default.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/custom_data_directory.py
"""

import csv
import tempfile
from pathlib import Path

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import (
    AtmosphereBuilder,
    GlowContext,
    GlowRunnerBuilder,
)
from whenever import Instant

WHEN = Instant.from_utc(2015, 12, 13, hour=18)  # daytime
LAT, LON = 42.6 * u.deg, -71.2 * u.deg
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}
CROSS_SECTION_SCALE_FACTOR = 1.5


def run_column(context: GlowContext | None = None) -> "annoray.DataArray":  # noqa: F821 -- the string annotation avoids importing annoray
    """5577 A VER profile of a daytime column, using `context` or the default data."""
    atmosphere = AtmosphereBuilder(magmodel="IGRF14").generate(
        200, WHEN, LAT, LON, geomag_params=GEOMAG_PARAMS,
    )
    runner = GlowRunnerBuilder(
        energy=200, sflux="Euvac", context=context
    ).build()
    runner.load_atmosphere(atmosphere)
    return runner.run()["ver"].sel(wavelength="5577")


def scale_cross_sections(source_csv: Path, dest_csv: Path, factor: float) -> None:
    """Writes `dest_csv` as `source_csv` with the ionization and absorption cross-section columns multiplied by `factor`."""
    with source_csv.open(newline="") as f:
        rows = list(csv.reader(f))
    header, body = rows[0], rows[1:]
    columns = [
        header.index("ionization_cross_section_1e18cm2"),
        header.index("absorption_cross_section_1e18cm2"),
    ]
    for row in body:
        for column in columns:
            row[column] = str(float(row[column]) * factor)
    with dest_csv.open("w", newline="") as f:
        csv.writer(f).writerows([header, *body])


def main() -> None:
    """Runs the default and the scaled-cross-section columns and plots both VER profiles."""
    setup_style()

    baseline = run_column()

    with tempfile.TemporaryDirectory(prefix="glow_custom_data_") as tmpdir:
        custom_data_dir = Path(tmpdir)
        GlowContext().export(custom_data_dir)
        cross_section_csv = custom_data_dir / "photochemistry" / "ephoto_xo.csv"
        scale_cross_sections(
            cross_section_csv, cross_section_csv, CROSS_SECTION_SCALE_FACTOR
        )
        print(f"Scaled {cross_section_csv} by {CROSS_SECTION_SCALE_FACTOR}x")

        scaled = run_column(GlowContext(root=custom_data_dir))

    fig, ax = plt.subplots(figsize=FIGSIZE, dpi=DPI)
    baseline.plot(y="alt_km", ax=ax, color="k", lw=1.0, label="Default O cross sections")
    scaled.plot(y="alt_km", ax=ax, color="r", lw=1.0, label=f"O cross sections x{CROSS_SECTION_SCALE_FACTOR}")
    ax.set_xscale("log")
    ax.set_xlabel("5577 Å VER [ph cm$^{-3}$ s$^{-1}$]")
    ax.set_ylabel("Altitude [km]")
    ax.set_ylim(60, 400)
    ax.set_title("Effect of a custom data directory on dayglow VER")
    ax.legend(loc="upper right", fontsize="small")
    fig.tight_layout()
    fig.savefig("custom_data_directory.png", dpi=DPI)
    print("Wrote custom_data_directory.png")
    plt.show()


if __name__ == "__main__":
    main()
