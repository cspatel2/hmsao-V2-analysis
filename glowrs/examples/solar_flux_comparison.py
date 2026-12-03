#!/usr/bin/env python3
"""Observed per-column Total Electron Content (TEC) matching.
`TecInput.from_glotec` resolves a real-time TEC map from NOAA SWPC
GloTEC (no authentication, cached automatically), passed as
`AtmosphereBuilder.generate_grid`'s `target_tec`. Each column's
IRI-derived `Ne` is matched to it by iterating NmF2 during the batched
MSIS/IRI/IGRF evaluation.

Plots the GloTEC map next to the ratio of the measured TEC to the
unmatched IRI TEC, which NmF2 matching corrects.

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/tec_scaling.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from backend.plotting import DPI, FIGSIZE, setup_style
from glowrs.examples import AtmosphereBuilder, GlobalAtmosphereGrid, TecInput
from whenever import Instant

WHEN = Instant.now()  # GloTEC is real-time
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

GRID_KWARGS = {
    "lat_bounds": (20.0 * u.deg, 60.0 * u.deg),
    "lon_bounds": (-130.0 * u.deg, -60.0 * u.deg),
    "lat_resolution": 4.0 * u.deg,
    "lon_resolution": 5.0 * u.deg,
    "geomag_params": GEOMAG_PARAMS,
}


def _integrated_tec_tecu(grid: GlobalAtmosphereGrid) -> np.ndarray:
    """A trapezoidal integral of `grid`'s `Ne`, TECU. Approximate; the
    NmF2 matching converges against a more precise integral.
    """
    altitude_cm = grid.dataset.coords["alt_km"].values.astype(np.float64) * 1.0e5
    ne_finite = np.nan_to_num(grid.dataset["Ne"].values)
    return np.trapezoid(ne_finite, altitude_cm, axis=-1) / 1.0e12


def main() -> None:
    setup_style()

    builder = AtmosphereBuilder()
    baseline = builder.generate_grid(150, WHEN, **GRID_KWARGS)
    tec_input = TecInput.from_glotec(baseline)
    print(
        f"GloTEC over the grid: min={tec_input.tec.min():.1f}, "
        f"max={tec_input.tec.max():.1f} TECU"
    )

    matched = builder.generate_grid(150, WHEN, target_tec=tec_input, **GRID_KWARGS)
    achieved_tecu = _integrated_tec_tecu(matched)
    modeled_tecu = _integrated_tec_tecu(baseline)
    print(
        f"Achieved TEC after matching: min={achieved_tecu.min():.1f}, "
        f"max={achieved_tecu.max():.1f} TECU (measured min/max above)"
    )

    fig, (ax_tec, ax_ratio) = plt.subplots(1, 2, figsize=(FIGSIZE[0] * 1.8, FIGSIZE[1]), dpi=DPI)

    lat = baseline.dataset.coords["lat"].values
    lon = baseline.dataset.coords["lon"].values
    tec_map = ax_tec.pcolormesh(lon, lat, tec_input.tec, cmap="plasma", shading="nearest")
    fig.colorbar(tec_map, ax=ax_tec, label="TEC [TECU]")
    ax_tec.set_xlabel("Longitude [°]")
    ax_tec.set_ylabel("Latitude [°]")
    ax_tec.set_title("Real-time GloTEC")

    ratio = tec_input.tec / modeled_tecu
    ratio_map = ax_ratio.pcolormesh(lon, lat, ratio, cmap="coolwarm", shading="nearest")
    fig.colorbar(ratio_map, ax=ax_ratio, label="Measured GloTEC / IRI-modeled TEC")
    ax_ratio.set_xlabel("Longitude [°]")
    ax_ratio.set_ylabel("")
    ax_ratio.set_title("Measured-to-modeled TEC ratio")

    fig.suptitle(f"TEC-driven NmF2 matching -- {WHEN}")
    fig.tight_layout()
    fig.savefig("tec_scaling.png", dpi=DPI)
    print("Wrote tec_scaling.png")
    plt.show()


if __name__ == "__main__":
    main()
