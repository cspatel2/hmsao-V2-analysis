#!/usr/bin/env python3
"""Three solar flux and photoionization configurations on a daytime column:
unmodified GLOW (EUVAC flux, GLOW's cross-section tables, sequential transport),
GLOW's tables with HEUVAC flux, and SPEAH-RIT (coupled transport and the
Soto et al. 2024 cross sections) with HEUVAC summed into 0.5 Å bins. HEUVAC
on the 123-bin grid isolates the flux change, and the 0.5 Å grid lets
SPEAH-RIT resolve structure in the cross sections that wide bins average away.

Plots the 5577 and 6300 Å volume emission rates (top row) and the calculated
electron density and total ionization rate (bottom row).

Run manually after `maturin develop --features python`:

    source .venv/bin/activate
    maturin develop --features python
    python examples/solar_flux_comparison.py
"""

import astropy.units as u
import matplotlib.pyplot as plt
from backend.plotting import DPI, FIGSIZE, format_location, setup_style
from glowrs.examples import AtmosphereBuilder, GlowRunnerBuilder, SolarFluxHeuvac
from whenever import Instant

GLAT, GLON = 42.6 * u.deg, -71.2 * u.deg  # Lowell, MA
WHEN = Instant.from_utc(2015, 12, 13, hour=17)  # local noon
GEOMAG_PARAMS = {"f107a": 120.0, "f107": 120.0, "f107p": 120.0, "Ap": 4.0}

# label, sflux, transport solver, photoionization source, color, line style,
# line width
CONFIGS = (
    ("GLOW", "Euvac", "Sequential", "GlowNative", "tab:blue", "-", 2.2),
    ("GLOW + HEUVAC", "Heuvac", "Sequential", "GlowNative", "tab:orange", "--", 1.4),
    (
        "SPEAH-RIT + HEUVAC",
        SolarFluxHeuvac(bin_width=0.5 * u.AA),
        "CoupledImplicit",
        "SpeahRit",
        "tab:red",
        ":",
        1.6,
    ),
)


def main() -> None:
    setup_style()

    atmosphere = AtmosphereBuilder(magmodel="IGRF14").generate(
        250, WHEN, GLAT, GLON, geomag_params=GEOMAG_PARAMS
    )

    fig, axes = plt.subplots(
        2, 2, figsize=(FIGSIZE[0] * 1.6, FIGSIZE[1] * 1.7), dpi=DPI, sharey=True
    )
    (ax_green, ax_red), (ax_ne, ax_ion) = axes
    for label, sflux, solver, source, color, style, width in CONFIGS:
        runner = GlowRunnerBuilder(energy=200, sflux=sflux).build()
        runner.load_atmosphere(atmosphere)
        ds = runner.run(transport_solver=solver, photoionization_source=source)
        alt = ds["alt_km"].values
        window = (alt >= 90) & (alt <= 300)
        kwargs = {"color": color, "lw": width, "ls": style, "label": label}
        for ax, wavelength in ((ax_green, "5577"), (ax_red, "6300")):
            ver = ds["ver"].sel(wavelength=wavelength).values
            ax.plot(ver[window], alt[window], **kwargs)
        ax_ne.plot(ds["NeOut"].values[window], alt[window], **kwargs)
        ax_ion.plot(ds["ionrate"].values[window], alt[window], **kwargs)

    ax_green.set_xlabel("5577 Å volume emission rate (cm$^{-3}$ s$^{-1}$)")
    ax_red.set_xlabel("6300 Å volume emission rate (cm$^{-3}$ s$^{-1}$)")
    ax_ne.set_xlabel("Electron density (cm$^{-3}$)")
    ax_ion.set_xlabel("Total ionization rate (cm$^{-3}$ s$^{-1}$)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Altitude (km)")
    for ax in axes.flat:
        ax.set_xscale("log")
        ax.grid(alpha=0.3, which="both")
    ax_green.legend(loc="upper right", fontsize="small")
    fig.suptitle(
        f"Solar flux and photoionization source comparison\n"
        f"{format_location(GLAT, GLON)}, {WHEN.format_iso()}"
    )
    fig.tight_layout()
    fig.savefig("solar_flux_comparison.png", dpi=DPI)
    print("Wrote solar_flux_comparison.png")
    plt.show()


if __name__ == "__main__":
    main()
