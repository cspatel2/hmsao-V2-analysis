"""Figure of GOLD's observed scans and the simulation on one colour scale."""

from __future__ import annotations

from dataclasses import dataclass

import cartopy.crs as ccrs
import matplotlib.pyplot as plt
import numpy as np
from backend.gold import Scan, disk_coverage
from backend.plotting import DPI, GLOBE_DIAMETER, GLOBE_FIGURE_WIDTH
from matplotlib.colors import LinearSegmentedColormap, PowerNorm
from matplotlib.ticker import ScalarFormatter

#: Colour of 135.6 nm, drawn from black with the square-root stretch and line colours of `full_globe_disk_composite.py`.
LINE_COLOUR = "#7600fc"
STRETCH_GAMMA = 0.5

#: Figure layout in inches: gap between panels, title height, and the colorbar block under the panels.
PANEL_GAP = 0.2
TITLE_HEIGHT = 0.4
COLORBAR_BLOCK = 0.75
COLORBAR_THICKNESS = 0.14
COLORBAR_WIDTH_FRACTION = 0.6
BOTTOM_MARGIN = 0.1


def colorbar_ticks(top: float) -> list[float]:
    """Zero and the 1-2-5 values within a factor of 20 of `top`, which the square-root stretch spaces evenly enough."""
    exponent = int(np.floor(np.log10(top)))
    values = [m * 10.0**k for k in range(exponent - 2, exponent + 1) for m in (1, 2, 5)]
    return [0.0] + [value for value in values if top / 20.0 <= value <= top]


def line_colour_map() -> LinearSegmentedColormap:
    return LinearSegmentedColormap.from_list("line", ["black", LINE_COLOUR])


def draw_scans(axis, scans: list[Scan], norm: PowerNorm):
    """Draws `scans` in order on a geostationary axis. Returns the last image."""
    for scan in scans:
        image = axis.tripcolor(
            scan.mesh,
            scan.values,
            norm=norm,
            cmap=line_colour_map(),
            shading="gouraud",
        )
        # Rays above the limb fall outside the globe's outline, so clip to the axes box instead.
        image.set_clip_path(None)
        image.set_clip_box(axis.bbox)
    return image


def draw_globe(axis, projection: ccrs.Geostationary) -> None:
    """The limb and coastlines, faint on the black sky."""
    axis.set_facecolor("black")
    axis.spines["geo"].set_visible(False)
    limb_x, limb_y = projection.boundary.xy
    axis.plot(limb_x, limb_y, color="white", linewidth=0.4, alpha=0.3)
    axis.coastlines(resolution="110m", color="white", linewidth=0.4, alpha=0.5)


@dataclass
class Simulation:
    """Simulated brightness (photons cm^-2 s^-1) at pixel positions (m) in the geostationary projection plane."""

    brightness: np.ndarray
    x: np.ndarray
    y: np.ndarray


def view_limits(
    full_disk: bool,
    scans: list[Scan],
    simulation: Simulation | None,
    projection: ccrs.Geostationary,
) -> tuple[float, float, float, float]:
    """x and y limits (m) of each panel: the simulated grid, or the scans' extent or, with `full_disk`, the whole disk."""
    if simulation is not None:
        x, y = simulation.x, simulation.y
        return float(x.min()), float(x.max()), float(y.min()), float(y.max())
    x = np.concatenate([scan.x for scan in scans])
    y = np.concatenate([scan.y for scan in scans])
    if full_disk:
        reach = max(np.abs(x).max(), np.abs(y).max(), projection.x_limits[1]) * 1.08
        return -reach, reach, -reach, reach
    pad = 0.08 * max(np.ptp(x), np.ptp(y))
    return (
        float(x.min() - pad),
        float(x.max() + pad),
        float(y.min() - pad),
        float(y.max() + pad),
    )


def plot_comparison(
    scans: list[Scan],
    simulation: Simulation | None,
    *,
    central_longitude: float,
    satellite_height_m: float,
    when_label: str,
    vmax: float | None,
    full_disk: bool,
    output,
) -> None:
    """Draws the observed scans, the simulation, or both side by side, on one colour scale.

    `vmax` is the top of the scale, defaulting to the peak brightness. `when_label` titles the simulation panel.
    """
    projection = ccrs.Geostationary(
        central_longitude=central_longitude, satellite_height=satellite_height_m
    )
    limb_x, limb_y = projection.boundary.xy
    if scans:
        print(
            f"Coverage of the disk: {disk_coverage(scans, float(np.max(np.hypot(limb_x, limb_y)))):.0%}"
        )

    top = vmax
    if top is None:
        peaks = [float(scan.values.max()) for scan in scans]
        if simulation is not None:
            peaks.append(float(np.nanmax(simulation.brightness)))
        top = max(peaks)
    norm = PowerNorm(gamma=STRETCH_GAMMA, vmin=0.0, vmax=top)
    panels = 2 if scans and simulation is not None else 1

    x0, x1, y0, y1 = view_limits(full_disk, scans, simulation, projection)
    # Panels sized to the view so the limb is `GLOBE_DIAMETER` across, as in the full-disk figure,
    # shrunk only if the panels would not fit the figure width.
    width = GLOBE_FIGURE_WIDTH
    limb_radius = float(np.max(np.hypot(limb_x, limb_y)))
    scale = min(
        GLOBE_DIAMETER / (2.0 * limb_radius),
        (width - (panels - 1) * PANEL_GAP) / (panels * (x1 - x0)),
    )
    panel_width, panel_height = (x1 - x0) * scale, (y1 - y0) * scale
    left = (width - panels * panel_width - (panels - 1) * PANEL_GAP) / 2.0
    panels_bottom = BOTTOM_MARGIN + COLORBAR_BLOCK
    height = panels_bottom + panel_height + TITLE_HEIGHT
    figure = plt.figure(figsize=(width, height), dpi=DPI, facecolor="black")
    axes = [
        figure.add_axes(
            (
                (left + index * (panel_width + PANEL_GAP)) / width,
                panels_bottom / height,
                panel_width / width,
                panel_height / height,
            ),
            projection=projection,
        )
        for index in range(panels)
    ]
    colorbar_axis = figure.add_axes(
        (
            (1.0 - COLORBAR_WIDTH_FRACTION) / 2.0,
            (BOTTOM_MARGIN + COLORBAR_BLOCK - 0.25) / height,
            COLORBAR_WIDTH_FRACTION,
            COLORBAR_THICKNESS / height,
        )
    )
    image = None
    if scans:
        image = draw_scans(axes[0], scans, norm)
        times = [scan.name.split()[1].split("-") for scan in scans]
        axes[0].set_title(
            f"GOLD O I 1356 Å, {min(t[0] for t in times)}-{max(t[1] for t in times)} UTC",
            fontsize="small",
            color="white",
        )
    if simulation is not None:
        image = axes[-1].pcolormesh(
            simulation.x,
            simulation.y,
            np.ma.masked_invalid(simulation.brightness),
            shading="nearest",
            norm=norm,
            cmap=line_colour_map(),
        )
        # Rays above the limb fall outside the globe's outline.
        image.set_clip_on(False)
        axes[-1].set_title(f"Simulation, {when_label}", fontsize="small", color="white")
    for axis in axes:
        draw_globe(axis, projection)
        axis.set_xlim(x0, x1)
        axis.set_ylim(y0, y1)
    colorbar = figure.colorbar(
        image,
        cax=colorbar_axis,
        orientation="horizontal",
        label="1356 Å brightness [ph cm$^{-2}$ s$^{-1}$]",
    )
    colorbar.set_ticks(colorbar_ticks(top))
    # The shared power of ten is shown once, above the bar.
    formatter = ScalarFormatter(useMathText=True)
    formatter.set_powerlimits((0, 0))
    colorbar.formatter = formatter
    colorbar.update_ticks()
    colorbar.ax.xaxis.get_offset_text().set_color("white")
    colorbar.ax.xaxis.label.set_color("white")
    colorbar.ax.tick_params(colors="white")
    colorbar.outline.set_edgecolor("white")
    figure.savefig(output, dpi=DPI, facecolor="black")
    print(f"Wrote {output}")
    plt.show()
