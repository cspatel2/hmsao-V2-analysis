"""
Draw the data-processing pipeline flow chart (Raw -> L0 / L1 / L2).

Requirements:  pip install matplotlib
Usage:         python make_flowchart.py
Output:        pipeline_flowchart.png, .svg and .pdf in the current folder

The layout is placed by hand (coordinates below) to mirror the original sketch:
main pipeline down the left, input files on the right, Level 0 branching off
to the right of the raw data.
"""
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, Rectangle

# ---- style -----------------------------------------------------------------
RED, RED_FILL, RED_TEXT = "#d64545", "#fdf1f1", "#7a1f1f"
BLUE, BLUE_FILL, BLUE_TEXT = "#2b5f9e", "#eef4fb", "#16365c"
GREY = "#333333"
SUB = "#666666"
plt.rcParams["font.family"] = "DejaVu Sans"

W, H = 12.6, 17                     # canvas size (inches == data units)
MAIN_X = 3.6                      # centre of main pipeline column
STEP_W, STEP_H = 5.0, 0.62
IN_X = 9.3                        # centre of input-file column
IN_W = 4.2


def text_block(ax, x, y, title, sub_lines=(), title_color="black", sub_color=SUB,
               title_size=10.5, sub_size=8.5, gap=0.2):
    """Title line plus smaller lines underneath, centred on (x, y)."""
    n = len(sub_lines)
    top = y + gap * n / 2
    ax.text(x, top, title, ha="center", va="center", fontsize=title_size,
            fontweight="bold", color=title_color)
    for i, ln in enumerate(sub_lines, 1):
        ax.text(x, top - gap * i, ln, ha="center", va="center",
                fontsize=sub_size, color=sub_color)


def step(ax, y, title, unit="", axes=""):
    """Rounded red processing step. Returns (top, bottom, right-edge) anchors."""
    ax.add_patch(FancyBboxPatch((MAIN_X - STEP_W / 2, y - STEP_H / 2), STEP_W, STEP_H,
                                boxstyle="round,pad=0.02,rounding_size=0.12",
                                fc=RED_FILL, ec=RED, lw=1.2))
    head = f"{title}  [{unit}]" if unit else title
    text_block(ax, MAIN_X, y, head, [axes] if axes else [], title_color=RED_TEXT,
               title_size=10)
    return y + STEP_H / 2, y - STEP_H / 2


def oval(ax, x, y, w, h, title, lines):
    ax.add_patch(Ellipse((x, y), w, h, fc="white", ec=GREY, lw=1.6))
    text_block(ax, x, y, title, lines, title_size=12, sub_color=GREY, sub_size=8.8,
               gap=0.22)


def input_file(ax, y, name, lines):
    h = 0.42 + 0.2 * len(lines)
    ax.add_patch(Rectangle((IN_X - IN_W / 2, y - h / 2), IN_W, h,
                           fc=BLUE_FILL, ec=BLUE, lw=1.2))
    top = y + h / 2 - 0.22
    ax.text(IN_X - IN_W / 2 + 0.15, top, name, ha="left", va="center",
            fontsize=9.5, fontweight="bold", color=BLUE_TEXT)
    for i, ln in enumerate(lines, 1):
        ax.text(IN_X - IN_W / 2 + 0.15, top - 0.2 * i, ln, ha="left", va="center",
                fontsize=8.2, color=BLUE_TEXT)


def arrow(ax, x0, y0, x1, y1, color=RED, lw=1.3):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw,
                                mutation_scale=12, shrinkA=0, shrinkB=0))


def level_frame(ax, y_top, y_bot, title, subtitle):
    x0, x1 = MAIN_X - STEP_W / 2 - 0.45, MAIN_X + STEP_W / 2 + 0.35
    ax.add_patch(Rectangle((x0, y_bot), x1 - x0, y_top - y_bot,
                           fc="none", ec=RED, lw=1.6))
    mid = (y_top + y_bot) / 2
    ax.text(x0 - 0.55, mid, title, rotation=90, ha="center", va="center",
            fontsize=17, fontweight="bold", color=RED)
    ax.text(x0 - 0.2, mid, subtitle, rotation=90, ha="center", va="center",
            fontsize=8, color=RED, style="italic")


def build(path_stem="pipeline_flowchart"):
    fig, ax = plt.subplots(figsize=(W, H))
    ax.set_xlim(0, W)
    ax.set_ylim(0, H)
    ax.axis("off")

    # ---- RAW DATA ----------------------------------------------------------
    raw_y = 16.2
    oval(ax, MAIN_X, raw_y, 3.4, 1.1, "RAW DATA", ["FITS files for each timestamp"])

    # ---- LEVEL 0 (right of raw data) ---------------------------------------
    l0_x, l0_w = 7.2, 2.6
    ax.add_patch(Rectangle((l0_x - l0_w / 2, raw_y - 0.62), l0_w, 1.24,
                           fc=RED_FILL, ec=RED, lw=1.2))
    ax.text(l0_x - l0_w / 2 - 0.22, raw_y, "LEVEL 0", rotation=90, ha="center",
            va="center", fontsize=11, fontweight="bold", color=RED)
    ax.text(l0_x, raw_y + 0.3, "Divide image into windows", ha="center",
            va="center", fontsize=8.8, color=RED_TEXT, fontweight="bold")
    arrow(ax, l0_x, raw_y + 0.15, l0_x, raw_y - 0.15)
    ax.text(l0_x, raw_y - 0.3, "Get mean value of counts", ha="center",
            va="center", fontsize=8.8, color=RED_TEXT, fontweight="bold")
    arrow(ax, MAIN_X + 1.7, raw_y, l0_x - l0_w / 2 - 0.4, raw_y, color=GREY)

    l0_out_x = 10.6
    oval(ax, l0_out_x, raw_y, 3.3, 1.0, "L0_[date].nc",
         ["Window intensity (tstamp) → ADU"])
    arrow(ax, l0_x + l0_w / 2, raw_y, l0_out_x - 1.65, raw_y, color=GREY)

    # ---- LEVEL 1 -----------------------------------------------------------
    l1 = [
        ("Raw Image + Read Noise", "ADU", "(3008×3008)          (3008×3008)"),
        ("Sort by 24-hour windows", "ADU", ""),
        ("Hot pixel removal", "ADU", ""),
        ("Dark correction", "ADU", ""),
        ("Convert to count rate", "ADU/s", ""),
        ("Divide into spectral windows", "ADU/s", "Image (gamma, wavelength)"),
        ("Primary straightening", "ADU/s", "Image (gamma, wavelength)"),
        ("Secondary straightening", "ADU/s", "Image (gamma, wavelength)"),
        ("Wavelength calibration", "ADU/s", "Image (gamma, wavelength)"),
        ("Spatial calibration", "ADU/s", "Image (za, wavelength)"),
    ]
    l1_top, spacing = 14.75, 0.92
    anchors = []
    for i, (t, u, a) in enumerate(l1):
        anchors.append(step(ax, l1_top - i * spacing, t, u, a))
    for (_, b0), (t1, _) in zip(anchors, anchors[1:]):
        arrow(ax, MAIN_X, b0, MAIN_X, t1)
    l1_frame_top = anchors[0][0] + 0.3
    l1_frame_bot = anchors[-1][1] - 0.3
    level_frame(ax, l1_frame_top, l1_frame_bot, "LEVEL 1",
                "Pre-calibration (instrumental) — changes axes")
    arrow(ax, MAIN_X, raw_y - 0.55, MAIN_X, l1_frame_top, color=GREY)
    arrow(ax, MAIN_X, l1_frame_top, MAIN_X, anchors[0][0])

    # Inputs: each arrow lands just above the step it is needed to complete.
    def feed_direct(step_idx, name, lines, anchor_list):
        """Horizontal blue arrow into the gap just above the target step."""
        y = anchor_list[step_idx][0] + 0.15
        input_file(ax, y, name, lines)
        arrow(ax, IN_X - IN_W / 2, y, MAIN_X + 0.08, y, color=BLUE)

    feed_direct(3, "DARK.nc", ["DarkRate (y, x) → ADU/s", "Bias (y, x) → ADU"], anchors)
    feed_direct(5, "MODEL.bin", ["Exported from SpectroForge"], anchors)
    feed_direct(7, "LINE_PROFILE_[window].nc", ["profile (gamma) → nm"], anchors)
    feed_direct(8, "WL_CALIB_PARAMS.json", [], anchors)

    # ---- L1 DATA PRODUCT ---------------------------------------------------
    l1_out_y = l1_frame_bot - 1.0
    oval(ax, MAIN_X, l1_out_y, 4.9, 1.35, "L1 Data Product",
         ["for each window",
          "image (tstamp, za, wavelength) → ADU/s",
          "err (tstamp, za, wavelength) → ADU/s"])
    arrow(ax, MAIN_X, l1_frame_bot, MAIN_X, l1_out_y + 0.68, color=GREY)

    # ---- LEVEL 2 -----------------------------------------------------------
    l2_top = l1_out_y - 1.9
    a2 = [step(ax, l2_top, "Flat fielding", "ADU/s", "Image (tstamp, za, wavelength)"),
          step(ax, l2_top - 1.3, "Photometric calibration", "photons/s/cm²/sr/nm",
               "Image (tstamp, za, wavelength)")]
    arrow(ax, MAIN_X, a2[0][1], MAIN_X, a2[1][0])
    l2_frame_top, l2_frame_bot = a2[0][0] + 0.6, a2[1][1] - 0.6
    level_frame(ax, l2_frame_top, l2_frame_bot, "LEVEL 2",
                "Calibration — changes pixel values, not axes")
    arrow(ax, MAIN_X, l1_out_y - 0.68, MAIN_X, l2_frame_top, color=GREY)
    arrow(ax, MAIN_X, l2_frame_top, MAIN_X, a2[0][0])

    feed_direct(0, "FLAT_L1_[window].nc",
                ["flat (za, wavelength) → ADU/s", "err (za, wavelength) → ADU/s"], a2)
    feed_direct(1, "PHOTOMETRIC_CALIB_MAP_[window].nc",
                ["Kp (za, wavelength) → photons/ADU/cm²/sr/nm"], a2)

    # ---- L2 DATA PRODUCT ---------------------------------------------------
    l2_out_y = l2_frame_bot - 1.05
    oval(ax, MAIN_X, l2_out_y, 5.6, 1.4, "L2 Data Product",
         ["for each window",
          "image (tstamp, za, wavelength) → photons/s/cm²/sr/nm",
          "err (tstamp, za, wavelength) → photons/s/cm²/sr/nm"])
    arrow(ax, MAIN_X, l2_frame_bot, MAIN_X, l2_out_y + 0.7, color=GREY)

    ax.set_ylim(l2_out_y - 1.0, H)
    for ext in ("png", "svg", "pdf"):
        fig.savefig(f"{path_stem}.{ext}", dpi=200, bbox_inches="tight", facecolor="white")
        print(f"wrote {path_stem}.{ext}")
    plt.close(fig)


if __name__ == "__main__":
    build()
