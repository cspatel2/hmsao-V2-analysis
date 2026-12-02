"""
Flow chart: fitting the GLOW model to measured auroral emissions.
"""
#%%
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Polygon, FancyBboxPatch, Ellipse
#%%
# ---- style -----------------------------------------------------------------
ORANGE = "#ed7d31"          # "repeat for each timestamp" frame
BLACK = "#000000"           # main structure: boxes and flow arrows
INIT = "#29B44C"            # initialisation inputs (Initialize Models, Initial Guess)
GREY = "#7f7f7f"
RED, GREEN, BLUE = "#ff0000", "#4ea72e", "#1f5c99"
PURPLE, BROWN = "#7030a0", "#a0522d"   # near-IR lines (OI 777.4, N2+ Meinel 782.6)
FS = 14                     # base font size
LINE = 0.52                 # line spacing in data units
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["mathtext.default"] = "regular"


def box(ax, cx, cy, w, h, lines, ec=BLACK, lw=2.2):
    """Rectangle centred on (cx, cy) with centred multi-colour text lines.
    `lines` is a list of (text, colour) tuples."""
    ax.add_patch(Rectangle((cx - w / 2, cy - h / 2), w, h, fc="white", ec=ec, lw=lw, zorder=2))
    top = cy + LINE * (len(lines) - 1) / 2
    for i, (txt, col) in enumerate(lines):
        ax.text(cx, top - i * LINE, txt, ha="center", va="center", fontsize=FS, color=col, zorder=3)
    return dict(l=cx - w / 2, r=cx + w / 2, t=cy + h / 2, b=cy - h / 2, cx=cx, cy=cy)


def ellipse(ax, cx, cy, w, h, lines, ec=INIT, lw=2.6):
    """Ellipse centred on (cx, cy) with centred multi-colour text lines."""
    ax.add_patch(Ellipse((cx, cy), w, h, fc="white", ec=ec, lw=lw, zorder=2))
    top = cy + LINE * (len(lines) - 1) / 2
    for i, (txt, col) in enumerate(lines):
        ax.text(cx, top - i * LINE, txt, ha="center", va="center", fontsize=FS, color=col, zorder=3)
    return dict(l=cx - w / 2, r=cx + w / 2, t=cy + h / 2, b=cy - h / 2, cx=cx, cy=cy)


def diamond(ax, cx, cy, hw, hh, lines):
    ax.add_patch(Polygon([(cx, cy + hh), (cx + hw, cy), (cx, cy - hh), (cx - hw, cy)],
                         closed=True, fc="white", ec=BLACK, lw=2.2, zorder=2))
    top = cy + LINE * 0.9 * (len(lines) - 1) / 2
    for i, txt in enumerate(lines):
        ax.text(cx, top - i * LINE * 0.9, txt, ha="center", va="center",
                fontsize=FS - (0 if i == 0 else 2), zorder=3)
    return dict(l=cx - hw, r=cx + hw, t=cy + hh, b=cy - hh, cx=cx, cy=cy)


def path(ax, pts, color=BLACK, lw=2.2):
    """Poly-line through pts with an arrowhead at the last point."""
    xs, ys = zip(*pts)
    ax.plot(xs[:-1] + (xs[-1],), ys[:-1] + (ys[-1],), color=color, lw=lw,
            solid_capstyle="butt", zorder=1)
    ax.annotate("", xy=pts[-1], xytext=pts[-2],
                arrowprops=dict(arrowstyle="-|>", color=color, lw=lw,
                                mutation_scale=18, shrinkA=0, shrinkB=0), zorder=4)


def label(ax, x, y, txt, **kw):
    ax.text(x, y, txt, fontsize=FS, ha=kw.pop("ha", "left"), va=kw.pop("va", "center"),
            zorder=5, **kw)


# ---- diagram variants ------------------------------------------------------
# Each variant sets the emission lists and the vertical layout inside the GLOW
# block (centre y of the initial-models ellipse and GLOW box, top of the
# modeled-emissions box, ellipse height).
VARIANTS = {
    "v1": dict(
        stem="fitting_flowchart",
        measured=[
            ("OI 630.0 nm (Red)", RED),
            ("OI 557.7 nm (Green)", GREEN),
            (r"N$_2^+$ 1NG 427.8 nm (Blue)", BLUE),
        ],
        modeled=[
            ("OI 630.0 nm", RED),
            ("OI 557.7 nm", GREEN),
            (r"N$_2^+$ 1NG 427.8 nm", BLUE),
        ],
        init_cy=10.7, init_h=3.4, model_cy=7.85, emis_t=6.7,
        fit_extra=[], fit_cy=2.4, fit_w=5.8, conv_cy=0.3,
    ),
    "v2": dict(
        stem="fitting_flowchart_v2",
        measured=[
            ("OI 630.0 nm (Red)", RED),
            ("OI 557.7 nm (Green)", GREEN),
            ("OI 777.4 nm (NIR)", PURPLE),
            (r"N$_2^+$M 782.6 nm (NIR)", BROWN),
        ],
        modeled=[
            ("OI 630.0 nm", RED),
            ("OI 557.7 nm", GREEN),
            ("OI 777.4 nm", PURPLE),
            (r"N$_2^+$ 1NG 427.8 nm", BLUE),
        ],
        init_cy=10.95, init_h=3.2, model_cy=8.3, emis_t=7.25,
        fit_extra=[(r"N$_2^+$M modeled inferred from N$_2^+$ 1NG", BROWN)],
        fit_cy=2.55, fit_w=6.6, conv_cy=0.15,
    ),
}


def list_h(n):
    """Box height for n text lines (4 lines -> 2.3)."""
    return 2.3 + LINE * (n - 4)


def build(variant="v1"):
    V = VARIANTS[variant]
    stem = V["stem"]
    fig, ax = plt.subplots(figsize=(17.8, 16.1))
    ax.set_xlim(0, 22.2)
    ax.set_ylim(-5.0, 15.15)
    ax.set_aspect("equal")
    ax.axis("off")

    # ---- "repeat for each timestamp" frame ---------------------------------
    ax.add_patch(FancyBboxPatch((0.25, -2.4), 21.7, 17.3,
                                boxstyle="round,pad=0,rounding_size=0.25",
                                fc="none", ec=ORANGE, lw=2.0, ls=(0, (6, 4)), zorder=0))
    ax.text(0.55, 14.6, "Repeat for each timestamp t", fontsize=FS, color=ORANGE,
            style="italic", ha="left", va="center")

    # ---- model chain (centre column) ---------------------------------------
    MX = 12.0
    tstep = box(ax, MX, 14.0, 5.0, 1.1, [
        ("Timestamp t", BLACK),
        ("Date, time, location", BLACK),
    ])
    # GLOW block (outer container) -- drawn first, contents added on top
    G_T, G_B, G_W = 12.9, 4.1, 10.8
    glow = dict(l=MX - G_W / 2, r=MX + G_W / 2, t=G_T, b=G_B, cx=MX, cy=(G_T + G_B) / 2)
    ax.add_patch(Rectangle((glow["l"], G_B), G_W, G_T - G_B, fc="white", ec=BLACK, lw=2.2, zorder=2))
    # GLOW's built-in initial models (not computed separately)
    init = ellipse(ax, MX, V["init_cy"], 9.8, V["init_h"], [
        ("Initialize Models", BLACK),
        ("Neutral Atmosphere (MSIS)", BLACK),
        ("Reference Ionosphere (IRI)", BLACK),
        ("Electron Precipitation (Maxwellian)", BLACK),
        ("Magnetic Conditions (WMM)", BLACK),
    ])
    model = box(ax, MX, V["model_cy"], 6.4, 1.1, [
        (r"GLobal airglOW (GLOW) Model", BLACK),
        ("2-stream electron transport", BLACK),
    ])
    emis_lines = [("Modeled emissions:", BLACK)] + V["modeled"]
    emis_h = list_h(len(emis_lines))
    emis = box(ax, MX, V["emis_t"] - emis_h / 2, 5.0, emis_h, emis_lines)

    guess = ellipse(ax, 19.75, glow["cy"], 4.0, 1.6, [
        ("Initial Guess (user)", BLACK),
        ("E$_0$, Q", BLACK),
    ])

    # ---- measured data for this timestamp (left) ---------------------------
    meas_lines = [("Measured Emissions at t", BLACK)] + V["measured"]
    meas = box(ax, 3.6, glow["cy"], 5.0, list_h(len(meas_lines)), meas_lines)

    # ---- fit, decision, store ----------------------------------------------
    fit_lines = [
        ("Fitting Algorithm", BLACK),
        ("Vary E$_0$, Q, Neutral Densities", BLACK),
        ("Minimize (Meas − Modeled)", BLACK),
    ] + V["fit_extra"]
    fit = box(ax, 8.0, V["fit_cy"], V["fit_w"], 1.75 + LINE * len(V["fit_extra"]), fit_lines)
    conv = diamond(ax, 8.0, V["conv_cy"], 3.0, 1.0, ["Converged?", "|Meas − Modeled| < tol"])
    store = box(ax, 8.0, -1.6, 5.0, 0.8, [("Store best-fit E$_0$, Q", BLACK)])
    out = box(ax, 8.0, -4.1, 5.0, 1.15, [
        ("Best Fit E$_0$, Q as a", BLACK),
        ("function of time", BLACK),
    ])

    # ---- arrows ------------------------------------------------------------
    path(ax, [(MX, tstep["b"]), (MX, init["t"])])                    # t -> initial models
    path(ax, [(MX, init["b"]), (MX, model["t"])])                    # initial models -> GLOW
    path(ax, [(MX, model["b"]), (MX, emis["t"])])                    # GLOW -> modeled emissions
    path(ax, [(guess["l"], guess["cy"]), (glow["r"], guess["cy"])], color=INIT)  # E0, Q guess -> GLOW
    path(ax, [(5.5, meas["b"]), (5.5, fit["t"])])                    # measured -> fit
    path(ax, [(10.0, emis["b"]), (10.0, fit["t"])])                  # modeled -> fit
    path(ax, [(fit["cx"], fit["b"]), (conv["cx"], conv["t"])])       # fit -> check
    # No: rerun GLOW with updated parameters
    loop_x = 15.5
    path(ax, [(conv["r"], conv["cy"]), (loop_x, conv["cy"]), (loop_x, glow["b"])])
    label(ax, conv["r"] + 0.2, conv["cy"] + 0.3, "No")
    label(ax, loop_x + 0.2, 2.4, "Rerun GLOW with\nupdated E$_0$, Q,\nNeutral Densities",
          linespacing=1.3)
    # Yes: store result
    path(ax, [(conv["cx"], conv["b"]), (store["cx"], store["t"])])
    label(ax, conv["cx"] + 0.2, (conv["b"] + store["t"]) / 2, "Yes")
    # Next timestamp: back to the top of the loop
    nx = 0.85
    path(ax, [(store["l"], store["cy"]), (nx, store["cy"]), (nx, tstep["cy"]), (tstep["l"], tstep["cy"])])
    ax.text(nx - 0.25, 5.0, "Next timestamp", rotation=90, ha="center", va="center", fontsize=FS)
    # All timestamps done -> final output
    path(ax, [(store["cx"], store["b"]), (out["cx"], out["t"])])
    label(ax, store["cx"] + 0.2, (store["b"] + out["t"]) / 2 - 0.05, "All timestamps done")

    for ext in ("png", "svg", "pdf"):
        fig.savefig(f"{stem}.{ext}", dpi=200, bbox_inches="tight", facecolor="white")
        print(f"wrote {stem}.{ext}")
    plt.close(fig)


if __name__ == "__main__":
    import sys
    # Only accept known variant names, so stray args (e.g. the Jupyter/VS Code
    # interactive kernel's "--f=...json") are ignored; default to all variants.
    requested = [a for a in sys.argv[1:] if a in VARIANTS]
    for v in (requested or VARIANTS):
        build(v)

# %%
