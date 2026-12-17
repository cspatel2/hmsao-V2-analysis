#%%
"""HMSAO slit on the sky: the slit footprint found in the mima9 image (fit_slit_orientation.py) converted to
azimuth / zenith angle with the mima9 star calibration (alis_star_calibration.py).

Footprint fits (cube pixels): all hours plus leave-one-hour-out, (theta, x0, y0, s):
the spread of the leave-one-out results is used as the uncertainty.
"""
import numpy as np
from pathlib import Path
import matplotlib as mpl
import matplotlib.pyplot as plt

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'legend.fontsize': 9})

here = Path(__file__).resolve().parent
data = here.parent / 'visualize/alis4d'       # ALIS star frames / KRN / star catalogue
model = np.load(here / 'products/mima9_star_model.npy')
p, mirror = model[:7], int(model[7])
za = np.arange(-14.5, 13.6, 1.0)                                     # HMSAO L3 za bin centres (29)

# (theta deg, x0, y0, s cube px per HMSAO deg) from fit_slit_orientation.py: row 0 all hours, then leave-one-hour-out
_fits = np.load(here / 'products/slit_footprint_fits.npy')
fit_all = tuple(_fits[0, 1:5])
fit_jack = [tuple(r[1:5]) for r in _fits[1:]]


def pix_to_sky(x, y):
    az0, ze0, rot, sc, k2, cx, cy = p
    du, dv = np.asarray(x, float) - cx, mirror * (np.asarray(y, float) - cy)
    r = np.hypot(du, dv)
    rho = np.deg2rad(sc * r * (1 + k2 * r ** 2))
    psi = np.arctan2(du, dv) + np.deg2rad(rot)
    v = np.stack([np.sin(rho) * np.sin(psi), np.sin(rho) * np.cos(psi), np.cos(rho)])
    a, z = np.deg2rad(az0), np.deg2rad(ze0)
    Rx = np.array([[1, 0, 0], [0, np.cos(z), np.sin(z)], [0, -np.sin(z), np.cos(z)]])
    Rz = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    e, n, u = Rz @ Rx @ v.reshape(3, -1)
    return e, n, u                                                   # unit vector (east, north, up)


def slit(fit):
    th, x0, y0, s = fit
    xc = x0 + s * za * np.sin(np.deg2rad(th))                        # cube pixels
    yc = y0 + s * za * np.cos(np.deg2rad(th))
    e, n, u = pix_to_sky(8 * xc + 3.5, 8 * yc + 3.5)                 # -> full-res pixels -> sky
    v = np.stack([e, n, u], 1)
    step = np.rad2deg(np.arccos(np.clip(np.sum(v[1:] * v[:-1], 1), -1, 1)))
    bearing = np.rad2deg(np.arctan2(np.polyfit(za, e, 1)[0], np.polyfit(za, n, 1)[0])) % 360
    e0, n0, u0 = pix_to_sky(8 * x0 + 3.5, 8 * y0 + 3.5)
    ze0 = np.rad2deg(np.arccos(u0[0]))
    az0 = np.rad2deg(np.arctan2(e0[0], n0[0])) % 360
    # perpendicular distance of the zenith from the slit line (great circle through the end points)
    nrm = np.cross(v[0], v[-1])
    nrm /= np.linalg.norm(nrm)
    off = np.rad2deg(np.arcsin(nrm[2]))                              # signed angle of the zenith from the slit
    return dict(e=e, n=n, u=u, step=step, bearing=bearing, az0=az0, ze0=ze0, off=off,
                ze=np.rad2deg(np.arccos(u)), az=np.rad2deg(np.arctan2(e, n)) % 360)


S = slit(fit_all)
J = [slit(f) for f in fit_jack]
unwrap = lambda a, ref: (a - ref + 180) % 360 - 180 + ref
bj = np.array([unwrap(j['bearing'], S['bearing']) for j in J])
jk = lambda x: np.sqrt((len(x) - 1) / len(x) * np.sum((x - x.mean()) ** 2))   # jackknife standard error
print(f'+za direction: azimuth {S["bearing"]:.1f} ± {jk(bj):.1f} deg  (−za: {(S["bearing"] + 180) % 360:.1f})')
print(f'za = 0 points at: ze {S["ze0"]:.2f} ± {jk(np.array([j["ze0"] for j in J])):.2f} deg, '
      f'towards az {S["az0"]:.1f}')
side = 'east' if np.sin(np.deg2rad(S['az0'])) > 0 else 'west'
print(f'the slit line passes {abs(S["off"]):.2f} ± {jk(np.array([j["off"] for j in J])):.2f} deg from the zenith, '
      f'on the {side} side')
print(f'true sky angle per HMSAO za degree: {np.median(S["step"]):.3f} '
      f'± {jk(np.array([np.median(j["step"]) for j in J])):.3f}  '
      f'(slit length {np.sum(S["step"]):.1f} deg for {za[-1] - za[0]:.0f} HMSAO deg)')
for k in [0, 14, len(za) - 1]:
    print(f'  za {za[k]:+5.1f}: az {S["az"][k]:6.1f}, ze {S["ze"][k]:5.2f}')

#%% figure: the slit on the sky (sky view, E left)
fig, ax = plt.subplots(figsize=(5.2, 5.2), dpi=150)
th = np.linspace(0, 2 * np.pi, 361)
for zc in (10, 20, 30):
    r = np.sin(np.deg2rad(zc))
    ax.plot(r * np.sin(th), r * np.cos(th), color='#e6e6e6', lw=0.8)
    ax.annotate(f'{zc}°', (0, r), fontsize=7, color='#666666', ha='center', va='bottom')
for j in J:
    ax.plot(j['e'], j['n'], '-', color='#f47230', lw=0.6, alpha=0.4)
ax.plot(S['e'], S['n'], 'o-', color='#f47230', ms=2.5, lw=1.5, label='HMSAO slit (1 dot per za bin)')
ax.plot(S['e'][0], S['n'][0], 's', color='#191919', ms=5, label=f'za {za[0]:+.1f}°')
ax.plot(S['e'][-1], S['n'][-1], '^', color='#191919', ms=5, label=f'za {za[-1]:+.1f}°')
ax.plot(0, 0, '+', color='#191919', ms=12, mew=1.5)
ax.annotate('zenith', (0, 0), xytext=(4, -10), textcoords='offset points', fontsize=8)
lim = 0.45
ax.set_xlim(lim, -lim)                                              # east to the left (sky view)
ax.set_ylim(-lim, lim)
ax.set_aspect('equal')
for lab, xy in [('N', (0, lim * 0.92)), ('S', (0, -lim * 0.92)), ('E', (lim * 0.92, 0)), ('W', (-lim * 0.92, 0))]:
    ax.annotate(lab, xy, ha='center', va='center', fontsize=11, fontweight='bold', color='#666666')
ax.set_xticks([])
ax.set_yticks([])
ax.legend(loc='lower left', fontsize=7, frameon=False)
ax.set_title(f'HMSAO slit on the sky (sky view, N up, E left)\n+za → az {S["bearing"]:.0f}° ± {jk(bj):.0f}°, '
             f'za 0 at ze {S["ze0"]:.1f}°, {np.median(S["step"]):.2f}° per za°', fontsize=10)
fig.tight_layout()
out = here / 'plots/hmsao_slit_on_sky_20251116.png'
fig.savefig(out, dpi=200)
print(out)

# %%
