#%%
"""Find the orientation of the HMSAO slit on the sky by matching its 5577 za profile to the ALIS_4D mima9 camera at
Optiklab, Kiruna (same site, so the match is purely angular).

Model: the slit is a straight line in the ALIS image,
    (x, y)(za) = (x0, y0) + s * za * (sin(theta), cos(theta))
theta = 0 points along +y of the ALIS image, theta = 90 along +x. s is the ALIS scale in px per HMSAO degree,
(x0, y0) is where HMSAO za = 0 falls. Over +/-15 deg in the middle of the ALIS field a straight line with one scale
is a fair approximation (lens distortion ignored).

Score: for every za bin, the correlation between the HMSAO brightness time series and ALIS sampled (bilinear, on a
slightly smoothed image) at that bin's position; the score is the mean of the 29 correlations (Fisher z averaged).
Only time variations are compared, so the unknown ALIS flat field, offset and calibration do not matter.

For each theta on a grid, (x0, y0, s) are optimised; the resulting profile score(theta) shows how well each slit
direction can explain the data. ALIS orientation (from the KRN all-sky images, which are N up / E left, the arcs run
left-right in both cameras): ALIS y is roughly north-south, ALIS x roughly east-west. So theta ~ 0/180 is a
north-south slit, theta ~ 90/270 an east-west slit. Whether ALIS +y is north or south is not yet known.

Data: all ALIS O 5577 hourly cubes in calib_validation/data (2025-11-16, 15-21 UT) and HMSAO L3 5577 of that night.
Other nights: --date YYYYMMDD --cubes '<glob>' --l3 <L3 file> [<L3 file> ...] (L3 files concatenated in time);
outputs then get a _<date> suffix (products/slit_footprint_fits_<date>.npy, ...). Defaults reproduce 2025-11-16.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import minimize
import annoray as ar
import argparse
import glob

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'legend.fontsize': 9})

here = Path(__file__).resolve().parent
data = here.parent / 'visualize/alis4d'       # ALIS star frames / KRN / star catalogue
cube_dir = here.parent / 'calib_validation/data'  # ALIS 5577 hour cubes
ap = argparse.ArgumentParser(description='Fit the HMSAO slit line in the ALIS mima9 5577 image.')
ap.add_argument('--date', default='20251116', help='night label used in the output names')
ap.add_argument('--cubes', default=str(cube_dir / '2025-11-16T*O.5577.hour.fits'), help='glob of ALIS 5577 hour cubes')
ap.add_argument('--l3', nargs='+', default=['~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_5577.nc'],
                help='HMSAO L3 5577 file(s), concatenated in time')
args, _ = ap.parse_known_args()
alis_files = sorted(Path(p) for p in glob.glob(str(Path(args.cubes).expanduser())))
l3_fns = [Path(p).expanduser() for p in args.l3]
sfx = '' if args.date == '20251116' else f'_{args.date}'       # 11-16 keeps its original product names
smooth_sigma = 1.0                  # px, ALIS smoothing before sampling (~0.6 deg)
thetas = np.arange(0, 360, 5)       # deg, slit direction in the ALIS image
seed = 1

#%% ALIS: all hourly cubes
cubes, times = [], []
for fn in alis_files:
    with fits.open(fn) as h:
        hdr = h[0].header
        c = h[0].data.astype(float)
    t = [datetime.fromisoformat(hdr[f'DATEF{i:03d}']).replace(tzinfo=timezone.utc).timestamp() + 0.5 * hdr['EXPTIME']
         for i in range(c.shape[0])]
    cubes.append(c)
    times.append(t)
cube = np.concatenate(cubes)
t_alis = np.concatenate(times)
n = cube.shape[-1]
print(f'ALIS: {len(alis_files)} files, {cube.shape[0]} frames, '
      f'{datetime.fromtimestamp(t_alis.min(), tz=timezone.utc):%H:%M}–{datetime.fromtimestamp(t_alis.max(), tz=timezone.utc):%H:%M} UTC')

#%% HMSAO
ds = ar.open_mfdataset(l3_fns)
t_h = np.asarray(ds.tstamp.values, float)
exp_h = np.asarray(ds.exposure.values, float)
za = np.asarray(ds.za.values, float)
B = np.asarray(ds['5577'].values, float)

#%% ALIS frames averaged inside each HMSAO exposure (tstamp = exposure start)
rows, keep = [], []
for i, (t, e) in enumerate(zip(t_h, exp_h)):
    m = (t_alis >= t) & (t_alis < t + e)
    if m.any() and np.all(np.isfinite(B[i])):
        rows.append(cube[m].mean(0))
        keep.append(i)
keep = np.array(keep)
A = gaussian_filter(np.stack(rows), sigma=(0, smooth_sigma, smooth_sigma))   # (time, y, x)
Bk = B[keep]                                                                  # (time, za)
nt = len(keep)
print(f'matched exposures: {nt}')
Bz = (Bk - Bk.mean(0)) / Bk.std(0)


def sample(x, y):
    """ALIS time series at fractional pixel positions x, y (arrays over za) -> (time, za)."""
    coords = np.array([np.repeat(np.arange(nt), x.size), np.tile(y, nt), np.tile(x, nt)])
    return map_coordinates(A, coords, order=1, mode='nearest').reshape(nt, x.size)


def per_za_r(p, theta):
    x0, y0, s = p
    th = np.deg2rad(theta)
    x = x0 + s * za * np.sin(th)
    y = y0 + s * za * np.cos(th)
    S = sample(x, y)
    Sz = (S - S.mean(0)) / (S.std(0) + 1e-12)
    return (Sz * Bz).mean(0), x, y


def score(p, theta):
    x0, y0, s = p
    th = np.deg2rad(theta)
    ends = np.array([x0 + s * za[[0, -1]] * np.sin(th), y0 + s * za[[0, -1]] * np.cos(th)])
    if s < 0.3 or s > 4 or ends.min() < 2 or ends.max() > n - 3:      # keep the slit inside the image
        return 1.0
    r, _, _ = per_za_r(p, theta)
    return -np.mean(np.arctanh(np.clip(r, -0.999, 0.999)))          # minimise -mean Fisher z


#%% profile over theta
rng = np.random.default_rng(seed)
starts = [(64, 64, 1.0), (64, 64, 2.0), (50, 50, 1.5), (78, 78, 1.5), (50, 78, 1.5), (78, 50, 1.5)]
prof = []
for th in thetas:
    best = None
    for p0 in starts:
        res = minimize(score, p0, args=(th,), method='Nelder-Mead',
                       options=dict(xatol=0.05, fatol=1e-5, maxiter=600))
        if best is None or res.fun < best.fun:
            best = res
    r, x, y = per_za_r(best.x, th)
    prof.append((th, *best.x, np.tanh(-best.fun), r.min()))
    print(f'theta {th:5.0f}  x0 {best.x[0]:6.1f}  y0 {best.x[1]:6.1f}  s {best.x[2]:5.2f}  '
          f'mean r {np.tanh(-best.fun):.4f}  min r {r.min():.4f}')
prof = np.array(prof)

#%% refine around the best theta
ib = int(np.argmax(prof[:, 4]))
fine = []
for th in np.arange(prof[ib, 0] - 6, prof[ib, 0] + 6.01, 0.5):
    res = minimize(score, prof[ib, 1:4], args=(th,), method='Nelder-Mead', options=dict(xatol=0.02, fatol=1e-6))
    fine.append((th, *res.x, np.tanh(-res.fun)))
fine = np.array(fine)
jb = int(np.argmax(fine[:, 4]))
th_best, x0b, y0b, sb, rb = fine[jb]
print(f'\nbest: theta = {th_best:.1f} deg, x0 = {x0b:.1f}, y0 = {y0b:.1f}, s = {sb:.2f} px/deg, mean r = {rb:.4f}')
for lab, cand in [('north-south (theta 0/180)', (0, 180)), ('east-west (theta 90/270)', (90, 270))]:
    v = max(prof[np.isin(prof[:, 0], cand), 4])
    print(f'{lab:28s} best mean r = {v:.4f}')

np.save(here / f'products/fit_slit_orientation_profile{sfx}.npy', prof)

#%% leave-one-hour-out: drop the exposures of one UT hour at a time and refit near the best theta.
# The spread of these fits is the uncertainty used in slit_on_sky.py.
A_all, Bk_all, best_all = A, Bk, (th_best, x0b, y0b, sb)
hour_of = (t_h[keep] // 3600 % 24).astype(int)


def refit(th0, p0, half=14.0, step=0.5):
    out = None
    for th in np.arange(th0 - half, th0 + half + 1e-6, step):
        res = minimize(score, p0, args=(th,), method='Nelder-Mead', options=dict(xatol=0.02, fatol=1e-6))
        if out is None or res.fun < out[-1]:
            out = (th, *res.x, res.fun)
    return out


fits_out = [(-1, th_best, x0b, y0b, sb, rb)]                 # row 0: all hours
for hr in np.unique(hour_of):
    m = hour_of != hr
    A, Bk = A_all[m], Bk_all[m]
    nt = int(m.sum())
    Bz = (Bk - Bk.mean(0)) / Bk.std(0)
    th, x0, y0, s, f = refit(best_all[0], best_all[1:])
    fits_out.append((hr, th, x0, y0, s, np.tanh(-f)))
    print(f'without {hr:02d} UT ({nt} exposures): theta {th:6.1f}  x0 {x0:5.1f}  y0 {y0:5.1f}  s {s:4.2f}  '
          f'mean r {np.tanh(-f):.4f}')
A, Bk, nt = A_all, Bk_all, len(keep)                          # restore for the figure
Bz = (Bk - Bk.mean(0)) / Bk.std(0)
fits_out = np.array(fits_out)
np.save(here / f'products/slit_footprint_fits{sfx}.npy', fits_out)  # rows: (hour dropped or -1, theta, x0, y0, s, mean r)
print(f'theta jackknife spread: {fits_out[1:, 1].min():.1f} – {fits_out[1:, 1].max():.1f} deg')

#%% plot
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.3), dpi=150, gridspec_kw=dict(width_ratios=[1.4, 1]))
a1.plot(prof[:, 0], prof[:, 4], 'o-', color='#191919', ms=3, lw=1.2, label='mean r over za bins')
a1.plot(prof[:, 0], prof[:, 5], 's--', color='#666666', ms=2.5, lw=0.9, label='worst za bin')
for c, lab in [(0, 'N–S'), (180, 'N–S'), (90, 'E–W'), (270, 'E–W')]:
    a1.axvline(c, color='#f47230' if lab == 'N–S' else '#257de0', lw=0.8, alpha=0.7)
    a1.text(c + 3, 0.02, lab, transform=a1.get_xaxis_transform(), fontsize=8,
            color='#f47230' if lab == 'N–S' else '#257de0')
a1.set_xlabel(r'slit direction in the ALIS image $\theta$ ($^\circ$, 0 = along +y)')
a1.set_ylabel('correlation with ALIS')
a1.set_xlim(0, 360)
a1.set_xticks(np.arange(0, 361, 45))
a1.grid(alpha=0.3, lw=0.5)
a1.legend(loc='lower right', frameon=False)
a1.set_title(f'Slit direction scan, {args.date}, {nt} exposures' if sfx else f'Slit direction scan, {nt} exposures 15–21 UTC')

img = cube.mean(0)
a2.imshow(img, origin='lower', cmap='gray', vmin=np.percentile(img, 0.5), vmax=np.percentile(img, 99.5))
for th, col, ls in [(th_best, '#f47230', '-'), ((th_best + 90) % 360, '#257de0', '--')]:
    row = prof[np.argmin(np.abs((prof[:, 0] - th + 180) % 360 - 180))]
    p = (x0b, y0b, sb) if th == th_best else row[1:4]
    _, x, y = per_za_r(p, th)
    a2.plot(x, y, ls, color=col, lw=1.6, label=f'θ = {th:.0f}°' + (' (best)' if th == th_best else ' (best at 90° off)'))
    a2.plot(x[0], y[0], 'o', color=col, ms=4)
a2.set_title('Best slit (dot: za = −14.5°) on the ALIS mean image')
a2.set_xlabel('ALIS x pixel')
a2.set_ylabel('ALIS y pixel')
a2.legend(loc='lower right', fontsize=8)
fig.tight_layout()
out = here / f'plots/fit_slit_orientation_{args.date}.png'
fig.savefig(out, dpi=200)
print(out)

# %%
