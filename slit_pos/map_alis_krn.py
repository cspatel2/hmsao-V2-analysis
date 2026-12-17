#%%
"""Approximate pixel -> sky mapping of ALIS_4D mima9 (Optiklab, Kiruna) using the IRF Kiruna all-sky camera (KRN),
then the HMSAO slit orientation on the sky.

1. KRN all-sky JPEGs (N up, E left; checked against the town markers on the IRF page) are a fisheye centred on the
   zenith. Model: equidistant, r = R_krn * ze / 90 deg, col = cx - r sin(az), row = cy - r cos(az).
   KRN is not calibrated and not filtered: the green channel (sRGB gamma removed) is used as a 5577 proxy.
2. For a grid of mima9 pixels, the KRN pixel whose time series (15-21 UTC, one frame per minute) correlates best
   is found. Each frame of both cameras is divided by its median first, so automatic exposure changes in KRN do
   not count; only the moving spatial structure is matched.
3. A camera model for mima9 is fitted to those matches: optical axis (az0, ze0), rotation, scale (deg/px), lens
   (equidistant or gnomonic) and mirror flag. The best combination is kept.
4. The HMSAO slit found in fit_slit_orientation.py (a line in the mima9 image) is mapped to the sky: its bearing,
   where za = 0 points, and the true angle per HMSAO degree.

Limits: KRN is a JPEG fisheye with an assumed ideal projection, and auroral arcs locate positions well across them
and poorly along them. Expect a few degrees of accuracy, not a fraction of a degree.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
from astropy.io import fits
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'legend.fontsize': 9})

here = Path(__file__).resolve().parent
data = here.parent / 'visualize/alis4d'       # ALIS star frames / KRN / star catalogue
cube_dir = here.parent / 'calib_validation/data'  # ALIS 5577 hour cubes
krn_dir = data / 'krn'
alis_files = sorted(cube_dir.glob('2025-11-16T*O.5577.hour.fits'))
krn_c = np.array([243.0, 239.0])     # KRN fisheye centre (col, row) in the 482 px small JPEGs
krn_R = 234.0                         # KRN radius (px) of ze = 90 deg
krn_rmax = 0.8                        # use KRN pixels within this fraction of the radius (ze < 72 deg)
grid_step = 6                         # mima9 sample grid (px of the 128 px image)
min_peak_r = 0.6                      # keep matches whose peak correlation exceeds this
# HMSAO slit in the mima9 image (from fit_slit_orientation.py, all hours): (x, y) = (x0, y0) + s*za*(sin th, cos th)
slit = dict(x0=71.4, y0=72.7, s=1.78, theta=187.5)

#%% mima9 frames
frames, t_m = [], []
for fn in alis_files:
    with fits.open(fn) as h:
        hdr = h[0].header
        c = h[0].data.astype(float)
    frames.append(c)
    t_m += [datetime.fromisoformat(hdr[f'DATEF{i:03d}']).replace(tzinfo=timezone.utc).timestamp()
            for i in range(c.shape[0])]
M = np.concatenate(frames)
t_m = np.array(t_m)
n = M.shape[-1]

#%% KRN frames, matched to the mima9 frame nearest in time (within 45 s)
krn_files = sorted(krn_dir.glob('*KRN_small.jpeg'))
t_k = np.array([datetime.strptime(f.name[:19], '%Y-%m-%dT%H.%M.%S').replace(tzinfo=timezone.utc).timestamp()
                for f in krn_files])
pairs = []
for i, t in enumerate(t_k):
    j = int(np.argmin(np.abs(t_m - t)))
    if abs(t_m[j] - t) <= 45:
        pairs.append((i, j))
print(f'mima9 frames {M.shape[0]}, KRN frames {len(krn_files)}, matched pairs {len(pairs)}')

K = np.stack([((np.asarray(Image.open(krn_files[i]), float)[..., 1] / 255.0) ** 2.2) for i, _ in pairs])
K = gaussian_filter(K, sigma=(0, 1.0, 1.0))
Mm = gaussian_filter(M[[j for _, j in pairs]], sigma=(0, 1.0, 1.0))
T = K.shape[0]

hk, wk = K.shape[1:]
rowk, colk = np.mgrid[:hk, :wk]
rk = np.hypot(colk - krn_c[0], rowk - krn_c[1]) / krn_R
kmask = rk < krn_rmax
yy, xx = np.mgrid[:n, :n]
mmask = np.hypot(xx - (n - 1) / 2, yy - (n - 1) / 2) / (n / 2) < 0.95


def norm_frames(X, mask):
    """Divide each frame by its median inside mask, then standardise each pixel's time series."""
    X = X / np.median(X[:, mask], axis=1)[:, None, None]
    X = X - X.mean(0)
    return X / (X.std(0) + 1e-12)


Kz = norm_frames(K, kmask)[:, kmask]                               # (T, nk)
Mz = norm_frames(Mm, mmask)

#%% correlation peaks for a grid of mima9 pixels
gy, gx = np.mgrid[grid_step // 2:n:grid_step, grid_step // 2:n:grid_step]
sel = mmask[gy, gx]
gx, gy = gx[sel], gy[sel]
Mg = Mz[:, gy, gx]                                                  # (T, ng)
C = Mg.T @ Kz / T                                                   # (ng, nk) correlations
kcol, krow = colk[kmask], rowk[kmask]
matches = []
for g in range(gx.size):
    c = C[g]
    j = int(np.argmax(c))
    top = c > c[j] - 0.01                                           # centroid of the peak region
    w = c[top] - (c[j] - 0.01)
    matches.append((gx[g], gy[g], np.sum(kcol[top] * w) / w.sum(), np.sum(krow[top] * w) / w.sum(), c[j]))
matches = np.array(matches)                                         # (x_m, y_m, col_k, row_k, r)
good = matches[:, 4] > min_peak_r
print(f'grid points {gx.size}, good peaks (r > {min_peak_r}) {good.sum()}, median peak r {np.median(matches[:, 4]):.3f}')

#%% camera models
def krn_pixel(az, ze):
    r = krn_R * ze / 90.0
    return krn_c[0] - r * np.sin(np.deg2rad(az)), krn_c[1] - r * np.cos(np.deg2rad(az))


def krn_to_sky(col, row):
    dx, dy = col - krn_c[0], row - krn_c[1]
    return np.rad2deg(np.arctan2(-dx, -dy)) % 360, 90.0 * np.hypot(dx, dy) / krn_R


def mima_to_sky(x, y, p, lens, mirror):
    """mima9 pixel -> (az, ze). p = (az0, ze0, rot, scale[deg/px])."""
    az0, ze0, rot, sc = p
    du, dv = x - (n - 1) / 2, mirror * (y - (n - 1) / 2)
    rho = np.deg2rad(sc * np.hypot(du, dv))
    if lens == 'gnomonic':
        rho = np.arctan(rho)                                        # sc is then the scale at the centre
    psi = np.arctan2(du, dv) + np.deg2rad(rot)
    v = np.stack([np.sin(rho) * np.sin(psi), np.sin(rho) * np.cos(psi), np.cos(rho)])   # camera frame
    a, z = np.deg2rad(az0), np.deg2rad(ze0)
    # camera axis -> local (E, N, Up): tilt by ze0 towards azimuth az0
    Rx = np.array([[1, 0, 0], [0, np.cos(z), np.sin(z)], [0, -np.sin(z), np.cos(z)]])
    Rz = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    w = Rz @ Rx @ v.reshape(3, -1)
    e, nn, u = w
    return (np.rad2deg(np.arctan2(e, nn)) % 360).reshape(np.shape(x)), \
        np.rad2deg(np.arccos(np.clip(u, -1, 1))).reshape(np.shape(x))


def resid(p, lens, mirror, m):
    az, ze = mima_to_sky(m[:, 0], m[:, 1], p, lens, mirror)
    c, r = krn_pixel(az, ze)
    w = np.sqrt(np.clip(m[:, 4], 0, 1))
    return np.concatenate([(c - m[:, 2]) * w, (r - m[:, 3]) * w])


mg = matches[good]

# Correlation maps on the KRN image grid (one per mima9 grid point), smoothed: the model is fitted by maximising
# the mean correlation at the KRN positions it predicts. Matches elongated along arcs then constrain only the
# direction across the arcs, instead of pulling the fit with an arbitrary peak position along the arc.
Cmap = np.zeros((gx.size, hk, wk), dtype=np.float32)
Cmap[:, kmask] = C
Cmap = gaussian_filter(Cmap, sigma=(0, 1.5, 1.5))
from scipy.ndimage import map_coordinates
from scipy.optimize import minimize
gidx = np.arange(gx.size, dtype=float)


def neg_score(p, lens, mirror):
    if not (0.2 < p[3] < 1.5 and 0 <= p[1] < 60):
        return 1.0
    az, ze = mima_to_sky(gx.astype(float), gy.astype(float), p, lens, mirror)
    c, r = krn_pixel(az, ze)
    return -map_coordinates(Cmap, [gidx, r, c], order=1, mode='constant', cval=0.0).mean()


fits_ = []
for lens in ('equidistant', 'gnomonic'):
    for mirror in (1, -1):
        best = None
        for rot0 in range(0, 360, 20):
            for sc0 in (0.45, 0.6, 0.75):
                x0 = [27.0, 13.8, rot0, sc0]
                v0 = neg_score(x0, lens, mirror)
                if best is not None and v0 > best[1] + 0.25:
                    continue
                res = minimize(neg_score, x0, args=(lens, mirror), method='Nelder-Mead',
                               options=dict(xatol=0.01, fatol=1e-6, maxiter=3000))
                if best is None or res.fun < best[1]:
                    best = (res.x, res.fun)
        az, ze = mima_to_sky(mg[:, 0], mg[:, 1], best[0], lens, mirror)
        c, r = krn_pixel(az, ze)
        rms = np.sqrt(np.mean((c - mg[:, 2]) ** 2 + (r - mg[:, 3]) ** 2))
        fits_.append((lens, mirror, best[0], -best[1], rms))
        print(f'{lens:11s} mirror {mirror:+d}: az0 {best[0][0] % 360:6.1f}  ze0 {best[0][1]:5.1f}  '
              f'rot {best[0][2] % 360:6.1f}  scale {best[0][3]:.3f} deg/px  mean r at model {-best[1]:.4f}  '
              f'(peak-position rms {rms:.1f} KRN px)')
lens, mirror, p, score_best, rms = max(fits_, key=lambda f: f[3])

# uncertainty: refit on bootstrap resamples of the mima9 grid points
rng = np.random.default_rng(0)
boot = []
Cfull = Cmap
for b in range(30):
    ii = rng.integers(0, gx.size, gx.size)
    Cmap, gxb, gyb = Cfull[ii], gx[ii], gy[ii]
    gx_s, gy_s = gx, gy
    gx, gy = gxb, gyb
    res = minimize(neg_score, p, args=(lens, mirror), method='Nelder-Mead', options=dict(xatol=0.01, fatol=1e-6))
    boot.append(res.x)
    gx, gy = gx_s, gy_s
Cmap = Cfull
boot = np.array(boot)
boot[:, 2] = (boot[:, 2] - p[2] + 180) % 360 - 180 + p[2]
perr = boot.std(0)
print(f'\nbest model: {lens}, mirror {mirror:+d}; az0 = {p[0] % 360:.1f} ± {perr[0]:.1f}, ze0 = {p[1]:.1f} ± {perr[1]:.1f}, '
      f'rot = {p[2] % 360:.1f} ± {perr[2]:.1f}, scale = {p[3]:.3f} ± {perr[3]:.3f} deg/px; mean r {score_best:.4f}')
rms_deg = rms * 90 / krn_R
print(f'header pointing: az {hdr["AZIMUTH"]:.1f}, ze {hdr["ZENITANG"]:.1f}')

# where the zenith and north fall in mima9
yyg, xxg = np.mgrid[0:n:0.25, 0:n:0.25]
az_g, ze_g = mima_to_sky(xxg, yyg, p, lens, mirror)
iz = np.unravel_index(np.argmin(ze_g), ze_g.shape)
print(f'zenith in mima9 at x = {xxg[iz]:.1f}, y = {yyg[iz]:.1f} (ze there {ze_g[iz]:.2f})')

#%% HMSAO slit on the sky
za = np.arange(-14.5, 13.6, 1.0)                                    # HMSAO L3 za bin centres
th = np.deg2rad(slit['theta'])
xs = slit['x0'] + slit['s'] * za * np.sin(th)
ys = slit['y0'] + slit['s'] * za * np.cos(th)


def slit_on_sky(pp):
    a_, z_ = mima_to_sky(xs, ys, pp, lens, mirror)
    e_ = np.sin(np.deg2rad(z_)) * np.sin(np.deg2rad(a_))
    n_ = np.sin(np.deg2rad(z_)) * np.cos(np.deg2rad(a_))
    u_ = np.cos(np.deg2rad(z_))
    v_ = np.stack([e_, n_, u_], 1)
    st = np.rad2deg(np.arccos(np.clip(np.sum(v_[1:] * v_[:-1], 1), -1, 1)))
    brg = np.rad2deg(np.arctan2(np.polyfit(za, e_, 1)[0], np.polyfit(za, n_, 1)[0])) % 360
    a0, z0 = mima_to_sky(np.array(slit['x0']), np.array(slit['y0']), pp, lens, mirror)
    return a_, z_, e_, n_, st, brg, float(a0), float(z0)


az_s, ze_s, E, N, step, bearing, az0s, ze0s = slit_on_sky(p)
bs = np.array([slit_on_sky(b)[5:] for b in boot])
bs[:, 0] = (bs[:, 0] - bearing + 180) % 360 - 180 + bearing
i0 = np.argmin(np.abs(za))
print(f'\nHMSAO slit: +za points towards azimuth {bearing:.1f} ± {bs[:, 0].std():.1f} deg '
      f'(-za towards {(bearing + 180) % 360:.1f})  [± from the camera-model bootstrap only]')
print(f'HMSAO za = 0 points at az {az0s:.1f}, ze {ze0s:.1f} ± {bs[:, 2].std():.1f} deg')
print(f'true angle per HMSAO degree: {np.median(step):.3f} (range {step.min():.3f}-{step.max():.3f})')
for k in [0, i0, len(za) - 1]:
    print(f'  za {za[k]:+5.1f}: az {az_s[k]:6.1f}, ze {ze_s[k]:5.1f}')

#%% figure
fig, ax = plt.subplots(1, 3, figsize=(15, 5), dpi=150)
img_k = np.asarray(Image.open(krn_files[pairs[len(pairs) * 2 // 3][0]]))
ax[0].imshow(img_k)
ax[0].scatter(mg[:, 2], mg[:, 3], c=mg[:, 4], s=6, cmap='viridis', vmin=min_peak_r, vmax=1)
cm, rm_ = krn_pixel(*mima_to_sky(mg[:, 0], mg[:, 1], p, lens, mirror))
ax[0].plot(np.c_[mg[:, 2], cm].T, np.c_[mg[:, 3], rm_].T, '-', color='#f47230', lw=0.6)
bx, by = np.r_[0:n, [n - 1] * n, n - 1 - np.arange(n), [0] * n], np.r_[[0] * n, 0:n, [n - 1] * n, n - 1 - np.arange(n)]
ax[0].plot(*krn_pixel(*mima_to_sky(bx.astype(float), by.astype(float), p, lens, mirror)), '-', color='w', lw=1)
ax[0].plot(*krn_pixel(az_s, ze_s), '-', color='#f47230', lw=2)
ax[0].set_title('KRN: matched positions (dots), model (lines),\nmima9 field (white), HMSAO slit (orange)')
ax[0].set_xlim(0, wk)
ax[0].set_ylim(hk, 0)

img_m = M.mean(0)
ax[1].imshow(img_m, origin='lower', cmap='gray', vmin=np.percentile(img_m, 0.5), vmax=np.percentile(img_m, 99.5))
cs = ax[1].contour(xxg, yyg, ze_g, levels=np.arange(0, 60, 10), colors='#00b894', linewidths=0.8)
ax[1].clabel(cs, fmt='%d°', fontsize=7)
ca = ax[1].contour(xxg, yyg, np.where(ze_g > 2, (az_g + 180) % 360 - 180, np.nan), levels=np.arange(-180, 181, 45),
                   colors='#257de0', linewidths=0.6, linestyles='--')
ax[1].clabel(ca, fmt=lambda v: f'az {v % 360:.0f}', fontsize=7)
ax[1].plot(xs, ys, '-', color='#f47230', lw=2)
ax[1].plot(xs[0], ys[0], 'o', color='#f47230', ms=4)
ax[1].plot(xxg[iz], yyg[iz], '+', color='w', ms=10, mew=1.5)
ax[1].set_title('mima9 with fitted ze (green) and az (blue) lines;\nzenith (+), HMSAO slit (orange, dot = za −14.5)')
ax[1].set_xlabel('mima9 x pixel')
ax[1].set_ylabel('mima9 y pixel')

ax[2].plot(E, N, 'o-', color='#f47230', ms=3)
ax[2].plot(0, 0, '+', color='k', ms=10)
ax[2].annotate('za −14.5', (E[0], N[0]), fontsize=8)
ax[2].annotate('za +13.5' if za[-1] < 14 else f'za {za[-1]:+.1f}', (E[-1], N[-1]), fontsize=8)
ax[2].set_aspect('equal')
lim = 0.35
ax[2].set_xlim(lim, -lim)                                            # sky view: east to the left
ax[2].set_ylim(-lim, lim)
ax[2].set_xlabel('east  (sin ze · sin az)')
ax[2].set_ylabel('north  (sin ze · cos az)')
ax[2].grid(alpha=0.3, lw=0.5)
ax[2].set_title(f'HMSAO slit on the sky (E left, + = zenith)\n+za → az {bearing:.0f}°, za 0 at ze {ze0s:.1f}°')
fig.suptitle(f'mima9 camera model from KRN: {lens}, mirror {mirror:+d}, axis az {p[0] % 360:.1f}° ze {p[1]:.1f}°, '
             f'rotation {p[2] % 360:.1f}°, {p[3]:.3f}°/px; mean r {score_best:.3f}')
fig.tight_layout()
out = here / 'plots/map_alis_krn_20251116.png'
fig.savefig(out, dpi=200)
print(out)

# %%
