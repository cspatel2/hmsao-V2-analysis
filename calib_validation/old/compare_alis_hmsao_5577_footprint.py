#%%
"""Rough comparison of HMSAO L3 5577 brightness with the ALIS_4D mima9 camera at Optiklab, Kiruna (same site).

ALIS is not calibrated (raw counts, DN) and its pixel -> sky-direction mapping is not given in the files, so this is
a relative check only.

Matching: HMSAO frames are 120 s exposures starting at tstamp (start gave the best match of start / middle / end);
ALIS has one 1 s frame per minute, so the ALIS frames whose mid-time falls inside an HMSAO exposure are averaged.

Figure 1 (time series + scatter): HMSAO slit mean vs one ALIS region (`alis_region`):
  'full'  mean of the whole 128 x 128 image
  'disc'  mean inside a centred disc of radius `disc_r` (fraction of the half-width; drops the vignetted corners)
  'slit'  mean along the HMSAO slit footprint found in figure 2
A straight line ALIS_DN = gain * B + offset is fitted; the offset absorbs the ALIS bias and its continuum
background (3.9 nm filter). The ALIS curve in the time series is (DN - offset) / gain. Nothing is calibrated by this.

Figure 2 (slit footprint): for every HMSAO za bin, the ALIS pixel (5 x 5 smoothed) whose time series correlates
best with that bin. These positions lie on a straight line in the ALIS image, which locates the HMSAO slit there:
the position across the auroral arcs is well determined, the position along the arcs is not (arcs vary little
along their length). Per-za comparisons then use ALIS sampled on that line. The footprint is found from the same
data it is compared with, so its correlations are optimistic.
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.patheffects as pe
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import uniform_filter
import annoray as ar

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
mpl.rc('text', usetex=False)
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10,
                     'xtick.labelsize': 9, 'ytick.labelsize': 9, 'legend.fontsize': 9, 'figure.titlesize': 12})

here = Path(__file__).resolve().parent
data = here.parent / 'data'                   # ALIS 5577 hour cubes
alis_fn = data / '2025-11-16T19.00.00O.5577.hour.fits'
l3_fn = Path('~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_5577.nc').expanduser()
alis_region = 'slit'                # 'full' | 'disc' | 'slit'
disc_r = 0.7
smooth_px = 5                       # ALIS box size (pixels) for the footprint search and slit sampling
C_HMSAO, C_ALIS = '#191919', '#00b894'
REGION_LABEL = {'full': 'whole image mean', 'disc': f'disc r < {disc_r} mean', 'slit': 'mean along slit footprint'}

#%% ALIS
with fits.open(alis_fn) as h:
    hdr = h[0].header
    cube = h[0].data.astype(float)                                  # (frame, y, x) DN
t_alis = np.array([datetime.fromisoformat(hdr[f'DATEF{i:03d}']).replace(tzinfo=timezone.utc).timestamp()
                   for i in range(cube.shape[0])]) + 0.5 * hdr['EXPTIME']    # frame mid-times
n = cube.shape[-1]
yy, xx = np.mgrid[:n, :n]
rr = np.hypot(xx - (n - 1) / 2, yy - (n - 1) / 2) / (n / 2)

#%% HMSAO L3
ds = ar.open_mfdataset([l3_fn])
t_h = np.asarray(ds.tstamp.values, float)
exp_h = np.asarray(ds.exposure.values, float)
za = np.asarray(ds.za.values, float)
B = np.asarray(ds['5577'].values, float)                           # (tstamp, za)
E = np.asarray(ds['5577_total_err'].values, float)
units = ds['5577'].attrs.get('units', 'photons/s.cm2.sr')
nz = np.sum(np.isfinite(B), axis=1)
with np.errstate(invalid='ignore'):
    B_mean = np.nanmean(np.where(nz[:, None] > 0, B, 0), axis=1)
B_mean[nz == 0] = np.nan
E_mean = np.sqrt(np.nansum(E ** 2, axis=1)) / np.maximum(nz, 1)    # errors treated as independent

#%% ALIS frames averaged inside each HMSAO exposure
weights = np.zeros((t_h.size, t_alis.size))
for i, (t, e) in enumerate(zip(t_h, exp_h)):
    m = (t_alis >= t) & (t_alis < t + e)
    if m.any():
        weights[i, m] = 1 / m.sum()
has = weights.sum(1) > 0
cube_m = np.full((t_h.size, n, n), np.nan)
cube_m[has] = np.tensordot(weights[has], cube, 1)                  # (tstamp, y, x) matched ALIS frames

#%% slit footprint: best-correlated ALIS position for each za bin
ok_t = has & np.all(np.isfinite(B), axis=1)
X = uniform_filter(cube_m[ok_t], size=(1, smooth_px, smooth_px))
Xc = X - X.mean(0)
Xn = np.sqrt((Xc ** 2).sum(0))
best = []
for k in range(za.size):
    b = B[ok_t, k] - B[ok_t, k].mean()
    rmap = (Xc * b[:, None, None]).sum(0) / (Xn * np.sqrt((b ** 2).sum()))
    rmap[rr > 0.9] = np.nan
    j = np.unravel_index(np.nanargmax(rmap), rmap.shape)
    best.append((j[1], j[0], np.nanmax(rmap)))
best = np.array(best)                                               # (za, [x, y, r])
py = np.polyfit(za, best[:, 1], 1)                                  # y = py[0]*za + py[1]
x_slit = float(np.median(best[:, 0]))
y_res = best[:, 1] - np.polyval(py, za)
print(f'slit footprint: y = {py[1]:.1f} + ({py[0]:.2f}) * za [px], rms {y_res.std():.1f} px; x ~ {x_slit:.0f} px '
      f'(spread {best[:, 0].std():.1f} px); scale {abs(py[0]):.2f} px/deg along y')

Xall = uniform_filter(cube_m, size=(1, smooth_px, smooth_px))
iy = np.clip(np.round(np.polyval(py, za)).astype(int), 0, n - 1)
ix = int(round(x_slit))
alis_on_slit = Xall[:, iy, ix]                                      # (tstamp, za) ALIS DN along the footprint

#%% region series and fit
region_series = {'full': cube_m.mean((1, 2)), 'disc': cube_m[:, rr < disc_r].mean(1), 'slit': alis_on_slit.mean(1)}


def fit(h, a):
    ok = np.isfinite(h) & np.isfinite(a)
    (g, o), cov = np.polyfit(h[ok], a[ok], 1, cov=True)
    r = np.corrcoef(h[ok], a[ok])[0, 1]
    rms = np.sqrt(np.mean(((a[ok] - o) / g - h[ok]) ** 2)) / np.mean(h[ok])
    return ok, g, o, np.sqrt(np.diag(cov)), r, rms


for k_, v in region_series.items():
    _, _, _, _, r_, rms_ = fit(B_mean, v)
    print(f'{REGION_LABEL[k_]:28s} r = {r_:.4f}, rms residual = {rms_:.1%} of mean')
a = region_series[alis_region]
ok, gain, offset, (gain_err, offset_err), r, rms = fit(B_mean, a)

#%% figure 1: time series + scatter
dt = lambda x: [datetime.fromtimestamp(v, tz=timezone.utc) for v in np.atleast_1d(x)]
t_mid = t_h + 0.5 * exp_h
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=150, gridspec_kw=dict(width_ratios=[1.7, 1]))
sel = (t_h >= t_alis[0] - 600) & (t_h <= t_alis[-1] + 600)
ax1.errorbar(dt(t_mid[sel]), B_mean[sel], yerr=E_mean[sel], fmt='o', ms=3.5, color=C_HMSAO, lw=0.8, capsize=0,
             label='HMSAO L3 5577, slit mean (120 s)', zorder=3)
ax1.plot(dt(t_mid[ok]), (a[ok] - offset) / gain, '-', color=C_ALIS, lw=1.4,
         label=f'ALIS mima9, {REGION_LABEL[alis_region]}, scaled by the fit')
ax1.set_xlabel('Time (UTC), 2025-11-16')
ax1.set_ylabel(f'5577 brightness ({units})')
ax1.xaxis.set_major_formatter(mdates.DateFormatter('%H:%M'))
ax1.grid(alpha=0.3, lw=0.5)
ax1.legend(loc='upper right', frameon=False)
ax1.set_title('Time series (matched exposures)')

ax2.errorbar(B_mean[ok], a[ok], xerr=E_mean[ok], fmt='o', ms=3.5, color=C_HMSAO, lw=0.8, capsize=0, zorder=3)
xx_ = np.linspace(0, np.nanmax(B_mean[ok]) * 1.05, 50)
ax2.plot(xx_, gain * xx_ + offset, '-', color=C_ALIS, lw=1.4)
ax2.set_xlabel(f'HMSAO slit mean ({units})')
ax2.set_ylabel(f'ALIS {REGION_LABEL[alis_region]} (raw DN)')
ax2.grid(alpha=0.3, lw=0.5)
ax2.set_title('ALIS vs HMSAO')
ax2.text(0.04, 0.96, f'$r$ = {r:.4f},  n = {ok.sum()}\nrms residual = {rms:.1%} of mean\n'
         f'gain = ({gain:.2e} ± {gain_err:.1e}) DN per unit\noffset = {offset:.0f} ± {offset_err:.0f} DN',
         transform=ax2.transAxes, va='top', fontsize=9)
fig.suptitle('HMSAO vs ALIS_4D mima9 (Optiklab, Kiruna), 557.7 nm: relative comparison, ALIS not calibrated')
fig.tight_layout()
out1 = here / f'compare_alis_hmsao_5577_20251116_{alis_region}.png'
fig.savefig(out1, dpi=200)
print(out1)

#%% figure 2: slit footprint and per-za comparison
r_slit = np.array([fit(B[:, k], alis_on_slit[:, k])[4] for k in range(za.size)])
r_full = np.array([fit(B[:, k], region_series['full'])[4] for k in range(za.size)])

fig2, (bx1, bx2) = plt.subplots(1, 2, figsize=(11, 4.6), dpi=150, gridspec_kw=dict(width_ratios=[1, 1.3]))
img = cube.mean(0)
lo, hi = np.percentile(img, (0.5, 99.5))
bx1.imshow(img, origin='lower', cmap='gray', vmin=lo, vmax=hi, interpolation='nearest')
sc = bx1.scatter(best[:, 0], best[:, 1], c=za, cmap='coolwarm', s=18, edgecolor='k', lw=0.4, zorder=3)
bx1.plot(np.full(2, x_slit), np.polyval(py, za[[0, -1]]), '-', color='#f47230', lw=1.5, label='fitted footprint')
bx1.set_xlabel('ALIS x pixel')
bx1.set_ylabel('ALIS y pixel')
bx1.set_title('Best-matching ALIS position per HMSAO za bin')
cb = fig2.colorbar(sc, ax=bx1, fraction=0.046, pad=0.03)
cb.set_label(r'HMSAO zenith angle ($^\circ$)')
bx1.legend(loc='lower right', frameon=True, fontsize=8)

bx2.plot(za, r_slit, 'o-', color=C_ALIS, ms=4, lw=1.3, label='ALIS on the slit footprint')
bx2.plot(za, r_full, 's--', color=C_HMSAO, ms=3.5, lw=1.0, label='ALIS whole-image mean')
bx2.set_xlabel(r'HMSAO zenith angle ($^\circ$)')
bx2.set_ylabel('correlation $r$ with that za bin')
bx2.set_title('Per-za-bin correlation over 19:00–20:00 UTC')
bx2.grid(alpha=0.3, lw=0.5)
bx2.legend(loc='lower left', frameon=False)
bx2.text(0.98, 0.04, f'footprint: y = {py[1]:.1f} {py[0]:+.2f}·za px (rms {y_res.std():.1f} px), x ≈ {x_slit:.0f} px\n'
         'found from the same data: correlations are optimistic',
         transform=bx2.transAxes, ha='right', va='bottom', fontsize=8)
fig2.tight_layout()
out2 = here / 'compare_alis_hmsao_5577_20251116_footprint.png'
fig2.savefig(out2, dpi=200)
print(out2)

#%% figure 3: the slit footprint drawn on ALIS frames
x_sd = float(best[:, 0].std())                                      # along-arc uncertainty of the x position
y_ends = np.polyval(py, za[[0, -1]])
frame_times = [t_alis[0], t_alis[15], t_alis[33], t_alis[-1]]       # start, the 19:15 arcs, the 19:33 peak, end
fig3, cx = plt.subplots(1, len(frame_times) + 1, figsize=(15, 3.9), dpi=150)
panels = [('hour mean, 19:00–20:00 UTC', cube.mean(0))] + \
         [(f'{datetime.fromtimestamp(t - 0.5 * hdr["EXPTIME"], tz=timezone.utc):%H:%M:%S} UTC',
           cube[np.argmin(abs(t_alis - t))]) for t in frame_times]
for ax, (ttl, img) in zip(cx, panels):
    lo, hi = np.percentile(img, (0.5, 99.5))
    ax.imshow(img, origin='lower', cmap='gray', vmin=lo, vmax=hi, interpolation='nearest')
    ax.fill_betweenx(y_ends, x_slit - x_sd, x_slit + x_sd, color='#f47230', alpha=0.18, lw=0)
    ax.plot([x_slit, x_slit], y_ends, '-', color='#f47230', lw=1.6)
    for zt in (-10, -5, 0, 5, 10):                                  # za tick marks along the footprint
        yt = np.polyval(py, zt)
        ax.plot([x_slit - 3, x_slit + 3], [yt, yt], '-', color='#f47230', lw=1.2)
        ax.annotate(f'{zt:+d}°' if zt else '0°', (x_slit + 4, yt), color='white', fontsize=9, va='center',
                    path_effects=[pe.withStroke(linewidth=1.8, foreground='#191919')])
    ax.set_title(ttl)
    ax.set_xlabel('ALIS x pixel')
    ax.set_xlim(0, n - 1)
    ax.set_ylim(0, n - 1)
cx[0].set_ylabel('ALIS y pixel')
fig3.suptitle('HMSAO slit footprint on ALIS_4D mima9 (Optiklab), 557.7 nm, raw counts. Line: footprint with HMSAO '
              r'za marks; band: $\pm$1 s.d. of the x position (poorly constrained along the arcs)', fontsize=10)
fig3.tight_layout()
out3 = here / 'alis_slit_footprint_20251116.png'
fig3.savefig(out3, dpi=200)
print(out3)
plt.show()

# %%
