#%%
"""Relative intensity comparison of HMSAO L3 5577 or 6300 with the ALIS_4D mima9 camera (Optiklab, Kiruna, same site).

ALIS is sampled along the HMSAO slit position found in ../slit_pos (fit_slit_orientation.py, all hours): the slit is
a straight line in the 128 x 128 ALIS cube image,
    (x, y)(za) = (x0, y0) + s * za * (sin theta, cos theta)
with theta = 187.5 deg, (x0, y0) = (71.4, 72.7), s = 1.78 px per HMSAO degree (values are read from
../slit_pos/products/slit_footprint_fits.npy). Each HMSAO za bin (1 deg) is represented by the ALIS mean over
`n_sub` points spread evenly along that bin's length (bilinear interpolation, no smoothing).

Time matching: HMSAO exposures are 120 s and start at tstamp. ALIS has one ~1 s 5577 frame per minute; the ALIS frames
whose mid-time falls inside an HMSAO exposure are averaged. Only exposures with all za bins finite are used.

ALIS is not calibrated (raw DN), so this is a relative check: ALIS_DN = gain * B_HMSAO + offset is fitted, where the
offset absorbs the ALIS bias and its continuum background. HMSAO stays in photons/s.cm2.sr.

Outputs: plots/compare_alis_hmsao_<feature>_<date>.png, products/alis_hmsao_<feature>_<date>.npz (matched series + fits).
Defaults reproduce 2025-11-16 5577. Another night / feature, e.g.:
    python3 compare_alis_hmsao_5577.py --date 20251223 --feature 6300 --cubes 'data/20251223/*O.6300.hour.fits' \
        --l3 ~/local_data/hmsao-v2/l3/202512/hmsaov2_l3_2025122[34]_6300.nc \
        --slit ../slit_pos/products/slit_footprint_fits_20251223.npy
(the file name keeps _5577 for continuity; it handles both features).
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
from astropy.io import fits
from scipy.ndimage import map_coordinates
import annoray as ar
import argparse
import glob

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'xtick.labelsize': 9,
                     'ytick.labelsize': 9, 'legend.fontsize': 8.5})

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description='HMSAO vs ALIS relative intensity comparison along the slit.')
ap.add_argument('--date', default='20251116', help='night label (YYYYMMDD of the evening) used in names and titles')
ap.add_argument('--feature', default='5577', choices=['5577', '6300'], help='HMSAO L3 feature / ALIS filter')
ap.add_argument('--cubes', default=None, help="glob of ALIS hour cubes (default: data/2025-11-16T*O.<feature>.hour.fits)")
ap.add_argument('--l3', nargs='+', default=None,
                help='HMSAO L3 file(s), concatenated in time (default: the 2025-11-16 L3 file of the feature)')
ap.add_argument('--slit', default=str(here.parent / 'slit_pos/products/slit_footprint_fits.npy'),
                help='slit-line fit file from slit_pos/fit_slit_orientation.py')
ap.add_argument('--slit-row', type=int, default=0, help='row of the slit file to use (0 = all hours)')
args, _ = ap.parse_known_args()
FEAT, DATE = args.feature, args.date
cubes_glob = args.cubes or str(here / 'data' / f'2025-11-16T*O.{FEAT}.hour.fits')
alis_files = sorted(Path(p) for p in glob.glob(str(Path(cubes_glob).expanduser())))
l3_fns = [Path(p).expanduser() for p in (args.l3 or [f'~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_{FEAT}.nc'])]
slit_fit_fn = Path(args.slit).expanduser()
night = f'{DATE[:4]}-{DATE[4:6]}-{DATE[6:]}'
n_sub = 5                                  # sample points per za bin along the slit
UNIT = r'photons s$^{-1}$ cm$^{-2}$ sr$^{-1}$'

#%% ALIS cubes
cubes, times = [], []
for fn in alis_files:
    with fits.open(fn) as h:
        hdr = h[0].header
        c = h[0].data.astype(float)
    times.append([datetime.fromisoformat(hdr[f'DATEF{i:03d}']).replace(tzinfo=timezone.utc).timestamp()
                  + 0.5 * hdr['EXPTIME'] for i in range(c.shape[0])])
    cubes.append(c)
cube = np.concatenate(cubes)               # (time, y, x)
t_alis = np.concatenate(times)

#%% HMSAO L3
ds = ar.open_mfdataset(l3_fns)
t_h = np.asarray(ds.tstamp.values, float)
exp_h = np.asarray(ds.exposure.values, float)
za = np.asarray(ds.za.values, float)
B = np.asarray(ds[FEAT].values, float)                 # (tstamp, za)
Be = np.asarray(ds[f'{FEAT}_total_err'].values, float)

#%% slit line in the ALIS image
_, theta, x0, y0, s, _ = np.load(slit_fit_fn)[args.slit_row]
dza = np.median(np.diff(za))
frac = (np.arange(n_sub) + 0.5) / n_sub - 0.5          # positions inside a bin, in bin widths
zs = (za[:, None] + frac[None, :] * dza).ravel()       # (za * n_sub)
xs = x0 + s * zs * np.sin(np.deg2rad(theta))
ys = y0 + s * zs * np.cos(np.deg2rad(theta))

#%% match in time and sample
rows, keep, wins = [], [], []
for i, (t, e) in enumerate(zip(t_h, exp_h)):
    m = (t_alis >= t) & (t_alis < t + e)
    if m.any() and np.all(np.isfinite(B[i])):
        rows.append(cube[m].mean(0))
        keep.append(i)
        wins.append(np.where(m)[0])
keep = np.array(keep)
A = np.stack(rows)
nt = len(keep)
coords = np.array([np.repeat(np.arange(nt), zs.size), np.tile(ys, nt), np.tile(xs, nt)])
alis_za = map_coordinates(A, coords, order=1).reshape(nt, za.size, n_sub).mean(-1)   # (time, za) DN
alis_full = A.mean((1, 2))
hm_za, hm_za_e = B[keep], Be[keep]
t = t_h[keep] + 0.5 * exp_h[keep]                     # exposure mid-time for plotting
hm = hm_za.mean(1)                                     # slit mean
hm_e = np.sqrt(np.sum(hm_za_e ** 2, 1)) / za.size
al = alis_za.mean(1)
# ALIS uncertainty per exposure: scatter of the individual ALIS frames (slit mean) inside the HMSAO exposure,
# std / sqrt(n). ALIS has no noise model in its files (counts -> electrons not given), and with ~1 frame per minute
# this sampling scatter is the dominant term anyway. Exposures with a single ALIS frame get the median relative error.
cf = np.array([np.arange(cube.shape[0]).repeat(zs.size), np.tile(ys, cube.shape[0]), np.tile(xs, cube.shape[0])])
frame_slit = map_coordinates(cube, cf, order=1).reshape(cube.shape[0], -1).mean(1)          # every ALIS frame, DN
n_fr = np.array([len(w) for w in wins])
al_e = np.array([frame_slit[w].std(ddof=1) / np.sqrt(len(w)) if len(w) > 1 else np.nan for w in wins])
one = ~np.isfinite(al_e)
al_e[one] = np.nanmedian(al_e / al) * al[one]
print(f'ALIS frames per exposure: {np.bincount(n_fr)} (index = n); single-frame exposures use the median relative '
      f'error {np.nanmedian(al_e / al) * 100:.2f}%')
print(f'ALIS: {len(alis_files)} hour files, {cube.shape[0]} frames; matched HMSAO exposures: {nt}')
print(f'slit: theta {theta:.1f} deg, x0 {x0:.1f}, y0 {y0:.1f}, s {s:.2f} px/deg (from {slit_fit_fn.name})')


def linfit(x, y):
    """y = g x + o; returns g, o, their 1-sigma errors, r, residuals of y."""
    (g, o), cov = np.polyfit(x, y, 1, cov=True)
    res = y - (g * x + o)
    return g, o, np.sqrt(cov[0, 0]), np.sqrt(cov[1, 1]), np.corrcoef(x, y)[0, 1], res


g, o, ge, oe, r, res = linfit(hm, al)
al_cal = (al - o) / g                                  # ALIS converted to HMSAO units with this fit
rel = (al_cal - hm) / hm.mean()
print(f'\nslit mean:  ALIS_DN = ({g:.4e} ± {ge:.1e}) * B + ({o:.1f} ± {oe:.1f})')
print(f'            r = {r:.5f}, rms residual = {np.std(rel) * 100:.2f}% of the mean HMSAO brightness '
      f'({np.std(al_cal - hm):.3g} {UNIT.replace("$", "")})')
print(f'            robust residual spread (1.4826 MAD) = {1.4826 * np.median(np.abs(rel - np.median(rel))) * 100:.2f}% '
      f'of the mean; {np.mean(np.abs(rel) < 0.10) * 100:.0f}% of exposures within ±10%')
print(f'            mean HMSAO slit brightness {hm.mean():.4g} ± {np.mean(hm_e):.2g} (mean 1-sigma per exposure)')
gf, of, _, _, rf, resf = linfit(hm, alis_full)
print(f'reference, whole ALIS image mean: r = {rf:.5f}, rms residual = {np.std(resf / gf) / hm.mean() * 100:.2f}%')

# per za bin
pz = np.array([linfit(hm_za[:, k], alis_za[:, k])[:5] for k in range(za.size)])   # g, o, ge, oe, r
print(f'\nper za bin: r {pz[:, 4].min():.4f}–{pz[:, 4].max():.4f} (median {np.median(pz[:, 4]):.4f}); '
      f'gain / slit gain {np.min(pz[:, 0] / g):.3f}–{np.max(pz[:, 0] / g):.3f}')
for k in [0, za.size // 2, za.size - 1]:
    print(f'  za {za[k]:+5.1f}: r {pz[k, 4]:.4f}, gain {pz[k, 0]:.4e} ± {pz[k, 2]:.1e}, offset {pz[k, 1]:.1f}')

out_npz = here / f'products/alis_hmsao_{FEAT}_{DATE}.npz'
out_npz.parent.mkdir(exist_ok=True)
np.savez(out_npz, t=t, za=za, hmsao_za=hm_za.astype(np.float32), hmsao_za_err=hm_za_e.astype(np.float32),
         alis_za_dn=alis_za.astype(np.float32), hmsao_slit=hm.astype(np.float32), hmsao_slit_err=hm_e.astype(np.float32),
         alis_slit_dn=al.astype(np.float32), alis_slit_dn_err=al_e.astype(np.float32), alis_n_frames=n_fr, slit_fit=np.array([g, o, ge, oe, r]), za_fits=pz,
         slit_line=np.array([theta, x0, y0, s]),
         notes=np.array('hmsao in photons/s.cm2.sr; alis in raw DN; fits: alis_dn = gain*hmsao + offset, '
                        'columns gain, offset, gain_err, offset_err, r'))

#%% figure
t_mid0 = datetime.strptime(DATE, '%Y%m%d').replace(tzinfo=timezone.utc).timestamp()
hrs = (t - t_mid0) / 3600                              # hours since 00 UT of the night's date (> 24 after midnight)
P = 10.0 ** np.floor(np.log10(np.nanmax(hm)))         # display scale for HMSAO brightness
PL = f'10^{{{int(np.log10(P))}}}'
gap = np.r_[False, np.diff(hrs) > 10 / 60]             # break lines at gaps > 10 min
brk = lambda v: np.insert(np.asarray(v, float), np.where(gap)[0], np.nan)
hb = brk(hrs)
fig = plt.figure(figsize=(11, 7.2), dpi=150)
gs = fig.add_gridspec(2, 3, width_ratios=[1.7, 1, 1], height_ratios=[1, 1], hspace=0.38, wspace=0.38)
C_H, C_A = '#191919', '#f47230'

ax = fig.add_subplot(gs[0, 0])
ax.fill_between(hb, brk(hm - hm_e) / P, brk(hm + hm_e) / P, color=C_H, alpha=0.25, lw=0)
ax.plot(hb, brk(hm) / P, '-', color=C_H, lw=1.2, label='HMSAO L3 (slit mean, ±1σ)')
ax.plot(hb, brk(al_cal) / P, '-', color=C_A, lw=1.0, label='ALIS on slit, (DN − offset) / gain')
ax.set_ylabel(f'{FEAT} (${PL}$ {UNIT})')
ax.set_title(f'Slit-mean {FEAT} brightness, {night}')
ax.legend(loc='upper left', frameon=False)
ax.grid(alpha=0.3, lw=0.5)
ax.tick_params(labelbottom=False)

axr = fig.add_subplot(gs[1, 0], sharex=ax)
axr.axhline(0, color='#999999', lw=0.8)
axr.plot(hb, brk(rel) * 100, '.-', color=C_A, ms=2.5, lw=0.7)
axr.set_ylabel('(ALIS − HMSAO) / mean HMSAO (%)')
axr.set_xlabel('Time (UTC hours)')
if hrs.max() >= 24:
    axr.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f'{v % 24:g}'))
axr.set_title(f'Residual: rms {np.std(rel) * 100:.1f}%')
axr.grid(alpha=0.3, lw=0.5)

axs = fig.add_subplot(gs[0, 1])
sc = axs.scatter(hm / P, al, c=hrs, s=8, cmap='viridis', lw=0)
xx = np.array([hm.min(), hm.max()])
axs.plot(xx / P, g * xx + o, '-', color=C_A, lw=1.2)
axs.set_xlabel(f'HMSAO (${PL}$ {UNIT})')
axs.set_ylabel('ALIS (DN)')
axs.set_title(f'r = {r:.4f}')
axs.text(0.04, 0.96, f'gain {g * P:.1f} ± {ge * P:.1f} DN per ${PL}$\noffset {o:.0f} ± {oe:.0f} DN',
         transform=axs.transAxes, va='top', fontsize=8)
cb = fig.colorbar(sc, ax=axs, pad=0.02)
cb.set_label('UTC hours')
if hrs.max() >= 24:
    cb.formatter = mpl.ticker.FuncFormatter(lambda v, _: f'{v % 24:g}')
    cb.update_ticks()
axs.grid(alpha=0.3, lw=0.5)

axi = fig.add_subplot(gs[0, 2])
img = cube.mean(0)
axi.imshow(img, origin='lower', cmap='gray', vmin=np.percentile(img, 0.5), vmax=np.percentile(img, 99.5))
axi.plot(xs, ys, '-', color=C_A, lw=1.5)
axi.plot(xs[0], ys[0], 's', color=C_A, ms=3.5)
axi.annotate(f'za {za[0]:+.1f}°', (xs[0], ys[0]), xytext=(5, -2), textcoords='offset points', color='w', fontsize=7.5)
axi.annotate(f'za {za[-1]:+.1f}°', (xs[-1], ys[-1]), xytext=(5, 0), textcoords='offset points', color='w',
             fontsize=7.5)
axi.set_title('Slit on the ALIS mean image')
axi.set_xlabel('ALIS x (px)')
axi.set_ylabel('ALIS y (px)')

axz = fig.add_subplot(gs[1, 1])
axz.plot(za, pz[:, 4], 'o-', color=C_H, ms=3, lw=1)
axz.set_xlabel(r'Zenith Angle ($^\circ$)')
axz.set_ylabel('r per za bin')
axz.set_title('Correlation per za bin')
axz.grid(alpha=0.3, lw=0.5)

axg = fig.add_subplot(gs[1, 2], sharex=axz)
axg.errorbar(za, pz[:, 0] / g, yerr=pz[:, 2] / g, fmt='o-', color=C_A, ms=3, lw=1, capsize=0)
axg.axhline(1, color='#999999', lw=0.8)
axg.set_xlabel(r'Zenith Angle ($^\circ$)')
axg.set_ylabel('gain / slit-mean gain')
axg.set_title('Relative gain per za bin')
axg.grid(alpha=0.3, lw=0.5)

out = here / f'plots/compare_alis_hmsao_{FEAT}_{DATE}.png'
fig.savefig(out, dpi=200, bbox_inches='tight')
print(out)
print(out_npz)

# %%
