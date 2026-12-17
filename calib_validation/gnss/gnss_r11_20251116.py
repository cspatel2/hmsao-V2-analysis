#%%
"""HMSAO 5577 / 6300 / 7774 vs GNSS TEC along the GLONASS R11 pass, 2025-11-16 19:11-20:23 UT.

The GNSS receiver is next to HMSAO, so when R11's line of sight lies in the slit (19:32-19:46 UT, within 1.5 deg,
closest 0.2 deg at za -4.5) both look through the same column at every altitude. Outside that interval the satellite
is matched to the slit za bin at the same north-south position at the emission height of each line, 110 km for 5577
and 7774, 250 km for 6300 (the arcs that night ran roughly east-west, so brightness depends mainly on latitude); this
matched track is an approximation, the true crossing is not (it is the same at every height).

GNSS: carrier-phase slant TEC at 1 s (TECU; arbitrary offset per pass, so only changes are used). The window
19:11:00-20:23:00 has no cycle slips (slips at 19:10:21, 20:23:27, 20:40:37). Two quantities per HMSAO exposure:
  dTEC  slant TEC minus its 15-min centred running mean (removes the elevation trend), averaged over the exposure
  ROTI  standard definition: TEC averaged to 30 s, rate of TEC (TECU/min) from successive 30 s values, ROTI = its
        standard deviation over 5 min centred on the exposure (so neighbouring exposures overlap)
HMSAO: L3 (photons/s.cm2.sr), exposure mid-times; brightness taken in the za bin on the satellite track.

Outputs: calib_validation/gnss/plots/gnss_r11_hmsao_20251116.png
"""
import contextlib, io, json, tarfile
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
import annoray as ar

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'xtick.labelsize': 9,
                     'ytick.labelsize': 9, 'legend.fontsize': 8.5})

here = Path(__file__).resolve().parent
repo = here.parents[1]
gnss_tar = Path('~/local_data/gnss/20251116.tar.gz').expanduser()
l3 = {f: Path(f'~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_{f}.nc').expanduser() for f in ('5577', '6300', '7774')}
SAT = 'R11'
T0, T1 = '2025-11-16T19:11:00', '2025-11-16T20:23:00'     # slip-free window
HEIGHT = {'5577': 110.0, '6300': 250.0, '7774': 110.0}    # km, emission height used for each line's matched track
RE = 6371.0
CROSS_SEP = 1.5                   # deg, "in the slit"
UNIT = r'photons s$^{-1}$ cm$^{-2}$ sr$^{-1}$'
ts = lambda s: datetime.fromisoformat(s).replace(tzinfo=timezone.utc).timestamp()
t0, t1 = ts(T0), ts(T1)

#%% slit directions (east, north, up unit vectors per za bin) from slit_pos
src = (repo / 'slit_pos/slit_on_sky.py').read_text().split('#%% figure')[0]
g = {'__file__': str(repo / 'slit_pos/slit_on_sky.py')}
with contextlib.redirect_stdout(io.StringIO()):
    exec(src, g)
S, za = g['S'], g['za']
slit_v = np.stack([S['e'], S['n'], S['u']], 1)


def unit(az, el):
    az, el = np.deg2rad(az), np.deg2rad(el)
    return np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], -1)


def north_at_h(v, h):
    """northward ground distance (km) of the point where direction v (east, north, up) reaches height h."""
    el = np.arcsin(np.clip(v[..., 2], -1, 1))
    psi = np.pi / 2 - el - np.arcsin(RE / (RE + h) * np.cos(el))        # Earth-centre angle to the pierce point
    az = np.arctan2(v[..., 0], v[..., 1])
    return RE * psi * np.cos(az)


HS = sorted(set(HEIGHT.values()))
slit_north = {h: north_at_h(slit_v, h) for h in HS}     # monotonic in za (north-south slit)

#%% GNSS
rows = []
with tarfile.open(gnss_tar) as tar:
    for h in (19, 20):
        for line in tar.extractfile(f'20251116/20251116{h:02d}0000.json'):
            rec = json.loads(line)
            t = ts(rec['timestamp'].replace('Z', ''))
            if not t0 <= t <= t1:
                continue
            for s in rec['tec']:
                if s['source'] == SAT:
                    rows.append((t, *s['pointing'], s['phase_tec'][0]))
gt, gaz, gel, tec = np.array(rows, float).T
assert np.max(np.abs(np.diff(tec))) < 1.0, 'cycle slip inside the window'
gv = unit(gaz, gel)
cos = gv @ slit_v.T
sep = np.rad2deg(np.arccos(np.clip(cos.max(1), -1, 1)))           # angle to the nearest slit bin centre
za_cross = za[np.argmax(cos, 1)]
za_track = {}
for h in HS:
    o_ = np.argsort(slit_north[h])
    za_track[h] = np.interp(north_at_h(gv, h), slit_north[h][o_], za[o_], left=np.nan, right=np.nan)
# 15-min running mean on the 1 s grid
tg = np.arange(gt[0], gt[-1] + 0.5, 1.0)
tec_g = np.interp(tg, gt, tec)
w = 15 * 60
kern = np.ones(w + 1) / (w + 1)
trend = np.convolve(np.pad(tec_g, w // 2, mode='edge'), kern, mode='valid')
dtec_g = tec_g - trend
# standard ROT / ROTI: TEC averaged to 30 s, ROT = difference / 0.5 min, ROTI = std of ROT over 5 min
n30 = tg.size // 30
t30 = tg[:n30 * 30].reshape(n30, 30).mean(1)
tec30 = tec_g[:n30 * 30].reshape(n30, 30).mean(1)
rot30 = np.diff(tec30) / 0.5                                        # TECU/min, at t30[1:]
t_rot = 0.5 * (t30[1:] + t30[:-1])

#%% HMSAO
B, Be = {}, {}
for f, fn in l3.items():
    ds = ar.open_mfdataset([fn])
    th = np.asarray(ds.tstamp.values, float)
    ex = np.asarray(ds.exposure.values, float)
    B[f], Be[f] = np.asarray(ds[f].values, float), np.asarray(ds[f'{f}_total_err'].values, float)
assert np.allclose(za, np.asarray(ds.za.values, float), atol=0.05)    # L3 centres are -14.49 ... +13.51
k = (th >= t0) & (th + ex <= t1)
th, ex = th[k], ex[k]
tm = th + ex / 2
B = {f: v[k] for f, v in B.items()}
Be = {f: v[k] for f, v in Be.items()}

# per exposure: GNSS averages and the za on the track at mid-time
n = len(th)
dtec, roti, sep_e, zcr = (np.full(n, np.nan) for _ in range(4))
ztr = {h: np.full(n, np.nan) for h in HS}
for i, (a, e) in enumerate(zip(th, ex)):
    m = (tg >= a) & (tg < a + e)
    mg = (gt >= a) & (gt < a + e)
    if m.sum() > 0.8 * e:
        dtec[i] = dtec_g[m].mean()
        mr = np.abs(t_rot - (a + e / 2)) <= 150                    # 5 min centred on the exposure
        roti[i] = np.std(rot30[mr]) if mr.sum() >= 8 else np.nan
    if mg.any():
        for h in HS:
            ztr[h][i] = np.nanmedian(za_track[h][mg])
        sep_e[i] = sep[mg].min()
        zcr[i] = za_cross[mg][np.argmin(sep[mg])]
cross = sep_e < CROSS_SEP
on, on_e = {}, {}
for f in B:
    zt = ztr[HEIGHT[f]]
    zi = np.full(n, -1)
    ok = np.isfinite(zt)
    zi[ok] = np.clip(np.round(zt[ok] - za[0]).astype(int), 0, za.size - 1)
    zi[cross] = np.round(zcr[cross] - za[0]).astype(int)            # inside the slit: direct match (any height)
    on[f] = np.where(zi >= 0, B[f][np.arange(n), np.maximum(zi, 0)], np.nan)
    on_e[f] = np.where(zi >= 0, Be[f][np.arange(n), np.maximum(zi, 0)], np.nan)
print(f'{SAT}: {gt.size} samples, el {gel.min():.0f}-{gel.max():.0f}; HMSAO exposures in window: {n}, '
      f'on the 110 / 250 km tracks: {np.isfinite(on['5577']).sum()} / {np.isfinite(on['6300']).sum()}, in the slit (< {CROSS_SEP} deg): {cross.sum()}')


def corr(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    return (np.corrcoef(x[m], y[m])[0, 1], m.sum()) if m.sum() > 3 else (np.nan, m.sum())


lags = np.arange(-5, 6)                          # in exposures (~2 min each)
lagr = {}
for f in B:
    for q, qv in (('dTEC', dtec), ('ROTI', roti)):
        r0, nn = corr(on[f], qv)
        # shifted correlation (no wrap): brightness at exposure i vs GNSS at exposure i + L
        rl = []
        for L in lags:
            x = on[f][max(0, -L):n - max(0, L)]
            y = qv[max(0, L):n + min(0, L)]
            rl.append(corr(x, y)[0])
        lagr[(f, q)] = np.array(rl)
        rc, nc = corr(on[f][cross], qv[cross])
        print(f'{f} vs {q}: r = {r0:+.3f} (n {nn}) on the matched track; r = {rc:+.3f} (n {nc}) inside the slit; '
              f'best lag {lags[np.nanargmax(rl)]:+d} exposures (r {np.nanmax(rl):+.3f})')
med_ex = np.median(ex)
print(f'median exposure {med_ex:.0f} s; ROTI median {np.nanmedian(roti):.2f}, range {np.nanmin(roti):.2f}-{np.nanmax(roti):.2f} TECU/min')

#%% figure
hr = lambda t: (np.asarray(t) % 86400) / 3600
fig = plt.figure(figsize=(11, 10), dpi=150)
gs = fig.add_gridspec(5, 2, width_ratios=[2.3, 1], height_ratios=[1.3, 1, 1, 1, 1], hspace=0.12, wspace=0.28)
COLS = {'5577': '#1a7f37', '6300': '#b3141c', '7774': '#257de0'}
CG = '#191919'
cs = [hr(tm[cross].min() - med_ex / 2), hr(tm[cross].max() + med_ex / 2)]

ax0 = fig.add_subplot(gs[0, 0])
edges_t = hr(np.r_[th, th[-1] + ex[-1]])
edges_z = np.r_[za - 0.5, za[-1] + 0.5]
im = ax0.pcolormesh(edges_t, edges_z, B['5577'].T / 1e8, cmap='viridis', shading='flat', vmin=0)
for h, ls in zip(HS, (':', '--')):
    trk = np.isfinite(za_track[h])
    ax0.plot(hr(gt[trk]), za_track[h][trk], ls, color='w', lw=1.2, label=f'R11, same north position at {h:.0f} km')
inn = sep < CROSS_SEP
ax0.plot(hr(gt[inn]), za_cross[inn], '-', color='#ff3b3b', lw=2.2, label=f'R11 in the slit (< {CROSS_SEP}°)')
ax0.set_ylabel(r'Zenith Angle ($^\circ$)')
ax0.set_title('HMSAO 5577 and GLONASS R11, 2025-11-16')
ax0.legend(loc='upper right', fontsize=7.5, framealpha=0.6)
cb = fig.colorbar(im, ax=ax0, pad=0.01, fraction=0.04)
cb.set_label(f'$10^8$ {UNIT}', fontsize=8)

axes = [ax0]
for row, f in enumerate(('5577', '6300', '7774'), start=1):
    col = COLS[f]
    a = fig.add_subplot(gs[row, 0], sharex=ax0)
    sc = 10.0 ** np.floor(np.log10(np.nanmax(on[f])))
    a.errorbar(hr(tm), on[f] / sc, yerr=on_e[f] / sc, fmt='o-', color=col, ms=2.5, lw=0.9, elinewidth=0.7, capsize=0)
    a.set_ylabel(f'{f} on track\n($10^{{{int(np.log10(sc))}}}$ {UNIT})', fontsize=8.5)
    a.text(0.99, 0.92, f'{f}, track at {HEIGHT[f]:.0f} km', transform=a.transAxes, ha='right', va='top', fontsize=8,
           color=col)
    axes.append(a)
a = fig.add_subplot(gs[4, 0], sharex=ax0)
a.plot(hr(tg), dtec_g, '-', color='#999999', lw=0.5, label='1 s')
a.plot(hr(tm), dtec, 'o-', color=CG, ms=2.5, lw=0.9, label='exposure mean')
a.set_ylabel('dTEC (TECU)')
a.legend(loc='lower right', fontsize=7.5, ncol=2, framealpha=0.85, edgecolor='none')
axes.append(a)
for a in axes[1:]:
    a.axvspan(*cs, color='#ffcf99', alpha=0.35, lw=0)
    a.grid(alpha=0.3, lw=0.5)
for a in axes[:-1]:
    a.tick_params(labelbottom=False)
axes[-1].set_xlabel('Time (UTC hours)')
axes[1].text(0.01, 0.92, 'shaded: R11 inside the slit', transform=axes[1].transAxes, fontsize=7.5, va='top')

# right column: ROTI, scatter, lag correlation
gr = gs[:, 1].subgridspec(2, 1, hspace=0.35)
ar1 = fig.add_subplot(gr[0])
ar1.plot(hr(tm), roti, 'o-', color=CG, ms=2.5, lw=0.9)
ar1.axvspan(*cs, color='#ffcf99', alpha=0.35, lw=0)
ar1.set_ylabel('ROTI, 5 min (TECU min$^{-1}$)')
ar1.set_xlabel('Time (UTC hours)')
ar1.set_title('R11 TEC fluctuation')
ar1.grid(alpha=0.3, lw=0.5)

ar2 = fig.add_subplot(gr[1])
for (f, q), rl in lagr.items():
    ar2.plot(lags * med_ex / 60, rl, 'o-' if q == 'dTEC' else 's--', ms=3, lw=1,
             color=COLS[f], label=f'{f} vs {q}')
ar2.axvline(0, color='#999999', lw=0.8)
ar2.axhline(0, color='#999999', lw=0.8)
ar2.set_xlabel('GNSS lag after HMSAO (min)')
ar2.set_ylabel('r (matched track)')
ar2.set_title('Lag correlation')
ar2.legend(fontsize=7.5, frameon=False)
ar2.grid(alpha=0.3, lw=0.5)

out = here / 'plots/gnss_r11_hmsao_20251116.png'
out.parent.mkdir(exist_ok=True)
fig.savefig(out, dpi=200, bbox_inches='tight')
print(out)

# %%
