#%%
"""HMSAO 5577 / 6300 / 7774 vs GNSS TEC for every satellite pass through the HMSAO slit on 2025-11-16.

Same method as gnss_r11_20251116.py, applied to the 9 passes that come within 1.5 deg of the slit (found by scanning
all 24 hourly GNSS files over the HMSAO coverage, 00-07 and 14-24 UT). For each pass:
  window   crossing +/- 30 min, cut to the longest stretch around the crossing with no cycle slip (|dTEC| > 1 TECU
           in 1 s) and no data gap > 10 s
  dTEC     slant phase TEC minus its 15-min centred running mean, averaged over each HMSAO exposure
  ROTI     TEC averaged to 30 s, rate of TEC (TECU/min), standard deviation over 5 min centred on the exposure
  HMSAO    L3 brightness in the za bin where the satellite is: inside the slit the direct match (same column at every
           height), elsewhere the bin at the same north-south position at 110 km (5577, 7774) / 250 km (6300),
           which relies on east-west aligned aurora.
Pooled statistics: each pass's series are standardised (zero mean, unit std within the pass) and concatenated;
lags are applied within each pass.

Outputs: plots/gnss_slit_passes_20251116.png (one column per pass), plots/gnss_slit_passes_summary_20251116.png,
products/gnss_slit_passes_20251116.npz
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
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 10.5, 'axes.labelsize': 10, 'xtick.labelsize': 8.5,
                     'ytick.labelsize': 8.5, 'legend.fontsize': 8.5})

here = Path(__file__).resolve().parent
repo = here.parents[1]
DATE = '20251116'
gnss_tar = Path(f'~/local_data/gnss/{DATE}.tar.gz').expanduser()
FEATS = ('5577', '6300', '7774')
l3 = {f: Path(f'~/local_data/hmsao-v2/l3/{DATE[:6]}/hmsaov2_l3_{DATE}_{f}.nc').expanduser() for f in FEATS}
# satellite -> crossing time (UT, closest approach) from the slit-crossing scan
PASSES = {'E0C': '00:10:32', 'R05': '03:30:09', 'G04': '05:29:58', 'E09': '05:44:25', 'R11': '19:37:12',
          'G12': '20:41:34', 'R12': '21:15:24', 'E0D': '22:31:47', 'R13': '23:00:09'}
HALF = 30 * 60                     # s, half window around the crossing
HEIGHT = {'5577': 110.0, '6300': 250.0, '7774': 110.0}
RE = 6371.0
CROSS_SEP = 1.5
COLS = {'5577': '#1a7f37', '6300': '#b3141c', '7774': '#257de0'}
UNIT = r'photons s$^{-1}$ cm$^{-2}$ sr$^{-1}$'
day0 = datetime.strptime(DATE, '%Y%m%d').replace(tzinfo=timezone.utc).timestamp()
tc = {s: day0 + sum(int(x) * m for x, m in zip(v.split(':'), (3600, 60, 1))) for s, v in PASSES.items()}

#%% slit directions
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
    el = np.arcsin(np.clip(v[..., 2], -1, 1))
    psi = np.pi / 2 - el - np.arcsin(RE / (RE + h) * np.cos(el))
    return RE * psi * np.cos(np.arctan2(v[..., 0], v[..., 1]))


HS = sorted(set(HEIGHT.values()))
slit_north = {h: north_at_h(slit_v, h) for h in HS}

#%% GNSS: read every hour that any pass window touches, once
hours = sorted({int(((t + d) % 86400) // 3600) for t in tc.values() for d in (-HALF, 0, HALF)
                if day0 <= t + d < day0 + 86400})
raw = {s: [] for s in PASSES}
with tarfile.open(gnss_tar) as tar:
    for h in hours:
        for line in tar.extractfile(f'{DATE}/{DATE}{h:02d}0000.json'):
            rec = json.loads(line)
            t = datetime.fromisoformat(rec['timestamp'].replace('Z', '+00:00')).timestamp()
            for s in rec['tec']:
                if s['source'] in raw and abs(t - tc[s['source']]) <= HALF:
                    raw[s['source']].append((t, *s['pointing'], s['phase_tec'][0]))
print(f'GNSS hours read: {hours}')

#%% HMSAO
B, Be = {}, {}
for f, fn in l3.items():
    ds = ar.open_mfdataset([fn])
    th_all = np.asarray(ds.tstamp.values, float)
    ex_all = np.asarray(ds.exposure.values, float)
    B[f], Be[f] = np.asarray(ds[f].values, float), np.asarray(ds[f'{f}_total_err'].values, float)
assert np.allclose(za, np.asarray(ds.za.values, float), atol=0.05)


def process(sat):
    a = np.array(sorted(raw[sat]), float)
    gt, gaz, gel, tec = a.T
    # longest clean stretch containing the crossing
    bad = np.where((np.abs(np.diff(tec)) > 1.0) | (np.diff(gt) > 10))[0]
    k0 = np.argmin(np.abs(gt - tc[sat]))
    lo = bad[bad < k0].max() + 1 if np.any(bad < k0) else 0
    hi = bad[bad >= k0].min() + 1 if np.any(bad >= k0) else gt.size
    gt, gaz, gel, tec = gt[lo:hi], gaz[lo:hi], gel[lo:hi], tec[lo:hi]
    gv = unit(gaz, gel)
    cos = gv @ slit_v.T
    sep = np.rad2deg(np.arccos(np.clip(cos.max(1), -1, 1)))
    za_cross = za[np.argmax(cos, 1)]
    za_trk = {}
    for h in HS:
        o_ = np.argsort(slit_north[h])
        za_trk[h] = np.interp(north_at_h(gv, h), slit_north[h][o_], za[o_], left=np.nan, right=np.nan)
    tg = np.arange(gt[0], gt[-1] + 0.5, 1.0)
    tec_g = np.interp(tg, gt, tec)
    w = 15 * 60
    trend = np.convolve(np.pad(tec_g, w // 2, mode='edge'), np.ones(w + 1) / (w + 1), mode='valid')
    dtec_g = tec_g - trend
    n30 = tg.size // 30
    t30 = tg[:n30 * 30].reshape(n30, 30).mean(1)
    rot30 = np.diff(tec_g[:n30 * 30].reshape(n30, 30).mean(1)) / 0.5
    t_rot = 0.5 * (t30[1:] + t30[:-1])
    k = (th_all >= gt[0]) & (th_all + ex_all <= gt[-1])
    th, ex = th_all[k], ex_all[k]
    n = th.size
    dtec, roti, sep_e, zcr = (np.full(n, np.nan) for _ in range(4))
    ztr = {h: np.full(n, np.nan) for h in HS}
    for i, (a0, e) in enumerate(zip(th, ex)):
        m = (tg >= a0) & (tg < a0 + e)
        mg = (gt >= a0) & (gt < a0 + e)
        if m.sum() > 0.8 * e:
            dtec[i] = dtec_g[m].mean()
            mr = np.abs(t_rot - (a0 + e / 2)) <= 150
            roti[i] = np.std(rot30[mr]) if mr.sum() >= 8 else np.nan
        if mg.any():
            for h in HS:
                ztr[h][i] = np.nanmedian(za_trk[h][mg])
            sep_e[i] = sep[mg].min()
            zcr[i] = za_cross[mg][np.argmin(sep[mg])]
    cross = sep_e < CROSS_SEP
    on, on_e = {}, {}
    for f in FEATS:
        zt = ztr[HEIGHT[f]]
        zi = np.full(n, -1)
        ok = np.isfinite(zt)
        zi[ok] = np.clip(np.round(zt[ok] - za[0]).astype(int), 0, za.size - 1)
        zi[cross] = np.round(zcr[cross] - za[0]).astype(int)
        on[f] = np.where(zi >= 0, B[f][k][np.arange(n), np.maximum(zi, 0)], np.nan)
        on_e[f] = np.where(zi >= 0, Be[f][k][np.arange(n), np.maximum(zi, 0)], np.nan)
    return dict(sat=sat, gt=gt, gel=gel, dtec_g=dtec_g, tg=tg, th=th, ex=ex, tm=th + ex / 2, dtec=dtec, roti=roti,
                cross=cross, on=on, on_e=on_e, zcr=zcr, ztr=ztr[110.0], sep=sep)


def corr(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    return (np.corrcoef(x[m], y[m])[0, 1], int(m.sum())) if m.sum() > 3 and np.std(x[m]) > 0 else (np.nan, int(m.sum()))


def shifted(x, y, L):
    n = x.size
    return x[max(0, -L):n - max(0, L)], y[max(0, L):n + min(0, L)]


def z(v):
    v = np.asarray(v, float)
    m = np.isfinite(v)
    out = np.full_like(v, np.nan)
    if m.sum() > 3 and np.nanstd(v) > 0:
        out[m] = (v[m] - v[m].mean()) / v[m].std()
    return out


P = [process(s) for s in PASSES]
lags = np.arange(-5, 6)
print(f'\n{"pass":5s} {"window (UT)":15s} {"el":7s} {"n":>3s} {"in":>3s} | r at zero lag, dTEC / ROTI: ' +
      '  '.join(f'{f:^13s}' for f in FEATS))
table = []
for p in P:
    hh = lambda t: datetime.fromtimestamp(t, timezone.utc).strftime('%H:%M')
    row = []
    for f in FEATS:
        row += [corr(p['on'][f], p['dtec'])[0], corr(p['on'][f], p['roti'])[0]]
    table.append(row)
    print(f'{p["sat"]:5s} {hh(p["gt"][0])}-{hh(p["gt"][-1])}    {p["gel"].min():2.0f}-{p["gel"].max():2.0f}  '
          f'{p["th"].size:3d} {p["cross"].sum():3d} | ' +
          '  '.join(f'{row[2 * j]:+.2f} / {row[2 * j + 1]:+.2f}' for j in range(len(FEATS))))
table = np.array(table)

# pooled lag correlation of standardised series
pooled = {}
for f in FEATS:
    for q in ('dtec', 'roti'):
        rl, nl = [], []
        for L in lags:
            xs, ys = [], []
            for p in P:
                x, y = shifted(z(p['on'][f]), z(p[q]), L)
                xs.append(x)
                ys.append(y)
            r_, n_ = corr(np.concatenate(xs), np.concatenate(ys))
            rl.append(r_)
            nl.append(n_)
        pooled[(f, q)] = (np.array(rl), np.array(nl))
        i0 = int(np.where(lags == 0)[0][0])
        # sign test over passes at zero lag
        col = table[:, 2 * FEATS.index(f) + (0 if q == 'dtec' else 1)]
        npos = int(np.sum(col > 0))
        print(f'pooled {f} vs {q:4s}: r(0) = {rl[i0]:+.3f} (n {nl[i0]}), best lag {lags[np.nanargmax(rl)] * 2:+d} min '
              f'(r {np.nanmax(rl):+.3f}); passes with r(0) > 0: {npos}/{np.isfinite(col).sum()}')

(here / 'products').mkdir(exist_ok=True)
np.savez(here / 'products/gnss_slit_passes_20251116.npz',
         sats=np.array(list(PASSES)), feats=np.array(FEATS), lags=lags, r0_table=table,
         pooled=np.array([pooled[(f, q)][0] for f in FEATS for q in ('dtec', 'roti')]),
         notes=np.array('r0_table columns: for each feature (dTEC r, ROTI r) at zero lag; pooled rows: '
                        '5577 dtec, 5577 roti, 6300 dtec, 6300 roti, 7774 dtec, 7774 roti'))

#%% figure 1: one column per pass, standardised series
fig, axs = plt.subplots(4, len(P), figsize=(2.15 * len(P), 7.2), sharey='row')
for j, p in enumerate(P):
    hrs = (p['tm'] - day0) / 3600
    for i, f in enumerate(FEATS):
        ax = axs[i, j]
        ax.plot(hrs, z(p['dtec']), '-', color='#999999', lw=0.9)
        ax.plot(hrs, z(p['on'][f]), 'o-', color=COLS[f], ms=2, lw=0.9)
        if p['cross'].any():
            ax.axvspan(hrs[p['cross']].min() - 1 / 60, hrs[p['cross']].max() + 1 / 60, color='#ffcf99', alpha=0.4,
                       lw=0)
        r0 = corr(p['on'][f], p['dtec'])[0]
        ax.text(0.03, 0.95, f'r {r0:+.2f}', transform=ax.transAxes, fontsize=7.5, va='top', color=COLS[f])
        if j == 0:
            ax.set_ylabel(f'{f} (z)\ngrey: dTEC (z)', fontsize=8.5)
    ax = axs[3, j]
    ax.plot(hrs, p['roti'], 'o-', color='#191919', ms=2, lw=0.9)
    if j == 0:
        ax.set_ylabel('ROTI\n(TECU min$^{-1}$)', fontsize=8.5)
    axs[0, j].set_title(f'{p["sat"]}  {datetime.fromtimestamp(tc[p["sat"]], timezone.utc):%H:%M}', fontsize=10)
    for ax in axs[:, j]:
        ax.grid(alpha=0.3, lw=0.4)
        ax.tick_params(labelsize=7.5)
    axs[3, j].set_xlabel('UT (h)', fontsize=8.5)
fig.suptitle('HMSAO on the satellite track vs slant TEC, every GNSS pass through the slit, 2025-11-16 '
             '(shaded: satellite inside the slit; series standardised within each pass)', fontsize=11, y=0.995)
fig.tight_layout()
out1 = here / 'plots/gnss_slit_passes_20251116.png'
fig.savefig(out1, dpi=200)
print(out1)

#%% figure 2: summary
fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4.2))
x = np.arange(len(P))
wd = 0.26
for j, f in enumerate(FEATS):
    a1.bar(x + (j - 1) * wd, table[:, 2 * j], wd, color=COLS[f], label=f)
a1.axhline(0, color='#999999', lw=0.8)
a1.set_xticks(x)
a1.set_xticklabels([f'{p["sat"]}\n{datetime.fromtimestamp(tc[p["sat"]], timezone.utc):%H:%M}' for p in P],
                   fontsize=8.5)
a1.set_ylabel('r(HMSAO on track, dTEC), zero lag')
a1.set_title('Per pass')
a1.legend(frameon=False, ncol=3)
a1.grid(alpha=0.3, lw=0.5, axis='y')
for f in FEATS:
    for q, ls in (('dtec', 'o-'), ('roti', 's--')):
        a2.plot(lags * 2, pooled[(f, q)][0], ls, color=COLS[f], ms=3.5, lw=1.1,
                label=f'{f} vs {"dTEC" if q == "dtec" else "ROTI"}')
a2.axvline(0, color='#999999', lw=0.8)
a2.axhline(0, color='#999999', lw=0.8)
a2.set_xlabel('GNSS lag after HMSAO (min)')
a2.set_ylabel('pooled r (standardised, all passes)')
a2.set_title(f'All {len(P)} passes pooled')
a2.legend(frameon=False, fontsize=8, ncol=2)
a2.grid(alpha=0.3, lw=0.5)
fig.tight_layout()
out2 = here / 'plots/gnss_slit_passes_summary_20251116.png'
fig.savefig(out2, dpi=200)
print(out2)

# %%
