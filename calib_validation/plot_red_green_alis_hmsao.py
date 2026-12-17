#%%
"""HMSAO vs ALIS for the red (6300) and green (5577) lines on one figure, with the gain / offset fit of each.

Reads products/alis_hmsao_{5577,6300}_<date>.npz written by compare_alis_hmsao_5577.py (run that for both features
first). Default night 2025-12-23:  python3 plot_red_green_alis_hmsao.py [--date 20251223]

Left: slit-mean brightness against time for 5577 (green) and 6300 (red). HMSAO is the dark solid line with its 1-sigma
band, ALIS the black dots with error bars, converted to photons/s.cm2.sr with that line's fit,
(DN - offset) / gain. Bottom: residual (ALIS - HMSAO) in % of the mean HMSAO brightness of that line.
Right: ALIS DN against HMSAO with the least-squares line ALIS_DN = gain * B + offset, one panel per line.
Errors as in plot_intensity_fit.py (HMSAO 5577/6300_total_err; ALIS frame scatter inside the exposure).
"""
import argparse
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from datetime import datetime, timezone
from pathlib import Path
from matplotlib.ticker import FuncFormatter

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 12, 'axes.titlesize': 14, 'axes.labelsize': 12, 'xtick.labelsize': 10,
                     'ytick.labelsize': 10, 'legend.fontsize': 10, 'figure.titlesize': 16})

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description='Red and green HMSAO vs ALIS comparison figure.')
ap.add_argument('--date', default='20251223')
args, _ = ap.parse_known_args()
DATE = args.date
night = f'{DATE[:4]}-{DATE[4:6]}-{DATE[6:]}'
day0 = datetime.strptime(DATE, '%Y%m%d').replace(tzinfo=timezone.utc).timestamp()
UNIT = r'photons s$^{-1}$ cm$^{-2}$ sr$^{-1}$'
P = 1e8                                                   # display scale for both lines
# (HMSAO colour, ALIS colour) per line: HMSAO green / red, ALIS black
COL = {'5577': ('#1a7f37', '#191919'), '6300': ('#b3141c', '#191919')}
NAME = {'5577': 'O I 557.7 nm', '6300': 'O I 630.0 nm'}

L = {}
for f in ('5577', '6300'):
    fn = here / f'products/alis_hmsao_{f}_{DATE}.npz'
    if not fn.exists():
        raise SystemExit(f'{fn.name} missing: run compare_alis_hmsao_5577.py --date {DATE} --feature {f} first')
    d = np.load(fn)
    g, o, ge, oe, r = d['slit_fit']
    hm, hm_e = d['hmsao_slit'].astype(float), d['hmsao_slit_err'].astype(float)
    al, al_e = d['alis_slit_dn'].astype(float), d['alis_slit_dn_err'].astype(float)
    hrs = (d['t'] - day0) / 3600
    cal, cal_e = (al - o) / g, al_e / g
    res = (cal - hm) / hm.mean() * 100
    res_e = np.hypot(hm_e, cal_e) / hm.mean() * 100
    rob = 1.4826 * np.median(np.abs(res - np.median(res)))
    L[f] = dict(hrs=hrs, hm=hm, hm_e=hm_e, al=al, al_e=al_e, cal=cal, cal_e=cal_e, res=res, res_e=res_e,
                g=g, o=o, ge=ge, oe=oe, r=r, rms=np.std(res), rob=rob, n=hm.size)
    print(f'{f}: n {hm.size}, r {r:.4f}, gain {g:.4e} ± {ge:.1e} DN per {UNIT.replace("$", "")}, '
          f'offset {o:.1f} ± {oe:.1f} DN, rms residual {np.std(res):.1f}%, robust {rob:.1f}%')


def brk(h, v):
    """insert NaN at gaps > 10 min so lines are not drawn across them"""
    gap = np.where(np.diff(h) > 10 / 60)[0] + 1
    return np.insert(h, gap, np.nan), np.insert(np.asarray(v, float), gap, np.nan)


utc = FuncFormatter(lambda x, _: f'{int(round(x)) % 24:02d}')
eb = dict(fmt='o', ms=2.6, elinewidth=0.6, capsize=0, lw=0)

#%% figure
fig = plt.figure(figsize=(13, 8.6))
gs = fig.add_gridspec(3, 2, width_ratios=[1.75, 1], height_ratios=[1, 1, 0.75], hspace=0.1, wspace=0.2)
axl = [fig.add_subplot(gs[0, 0])]
axl += [fig.add_subplot(gs[i, 0], sharex=axl[0]) for i in (1, 2)]

for ax, f in zip(axl[:2], ('5577', '6300')):
    c = L[f]
    dk, lt = COL[f]
    h, y = brk(c['hrs'], c['hm'] / P)
    _, lo = brk(c['hrs'], (c['hm'] - c['hm_e']) / P)
    _, hi = brk(c['hrs'], (c['hm'] + c['hm_e']) / P)
    ax.fill_between(h, lo, hi, color=dk, alpha=0.25, lw=0)
    ax.plot(h, y, '-', color=dk, lw=1.3, label='HMSAO L3', zorder=2)
    ax.errorbar(c['hrs'], c['cal'] / P, yerr=c['cal_e'] / P, color=lt, mec=lt, label='ALIS (DN − offset) / gain',
                zorder=3, **eb)                                       # ALIS dots drawn on top of the HMSAO line
    ax.set_ylabel(f'{f} ($10^8$ {UNIT})', fontsize=10.5)
    ax.text(0.01, 0.95, f'{f}: {NAME[f]}', transform=ax.transAxes, va='top', fontsize=12, color=dk,
            fontweight='bold')
    ax.legend(loc='upper right', frameon=False)
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3, lw=0.5)
    ax.tick_params(labelbottom=False)
axl[0].set_title(f'HMSAO vs ALIS (Optiklab) slit-mean brightness, night of {night}', loc='left')

axr = axl[2]
axr.axhline(0, color='#999999', lw=0.8)
for f in ('5577', '6300'):
    c = L[f]
    dk, lt = COL[f]
    h, y = brk(c['hrs'], c['res'])
    axr.plot(h, y, '-', color=dk, lw=0.7, alpha=0.8)
    axr.plot(c['hrs'], c['res'], 'o', color=dk, ms=2.2,
             label=f'{f}: rms {c["rms"]:.0f}%, robust {c["rob"]:.0f}%')
axr.set_ylabel('ALIS − HMSAO\n(% of mean)', fontsize=10.5)
axr.set_xlabel(f'Time (UTC hours, from {night})')
axr.xaxis.set_major_formatter(utc)
axr.legend(loc='lower left', ncol=2, fontsize=9, framealpha=0.9, edgecolor='none', borderpad=0.3)
lim = np.nanpercentile(np.abs(np.r_[L['5577']['res'], L['6300']['res']]), 99.5)
axr.set_ylim(-1.1 * lim, 1.1 * lim)
axr.grid(alpha=0.3, lw=0.5)

gr = gs[:, 1].subgridspec(2, 1, hspace=0.32)
for i, f in enumerate(('5577', '6300')):
    c = L[f]
    dk, lt = COL[f]
    ax = fig.add_subplot(gr[i])
    ax.errorbar(c['hm'] / P, c['al'], xerr=c['hm_e'] / P, yerr=c['al_e'], color=lt, mec=lt, alpha=0.85, zorder=2,
                **eb)
    xx = np.array([0, np.nanmax(c['hm']) * 1.03])
    ax.plot(xx / P, c['g'] * xx + c['o'], '-', color=dk, lw=1.8, zorder=3,
            label=f'gain {c["g"] * P:.0f} ± {c["ge"] * P:.0f} DN per $10^8$\n'
                  f'offset {c["o"]:.0f} ± {c["oe"]:.0f} DN\nr = {c["r"]:.3f}, n = {c["n"]}')
    ax.set_xlim(left=0)
    ax.set_ylabel(f'ALIS {f} (DN)')
    ax.set_xlabel(f'HMSAO {f} ($10^8$ {UNIT})', fontsize=10.5)
    ax.legend(loc='upper left', frameon=False, fontsize=9.5, handlelength=1.2)
    ax.grid(alpha=0.3, lw=0.5)
    if i == 0:
        ax.set_title('Gain fit: ALIS = gain × HMSAO + offset', loc='left', fontsize=12)

out = here / f'plots/red_green_alis_hmsao_{DATE}.png'
fig.savefig(out, dpi=200, bbox_inches='tight')
print(out)

# %%
