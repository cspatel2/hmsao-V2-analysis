#%%
"""HMSAO vs ALIS 5577 slit-mean brightness: time series with error bars, residuals, and the gain / offset fit.

Reads products/alis_hmsao_<feature>_<date>.npz written by compare_alis_hmsao_5577.py (run that first).
Defaults: 5577, 2025-11-16. Other: python3 plot_intensity_fit.py --date 20251223 --feature 6300
Left: both instruments in photons/s.cm2.sr (ALIS converted with (DN - offset) / gain), residuals below.
Right: ALIS DN vs HMSAO with the straight-line fit ALIS_DN = gain * B + offset.

Error bars, 1 sigma:
  HMSAO  quadrature mean of 5577_total_err over the 29 za bins.
  ALIS   scatter of the ALIS frames inside each HMSAO exposure (std / sqrt(n), usually n = 2; single-frame
         exposures use the median relative error). The gain / offset uncertainty is not included (0.3% in gain).
"""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
from scipy import odr
import argparse
from datetime import datetime, timezone

mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 12, 'axes.titlesize': 16, 'axes.labelsize': 14, 'xtick.labelsize': 10,
                     'ytick.labelsize': 10, 'legend.fontsize': 11, 'figure.titlesize': 18})

here = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description='HMSAO vs ALIS brightness, residuals and fit figure.')
ap.add_argument('--date', default='20251116')
ap.add_argument('--feature', default='5577', choices=['5577', '6300'])
args, _ = ap.parse_known_args()
FEAT, DATE = args.feature, args.date
night = f'{DATE[:4]}-{DATE[4:6]}-{DATE[6:]}'
d = np.load(here / f'products/alis_hmsao_{FEAT}_{DATE}.npz')
UNIT = r'photons s$^{-1}$ cm$^{-2}$ sr$^{-1}$'
C_H, C_A = '#191919', '#f47230'

t = d['t']
hrs = (t - datetime.strptime(DATE, '%Y%m%d').replace(tzinfo=timezone.utc).timestamp()) / 3600   # > 24 after midnight
hm, hm_e = d['hmsao_slit'].astype(float), d['hmsao_slit_err'].astype(float)
P = 10.0 ** np.floor(np.log10(np.nanmax(hm)))            # display scale
PL = f'10^{{{int(np.log10(P))}}}'
al, al_e = d['alis_slit_dn'].astype(float), d['alis_slit_dn_err'].astype(float)
g, o, ge, oe, r = d['slit_fit']
al_cal, al_cal_e = (al - o) / g, al_e / g
res = al_cal - hm
res_e = np.hypot(hm_e, al_cal_e)
rms_pct = np.std(res) / hm.mean() * 100
chi2r = np.sum((res / res_e) ** 2) / (res.size - 2)

# errors-in-both-variables fit, for comparison with the least-squares line used everywhere else
fo = odr.ODR(odr.RealData(hm, al, sx=hm_e, sy=al_e), odr.unilinear, beta0=[g, o]).run()
print(f'least squares : gain {g:.4e} ± {ge:.1e} DN per {UNIT.replace("$", "")}, offset {o:.1f} ± {oe:.1f} DN, r {r:.5f}')
print(f'ODR (x and y errors): gain {fo.beta[0]:.4e} ± {fo.sd_beta[0]:.1e}, offset {fo.beta[1]:.1f} ± {fo.sd_beta[1]:.1f}')
print(f'residual rms {rms_pct:.2f}% of the mean; reduced chi^2 with the plotted errors {chi2r:.1f}')

gap = np.r_[False, np.diff(hrs) > 10 / 60]                # break lines at gaps > 10 min
brk = lambda v: np.insert(np.asarray(v, float), np.where(gap)[0], np.nan)
eb = dict(ms=2.5, lw=0.9, elinewidth=0.7, capsize=0)

#%% figure
fig = plt.figure(figsize=(12, 7))
gs = fig.add_gridspec(2, 2, width_ratios=[1.6, 1], height_ratios=[2, 1], hspace=0.08, wspace=0.25)

ax = fig.add_subplot(gs[0, 0])
ax.errorbar(hrs, hm / P, yerr=hm_e / P, fmt='o', color=C_H, label='HMSAO L3', zorder=3, **eb)
ax.plot(brk(hrs), brk(hm) / P, '-', color=C_H, lw=0.8, zorder=3)
ax.errorbar(hrs, al_cal / P, yerr=al_cal_e / P, fmt='s', color=C_A, label='ALIS (DN − offset) / gain', zorder=2, **eb)
ax.plot(brk(hrs), brk(al_cal) / P, '-', color=C_A, lw=0.8, zorder=2)
ax.set_ylabel(f'{FEAT} (${PL}$ {UNIT})')
ax.set_title(f'Slit-mean {FEAT} brightness, {night}', pad=6)
ax.legend(loc='upper left', frameon=False)
ax.grid(alpha=0.3, lw=0.5)
ax.tick_params(labelbottom=False)

axr = fig.add_subplot(gs[1, 0], sharex=ax)
axr.axhline(0, color='#999999', lw=0.8)
axr.errorbar(hrs, res / P, yerr=res_e / P, fmt='o', color=C_A, **eb)
axr.set_ylabel('ALIS − HMSAO\n' + f'(${PL}$ ' + UNIT + ')', fontsize=11)
axr.set_xlabel('Time (UTC hours)')
if hrs.max() >= 24:
    axr.xaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f'{v % 24:g}'))
axr.text(0.01, 0.95, f'rms {rms_pct:.1f}% of mean', transform=axr.transAxes, va='top', fontsize=10)
axr.grid(alpha=0.3, lw=0.5)

axs = fig.add_subplot(gs[:, 1])
axs.errorbar(hm / P, al, xerr=hm_e / P, yerr=al_e, fmt='o', color=C_H, ms=2.5, elinewidth=0.6, capsize=0, alpha=0.8,
             zorder=2)
xx = np.array([0, hm.max() * 1.03])
axs.plot(xx / P, g * xx + o, '-', color=C_A, lw=1.5, zorder=3,
         label=f'gain = {g * P:.1f} ± {ge * P:.1f} DN per ${PL}$\noffset = {o:.0f} ± {oe:.0f} DN\nr = {r:.4f}')
axs.set_xlabel(f'HMSAO (${PL}$ {UNIT})')
axs.set_ylabel('ALIS (DN)')
axs.set_title('ALIS vs HMSAO', pad=6)
axs.legend(loc='upper left', frameon=False, handlelength=1.2)
axs.set_xlim(left=0)
axs.grid(alpha=0.3, lw=0.5)

out = here / f'plots/intensity_fit_alis_hmsao_{FEAT}_{DATE}.png'
fig.savefig(out, dpi=200, bbox_inches='tight')
print(out)

# %%
