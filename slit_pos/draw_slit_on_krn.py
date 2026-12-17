#%%
"""Draw the HMSAO slit on an IRF Kiruna all-sky (KRN) image.

1. The KRN image is star-calibrated (Yale BSC5): fisheye with the zenith near the image centre,
   rho = scale * r * (1 + k2 r^2 + k4 r^4), free rotation and centre (N up / E left is checked by the fit).
2. The slit positions on the sky (azimuth, zenith angle per HMSAO za bin) come from slit_on_sky.py
   (slit footprint in the mima9 image + mima9 star calibration).
3. The slit is drawn on the full-resolution KRN image with unlabelled za tick marks every 5 deg.
Output: plots/slit_on_<datetime>KRN.png (same size as the input image).
"""
import gzip
import re
import warnings
import numpy as np
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz
import astropy.units as u
from scipy.ndimage import median_filter, maximum_filter, center_of_mass, uniform_filter
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

warnings.filterwarnings('ignore', module='astropy')
here = Path(__file__).resolve().parent
data = here.parent / 'visualize/alis4d'       # ALIS star frames / KRN / star catalogue
krn_file = data / '2025-11-16T22.58.00.000KRN (1).jpeg'
bsc_file = data / 'bsc5.dat.gz'
font_file = '/usr/share/fonts/truetype/msttcorefonts/Times_New_Roman.ttf'
site = EarthLocation(lat=67.84074 * u.deg, lon=20.41123 * u.deg, height=425 * u.m)   # Optiklab (mima9 header)
C_SLIT = (244, 114, 48)                                              # #f47230

#%% KRN image, time, stars
img = Image.open(krn_file).convert('RGB')
W, H = img.size
m = re.search(r'(\d{4}-\d{2}-\d{2})T(\d{2})\.(\d{2})\.(\d{2})', krn_file.name)
t_obs = Time(f'{m.group(1)}T{m.group(2)}:{m.group(3)}:{m.group(4)}', scale='utc')
lum = np.asarray(img, float).mean(2)
res = lum - median_filter(lum, size=15)
sig = 1.4826 * np.median(np.abs(res - np.median(res)))
pk = (res == maximum_filter(res, 11)) & (res > 7 * sig)
ys, xs = np.nonzero(pk)
det = []
for y, x in zip(ys, xs):
    if 8 < x < W - 9 and 8 < y < H - 9:
        sub = res[y - 4:y + 5, x - 4:x + 5].clip(0)
        cy_, cx_ = center_of_mass(sub)
        det.append((x - 4 + cx_, y - 4 + cy_, res[y, x]))
det = np.array(det)

# fisheye circle (start values for the centre and scale)
a = uniform_filter(lum * 3, 9)
edge = []
for ang in np.arange(0, 360, 5):
    t = np.deg2rad(ang)
    r = np.arange(int(0.3 * W), W // 2)
    x = (W / 2 + r * np.cos(t)).astype(int)
    y = (H / 2 + r * np.sin(t)).astype(int)
    ok = (x >= 0) & (x < W) & (y >= 0) & (y < H)
    dark = np.nonzero(a[y[ok], x[ok]] < 45)[0]
    if len(dark):
        edge.append((x[ok][dark[0]], y[ok][dark[0]]))
E_ = np.array(edge, float)
A_ = np.c_[2 * E_[:, 0], 2 * E_[:, 1], np.ones(len(E_))]
ccx, ccy, cc = np.linalg.lstsq(A_, E_[:, 0] ** 2 + E_[:, 1] ** 2, rcond=None)[0]
R_circ = np.sqrt(cc + ccx ** 2 + ccy ** 2)
inside = np.hypot(det[:, 0] - ccx, det[:, 1] - ccy) < 0.92 * R_circ  # drop the caption text and the horizon
det = det[inside]
det = det[np.argsort(-det[:, 2])][:400]                              # brightest only (JPEG noise is faint)
print(f'{krn_file.name}: {W}x{H}, {len(det)} star candidates, circle centre ({ccx:.0f}, {ccy:.0f}) R {R_circ:.0f}')

ra, dec, vm = [], [], []
with gzip.open(bsc_file, 'rt', encoding='latin-1') as fh:
    for line in fh:
        try:
            v = float(line[102:107])
            rah, ram, ras = int(line[75:77]), int(line[77:79]), float(line[79:83])
            sgn = -1 if line[83] == '-' else 1
            dd, dm, ds = int(line[84:86]), int(line[86:88]), int(line[88:90])
        except ValueError:
            continue
        if v <= 4.5:
            ra.append(15 * (rah + ram / 60 + ras / 3600))
            dec.append(sgn * (dd + dm / 60 + ds / 3600))
            vm.append(v)
vm = np.array(vm)
aa = SkyCoord(ra=np.array(ra) * u.deg, dec=np.array(dec) * u.deg, frame='fk5', equinox='J2000').transform_to(
    AltAz(obstime=t_obs, location=site))
cat_az, cat_ze = aa.az.deg, 90 - aa.alt.deg
up = cat_ze < 80
cat_az, cat_ze, vm = cat_az[up], cat_ze[up], vm[up]


#%% KRN camera model: zenith-centred fisheye. p = (rot, scale, k2, k4, cx, cy); mirror fixed by the search
def sky_to_pix(az, ze, p, mirror):
    """r is solved from rho = sc * r * (1 + k2 q^2 + k4 q^4), q = r / 1000 px."""
    rot, sc, k2, k4, cx, cy = p
    rho = np.asarray(ze, float)
    r = rho / sc
    for _ in range(10):
        q = r / 1000
        r = rho / sc / (1 + k2 * q ** 2 + k4 * q ** 4)
    psi = np.deg2rad(az) - np.deg2rad(rot)
    return cx + r * np.sin(psi), cy + mirror * r * np.cos(psi)


def pairs(p, mirror, tol, vcut):
    sel = vm <= vcut
    x, y = sky_to_pix(cat_az[sel], cat_ze[sel], p, mirror)
    d, j = cKDTree(det[:, :2]).query(np.c_[x, y], distance_upper_bound=tol)
    ok = d < tol
    return np.c_[det[j[ok], :2], cat_az[sel][ok], cat_ze[sel][ok]]


def resid(p, P, mirror):
    x, y = sky_to_pix(P[:, 2], P[:, 3], p, mirror)
    return np.r_[x - P[:, 0], y - P[:, 1]]


best = (0, None, None)
for mirror in (1, -1):                                               # +1 with rot ~180 is N up / E left
    for rot in np.arange(150, 210.1, 0.5):
        for sc in 90 / R_circ * np.arange(0.85, 1.16, 0.025):
            for dx in (-20, 0, 20):
                for dy in (-20, 0, 20):
                    p = (rot, sc, 0.0, 0.0, ccx + dx, ccy + dy)
                    nmat = len(pairs(p, mirror, 8, 3.0))
                    if nmat > best[0]:
                        best = (nmat, np.array(p, float), mirror)
nmat, p, mirror = best
print(f'coarse: {nmat} bright-star matches, mirror {mirror:+d}, rot {p[0]:.1f}, scale {p[1]:.5f}, '
      f'centre ({p[4]:.0f}, {p[5]:.0f})')
lo = [100, 0.03, -1, -1, 0, 0]
hi = [260, 0.10, 1, 1, W, H]
for tol, vcut, free_k in [(10, 3.0, False), (8, 3.5, False), (8, 4.0, True), (6, 4.5, True), (5, 4.5, True)]:
    P = pairs(p, mirror, tol, vcut)
    if free_k:
        p = least_squares(resid, p, args=(P, mirror), loss='soft_l1', f_scale=2.0, bounds=(lo, hi)).x
    else:
        f_ = lambda q: resid(np.r_[q[:2], p[2:4], q[2:]], P, mirror)
        q = least_squares(f_, np.r_[p[:2], p[4:]], loss='soft_l1', f_scale=2.0).x
        p = np.r_[q[:2], p[2:4], q[2:]]
    rr = resid(p, P, mirror).reshape(2, -1)
    print(f'  tol {tol:2d} px, V<={vcut}: {len(P):3d} stars, rms {np.sqrt(np.mean(np.sum(rr ** 2, 0))):.1f} px')
rms_px = np.sqrt(np.mean(np.sum(rr ** 2, 0)))
print(f'KRN model: rot {p[0]:.2f}, scale {p[1] * 60:.3f} arcmin/px at centre, k2 {p[2]:.3g}, k4 {p[3]:.3g}, '
      f'zenith at ({p[4]:.1f}, {p[5]:.1f}), mirror {mirror:+d}; {len(P)} stars, rms {rms_px:.1f} px '
      f'(~{rms_px * p[1] * 60:.0f} arcmin)')

#%% slit on the sky (from slit_on_sky.py)
src = (here / 'slit_on_sky.py').read_text().split('#%% figure')[0]
g = {'__file__': str(here / 'slit_on_sky.py')}
exec(src, g)
S, J, za = g['S'], g['J'], g['za']

#%% draw
out_img = img.copy()
dr = ImageDraw.Draw(out_img)
lw = max(2, W // 400)
fs = max(14, W // 70)
font = ImageFont.truetype(font_file, fs)
font_small = ImageFont.truetype(font_file, int(fs * 0.8))
x, y = sky_to_pix(S['az'], S['ze'], p, mirror)
dr.line(list(zip(x, y)), fill=C_SLIT, width=lw)
# za tick marks every 5 deg (perpendicular to the slit), no labels
d = np.gradient(np.c_[x, y], axis=0)
d /= np.linalg.norm(d, axis=1)[:, None]
nrm = np.c_[-d[:, 1], d[:, 0]]
for zt in range(-15, 16, 5):
    if za[0] <= zt <= za[-1]:
        zi = np.interp(zt, za, np.arange(za.size))
        xi, yi = np.interp(zi, np.arange(za.size), x), np.interp(zi, np.arange(za.size), y)
        ni = nrm[int(round(zi))]
        L = 2.5 * lw
        dr.line([(xi - L * ni[0], yi - L * ni[1]), (xi + L * ni[0], yi + L * ni[1])],
                fill=(0, 0, 0) if zt == 0 else C_SLIT, width=lw)          # za = 0 tick in black
# zenith marker (white cross, no label)
zx, zy = sky_to_pix(0.0, 0.0, p, mirror)
L = 6 * lw
dr.line([(zx - L, zy), (zx + L, zy)], fill=(255, 255, 255), width=lw)
dr.line([(zx, zy - L), (zx, zy + L)], fill=(255, 255, 255), width=lw)
# caption
cap = [f'HMSAO slit (orange), za ticks every 5° from {za[0]:+.1f}° (south end) to {za[-1]:+.1f}° (north end)',
       f'+za → az {S["bearing"]:.0f}°, za 0 at ze {S["ze0"]:.1f}° (az {S["az0"]:.0f}°), {np.median(S["step"]):.2f}° sky per za°',
       f'from HMSAO 5577 vs ALIS mima9 (2025-11-16 15–21 UTC); KRN star fit: {len(P)} stars, rms {rms_px * p[1] * 60:.0f}′']
for i, c in enumerate(cap):
    dr.text((int(0.015 * W), int(0.012 * H) + i * int(fs * 1.25)), c, font=font, fill=(255, 255, 255),
            stroke_width=max(1, lw // 2), stroke_fill=(25, 25, 25))

stamp = f'{m.group(1)}T{m.group(2)}.{m.group(3)}.{m.group(4)}'
out = here / f'plots/slit_on_{stamp}KRN.png'
out_img.save(out, optimize=True)
out_img.save(out.with_suffix('.jpeg'), quality=92)
print(out)
print(out.with_suffix('.jpeg'))

# %%
