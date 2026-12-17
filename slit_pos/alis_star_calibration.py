#%%
"""Star calibration of ALIS_4D mima9 (Optiklab, Kiruna): pixel <-> sky (azimuth, zenith angle).

Uses full-resolution 1024 x 1024 mima9 frames taken through the broad 800 nm filter (100 nm wide), where many stars
are visible, and the Yale Bright Star Catalogue (bsc5.dat.gz, J2000; precession/aberration handled by astropy).

Camera model (pixels of the full 1024 image, x = column, y = row as stored in the FITS file):
    du = x - cx, dv = mirror * (y - cy), r = |(du, dv)|
    off-axis angle rho = scale * r * (1 + k2 * r^2)       (equidistant lens + radial distortion)
    position angle psi = atan2(du, dv) + rot
    then rotate from the camera axis to the sky: axis at (az0, ze0).
Fitted: az0, ze0, rot, scale, k2, cx, cy (mirror chosen by the fit). The 128 x 128 hourly cubes are exact 8 x 8
block means of the full frames: x_full = 8 * x_cube + 3.5.

Steps: detect stars (background-subtracted, both frames; pixels that are bright in both frames at the same place are
hot pixels and dropped), coarse search over rotation / mirror / scale around the header pointing, then iterative
matching to catalogue stars and least squares on the matched pairs.
"""
import gzip
import warnings
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz
import astropy.units as u
from scipy.ndimage import median_filter, maximum_filter, center_of_mass, label
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

warnings.filterwarnings('ignore', module='astropy')
mpl.rcParams.update({'mathtext.fontset': 'cm'})
mpl.rc('font', **{'family': 'serif', 'serif': ['Times New Roman']})
plt.rcParams.update({'font.size': 10, 'axes.titlesize': 11, 'axes.labelsize': 10, 'legend.fontsize': 9})

here = Path(__file__).resolve().parent
data = here.parent / 'visualize/alis4d'       # ALIS star frames / KRN / star catalogue
frame_files = [data / '2025-11-16T19.00.30O.fits', data / '2025-11-16T20.30.30O.fits']
bsc_file = data / 'bsc5.dat.gz'
vmax = 5.0                         # catalogue limit
det_sigma = 6.0                    # detection threshold (robust sigma)
N = 1024

#%% stars detected in each frame
frames = []
for fn in frame_files:
    with fits.open(fn) as h:
        hdr = h[0].header
        img = h[0].data.astype(float).mean(0)
    t = Time(hdr['DATE-OBS'], scale='utc') + 0.5 * hdr['CCDNKIN'] * hdr['CCDTKIN'] * u.s   # mid of the 8 x 1 s
    res = img - median_filter(img, size=21)
    sig = 1.4826 * np.median(np.abs(res - np.median(res)))
    pk = (res == maximum_filter(res, 9)) & (res > det_sigma * sig)
    lab, nl = label(res > 3 * sig)
    ys, xs = np.nonzero(pk)
    cents = []
    for y, x in zip(ys, xs):
        if 6 < x < N - 7 and 6 < y < N - 7:
            sub = res[y - 3:y + 4, x - 3:x + 4].clip(0)
            cy_, cx_ = center_of_mass(sub)
            cents.append((x - 3 + cx_, y - 3 + cy_, res[y, x] / sig))
    frames.append(dict(t=t, img=img, res=res, det=np.array(cents), hdr=hdr))
    print(f'{fn.name}: {len(cents)} detections above {det_sigma} sigma')

# hot pixels: detections at the same position (< 1.5 px) in both frames (stars move ~20 deg in 1.5 h)
d0, d1 = frames[0]['det'], frames[1]['det']
tr = cKDTree(d1[:, :2])
same = tr.query(d0[:, :2], distance_upper_bound=1.5)[0] < 1.5
hot = d0[same, :2]
for f in frames:
    if len(hot):
        dd = cKDTree(hot).query(f['det'][:, :2], distance_upper_bound=1.5)[0]
        f['det'] = f['det'][~(dd < 1.5)]
    print(f'  after removing {len(hot)} hot pixels: {len(f["det"])} detections')

#%% catalogue (Yale BSC5, fixed-width format)
ra, dec, vm, names = [], [], [], []
with gzip.open(bsc_file, 'rt', encoding='latin-1') as fh:
    for line in fh:
        try:
            v = float(line[102:107])
            rah, ram, ras = int(line[75:77]), int(line[77:79]), float(line[79:83])
            sgn = -1 if line[83] == '-' else 1
            dd, dm, ds = int(line[84:86]), int(line[86:88]), int(line[88:90])
        except ValueError:
            continue
        if v <= vmax:
            ra.append(15 * (rah + ram / 60 + ras / 3600))
            dec.append(sgn * (dd + dm / 60 + ds / 3600))
            vm.append(v)
            names.append(line[4:14].strip())
cat = SkyCoord(ra=np.array(ra) * u.deg, dec=np.array(dec) * u.deg, frame='fk5', equinox='J2000')
vm = np.array(vm)
loc = EarthLocation(lat=frames[0]['hdr']['LATITUDE'] * u.deg, lon=frames[0]['hdr']['LONGITUD'] * u.deg,
                    height=frames[0]['hdr']['ALTITUDE'] * u.m)
for f in frames:
    aa = cat.transform_to(AltAz(obstime=f['t'], location=loc))      # no refraction (pressure 0)
    f['cat_az'], f['cat_ze'] = aa.az.deg, 90 - aa.alt.deg
print(f'catalogue stars V <= {vmax}: {len(vm)}')


#%% camera model
def sky_vec(az, ze):
    a, z = np.deg2rad(az), np.deg2rad(ze)
    return np.array([np.sin(z) * np.sin(a), np.sin(z) * np.cos(a), np.cos(z)])


def rot_matrix(az0, ze0):
    a, z = np.deg2rad(az0), np.deg2rad(ze0)
    Rx = np.array([[1, 0, 0], [0, np.cos(z), np.sin(z)], [0, -np.sin(z), np.cos(z)]])
    Rz = np.array([[np.cos(a), np.sin(a), 0], [-np.sin(a), np.cos(a), 0], [0, 0, 1]])
    return Rz @ Rx                                                  # camera frame -> (E, N, Up)


def pix_to_sky(x, y, p, mirror):
    az0, ze0, rot, sc, k2, cx, cy = p
    du, dv = np.asarray(x, float) - cx, mirror * (np.asarray(y, float) - cy)
    r = np.hypot(du, dv)
    rho = np.deg2rad(sc * r * (1 + k2 * r ** 2))
    psi = np.arctan2(du, dv) + np.deg2rad(rot)
    v = np.stack([np.sin(rho) * np.sin(psi), np.sin(rho) * np.cos(psi), np.cos(rho)])
    e, nn, uu = rot_matrix(az0, ze0) @ v.reshape(3, -1)
    shp = np.shape(x)
    return (np.rad2deg(np.arctan2(e, nn)) % 360).reshape(shp), np.rad2deg(np.arccos(np.clip(uu, -1, 1))).reshape(shp)


def sky_to_pix(az, ze, p, mirror):
    az0, ze0, rot, sc, k2, cx, cy = p
    v = rot_matrix(az0, ze0).T @ sky_vec(az, ze)
    rho = np.rad2deg(np.arccos(np.clip(v[2], -1, 1)))
    psi = np.arctan2(v[0], v[1]) - np.deg2rad(rot)
    r = rho / sc
    for _ in range(3):                                              # invert r (1 + k2 r^2) = rho / sc
        r = rho / sc / (1 + k2 * r ** 2)
    du, dv = r * np.sin(psi), r * np.cos(psi)
    ok = v[2] > np.cos(np.deg2rad(70))
    return np.where(ok, cx + du, np.nan), np.where(ok, cy + mirror * dv, np.nan)


def n_matches(p, mirror, tol=8.0, vcut=4.0):
    tot = 0
    for f in frames:
        sel = vm <= vcut
        x, y = sky_to_pix(f['cat_az'][sel], f['cat_ze'][sel], p, mirror)
        ok = np.isfinite(x) & (x > 0) & (x < N) & (y > 0) & (y < N)
        if ok.sum() == 0 or len(f['det']) == 0:
            continue
        d = cKDTree(np.c_[x[ok], y[ok]]).query(f['det'][:, :2], distance_upper_bound=tol)[0]
        tot += np.sum(d < tol)
    return tot


#%% coarse search: bright catalogue stars vs bright detections, over pointing, rotation, mirror and scale
h0 = frames[0]['hdr']
n_bright_det, v_coarse, tol_coarse = 120, 3.0, 5.0
for f in frames:
    d = f['det'][np.argsort(-f['det'][:, 2])][:n_bright_det]
    f['tree_bright'] = cKDTree(d[:, :2])
    sel = vm <= v_coarse
    f['cvec'] = sky_vec(f['cat_az'][sel], f['cat_ze'][sel])         # (3, ncat)

pointings = [(h0['AZIMUTH'] + da, h0['ZENITANG'] + dz) for da in np.arange(-15, 15.1, 3) for dz in np.arange(-6, 6.1, 2)]
pointings += [(54.7 + da, 18.5 + dz) for da in np.arange(-9, 9.1, 3) for dz in np.arange(-4, 4.1, 2)]   # KRN model
scales = np.arange(0.060, 0.125, 0.002)
rots = np.deg2rad(np.arange(0, 360, 1.0))
best = (0, None, None)
for az0, ze0 in pointings:
    if ze0 < 0:
        continue
    rho_psi = []
    for f in frames:
        v = rot_matrix(az0, ze0).T @ f['cvec']
        rho_psi.append((np.rad2deg(np.arccos(np.clip(v[2], -1, 1))), np.arctan2(v[0], v[1])))
    for mirror in (1, -1):
        for sc in scales:
            cnt = np.zeros(rots.size)
            for f, (rho, psi0) in zip(frames, rho_psi):
                r = rho / sc
                inside = (rho < 60) & (r < 700)
                ps = psi0[inside][None, :] - rots[:, None]           # (nrot, nstar)
                x = 511.5 + r[inside] * np.sin(ps)
                y = 511.5 + mirror * r[inside] * np.cos(ps)
                ok = (x > 5) & (x < N - 5) & (y > 5) & (y < N - 5)
                d = f['tree_bright'].query(np.c_[x.ravel(), y.ravel()], distance_upper_bound=tol_coarse)[0]
                cnt += np.sum((d.reshape(x.shape) < tol_coarse) & ok, axis=1)
            k = int(np.argmax(cnt))
            if cnt[k] > best[0]:
                best = (int(cnt[k]), (az0, ze0, np.rad2deg(rots[k]), sc, 0.0, 511.5, 511.5), mirror)
print(f'coarse: {best[0]} bright-star matches, mirror {best[2]:+d}, '
      f'az0 {best[1][0]:.1f} ze0 {best[1][1]:.1f} rot {best[1][2]:.0f} scale {best[1][3]:.4f}')
p, mirror = np.array(best[1], float), best[2]


#%% refine: iterative matching + least squares (angular residuals on the sky)
def pairs(p, mirror, tol, vcut):
    P = []
    for fi, f in enumerate(frames):
        sel = np.nonzero(vm <= vcut)[0]
        x, y = sky_to_pix(f['cat_az'][sel], f['cat_ze'][sel], p, mirror)
        ok = np.isfinite(x)
        tree = cKDTree(np.c_[x[ok], y[ok]])
        d, j = tree.query(f['det'][:, :2], distance_upper_bound=tol)
        for k in np.nonzero(d < tol)[0]:
            ci = sel[ok][j[k]]
            P.append((fi, f['det'][k, 0], f['det'][k, 1], f['cat_az'][ci], f['cat_ze'][ci], vm[ci], ci))
    P = np.array(P)
    if len(P) == 0:
        return P
    # one detection per catalogue star per frame
    _, keep = np.unique(P[:, [0, 6]], axis=0, return_index=True)
    return P[np.sort(keep)]


def resid(q, P, mirror, fix_k2):
    pp = np.r_[q[:4], 0.0 if fix_k2 else q[4], q[-2:]]
    az, ze = pix_to_sky(P[:, 1], P[:, 2], pp, mirror)
    a = sky_vec(az, ze)
    b = sky_vec(P[:, 3], P[:, 4])
    return np.rad2deg(np.linalg.norm(a - b, axis=0))                   # chord ~ angle (deg), smooth gradient


for tol, vcut, fix_k2 in [(12, 3.5, True), (8, 4.0, True), (6, 4.5, False), (4, 5.0, False), (3, 5.0, False)]:
    P = pairs(p, mirror, tol, vcut)
    q0 = np.r_[p[:4], p[4], p[5:]] if not fix_k2 else np.r_[p[:4], p[5:]]
    if fix_k2:
        f_ = lambda q: resid(np.r_[q[:4], 0.0, q[4:]], P, mirror, True)
        r_ = least_squares(f_, np.r_[p[:4], p[5:]], loss='soft_l1', f_scale=0.1)
        p = np.r_[r_.x[:4], 0.0, r_.x[4:]]
    else:
        r_ = least_squares(lambda q: resid(q, P, mirror, False), p, loss='soft_l1', f_scale=0.1)
        p = r_.x
    res_deg = resid(p, P, mirror, False)
    print(f'tol {tol:2d} px, V<={vcut}: {len(P):3d} pairs, rms {np.sqrt(np.mean(res_deg ** 2)) * 60:.1f} arcmin, '
          f'median {np.median(res_deg) * 60:.1f} arcmin')

J = r_.jac
cov = np.linalg.pinv(J.T @ J) * np.sum(r_.fun ** 2) / max(1, len(r_.fun) - len(p))
perr = np.sqrt(np.diag(cov))
labels = ['az0', 'ze0', 'rot', 'scale', 'k2', 'cx', 'cy']
print('\nmima9 star calibration (full-res pixels):')
for l_, v_, e_ in zip(labels, p, perr):
    print(f'  {l_:5s} = {v_: .6g} ± {e_:.2g}')
print(f'  mirror = {mirror:+d};  {len(P)} star matches in {len(frames)} frames; '
      f'rms {np.sqrt(np.mean(res_deg ** 2)) * 60:.1f} arcmin')
print(f'  scale at centre = {p[3]:.4f} deg/px full res = {p[3] * 8:.3f} deg/px in the 128 cubes '
      f'({1 / (p[3] * 8):.2f} cube px/deg)')
print(f'header pointing az {h0["AZIMUTH"]:.2f} ze {h0["ZENITANG"]:.2f}')
np.save(here / 'products/mima9_star_model.npy', np.r_[p, mirror])

#%% figure
fig, ax = plt.subplots(1, 2, figsize=(12, 6), dpi=150)
for a_, f, fi in zip(ax, frames, range(2)):
    im = f['res']
    a_.imshow(im, origin='lower', cmap='gray', vmin=-2 * np.std(im), vmax=6 * np.std(im))
    sel = vm <= 5.0
    x, y = sky_to_pix(f['cat_az'][sel], f['cat_ze'][sel], p, mirror)
    a_.scatter(x, y, s=60, facecolors='none', edgecolors='#f47230', lw=0.8, label='catalogue V ≤ 5 (model)')
    Pm = P[P[:, 0] == fi]
    a_.scatter(Pm[:, 1], Pm[:, 2], s=8, color='#00b894', label='matched detections')
    yy, xx = np.mgrid[0:N:8, 0:N:8]
    azg, zeg = pix_to_sky(xx, yy, p, mirror)
    cs = a_.contour(xx, yy, zeg, levels=np.arange(0, 60, 10), colors='#257de0', linewidths=0.7)
    a_.clabel(cs, fmt='%d°', fontsize=7)
    a_.set_xlim(0, N)
    a_.set_ylim(0, N)
    a_.set_title(f'{f["t"].datetime:%H:%M:%S} UTC, 800 nm filter')
    a_.set_xlabel('x pixel (full resolution)')
ax[0].set_ylabel('y pixel (full resolution)')
ax[0].legend(loc='lower left', fontsize=8)
fig.suptitle(f'mima9 star calibration: axis az {p[0] % 360:.2f}°, ze {p[1]:.2f}°, rotation {p[2] % 360:.2f}°, '
             f'{p[3] * 60:.2f}′/px, mirror {mirror:+d}; {len(P)} stars, rms {np.sqrt(np.mean(res_deg ** 2)) * 60:.1f}′. '
             'Blue: zenith-angle contours')
fig.tight_layout()
out = here / 'plots/alis_star_calibration_20251116.png'
fig.savefig(out, dpi=200)
print(out)

# %%
