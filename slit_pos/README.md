# Where the HMSAO slit points on the sky

This folder finds the direction of the HMSAO-V2 slit on the sky. It uses the night of 2025-11-16 and compares HMSAO's 5577 brightness with the ALIS_4D mima9 camera at Optiklab, Kiruna, which sits in the dome next to HiT&MIS. The final product is the slit drawn on an IRF Kiruna all-sky (KRN) image: `plots/slit_on_2025-11-16T22.58.00KRN.png` (and `.jpeg`).

## Result

| Quantity | Value |
|---|---|
| Slit direction | north-south. +za points to azimuth 357° ± 9° (north), −za to 177° (south) |
| Where za = 0 looks | zenith angle 12.7° ± 1.4°, towards azimuth 78° (east of the zenith) |
| Closest approach of the slit to the zenith | 12.7° ± 1.3°, on the east side |
| Sky angle per HMSAO za degree | 1.30 ± 0.03 (36.5° of sky for the 28° L3 za range) |
| Slit ends | za −14.5°: az 142°, ze 21.0°. za +13.5°: az 29°, ze 23.2° |
| North-south vs east-west | best mean correlation 0.9970 for N-S, 0.9886 for E-W |

The ± values are jackknife errors from refitting with one UT hour of data left out each time (6 hours, 15-20 UT).

Read the last three rows with care:

1. The 12.7° east offset is in the direction the method constrains least. Auroral arcs that night ran roughly east-west, and an arc looks almost the same anywhere along its length, so sliding the slit east or west changes the match only a little. The correlation still clearly prefers the offset position (mean r 0.9970 at the fitted x vs 0.9932 with the slit through the zenith), but a night with different aurora would be a better test.
2. The 1.30 scale factor says each HMSAO za degree covers about 1.3° of sky. If that is real, the za axis in L1C is compressed by about 30%. It needs checking against the designed slit length on the sky. A star-only check (using the mima9 lens scale instead of the fitted scale) gives a worse fit, so the factor comes from the data rather than the lens model.
3. On the KRN image the slit looks slightly curved, bowing away from the zenith by about 5 px over its 609 px length. This is expected. A straight slit sees a great circle on the sky, and in a zenith-centred fisheye only great circles that pass through the zenith come out straight. An exact great circle through the same end points bows 8 px. The drawn points stay within 10 arcmin (about 3 KRN px) of that great circle, which is smaller than the drawn line width and far smaller than the uncertainties above.

## Method

The idea is that HMSAO and ALIS see the same aurora from the same site, so each HMSAO za bin should brighten and fade in step with one spot in the ALIS image. Finding those spots locates the slit in the ALIS image. A star calibration of ALIS then turns ALIS pixels into azimuth and zenith angle.

### 1. First look: slit footprint by correlation search (now in `../calib_validation/old/`)

The first step was the rough brightness comparison, which used only the 19 UT hour cube. For each za bin it found the ALIS pixel (5 × 5 smoothed) whose time series correlates best with that bin. Those pixels fall on a line: y = 71.6 − 1.76·za cube pixels, x ≈ 70. That already pointed to a north-south slit, and it is what step 2 refines. The script and its plots now live in `../calib_validation/old/`. The intensity comparison itself moved to `../calib_validation/compare_alis_hmsao_5577.py`, which samples ALIS on the fitted slit from step 2.

### 2. Slit direction scan (`fit_slit_orientation.py`)

This uses all six hour cubes (15-20 UT, 152 matched HMSAO exposures). The slit is modelled as a straight line in the ALIS image:

```
(x, y)(za) = (x0, y0) + s · za · (sin θ, cos θ)
```

θ is the slit direction in the image, (x0, y0) is where za = 0 lands, and s is ALIS cube pixels per HMSAO degree. ALIS is smoothed by σ = 1 px and sampled bilinearly on the line. The score is the Fisher-z mean of the 29 per-za correlations between the HMSAO and ALIS time series, so only time variation counts and the ALIS flat field and calibration drop out.

For every θ from 0 to 355° in 5° steps, (x0, y0, s) are optimised with Nelder-Mead from six starting points. The best θ is then refined in 0.5° steps. Best fit: θ = 187.5°, x0 = 71.4, y0 = 72.7, s = 1.78, mean r = 0.9971.

The leave-one-hour-out refits (search ±14° around the best θ) give θ between 183° and 197°. They are saved to `products/slit_footprint_fits.npy` and used for the errors in step 4.

### 3. mima9 star calibration (`alis_star_calibration.py`)

The 5577 frames show few stars, so this uses two full-resolution 1024 × 1024 frames through the broad 800 nm filter (19:00:30 and 20:30:30 UT). Stars are detected above 6σ, and pixels bright at the same place in both frames are removed as hot pixels. They are matched to the Yale Bright Star Catalogue (`bsc5.dat.gz`, positions to alt/az with astropy). The 128 cubes are exact 8 × 8 block means of the full frames (x_full = 8·x_cube + 3.5; checked, r = 1.00000).

Lens model: equidistant with a radial term, `rho = scale · r · (1 + k2 r²)`, plus rotation, centre, optical-axis pointing and a mirror flag. A coarse search uses bright stars only (V ≤ 3). Least squares then runs on progressively fainter stars with tighter match radii.

| Parameter | Value |
|---|---|
| Optical axis | az 36.02°, ze 12.10° (FITS header says az 27.05°, ze 13.80°) |
| Rotation | 328.0° |
| Scale | 0.09173 °/px full res (0.734 °/px in the 128 cubes) |
| k2 | ≈ 0 (no measurable distortion) |
| Mirror | −1 |
| Fit | 213 stars, rms 10.6 arcmin |

The header pointing is off by about 9° in azimuth, so don't use it for mapping.

### 4. Slit on the sky (`slit_on_sky.py`)

This converts the step 2 line through the step 3 camera model into (azimuth, zenith angle) for each za bin centre (−14.5 … +13.5). It reports the direction, the za = 0 position, the offset from the zenith and the angular step per za degree, with jackknife errors from the leave-one-hour-out fits.

### 5. Drawing on the KRN image (`draw_slit_on_krn.py`)

`visualize/alis4d/2025-11-16T22.58.00.000KRN (1).jpeg` (2832 × 2832, RGB, no filter) is star-calibrated the same way. Only detections inside 92% of the image circle are used, so the caption text and dome edge are left out. Model: `rho = scale · r · (1 + k2 q² + k4 q⁴)` with q = r/1000, free rotation and centre. Result: 93 stars, rms 2.7 px (about 10 arcmin), rotation 170.1°, 3.600 arcmin/px at the centre, zenith at pixel (1404.0, 1377.7), north up and east left. The image was taken about two hours after the ALIS data, which doesn't matter because only the star geometry is used.

The script runs the top part of `slit_on_sky.py` to get the slit positions, then draws the slit in orange. The ticks are every 5° of za, with the za = 0 tick in black, and a white cross marks the zenith. The south end is za −14.5° and the north end is za +13.5°.

### Superseded: `map_alis_krn.py`

This was the first attempt at a mima9 mapping. It correlated mima9 pixels with KRN all-sky frames (360 JPEGs in `visualize/alis4d/krn/`) instead of using stars. It gets the pointing wrong by about 19° in azimuth (54.7° vs 36.0° from stars): the along-arc ambiguity biases it, and the KRN geometry it assumes is idealised. It is kept only for the record. Don't use its numbers.

## Running it

Run from this folder, in this order (the later scripts read the products of the earlier ones):

```
python3 alis_star_calibration.py      # -> products/mima9_star_model.npy
python3 fit_slit_orientation.py       # -> products/fit_slit_orientation_profile.npy, products/slit_footprint_fits.npy
python3 slit_on_sky.py                # needs both products
python3 draw_slit_on_krn.py           # runs slit_on_sky.py internally; writes the slit_on_...KRN image
python3 map_alis_krn.py               # superseded, independent
```

All five were last run on 2026-12-17 (after the move to `hmsao-V2/slit_pos`) and finished without errors. Runtime is a few minutes each; `fit_slit_orientation.py` is the slowest because of the jackknife.

Dependencies: numpy, scipy, matplotlib, astropy, Pillow, annoray (HMSAO L3 reading).

## Inputs

The 5577 hour cubes are in `../calib_validation/data/` (variable `cube_dir`), because the intensity comparison uses them too. Everything else (star frames, KRN images, star catalogue) is in `../visualize/alis4d/` (variable `data`).

| File | What it is | Source |
|---|---|---|
| `calib_validation/data/2025-11-16T{15..20}.00.00O.5577.hour.fits` | mima9 5577 hour cubes, 128 × 128, 1 frame/min | https://alis.irf.se/xstdnames/2025/11/16/ |
| `visualize/alis4d/2025-11-16T19.00.30O.fits`, `20.30.30O.fits` | full-res mima9 frames, 800 nm filter, for stars | same |
| `visualize/alis4d/2025-11-16T19.00.20O.fits` | full-res 5577 frame (used to check the 8 × 8 binning) | same |
| `visualize/alis4d/2025-11-16T22.58.00.000KRN (1).jpeg` | IRF Kiruna all-sky RGB image | https://www.irf.se/alis/allsky/krn/ |
| `visualize/alis4d/krn/` | 360 small KRN JPEGs, 15-21 UT (only for `map_alis_krn.py`) | same |
| `visualize/alis4d/bsc5.dat.gz` | Yale Bright Star Catalogue | http://tdc-www.harvard.edu/catalogs/bsc5.dat.gz |
| `~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_5577.nc` | HMSAO L3 5577, photons/s.cm2.sr | HMSAO pipeline |

Optiklab: 67.84074° N, 20.41123° E, 425 m. mima9's 5577 filter cycle is 5577 / 800 / 4278 / 670 nm, about 10 s per frame at full resolution.

## Outputs

`products/`
- `mima9_star_model.npy`: [az0, ze0, rot, scale, k2, cx, cy, mirror], full-res pixels
- `fit_slit_orientation_profile.npy`: rows (θ, x0, y0, s, mean r, worst-bin r) for the θ scan
- `slit_footprint_fits.npy`: rows (hour left out or −1 for all, θ, x0, y0, s, mean r)

`plots/`
- `slit_on_2025-11-16T22.58.00KRN.png` / `.jpeg`: the slit on the KRN image (full 2832 px)
- `hmsao_slit_on_sky_20251116.png`: the slit on a sky map, with the jackknife lines
- `fit_slit_orientation_20251116.png`: correlation vs slit direction, and the best line on the ALIS mean image
- `alis_star_calibration_20251116.png`: detected and catalogue stars on the 800 nm frames, residuals
- `map_alis_krn_20251116.png`: superseded mapping

## Conventions

- HMSAO za runs from −14.5° (south end of the slit) to +13.5° (north end), in 1° L3 bins.
- Azimuth is measured from north through east. "ze" is the zenith angle.
- θ in `fit_slit_orientation.py` is measured in the ALIS cube image: 0 = along +y, 90 = along +x.
- ALIS image orientation (from stars): mirror −1, rotation 328°. Don't assume N-up / E-left for mima9.

## Second night: 2025-12-23

mima9 was repointed before this night (header AZIMUTH/ZENITANG 180.00°/12.00°, moved 2025-12-23 14:24 UT; on 11-16 27.05°/13.80°), so the 11-16 line in the ALIS image does not carry over. `fit_slit_orientation.py` now takes `--date`, `--cubes` and `--l3` (several L3 files are concatenated in time); with no arguments it reproduces 11-16 exactly (checked). The 12-23 run:

```
python3 fit_slit_orientation.py --date 20251223 --cubes '../calib_validation/data/20251223/*O.5577.hour.fits' \
    --l3 ~/local_data/hmsao-v2/l3/202512/hmsaov2_l3_20251223_5577.nc ~/local_data/hmsao-v2/l3/202512/hmsaov2_l3_20251224_5577.nc
```

347 matched exposures, 15:33-04:52 UT. Best fit θ = 185.5°, za = 0 at (79.2, 40.0), s = 1.89 cube px per HMSAO degree, mean r = 0.964 (N-S 0.963 vs E-W 0.889). Leaving out one hour at a time gives θ 180-187° (dropping 18 UT, the fast substorm hour, gives θ 180°, s 1.79, r 0.987); the other hours change x0 and y0 by less than 0.6 px and s by up to 0.05. Compared with 11-16 (θ 187.5°, jackknife 183-197°, s 1.78), the direction in the image and the scale agree; the position moved, as a repointing should do. Mapping this line to the sky would need a star calibration of the 12-23 frames (not done), so the sky numbers above are from 11-16 only. Outputs: `products/slit_footprint_fits_20251223.npy`, `products/fit_slit_orientation_profile_20251223.npy`, `plots/fit_slit_orientation_20251223.png`.

## What would firm this up

- Repeat steps 2-4 on another night, preferably with aurora that isn't a set of east-west arcs (patches, or arcs at another angle). That would pin down the east-west offset.
- Check the 1.30 sky degrees per za degree against the optical design of the slit and the L1C za calibration.
- Bright stars crossing the slit in the HMSAO data would give an independent check of both the offset and the scale.
