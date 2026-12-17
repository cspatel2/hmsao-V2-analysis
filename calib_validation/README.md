# HMSAO vs ALIS: relative intensity check (5577 and 6300)

`compare_alis_hmsao_5577.py` compares HMSAO-V2 L3 brightness with the ALIS_4D mima9 camera at Optiklab, Kiruna. ALIS sits in the dome next to HiT&MIS and sees the same sky. ALIS data are raw counts (DN) with no absolute calibration, so this checks that HMSAO's brightness varies the way ALIS does. It does not check the absolute photon scale. Despite the file name, the script handles both 5577 and 6300 (`--feature`).

Nights done so far:

| Night | ALIS hours (UT) | Features | Slit line used |
|---|---|---|---|
| 2025-11-16 | 15:16-20:49 | 5577 (mima9 had no 6300 filter before 2025-11-26) | `../slit_pos/products/slit_footprint_fits.npy` (fitted on 11-16) |
| 2025-12-23 | 15:33 on the 23rd to 04:52 on the 24th | 5577 and 6300 | `../slit_pos/products/slit_footprint_fits_20251223.npy` (fitted on 12-23, see below) |

## Method

ALIS is sampled along the HMSAO slit position from `../slit_pos`. The slit is a straight line in the 128 × 128 ALIS image, `(x, y)(za) = (x0, y0) + s·za·(sin θ, cos θ)`, fitted by `slit_pos/fit_slit_orientation.py` from the 5577 data of the same night. Each 1° za bin is the mean of 5 bilinear samples spread along that bin's length, with no smoothing.

HMSAO exposures are 120 s and start at `tstamp`. ALIS takes one frame per minute in each filter (on 12-23, 6300 at :00 s and 5577 at :10 s). The ALIS frames whose mid-times fall inside an HMSAO exposure are averaged. Exposures with any non-finite za bin are dropped (this also drops everything below SZA 96°, where L3 is NaN by design).

The slit mean is the plain mean over the 29 za bins, for both instruments. The HMSAO error is the quadrature sum of `<feature>_total_err` divided by 29. A straight line `ALIS_DN = gain × B_HMSAO + offset` is fitted by least squares. The offset takes up the ALIS bias and the continuum background in its filter. HMSAO stays in photons/s.cm2.sr.

## Results

| | 2025-11-16, 5577 | 2025-12-23, 5577 | 2025-12-23, 6300 |
|---|---|---|---|
| Matched HMSAO exposures | 152 | 347 | 346 |
| Correlation, slit mean | r = 0.9991 | r = 0.9738 | r = 0.9756 |
| rms of (ALIS − HMSAO), % of mean HMSAO | 2.8% | 20.0% | 13.1% |
| Robust spread (1.4826 × MAD) | 1.7% | 6.1% | 7.3% |
| Exposures within ±10% | 99% | 84% | 74% |
| Gain (DN per photons/s.cm2.sr) | 7.696 ± 0.026 × 10⁻⁶ | 2.798 ± 0.035 × 10⁻⁶ | 4.829 ± 0.059 × 10⁻⁶ |
| Offset (DN) | 633 ± 4 | 645 ± 16 | 681 ± 7 |
| ODR gain / offset (errors in both) | 7.779 × 10⁻⁶ / 623 | 3.011 × 10⁻⁶ / 579 | 4.960 × 10⁻⁶ / 659 |
| Reduced χ² of residuals | 7.0 | 28.9 | 11.4 |
| Mean HMSAO slit brightness | 1.26 × 10⁸ | 3.49 × 10⁸ | 1.06 × 10⁸ |
| Per-za-bin r | 0.996-0.998 | 0.924-0.980 (median 0.965) | 0.897-0.980 (median 0.971) |
| Per-za gain / slit-mean gain | 0.83-1.10 | 1.19 (za −14.5°) to 0.77 (za +13.5°) | 1.11 to 0.72, same trend |
| Whole ALIS image instead of the slit | r = 0.940 | r = 0.879 | r = 0.850 |

### 2025-11-16

The two instruments track each other closely over a brightness range of about 20 to 1. The residuals are about 1-2% in the quiet early evening and grow to ±5-10% during the bright, fast-changing aurora between 17:30 and 19:30. That is what you'd expect from 1 s ALIS snapshots each minute against a 120 s HMSAO exposure, plus small errors in where the slit footprint lands.

### 2025-12-23

The camera was repointed between the two nights (see "Pointing check"), so the slit line was refitted on 12-23. Both 5577 and 6300 follow ALIS through the whole night, but less tightly than on 11-16. The aurora was much brighter and faster: HMSAO 5577 reaches 2.4 × 10⁹ photons/s.cm2.sr, against 3.2 × 10⁸ on 11-16.

The plain rms comes mostly from the 18-20 UT substorm, where single exposures differ by up to ±200% for 5577. Residual rms by time block, 5577 / 6300: 15-18 UT 3.9% / 5.3%; 18-20 UT 45% / 17%; 20-24 UT 8.9% / 9.1%; 00-03 UT 9.4% / 10.0%; 03-05 UT 4.7% / 17.7%. 6300 has its own problem after about 04:30 UT on the 24th: ALIS 6300 rises while HMSAO 6300 stays flat (residuals up to +65%), and 5577 does not do this. The cause is not known yet. It could be on the ALIS side (stray light or background in the 630 nm filter) or on the HMSAO side (the 6300 background fit); the L3 quality flags and the KRN images for that time would be the first things to check.

The 5577 gain is not comparable between the nights without a correction. ALIS's 5577 exposure was 0.50 s on 12-23 and 1.00 s on 11-16; the other camera settings in the header are the same (EMCCD gain 200, pre-amp gain 1, −65 °C). Per second of ALIS exposure, the gain is 5.62 × 10⁻⁶ on 12-23 and 7.71 × 10⁻⁶ on 11-16, so 12-23 is 27% lower. The slit lies in a different part of the ALIS image on 12-23 (lower, y ≈ 14-68 instead of about 47-99), closer to the vignetted bottom edge, which may account for part or all of that.

### The za profile (both nights)

The per-za gain is not flat on either night, and its shape changes with the ALIS pointing. On 11-16 it rose from 0.83 at za −14.5° to 1.10 near za +3.5°. On 12-23 it falls steadily from about 1.15 at za −14.5° to about 0.75 at za +13.5°, and 5577 and 6300 show the same trend. On 12-23 the za +13.5° end of the slit is at ALIS y ≈ 14, near the dark, vignetted bottom edge of the image. A shape that follows the ALIS image position, the same in two filters, points to ALIS vignetting (the ALIS cubes are not flat-fielded) as the main cause. It does not exclude a smaller HMSAO za flat-field error underneath. A flat-fielded ALIS product would separate the two. Until then, treat a za-dependent difference of up to about ±20% as unresolved, not as an HMSAO error.

The slit position was fitted to each night by maximising the same kind of correlation, so the per-za correlations are somewhat optimistic. The slit-mean gain and offset depend only weakly on the exact position.

## Pointing check

All 12-23 cubes have the same instrument and site as 11-16: INSTRUME mima9, SITENAME Optiklab, 67.84074 N, 20.41123 E, 425 m, 128 × 128 binned images. The camera platform was moved, though:

| Header | 2025-11-16 | 2025-12-23 |
|---|---|---|
| AZIMUTH / ZENITANG | 27.05° / 13.80° | 180.00° / 12.00° |
| CPSALFA / CPSBETA | 6.37° / −12.26° | 0.00° / 12.00° |
| DATECPS (last move) | 2025-11-16 16:29:33 | 2025-12-23 14:24:26 |
| 5577 EXPTIME | 1.00 s | 0.50 s |
| 6300 filter | not fitted | 630.0 nm, centre 631.8, FWHM 3.8 nm (Barr4695-1) |
| 5577 filter | 557.7 nm, centre 559.5, FWHM 3.9 nm (Barr5095-1) | same |

The header pointing was 9° off in azimuth on 11-16 compared with the star calibration, so only the change matters here: the 11-16 slit line does not carry over. Refitting on 12-23 (`slit_pos/fit_slit_orientation.py --date 20251223`, 347 exposures) gives θ = 185.5° (leave-one-hour-out 180-187°), za = 0 at (79.2, 40.0), s = 1.89 px per HMSAO degree, mean r 0.964. On 11-16 it was θ = 187.5° (183-197°), (71.4, 72.7), s = 1.78. The slit direction and scale agree within the spreads; only the position in the image moved, as expected from a repointing. The 12-23 fit is used for both 12-23 comparisons. A new star calibration would be needed only to put the 12-23 slit on the sky; it was not done.

## Error bars

HMSAO: the quadrature mean of `<feature>_total_err` over the 29 za bins (0.4% of the 5577 brightness, about 1.6% for 6300). ALIS has no noise model in its files (the header gives the EMCCD gain, 200, but not the counts-to-electrons conversion). Its error is therefore the scatter of the ALIS frames inside each HMSAO exposure, std/√n. Nearly every exposure contains 2 ALIS frames; the few with one frame (3 on 11-16, 2 for 5577 and 1 for 6300 on 12-23) get the median relative error. The reduced χ² values (7 to 29) show that the two instruments differ by more than these errors. The main causes are the short ALIS frames (0.5-1 s each minute) against 120 s HMSAO exposures during fast aurora, and the slit footprint position.

## Running it

```
# 2025-11-16, 5577 (the defaults)
python3 compare_alis_hmsao_5577.py
python3 plot_intensity_fit.py

# 2025-12-23, 5577 and 6300 (night spans two UT dates: give both L3 files)
L3=~/local_data/hmsao-v2/l3/202512
for F in 5577 6300; do
  python3 compare_alis_hmsao_5577.py --date 20251223 --feature $F --cubes "data/20251223/*O.$F.hour.fits" \
      --l3 $L3/hmsaov2_l3_20251223_$F.nc $L3/hmsaov2_l3_20251224_$F.nc \
      --slit ../slit_pos/products/slit_footprint_fits_20251223.npy
  python3 plot_intensity_fit.py --date 20251223 --feature $F
done
```

Arguments of `compare_alis_hmsao_5577.py`: `--date` (night label, the evening's date; used in names, titles and the time axis, which runs past 24 h after midnight and is labelled modulo 24), `--feature` (5577 or 6300), `--cubes` (glob of ALIS hour cubes), `--l3` (one or more L3 files, concatenated in time), `--slit` (slit fit file) and `--slit-row` (default 0, the all-hours fit). With no arguments the outputs are identical to before (checked byte for byte). `plot_intensity_fit.py` takes `--date` and `--feature` and reads the matching npz.

Needs numpy, scipy, matplotlib, astropy and annoray. Each run takes a few seconds to a minute.

## Files

| Path | What it is |
|---|---|
| `compare_alis_hmsao_5577.py` | the comparison (5577 or 6300) |
| `plot_intensity_fit.py` | brightness series with error bars, residuals below, ALIS vs HMSAO fit on the right; reads the npz |
| `data/2025-11-16T{15..20}.00.00O.5577.hour.fits` | ALIS mima9 5577 hour cubes for 11-16, from https://alis.irf.se/xstdnames/2025/11/16/ . `../slit_pos/fit_slit_orientation.py` and `map_alis_krn.py` read them from here too |
| `data/20251223/2025-12-2{3,4}THH.00.00O.{5577,6300}.hour.fits` | ALIS mima9 5577 and 6300 hour cubes, 15-23 UT on the 23rd and 00-04 UT on the 24th, from https://alis.irf.se/xstdnames/2025/12/ |
| `~/local_data/hmsao-v2/l3/202511/hmsaov2_l3_20251116_5577.nc` | HMSAO L3 5577 for 11-16 |
| `~/local_data/hmsao-v2/l3/202512/hmsaov2_l3_2025122{3,4}_{5577,6300}.nc` | HMSAO L3 for the 12-23 night |
| `plots/compare_alis_hmsao_<feature>_<date>.png` | time series, residuals, scatter with fit, slit on the ALIS mean image, r and gain per za bin |
| `plots/intensity_fit_alis_hmsao_<feature>_<date>.png` | the error-bar / residual / fit figure |
| `products/alis_hmsao_<feature>_<date>.npz` | matched series per za and for the slit mean (HMSAO in photons/s.cm2.sr, ALIS in DN, float32), ALIS errors and frames per exposure, the slit-mean fit and per-za fits (gain, offset, gain_err, offset_err, r), and the slit line used |
| `old/compare_alis_hmsao_5577_footprint.py` and plots | the earlier version, which used only the 19 UT hour on 11-16 and found the slit footprint by per-za-bin correlation search. It gave r = 0.9984 and 2.6% rms for that hour. Kept for reference |
