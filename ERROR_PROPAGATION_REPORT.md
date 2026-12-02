# HMSAO-V2 pipeline: error propagation & accuracy review

*Review date: 2026-11-23. Line numbers refer to the code as of this date.*
*Data used for the checks: `~/local_data_final/hmsao-v2*` (20251117 sky data, 20251030 200 µm calibration set).*

---

## Summary

The error bars in the L2 product are not usable right now. Several brightnesses are also off by large factors.

- For 20251117 the stored night-time error is **about 70× the signal**. For 5577: brightness 3.6e8, error 2.4e10 photons/s/cm²/sr. 6300 looks the same.
- The main cause is a unit bug in L1A: the noise is in counts while the data is in counts/s.
- The dominant physical noise term, shot noise, is missing entirely.
- Separately, the brightness values are too high: **8×** from summing over za in L2, **×1.50** for 5577 from mismatched flat normalization, and **+1–7%** from saturated lamp frames.

Findings are split into **A, errors in the noise**, and **B, errors in the brightness values**. Each is ranked by impact.

---

## A. Errors in the noise (error bars)

### A1. The noise is never divided by exposure time. Severity: critical
[l1a_converter/hmsao_l1a_converter_specforge.py:332-361](l1a_converter/hmsao_l1a_converter_specforge.py#L332-L361)

`data` becomes `data / exposure` (counts/s), but `readnoise` stays in counts.

- The stored noise is about 548 ADU/nm next to a countrate in ADU/s/nm.
- Sky exposures run 9–51 s.
- So every error bar from L1A through L2 is **too large by a factor equal to the exposure time**.

### A2. Shot noise is missing entirely. Severity: critical
[same file, :332-357](l1a_converter/hmsao_l1a_converter_specforge.py#L332-L357)

The `eqn` attribute says `sqrt(RN² + Counts)/exp`, but no counts term is ever added.

- A frame-difference photon-transfer curve on the raw flats gives **gain ≈ 0.25 e⁻/ADU**. That fits a 14-bit ADC scaled ×4 into 16-bit FITS, with camera `GAIN=10`.
- So shot variance ≈ **3.95·S ADU²**. At S = 1000 ADU, σ_shot ≈ 63 ADU, against about 4.5 ADU of read noise.
- Bright aurora and daytime data are shot-noise dominated. Once A1 is fixed, their errors will be **underestimated by 10× or more** unless this term is added.
- On the night 5577 line, read noise + shot noise matches the measured frame-to-frame scatter to within the resampling factor in A4.

### A3. Read noise is set too high. Severity: moderate
The config uses `readnoise = 6` ADU. The dark frames give a per-frame std of **4.0–4.5 ADU**, and there is effectively no dark current. So the noise floor is overstated by about 1.4×.

### A4. σ is interpolated through the straightener. Severity: moderate (per pixel), small (binned)
L1A noise straightening at [:396-417](l1a_converter/hmsao_l1a_converter_specforge.py#L396-L417), plus `secondary_straightening` on `noise`.

Running σ through a linear resampler is not variance propagation. I ran a Monte Carlo: white noise through the actual `HMSAO-V2_curve_maps`, 150–200 realizations.

| quantity | true σ / stored σ |
|---|---|
| single pixel | 0.54–0.68 (stored is 1.5–1.9× too large) |
| 1 za × 20 wl | 0.79–1.00 |
| 8 za × 20 wl | 0.94–1.06 |
| 30 za × 60 wl | 0.93–0.99 |

Adjacent pixels are correlated after resampling: ρ ≈ 0.45 along wavelength and ρ ≈ 0.23 along za. Over large bins the two effects cancel. So L2 integrals come out roughly right, but per-pixel σ (as used by any per-pixel fit) is too large.

### A5. The dark/bias fit errors are wrong. Severity: low (math wrong, small effect)
[l1bc_calibration/step1_fits2ds.py:126](l1bc_calibration/step1_fits2ds.py#L126) and L1A [:353-357](l1a_converter/hmsao_l1a_converter_specforge.py#L353-L357)

- The weights are `w = 1/σ`; weighted least squares needs `1/σ²`. As a result `S_w/det` is not a variance.
- Read noise is counted twice: `stds` already contains it, and `read_noise²` is added on top.
- `stds` is the per-frame std (`np.nanstd`, ddof=0), not the std of the 5-frame mean. The /√n is missing.
- L1A drops the slope–intercept covariance, which has a median **ρ = −0.52**.

These partly cancel. Net effect on dark+bias σ:

| exposure | pipeline | correct |
|---|---|---|
| 1 s | 1.04 ADU | 0.55 ADU |
| 10 s | 2.94 ADU | 1.69 ADU |
| 60 s | 16.6 ADU | 11.3 ADU |

### A6. Calibration uncertainty is zero everywhere. Severity: moderate (systematic)
[l1c_converter/hmsao_l1C_converter.py:114](l1c_converter/hmsao_l1C_converter.py#L114) says so in a comment.

None of these are propagated:
- lamp radiance uncertainty
- the geometry terms (source diameter, distance, slit width, focal length, aperture)
- noise in the lamp countrate
- the spread of k across the 6 lamp positions, which `.mean("pos")` throws away

That spread is free, and it's the best empirical estimate of calibration uncertainty. Calibration error is systematic (fully correlated in time), so it should be stored separately, not added in quadrature to each frame's noise.

### A7. Solar-spectrum noise is the noise of a sum, not of a mean. Severity: low (daytime only)
[l2_converter/hmsao_l2_converter.py:194-195](l2_converter/hmsao_l2_converter.py#L194-L195)

The intensity uses `coarsen.mean`, but the noise uses `rms_func` (√Σσ²) with no /N. The solar noise and the scale factor `sf` are also never propagated into the daytime result.

---

## B. Errors in the brightness values

### B1. L2 sums radiance over za bins instead of averaging. Severity: critical (8×)
[l2_converter/hmsao_l2_converter.py:175](l2_converter/hmsao_l2_converter.py#L175)

After `kp / etendue_pix`, each pixel is already a radiance. `coarsen(...).sum()` over 8 rows makes **every L2 brightness 8× too high**. The bin count comes from 0.25° / 0.0323°, which rounds up to 8, so the bins are actually 0.258° wide. For 5577 at night, the brightness drops from about 4500 R to about 560 R before the B2 correction.

### B2. The flat is normalized differently for sky data and for the calibration map. Severity: high (×1.50 for 5577)
- L1B divides the sky data by `F / max(F_L1A − dark)` inside the za bounds: [l1b_converter/l1b_helpers.py:302](l1b_converter/l1b_helpers.py#L302).
- Step 4 divides the lamp data by `F / max(F_L1B)` over the whole image: [l1bc_calibration/step4_gen_calibmap.py:132](l1bc_calibration/step4_gen_calibmap.py#L132).

Radiance ∝ max_sky / max_cal, and these do not cancel:

| window | max_sky / max_cal | brightness bias |
|---|---|---|
| 5577 | **1.501** | +50% |
| 6300 | 1.044 | +4% |
| 7774 | 1.060 | +6% |

A single-pixel max is also a fragile normalizer, because it is set by the noisiest or hottest pixel.

### B3. Saturated lamp frames bias the calibration. Severity: moderate (+1–7%)
The 10 s lamp frames have 11k–38k pixels at 65518 ADU. Saturated pixels have std ≈ 0, so the `1/σ` weighting gives them the **highest** weight.

| lamp pos | saturated px (10 s) | total lamp countrate, pipeline / unsaturated | k bias |
|---|---|---|---|
| 0 (84 in) | 37,845 | 0.935 | +6.9% |
| 2 (114 in) | 32,039 | 0.949 | +5.4% |
| 5 (183 in) | 10,749 | 0.989 | +1.1% |

This also creates a spurious dependence of k on position.

### B4. Negative values are clipped to 0. Severity: high (at night)
- L1A [:350](l1a_converter/hmsao_l1a_converter_specforge.py#L350)
- L1B [hmsao_l1b_converter.py:171-172](l1b_converter/hmsao_l1b_converter.py#L171-L172)
- calib step 3 [step3_L1b_converter.py:185](l1bc_calibration/step3_L1b_converter.py#L185)
- step 1 [step1_fits2ds.py:147-148](l1bc_calibration/step1_fits2ds.py#L147-L148)

At night the continuum median is **exactly 0** after clipping. For true signal ≈ 0 with σ_RN = 4.5 ADU, clipping adds **about σ/√(2π) ≈ +1.8 ADU per pixel**. That is as large as the night line signal itself (~1–9 ADU/s/nm). Background subtraction only partly removes it, because the bias depends on the signal level. Clipping also cuts off half the noise distribution, so the noise looks smaller than it is.

### B5. The daytime solar subtraction formula is wrong. Severity: high (daytime only)
[l2_converter/util_functions.py:109-110](l2_converter/util_functions.py#L109-L110)

The code computes `sky/sf − sol`, which equals `(sky − sf·sol)/sf`, instead of `sky − sf·sol`. So the daytime emission comes out divided by an arbitrary factor sf. Line 105 also indexes the **unmasked** `wavelength` with indices meant for the masked arrays.

### B6. The flat gets dark-subtracted again for every date. Severity: latent bug
[l1b_converter/hmsao_l1b_converter.py:150-152](l1b_converter/hmsao_l1b_converter.py#L150-L152)

The subtraction sits inside `for date in config.dates` and overwrites `flatds`. It's harmless with one date, but wrong with two or more.

### B7. Smaller items
- **Line window:** `rel_height=0.8` on a profile smoothed with σ=3 px captures about 93% of a Gaussian's flux. The background windows sit only 0.01 nm from the line edge, so they include line wings and get over-subtracted. See [hmsao_l2_converter.py:153](l2_converter/hmsao_l2_converter.py#L153).
- **Flat pedestal:** the flat frames carry a ~2800 ADU pedestal with no shot noise, compared with a 38 ADU bias in the darks. The slope-based flat countrate is unaffected, but find out what it is (stray light during readout? an offset setting?).
- **Positional multiply in L1C:** [hmsao_l1C_converter.py:113](l1c_converter/hmsao_l1C_converter.py#L113) multiplies numpy arrays by position. The grids currently match exactly (checked), but this breaks silently if they ever differ.
- **Misleading comment in step 4:** it says C is "per pixel (ADU/s)". It is actually ADU/s/nm, because the straightener output is ×43.5 per nm. This is harmless because it cancels in k.

## What is correct
- The WLS matrix algebra (`var_slope = S_w/det`, `var_intercept = S_wxx/det`), once the weights are 1/σ².
- Unit bookkeeping through k. Lamp and sky go through the same straightener, so the per-nm factor cancels, and `/dwl` in L1C is right.
- The etendue division and the Rayleigh conversion (`× 4π·10⁻⁶`).
- The quadrature sum of line and background noise, and `√(σ₁²+σ₂²)/2` for the averaged background.
- The L1C calibration-map grids match the L1B grids exactly.

---

# Step-by-step fix guide

Do the steps in order. Steps 1–3 change the most, and the later steps assume they are done. After all the code changes, follow the **reprocessing** section at the end, because most fixes need upstream products rebuilt.

---

## Step 1: Fix the dark/bias/lamp fit (A5, B3, part of B4)

**File:** `l1bc_calibration/step1_fits2ds.py`

### 1a. Store the number of frames, and use an unbiased std
In the function that builds the `(exp, y, x)` dataset (around lines 41-59):

```python
nframes = []
for e in exps:
    fns = [...]
    if len(fns) > 0:
        im = [...]
        imgs.append(np.nanmean(np.array(im), axis=0))
        stds.append(np.nanstd(np.array(im), axis=0, ddof=1))   # <-- ddof=1
        nframes.append(len(fns))                                # <-- new
```

Then add it to the dataset's `data_vars`:

```python
"nframes": (("exp",), np.array(nframes), {"description": "number of frames averaged per exposure"}),
```

### 1b. Use correct WLS weights, mask saturation, return the covariance, and stop clipping
Replace the body of `fit_linear_counts_vs_exp` from `counts = ...` down to the clipping:

```python
SAT_LEVEL = 60000.0   # ADU; 16-bit scaled 14-bit ADC saturates at 65532

counts = ds['counts'].values.astype(float)
stds   = ds['stds'].values.astype(float)
n      = ds['nframes'].values.astype(float).reshape(bcast_shape)

# variance of the MEAN of n frames. stds already contains read noise -> do NOT add it again.
# floor avoids infinite weight for pixels with std == 0 (quantised / saturated)
var_mean = np.maximum(stds, read_noise) ** 2 / n
w = 1.0 / var_mean                                   # <-- 1/sigma^2, not 1/sigma

mask = np.isfinite(counts) & np.isfinite(var_mean) & (counts < SAT_LEVEL)
w = np.where(mask, w, 0.0)
y_meas = np.where(mask, counts, 0.0)

S_w   = w.sum(axis=exp_axis)
S_wx  = (w * x).sum(axis=exp_axis)
S_wxx = (w * x * x).sum(axis=exp_axis)
S_wy  = (w * y_meas).sum(axis=exp_axis)
S_wxy = (w * x * y_meas).sum(axis=exp_axis)
det = S_w * S_wxx - S_wx ** 2
npts = mask.sum(axis=exp_axis)

with np.errstate(invalid='ignore', divide='ignore'):
    ok = (det != 0) & (npts >= 3)
    slope         = np.where(ok, (S_w * S_wxy - S_wx * S_wy) / det, np.nan)
    intercept     = np.where(ok, (S_wxx * S_wy - S_wx * S_wxy) / det, np.nan)
    var_slope     = np.where(ok, S_w / det, np.nan)
    var_intercept = np.where(ok, S_wxx / det, np.nan)
    cov_si        = np.where(ok, -S_wx / det, np.nan)      # <-- new

# DO NOT clip slope / intercept to 0 (biases dark current & lamp rates)
```

Then also save the covariance:

```python
ds = ds.assign(countrate_bias_cov=xr.DataArray(cov_si, coords=template.coords, dims=template.dims))
ds.countrate_bias_cov.attrs["units"] = "ADU^2/s"
```

> `read_noise` here is used only as a floor on σ, so pass the measured value (≈4.5).

---

## Step 2: Rebuild the L1A noise (A1, A2, A3, A5, B4)

**Files:** `l1a_converter/hmsao_l1a_converter_specforge.py`, `pipeline.py`, `config/config.toml`

### 2a. Add the gain to the config
`config/config.toml`, under `[l1a_converter]`:

```toml
readnoise = 4.5      # ADU, measured from dark stds (was 6)
gain = 0.25          # e-/ADU, from photon transfer curve (camera GAIN=10). Re-measure if the camera gain setting changes.
```

`L1AConfig` dataclass: add `gain: float`.
`pipeline.py`, in the `L1AConfig(...)` call: add `gain=subdict['gain'],`.

> **Check first:** open one sky FITS header and confirm `GAIN = 10`, the same as the flats. If it differs, re-measure the gain with the photon-transfer method from this review: difference two equal-exposure flats after scaling one to the other's mean, then use var(diff)/2 = RN² + S/g.

### 2b. Replace the per-frame noise block (lines ~329-361)

```python
data_ = np.asarray(hdu.data, dtype=float)
data = data_.copy()

# 1b. hot pixel correction
_, data = find_outlier_pixels(data)

# variance budget in ADU^2 (raw counts, before /exposure)
var = np.full(data.shape, config.readnoise ** 2, dtype=float)

# 2. dark/bias correction
if darkds is not None:
    dark       = np.asarray(darkds["countrate"].values, dtype=float)
    dark_noise = np.asarray(darkds["countrate_err"].values, dtype=float)
    bias       = np.asarray(darkds["bias"].values, dtype=float)
    bias_noise = np.asarray(darkds["bias_err"].values, dtype=float)
    cov_db     = np.asarray(darkds["countrate_bias_cov"].values, dtype=float)

    data -= bias + dark * exposure                 # counts above bias+dark
    # NO np.clip here (B4)
    var += bias_noise**2 + (dark_noise * exposure)**2 + 2 * exposure * cov_db
    shot_signal = data + dark * exposure           # signal + dark electrons both carry shot noise
else:
    shot_signal = data

# shot noise: var_ADU = S_ADU / gain   (gain in e-/ADU)
var += np.clip(shot_signal, 0, None) / config.gain

# 3. counts -> counts/s (BOTH data and noise)
data  = data / exposure
noise = np.sqrt(var) / exposure
```

Then straighten `noise` instead of `readnoise` (line ~396):

```python
mapped_noise = straightener.load_image(noise)
straightened_noise = mapped_noise.straighten_image()
for window in valid_windows:
    rn = straightened_noise[window].to_xarray()
    ...
```

Update the attribute (line ~448):

```python
ds["noise"].attrs["eqn"] = r"sqrt(RN^2 + S/g + sigma_bias^2 + (t*sigma_dark)^2 + 2t*cov)/t, interpolated through straightener (see A4)"
```

> **Optional improvement:** use a per-pixel read-noise map instead of a constant: `rn_map = darkds['stds'].sel(exp=darkds.exp.min()).values`. This is the per-frame std at the shortest exposure, which is pure read noise.

---

## Step 3: Average, don't sum, over za in L2 (B1, A7)

**File:** `l2_converter/hmsao_l2_converter.py`

### 3a. Sky data (lines 172-176)

```python
ZABINSIZE = int(round(config.zabinsize / np.mean(np.diff(nds.za.values))))   # round, not ceil
coarsen = nds.coarsen(za=ZABINSIZE, boundary='trim')
nvalid  = nds.intensity.notnull().coarsen(za=ZABINSIZE, boundary='trim').sum()
nds_binned = coarsen.mean(skipna=True)
nds_binned['noise'] = np.sqrt((nds.noise**2).coarsen(za=ZABINSIZE, boundary='trim').sum(skipna=True)) / nvalid
nds = nds_binned
```

### 3b. Solar data (lines 193-196)
Apply the same pattern: mean for the intensity, √Σσ²/N for the noise. Then, for the time mean:

```python
nt = solards.intensity.notnull().sum('tstamp')
solards_noise = np.sqrt((solards.noise**2).sum('tstamp')) / nt
solards = solards.mean('tstamp', skipna=True)
solards['noise'] = solards_noise
```

---

## Step 4: Use one flat-field normalization everywhere (B2)

**Files:** `l1b_converter/l1b_helpers.py`, `l1bc_calibration/step4_gen_calibmap.py`, `l1b_converter/hmsao_l1b_converter.py`

### 4a. Add a shared helper in `l1b_helpers.py`

```python
def flat_norm_constant(flatda: xr.DataArray, q: float = 99.0) -> float:
    """Robust normalisation constant for a flat field (high percentile, not max)."""
    return float(np.nanpercentile(flatda.values, q))
```

### 4b. Make `apply_flatfield_correction` take the constant
Add an argument `norm: float | None = None`. At line 302 use:

```python
med = norm if norm is not None else flat_norm_constant(flatda.sel(za=zaslice))
```

### 4c. Compute the constant ONCE from the same flat, and pass it to both paths
The reference flat is the **L1A** calibration flat minus the L1A dark, per window.

- **In `hmsao_l1b_converter.py`**, after the flat is dark-subtracted (see Step 7), compute `flatnorm = flat_norm_constant(flatds['countrate'])`. Pass `norm=flatnorm` in both `apply_flatfield_correction` calls.
- **In `step4_gen_calibmap.py`**, open the L1A flat and dark for the window, which sit next to the L1B ones (`.../l1a/*flatfield*{win}.nc`, `.../l1a/*dark*{win}.nc`). Then:

  ```python
  flat_l1a = xr.open_dataset(l1a_flat_fn).countrate - xr.open_dataset(l1a_dark_fn).countrate
  flatnorm = flat_norm_constant(flat_l1a)
  flat_l1b = flatds.countrate - darkds_l1b.countrate   # subtract dark here too, same as sky
  flat_norm = flat_l1b / flatnorm                       # replaces line 132
  ```

  `main()` then needs to locate the L1A flat/dark files and the L1B dark, and pass them in.

> **Optional:** save `flatnorm` as an attribute on the calibration map (`calib_map_ds.attrs['flat_norm']`). Then L1B can read it and assert that it matches.

---

## Step 5: Stop clipping negative values (B4)

Remove or comment out:

| file | line | code |
|---|---|---|
| `l1a_converter/hmsao_l1a_converter_specforge.py` | ~350 | `data = np.clip(data, a_min=0, ...)` (already removed in Step 2) |
| `l1b_converter/hmsao_l1b_converter.py` | 171 | `ss['countrate'] = ss['countrate'].clip(min=0)` |
| `l1bc_calibration/step3_L1b_converter.py` | 185 | `ss["countrate"] = ss["countrate"].clip(min=0)` |
| `l1bc_calibration/step1_fits2ds.py` | 147-148 | already removed in Step 1 |

`ss['noise'].clip(min=0)` can stay, because noise is never negative.

> Check that downstream code tolerates negative values. `find_feature_width_core` normalizes with nanmin/nanmax and is fine. Plotting may need `vmin` set explicitly.

---

## Step 6: Fix daytime solar subtraction (B5, A7)

**File:** `l2_converter/util_functions.py`, `solar_subtraction_core`

```python
def solar_subtraction_core(sky, sol, wavelength):
    mask = np.isfinite(sky) & np.isfinite(sol)
    sky_m, sol_m, wl_m = sky[mask], sol[mask], wavelength[mask]
    if sky_m.size < 61:
        return np.full_like(sky, np.nan)
    n = 3
    leftmask  = np.arange(0, 30, n)
    rightmask = np.append(np.arange(-30, -1, n), -1)
    rsf = np.concatenate((sky_m[leftmask] / sol_m[leftmask],
                          sky_m[rightmask] / sol_m[rightmask]))
    rwl = np.concatenate((wl_m[leftmask], wl_m[rightmask]))        # <-- masked wavelengths
    sf  = np.interp(wl_m, rwl, rsf)
    res = sky_m - sf * sol_m                                        # <-- was sky/sf - sol
    out = np.full_like(sky, np.nan)
    out[mask] = res
    return out
```

**Noise:** also pass the noise arrays and return √(σ_sky² + sf²·σ_sol²). The simplest way is to make the core function return `(res, sf)`. Then, in `hmsao_l2_converter.py`:

```python
dayds['noise'] = np.sqrt(dayds.noise**2 + (sf * solards.noise)**2)
```

---

## Step 7: Move the flat dark-subtraction out of the date loop (B6)

**File:** `l1b_converter/hmsao_l1b_converter.py`, lines 150-152

Move the block so it runs **once per window**, right after `flatds`/`darkds` are opened (after line 123). Use the Note attribute of the first L1A file of the window:

```python
if flatds is not None and darkds is not None:
    first = sorted(config.rootdir.glob(f'*/*{win}*.nc'))[0]
    if ' not ' not in xr.open_dataset(first).Note.lower():
        flatds['countrate'] = flatds['countrate'] - darkds['countrate']
```

---

## Step 8: Add calibration uncertainty (A6)

**Files:** `l1bc_calibration/step4_gen_calibmap.py`, `l1c_converter/hmsao_l1C_converter.py`

### 8a. Step 4: keep the spread across lamp positions
Before `.mean("pos")`:

```python
npos = calib_map.sizes['pos']
kp_err_pos = calib_map.std('pos', ddof=1) / np.sqrt(npos)     # statistical, from position scatter
LAMP_FRAC_UNC = 0.0   # TODO: fill from lamp certificate (e.g. 0.03 for 3 %, check the RS-12D cert)
GEOM_FRAC_UNC = 0.0   # TODO: from uncertainty in pos distance, source_diam, slit width, fl, diam
kp_mean = calib_map.mean('pos')
kp_err = np.sqrt(kp_err_pos**2 + (kp_mean * LAMP_FRAC_UNC)**2 + (kp_mean * GEOM_FRAC_UNC)**2)
```

Save `kp_err` and `kr_err` (the latter is `kp_err * 4π·1e-6`) alongside `kp` and `kr`.

Geometry fractional uncertainty, to first order:
`(δk/k)² = (δA/A)² + (δΩ/Ω)²`, with `δA/A = 2·δd/d` for the aperture diameter, and `δΩ/Ω = √((δw/w)² + (δf/f)² + (δD/D)² + (δpos/pos)²)`.

### 8b. L1C: store calibration error separately (do not add it to the per-frame noise)

```python
ss['cal_err'] = ss.countrate * (calibds[id + '_err'] / calibds[id])     # systematic, correlated in time
```

Use `cal_err` in L2 the same way as `noise`, but **sum it linearly** when integrating over wavelength, not in quadrature, because it's fully correlated. Store it as `{win}_cal_err`.

### 8c. L1C: multiply by label, not position (B7)

```python
k = calibds[id].sel(za=ss.za, wavelength=ss.wavelength)   # raises if grids differ
ss['countrate'] = ss.countrate * k / dwl
ss['noise']     = ss.noise * k / dwl
```

---

## Step 9: Document or correct the resampling noise (A4)

There's no cheap exact fix, because the straightener is compiled and doesn't expose its weights. Pick one:

- **(Recommended, pragmatic)** Add an attribute to `noise`: *"σ is a per-pixel upper bound (1.5–1.9× high); adjacent pixels are correlated (ρ≈0.45 along λ). Quadrature sums over ≥8×20 pixels are accurate to ~±7%."* Then only quote errors for binned or integrated quantities (L2 already does this).
- **(If you do per-pixel fits)** Scale the per-pixel σ by about 0.6 and inflate the fit covariance for the correlation. Or, better, estimate the covariance empirically with the Monte Carlo used in this review: push white noise through `straightener.load_image(...).straighten_image(win)` about 200 times, and take the std and neighbor correlations.

---

## Step 10: Minor cleanups (B7)

1. **Line window:** in `get_feature_bounds`, use a wider `rel_height` (e.g. 0.95). Or better, place the background windows at least 2× the line FWHM away (raise `bgoffset`). Then check the fraction of line flux captured with a Gaussian fit to the night-averaged profile.
2. **Step 4 comment:** fix line 141 to read "C is ADU/s/nm (straightener output); the per-nm factor cancels in k".
3. **Flat pedestal:** look at the raw flat frames at 0.5 s and 1 s. Find out why `counts − bias` ≈ 2800 ADU has no shot noise (stray light during readout, or a different offset setting?).
4. **`zenith_angle`** in `l1_helpers.py`: the `isinstance(gamma_mm, (int, float))` branch iterates over a scalar and would crash. The logic is inverted.

---

## Reprocessing order

Most fixes change upstream products, so rebuild everything in this order. Flags are in `pipeline.py`.

1. `RUN_CALIB_L0 = True`: rebuilds the dark/flat/lamp L0 with the new fit (Step 1).
2. `RUN_CALIB_L1A = True`
3. `RUN_L1A = True`: new noise (Step 2). Set `overwrite = 'True'`.
4. `RUN_LINEPROF_GEN = True`: regenerate **all** line profiles, including 7774, 4861 and 6563 (these are stale, see the earlier `za` KeyError).
5. `RUN_CALIB = True`: steps 3 and 4 with the shared flat normalization and calibration errors.
6. `RUN_L1B`, `RUN_L1C`, `RUN_L2 = True` (set L2 `overwrite = 'True'`).

---

## Verification checklist (after reprocessing)

Run these checks to confirm the fixes worked:

- [ ] **Noise vs. measured scatter (night, L1A):** for a za/wavelength box on the line, compute the empirical σ from the second difference in time. Then compare it to the stored noise, binned over ≥8×20 pixels. Expect a ratio of 0.9–1.1.
  ```python
  c = ds.countrate.values            # (t, za, wl)
  d2 = 2*c[1:-1] - c[:-2] - c[2:]
  sigma_emp = np.sqrt(np.nanmedian(d2**2, axis=0) / 0.4549 / 6)   # robust, white-noise estimator
  ```
  Per pixel, expect about 0.55–0.7 (because of A4).
- [ ] **Night continuum is not pinned at 0:** about half the night continuum pixels should be negative.
- [ ] **L2 SNR is plausible:** night 5577/6300 line SNR should be ≫ 1 for a 0.25° bin. Currently it is ≈ 0.01.
- [ ] **L2 brightness scale:** night 5577 should come out at roughly 1/8 × 1/1.5 ≈ 1/12 of the current value (expected order: hundreds of R at Kiruna). 6300 should be about 1/8 × 1/1.04.
- [ ] **Calibration consistency:** k computed from each lamp position separately should agree within `kp_err_pos·√npos`, with no trend in pos once saturation is masked.
- [ ] **Re-run the flat-normalization check:** `max_sky/max_cal` is no longer relevant. Confirm that both paths log the same `flatnorm` value.
