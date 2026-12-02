# Uncertainty propagation in the HMSAO-V2 data pipeline

*Covers the pipeline as of 2026-11-24. Data used: night of 2025-11-17 (Kiruna) and the 2025-10-30 200 µm calibration set.*

---

## 1. Scope and summary

This chapter describes how measurement uncertainty is carried from the raw detector frames to the L2 line brightnesses. It also describes how each step of that propagation was checked against data. The pipeline has six levels:

| level | content | units |
|---|---|---|
| L0 | raw frames; calibration fits (dark, bias, flat, lamp) | ADU |
| L1A | dark/bias corrected, exposure normalised, straightened, spectrally and spatially calibrated | ADU s⁻¹ nm⁻¹ on a (za, λ) grid |
| L1B | flat-fielded, secondary (line-curvature) straightened | ADU s⁻¹ nm⁻¹ |
| L1C | absolutely calibrated | photons s⁻¹ cm⁻² sr⁻¹ nm⁻¹ (or R nm⁻¹) |
| L2 | za-binned line brightness, background subtracted | photons s⁻¹ cm⁻² sr⁻¹ (or R) |

Every L2 brightness $B$ is reported with two uncertainties that are kept separate on purpose:

* **`{win}_err`**: the *random* error (read noise, photon shot noise, uncertainty of the bias model). It is independent from one exposure to the next, so it averages down as $1/\sqrt{N}$ over time.
* **`{win}_cal_err`**: the *systematic* calibration error (lamp radiance, geometry, scatter between lamp positions). It is the same for every exposure. It does **not** average down in time, and it must not be added in quadrature to the random error before averaging.

The main results:

1. **On real night data the random error is now validated.** For the background-subtracted line in a 0.25° za bin, the stored σ matches the measured frame-to-frame scatter to within **1.4%** for both 557.7 nm and 630.0 nm (§9). The single-frame signal-to-noise ratio is 3–4 per 120 s exposure per bin. Before the corrections it was about 0.01.
2. **The night random error is dominated by read noise** (65–79% of the per-pixel variance), followed by photon shot noise (20–34%). The uncertainty of the bias model contributes about 1.5%.
3. **The calibration factor $k$ is repeatable to 2.1% (557.7 and 630.0 nm) and 3.1% (777.4 nm)** across six lamp distances (standard error of the mean). The lamp-certificate and geometry terms still have to be entered (§6.4).
4. Several corrections changed the brightness scale itself. The za binning had been summing instead of averaging (×8). The flat-field normalisation differed between the sky and calibration paths (×1.50 at 557.7 nm). Section 10 lists every change.

---

## 2. Notation and conventions

* $t$: exposure time [s]. $g$: conversion gain [e⁻ ADU⁻¹]. $R$: read noise [ADU].
* $D_{ij}$: raw frame value at detector pixel $(i,j)$ [ADU]. $b_{ij}$: bias. $d$: dark rate [ADU s⁻¹].
* $\sigma_X$ is the 1σ uncertainty of $X$. $\rho$ is a correlation coefficient.
* "Per-pixel" means one element of the straightened (za, λ) grid unless stated otherwise.
* **Random** errors are independent between exposures. **Systematic** errors are identical in every exposure. A third class, **fixed-pattern** errors, are constant in time but independent between pixels. The bias-model error is the only fixed-pattern term that is retained (§4.3).

All variances are built in raw ADU² before any division by $t$, so the data and their σ always carry the same units.

---

## 3. Detector characterisation

The camera is a ZWO ASI533MM Pro (Sony IMX533 CMOS). Its 14-bit ADC output is scaled ×4 into 16-bit FITS, and it runs at camera `GAIN = 10` and −15 °C. The sky and flat FITS headers both report `GAIN = 10`.

### 3.1 Conversion gain

A photon-transfer curve was built from pairs of equal-exposure flat frames. The second frame of each pair is scaled to the first frame's mean, to remove lamp flicker. The variance of the difference is then $\operatorname{var}(\Delta)/2 = R^2 + S/g$, where $S$ is the signal above the electronic pedestal (§3.5):

| t [s] | 0.5 | 1 | 2 | 5 |
|---|---|---|---|---|
| var(Δ)/2 [ADU²] | 963 | 1924 | 4515 | 10323 |

A linear fit gives a slope of 4.10, i.e. **$g = 0.244$ e⁻ ADU⁻¹**. The pipeline uses $g = 0.25$. This value is consistent with a 14-bit ADC whose output is multiplied by 4.

### 3.2 Read noise, and why a single number is not enough

The dark set has 10 exposures between 0.01 and 10 s, with 5 frames each. The per-pixel standard deviation across frames has a median of **4.5–4.8 ADU**, but the distribution has a heavy tail:

| threshold | fraction of pixels | fraction of total read variance |
|---|---|---|
| R > 6 ADU | 14.9% | 51.0% |
| R > 10 ADU | 4.7% | 36.7% |
| R > 20 ADU | 0.96% | 18.4% |

The variance-weighted (rms) read noise is **6.2 ADU**. A constant $R = 4.5$ ADU therefore describes a typical pixel. It under-predicts the noise of any *sum* over pixels by a factor of 6.2/4.5 ≈ 1.37, because sums are governed by the mean variance and not by the median pixel. The pipeline therefore uses a **per-pixel read-noise variance map**, pooled over all dark exposures:

$$R^2_{ij} = \frac{1}{N_\text{exp}}\sum_{e} s^2_{ij,e},$$

which has 10 × 4 = 40 degrees of freedom per pixel. The constant value is kept only as a fallback.

### 3.3 Row-correlated read noise

Frame differences of the darks show a common offset per detector row in each frame, with $\sigma_\text{row} \approx 0.50$ ADU. Means over a full 2000-pixel row scatter 3.8× more than white noise would. The detector rows map onto the **wavelength** direction of the straightened spectra: one detector row lands on about 7 za rows × 492 wavelength columns. The consequences:

* Sums along wavelength inside one za bin contain a common term. Measured in the darks, this inflates the σ of an 8 × 20 (za × λ) block by 1.13 and of an 8 × 60 block by 1.35, relative to white noise.
* The line window and its background windows lie in the **same detector rows**, so the common term **cancels in the line − background difference**. This is confirmed on sky data in §9.
* The background brightness on its own (`bg`, `bg_err`) is not differenced. Its stored σ under-predicts the real scatter by 1.3–1.5×. This is stated in the `bg_err` attribute.

Row noise is not modelled explicitly. A per-frame row-offset correction from unilluminated detector regions would remove it at source (§11).

### 3.4 Dark current

Fitting counts against exposure per pixel gives a median dark rate of **−0.020 ADU s⁻¹**, with a pixel-to-pixel scatter of 0.23 ADU s⁻¹. That scatter is the fit noise, not real structure. The physical dark current at −15 °C is therefore indistinguishable from zero. This matters because the dark frames only reach **10 s**, while sky exposures reach **120 s**. Extrapolating each pixel's fitted rate to 120 s gives a dark-model uncertainty of

$$\sigma_\text{model} = \sqrt{\sigma_b^2 + t^2\sigma_d^2 + 2t\,\mathrm{cov}(b,d)} \approx 27\ \text{ADU per pixel at } t = 120\ \text{s},$$

which is six times the read noise. A per-pixel dark subtraction would add this as fixed-pattern noise, while removing only about 2 ADU of real signal. The pipeline therefore subtracts the **per-pixel bias** ($\sigma_b$ = 0.87 ADU), plus **one detector-wide dark rate** (the median, whose standard error of 1×10⁻⁴ ADU s⁻¹ is negligible). Genuinely hot pixels are replaced frame by frame by an outlier filter. The per-pixel option is kept (`dark_model = 'pixel'`) for a future dark set that spans the sky exposure times.

A second effect explained a −2.8 ADU s⁻¹ nm⁻¹ offset that the night continuum showed before this correction. The earlier calibration fits clipped negative fitted rates to zero. That biased the mean dark rate to about +0.08 ADU s⁻¹, which over-subtracts about 9 ADU from every pixel at 120 s.

### 3.5 Flat-field pedestal

The raw flats sit **2763 ADU** above the dark bias at $t \to 0$. The photon-transfer variance extrapolates to about $R^2$ at the pedestal, so the pedestal carries no shot noise. It is an electronic offset (a different camera offset setting for the flat set), not light. The flat *rate* is a slope against exposure, so it is unaffected. The sky frames use the same bias as the darks: the night continuum lies about 2 ADU above bias.

---

## 4. L0: calibration fits (counts against exposure)

For every pixel of the dark, flat and lamp sets, the mean counts $\bar y_e$ of $n_e$ frames at exposure $t_e$ are fitted with $y = m t + c$ by weighted least squares.

### 4.1 Weights

The fit needs the variance of each *mean*, $\sigma^2_{\bar y_e} = \sigma^2_e / n_e$. The per-frame variance $\sigma^2_e$ is estimated from the frames themselves. With only $n_e = 5$ frames, however, the sample variance $s^2_e$ has only 4 degrees of freedom, and weighting by $1/s^2$ is biased: $E[1/s^2] = \frac{n-1}{n-3}\sigma^{-2} = 2\sigma^{-2}$. Points that happen to scatter low get too much weight. In a Monte Carlo test this under-reported the fit errors by about 22%.

Because the true per-frame variance is linear in exposure, $\sigma^2_e = R^2 + (m t_e)/g$, the sample variances are smoothed with a fitted model $\hat\sigma^2_e = a + b\,t_e$. The model is fitted by iteratively re-weighted least squares with weights $\hat\sigma_e^{-4}$, because a sample variance has $\operatorname{sd}(s^2) \propto \sigma^2$. This pools all exposures (about 20 dof per pixel), needs no gain value, and remains valid after background subtraction. The model is floored at $R^2$. The weights are then $w_e = n_e/\hat\sigma^2_e$, and

$$\Delta = S_w S_{wxx} - S_{wx}^2,\quad \sigma_m^2 = \frac{S_w}{\Delta},\quad \sigma_c^2 = \frac{S_{wxx}}{\Delta},\quad \mathrm{cov}(m,c) = -\frac{S_{wx}}{\Delta},$$

with $S_w = \sum w_e$, $S_{wx} = \sum w_e t_e$ and so on. The covariance is stored as `countrate_bias_cov`. For the darks the median correlation is ρ ≈ −0.5 to −0.6.

### 4.2 Saturation

The 10 s lamp frames contain 11 000–38 000 saturated pixels (65 518 ADU) per lamp position. A saturated pixel has $s \approx 0$, so under naive weighting it would receive the *largest* weight. Any exposure at which **any** of the averaged frames reached 60 000 ADU is flagged and excluded from that pixel's fit. A pixel needs at least three valid exposures.

### 4.3 Background subtraction of the lamp frames

Lamp frames are corrected with a background set (dark plus stray light) taken at the same exposures. Only the counts are subtracted. The variance of the difference of two independent means,

$$\sigma^2_{\bar y_l - \bar y_b} = \frac{s_l^2}{n_l} + \frac{s_b^2}{n_b},$$

is stored as an effective per-frame std $\sqrt{n_l\,\sigma^2_{\bar y_l-\bar y_b}}$, so that the fit's $\sigma^2 = s^2/n$ reproduces it. (A plain dataset subtraction would also have subtracted the standard deviations and frame counts, giving $n = 0$.)

### 4.4 No clipping

Fitted slopes and intercepts are not clipped at zero. Clipping a quantity whose true value is about 0 biases its mean upward by $\sigma/\sqrt{2\pi}$. That was the cause of the dark over-subtraction in §3.4.

### 4.5 Validation

The fit was checked by Monte Carlo against synthetic frames with Poisson + Gaussian noise. Rates ranged from 0.05 to 8000 ADU s⁻¹, using the real exposure list, 5 frames, saturation at 65 518 ADU, and 60–80 realisations:

| case | fitted slope | true scatter of slope | stored σ | ideal σ (true weights) |
|---|---|---|---|---|
| dark, 0.05 ADU/s | 0.051 (true 0.05) | 0.264 | 0.292 | 0.264 |
| 200 ADU/s | 200.04 | 3.86 | 3.51 | 3.68 |
| 8000 ADU/s, 10 s saturated | 7999.9 | 42.8 | 36.8 | 39.2 |
| bias (dark case) | 38.000 | 1.31 | 1.47 | 1.32 |

The estimates are unbiased. Their true scatter is within 5% of the ideal (known-variance) fit. The stored σ is within ±10% of the true scatter. The stored slope–intercept correlation (−0.61) matches the Monte Carlo value (−0.62). Lamp sets with a (position, exposure) frame-count array and background subtraction fit without loss.

---

## 5. L1A: signal and per-pixel noise

### 5.1 Per-frame model

For a raw frame $D$ (after hot-pixel replacement):

$$
\begin{aligned}
X &= D - b - \bar d\,t &&[\text{ADU}]\\
\sigma^2_X &= R^2_{ij} \;+\; \frac{\max(\tilde S,0)}{g} \;+\; \sigma_b^2 + t^2\sigma^2_{\bar d} &&[\text{ADU}^2]\\
\text{rate} &= X/t,\qquad \sigma_\text{rate} = \sigma_X/t &&[\text{ADU s}^{-1}]
\end{aligned}
$$

where $\tilde S$ is the *expected* signal above bias (sky plus dark electrons). The cross term $2t\,\mathrm{cov}(b,d)$ vanishes for the detector-wide dark rate. It is included when `dark_model = 'pixel'`.

**Shot-noise estimate.** If the pixel's own measured value $D - b$ is used for $\tilde S$, the variance is biased high at low signal, because $E[\max(\mathcal N(0,\sigma),0)] = \sigma/\sqrt{2\pi}$. At zero signal this overstated σ by 9%. $\tilde S$ is therefore taken as the 5 × 5 local mean of $D - b$. Only the noise estimate is smoothed, never the data.

**Validation.** Synthetic frames with $t = 30$ s and rates of 0–2000 ADU s⁻¹ gave a stored/true σ ratio of **1.005–1.006** at every signal level.

Negative values of $X$ are kept. On the 2025-11-17 night data, 53% of continuum pixels are negative before the dark-model fix and 10% after it (the continuum is then about +0.8 ADU s⁻¹ nm⁻¹). An unbiased estimator should behave this way at near-zero signal.

### 5.2 Night variance budget

Shares of the per-pixel variance for a 120 s night exposure on 2025-11-17:

| window | pixels | signal [ADU/pixel/frame] | read | shot | bias model |
|---|---|---|---|---|---|
| 630.0 nm | line | 3.9 (1.0 e⁻) | 70% | 28% | 1.4% |
| 630.0 nm | continuum | 2.4 | 79% | 20% | 1.5% |
| 557.7 nm | line | 5.1 (1.3 e⁻) | 65% | 34% | 1.3% |
| 557.7 nm | continuum | 2.9 | 76% | 23% | 1.5% |

Night measurements are read-noise limited. Bright aurora and daytime data are shot-noise limited: at 1000 ADU, $\sigma_\text{shot} = 63$ ADU against $R \approx 5$ ADU.

---

## 6. Resampling: what interpolation does to σ

### 6.1 The effect

The data pass through three linear interpolations:

1. the spectral straightener (detector → slit coordinates, wavelength);
2. the za linearisation and wavelength-calibration remap (L1A);
3. the secondary line-curvature straightening (L1B).

The σ image is passed through the same interpolators. An output pixel that is a weighted mean $\sum_k w_k x_k$ of independent inputs (with $\sum_k w_k = 1$) has

$$\sigma_\text{true} = \sqrt{\textstyle\sum_k w_k^2}\;\sigma_\text{in} \;\le\; \sigma_\text{stored} = \textstyle\sum_k w_k\,\sigma_\text{in} = \sigma_\text{in}.$$

The stored per-pixel σ is therefore an upper bound, and neighbouring output pixels share inputs, which makes them positively correlated. Over a bin of many pixels the two effects cancel: the variance that was "lost" per pixel reappears as covariance between pixels.

### 6.2 Monte Carlo measurement

Unit white noise was pushed through the actual instrument model 150 times (`l1a_converter/resampling_noise_mc.py`), and the true σ was compared with the stored σ:

| quantity | L1A (steps 1–2) | L1A + L1B (steps 1–3) |
|---|---|---|
| per pixel, true/stored | 0.48 (5–95%: 0.39–0.64) | 0.43–0.44 |
| neighbour ρ along λ | 0.51 | 0.63 |
| neighbour ρ along za | 0.52 | 0.55 |
| bin 1 za × 20 λ | 0.68 | 0.68 |
| bin 8 za × 1 λ | 0.68 | 0.62 |
| bin 8 za × 20 λ | 0.96 | 0.97 |
| bin 8 za × 60 λ | 0.97 | 0.98 |
| bin 30 za × 60 λ | 1.00 | 1.01–1.02 |

(The 557.7 and 630.0 nm windows agree to within 0.01.)

The consequences:

* L2 line integrals use 8 za rows × 21–35 wavelength pixels. Their quadrature-propagated σ is correct to about **3%** (slightly conservative).
* A per-pixel σ is about **2.3× too large**, and pixels are strongly correlated. Any fit done on individual pixels, such as line-shape or Doppler fits on L1B/L1C spectra, must scale σ by about 0.44 and use a correlated-noise covariance, or estimate it empirically with the Monte Carlo script. The stored `noise` attributes say this.

Exact variance propagation would need the interpolation weights, which the compiled straightener does not expose.

---

## 7. L1B: flat field

Both the sky data and the calibration-lamp data are divided by the same normalised flat:

$$C' = \frac{C}{F/F_\text{norm}},\qquad \sigma_{C'} = \frac{\sigma_C}{F/F_\text{norm}},\qquad F = F_\text{L1A} - d_\text{L1A},$$

where $F_\text{norm}$ is the 99th percentile of the dark-subtracted L1A calibration flat over the whole window. It is computed once per window and used in both paths. (Previously the sky path used the maximum over a za sub-range and the calibration path used the maximum of a differently processed flat. Their ratio then entered every brightness: 1.501 at 557.7 nm, 1.044 at 630.0 nm and 1.059 at 777.4 nm. After the change the brightness scale moved by exactly the predicted factors 0.666, 0.958 and 0.944.) $F_\text{norm}$ cancels algebraically between the sky and calibration paths, so its exact value does not matter, only its consistency. The value is stored in the L1B and calibration-map attributes.

The flat's own statistical error is not propagated. The flat is a fit over many high-signal frames, so its per-pixel error is small compared with the night sky noise. It would be a fixed-pattern term (§11).

---

## 8. Absolute calibration

### 8.1 Calibration factor

The lamp (Gamma Scientific RS-12D, spectral radiance $L_\lambda$, aperture diameter $D_s$) is imaged at distances $p$ between 84 and 183 in. Converted to photon units, the lamp's angular size along the slit is $D_s/p$, which overfills the slit width $w/f$ (8 mrad). The photon rate entering the instrument per wavelength pixel is

$$\Phi = L_\lambda\,\delta\lambda\;A\;\frac{w}{f}\frac{D_s}{p},$$

with $A$ the entrance aperture. With $\Sigma C$ the flat-corrected lamp count rate summed over the lamp's za extent, and each sky pixel having étendue $A\,(w/f)\,\delta z$, the radiance calibration is

$$k = \frac{\Phi/\Sigma C}{A\,(w/f)\,\delta z} = \frac{L_\lambda\,\delta\lambda\,D_s}{p\;\Sigma C\;\delta z}.$$

**The aperture area $A$ and the slit angle $w/f$ cancel exactly.** The lamp and the sky are viewed through the same étendue, so their uncertainties do not enter $k$. Only the lamp radiance, the lamp diameter, the distance, and the za plate scale remain. (Applying the straightener's per-nm scale to both lamp and sky also cancels. L1C then divides by $\delta\lambda$ to give per-nm units.)

Columns where only part of the lamp's za range is valid (at the edges of the curved window) are excluded. Summing a few valid rows there had produced $k$ values up to 2400× the median in 1–2% of the columns.

### 8.2 Validation: scaling with distance

In the extended-source regime, $\Sigma C \propto 1/p$. Measured in the central band: $\Sigma C \propto p^{-0.95}$ at 557.7 nm, $p^{-0.88}$ at 630.0 nm and $p^{-0.77}$ at 777.4 nm. The lamp image width scales as $p^{-0.5}$ to $p^{-0.85}$ rather than $p^{-1}$, which is consistent with a defocused or resolution-limited image of the 3 in. aperture. The product $C\cdot p$, which should be constant, has these values (normalised to the 114 in. position):

| p [in] | 84 | 99 | 114 | 132 | 150 | 183 |
|---|---|---|---|---|---|---|
| 557.7 nm, $k/\bar k$ | 1.062 | 0.980 | 0.941 | 0.971 | 0.980 | 1.066 |
| 630.0 nm, $k/\bar k$ | 1.097 | 0.982 | 0.952 | 0.970 | 0.985 | 1.013 |
| 777.4 nm, $k/\bar k$ | 1.149 | 1.003 | 0.968 | 0.954 | 0.967 | 0.959 |

*(These values are from lamp L0 products made before the saturation masking of §4.2 was in place.)* The excess at the nearest position (+6 to +15%) matches the sign and size expected from saturated pixels with too much weight (+6.9% predicted at 84 in.). It should shrink once the L0 products are rebuilt.

### 8.3 Calibration uncertainty

$$\left(\frac{\sigma_k}{k}\right)^2 = \underbrace{\left(\frac{\operatorname{sd}_p(k_p)}{\bar k\sqrt{N_p}}\right)^2}_{\text{statistical}} + \underbrace{\left(\frac{\sigma_L}{L}\right)^2 + \left(\frac{\sigma_{D_s}}{D_s}\right)^2 + \left\langle\frac{\sigma_p}{p}\right\rangle^2 + \left(\frac{\sigma_{\delta z}}{\delta z}\right)^2}_{\text{systematic}}$$

The statistical term is the standard error of the mean over the $N_p = 6$ independent lamp distances. It absorbs lamp count-rate noise, residual non-linearity and random distance errors. Its current values are **2.1% (557.7 nm), 2.1% (630.0 nm) and 3.1% (777.4 nm)**, both per wavelength pixel and as a band median. A distance offset $\sigma_p$ is treated as a common systematic and averaged over the positions used.

### 8.4 L1C

$$I = \frac{C' k}{\delta\lambda},\qquad \sigma_I = \frac{\sigma_{C'}\,k}{\delta\lambda},\qquad \sigma_{I,\text{cal}} = |I|\,\frac{\sigma_k}{k}.$$

The calibration factor is selected by za and wavelength label, so a grid mismatch raises an error instead of silently mixing pixels. The two error terms are stored separately as `noise` and `cal_err`.

---

## 9. L2: line brightness

### 9.1 za binning

Each L1C pixel is already a radiance, so pixels are **averaged** over $N_z$ = round(0.25°/δz) = 8 rows (bins are 0.258° wide):

$$\bar I = \frac{1}{N}\sum I_i,\qquad \sigma_{\bar I} = \frac{\sqrt{\sum\sigma_i^2}}{N},\qquad \sigma_{\bar I,\text{cal}} = \frac{1}{N}\sum\sigma_{i,\text{cal}},$$

where $N$ counts only valid rows. (The earlier sum over rows made every brightness 8× too high. Re-running L2 on existing data reduced the night 630.0 nm brightness by 7.96×.) The calibration error is averaged linearly, because it is fully correlated between rows.

### 9.2 Spectral windows

The line window $[\lambda_1,\lambda_2]$ is the width of the night-averaged line at 95% of its prominence (`rel_height` = 0.95). For 630.0 nm (FWHM 0.055 nm, 12 pixels) it spans 2.8 FWHM and contains **99.9%** of a Gaussian line's flux. (The previous 0.8 setting contained 96.6%.) Two background windows of the same width are placed 0.01 nm outside the line window, where the Gaussian wing is below 0.1% of the peak.

### 9.3 Integration and background subtraction

For each window, $I_w = \delta\lambda\sum I_i$, $\sigma_w = \delta\lambda\sqrt{\sum\sigma_i^2}$ and $\sigma_{w,\text{cal}} = \delta\lambda\sum\sigma_{i,\text{cal}}$. The background is the mean level of both background windows, scaled to the line window's number of valid pixels, $n_L/(n_{B_1}+n_{B_2})$:

$$
\begin{aligned}
B_\text{bg} &= (I_{B_1}+I_{B_2})\,\frac{n_L}{n_{B_1}+n_{B_2}}, & \sigma_\text{bg} &= \sqrt{\sigma_{B_1}^2+\sigma_{B_2}^2}\,\frac{n_L}{n_{B_1}+n_{B_2}},\\
B &= I_L - B_\text{bg}, & \sigma_B &= \sqrt{\sigma_L^2 + \sigma_\text{bg}^2},\\
\sigma_{B,\text{cal}} &= \left|\sigma_{L,\text{cal}} - \sigma_{\text{bg},\text{cal}}\right|.
\end{aligned}
$$

For equal pixel counts this reduces to $(B_1+B_2)/2$ with $\sigma = \sqrt{\sigma_1^2+\sigma_2^2}/2$. The random errors of the line and background windows are independent, so they add in quadrature. The calibration errors are fully correlated, so they subtract linearly: $\sigma_{B,\text{cal}} = B\,\sigma_k/k$ when $\sigma_k/k$ is uniform across the window. Windows with no valid pixels give NaN rather than 0.

### 9.4 Daytime: solar-spectrum subtraction

The Fraunhofer spectrum is removed with a time-averaged solar reference $S(\lambda)$, scaled per wavelength to the sky continuum by $s(\lambda)$, which is interpolated from 20 continuum samples:

$$E = I_\text{sky} - s\,S,\qquad \sigma_E^2 = \sigma_\text{sky}^2 + s^2\sigma_S^2,\qquad \sigma_{S} = \frac{\sqrt{\sum_t\sigma_{S,t}^2}}{N_t}.$$

Here $s$ is treated as exact; its own uncertainty, which comes from the continuum noise, is a second-order term (§11). Sky and reference share one calibration, so $\sigma_{E,\text{cal}} = |\sigma_\text{sky,cal} - s\,\sigma_{S,\text{cal}}|$. (The earlier code returned $E/s$.) Without a solar reference, daytime values are NaN.

### 9.5 Validation on real night data

40 consecutive 120 s exposures from 2025-11-17, 18:04–19:23 UT (solar zenith angle > 108°), were processed with the pipeline's L1A functions. The empirical σ of each quantity was estimated from the robust second difference in time, $\hat\sigma = \sqrt{\operatorname{median}(\Delta_2^2)/(6 \times 0.4549)}$, where $\Delta_2 = 2x_t - x_{t-1} - x_{t+1}$. This removes slow trends in the sky. The result was compared with the stored σ:

| quantity | 630.0 nm | 557.7 nm | expected |
|---|---|---|---|
| single pixel, empirical/stored | 0.483 | 0.486 | 0.48 (resampling, §6.2) |
| 8 za × 20 λ bin, no background subtraction | 1.18 | 1.17 | 0.96 × 1.13 (row noise) = 1.08 |
| background windows alone | 1.53 | 1.34 | > 1 (row noise, §3.3) |
| **line − background, 0.25° bin** | **1.014** | **1.014** | **1** |
| 16–84% range across za bins | 0.80–1.25 | 0.82–1.27 | ±12% (38 samples) |
| single-frame SNR per 0.25° bin | 3.7 | 3.2 | |

The per-pixel ratio confirms the resampling model. The line − background ratio confirms that the full random-error chain is correct for the quantity reported in L2, and that the row noise cancels. The remaining 5–10% excess of the plain bins over the row-noise expectation is consistent with genuine sky variability on the 6-minute timescale of the second difference.

*Of the three checks, only the line − background check exercises L1B and L1C as well. Those stages multiply signal and noise by the same factors, so the SNR is unchanged, and resampling adds less than 3% (§6.2).*

---

## 10. Changes relative to the earlier pipeline

The steps follow the fix guide in `ERROR_PROPAGATION_REPORT.md`. Items marked ★ go beyond that guide, either because a check on data showed it was needed, or because the guide's suggestion turned out to be incomplete.

| # | change | effect |
|---|---|---|
| 1 | L0 fit: weights $1/\sigma^2$ of the *mean*; read noise not counted twice; slope–intercept covariance stored; saturation masked; no clipping | correct dark/bias/lamp errors; removes +1–7% lamp bias |
| 1★ | sample variances smoothed by an IRLS linear model in $t$ | stored fit σ within ±10% of truth (was −22%) |
| 1★ | lamp − background subtracts counts only and adds variances | the earlier version zeroed all lamp weights |
| 1★ | per-frame saturation flag (any frame ≥ 60 000 ADU) | catches partially saturated means |
| 2 | L1A noise divided by $t$; shot noise $S/g$ added; $R$ = 4.5 ADU, $g$ = 0.25 e⁻/ADU | σ was × $t$ (9–120×) too large, and had no shot term |
| 2★ | detector-wide dark rate, per-pixel bias (`dark_model`) | removes a 27 ADU fixed-pattern term and a −9 ADU offset |
| 2★ | per-pixel read-noise variance map (`readnoise_map`) | bin σ correct despite the heavy-tailed read noise |
| 2★ | shot term from 5 × 5 local mean | removes a +9% bias at zero signal |
| 3 | za bins averaged, not summed | brightness ÷ 8 |
| 3★ | background scaled by valid-pixel ratio; all-NaN → NaN (`min_count`); background subtraction applied only to the brightness | the earlier code subtracted the background from every variable and wrote daytime as 0 |
| 4 | one flat normalisation constant for sky and calibration | brightness × 0.666 / 0.958 / 0.944 (557.7 / 630.0 / 777.4 nm) |
| 5 | no clipping of negatives in L1A, L1B, calibration step 3 | removes a ~+σ/√(2π) bias at night |
| 6 | $E = I - sS$ (was $I/s - S$); masked wavelength grid; $\sigma_E$ propagated | daytime emission no longer divided by $s$ |
| 7 | flat dark-subtracted once per window | latent bug for multi-date runs |
| 8 | calibration error from position scatter + systematic terms; stored separately; propagated linearly | `{win}_cal_err` |
| 8★ | geometry term derived from the algebra of $k$: $A$, $w$, $f$ cancel | the guide's formula would have double-counted |
| 8★ | lamp columns with incomplete za coverage excluded | removes $k$ outliers up to 2400× |
| 8c | L1C selects $k$ by label | fails loudly on grid mismatch |
| 9 | resampling quantified, documented in `noise` attributes; Monte Carlo tool added | per-pixel factor 0.44, binned 0.97–1.02 |
| 10 | `rel_height` 0.8 → 0.95 (configurable, with `bgoffset`); comments fixed; `zenith_angle` scalar branch fixed; pedestal explained (§3.5) | line flux captured 96.6% → 99.9% (630.0 nm) |

---

## 11. Known limitations and open items

1. **Systematic calibration inputs are still zero.** The rows `lamp_frac_unc`, `source_diam_err`, `pos_err` and `za_scale_frac_unc` in `config_requirements/l1bc_calib/calib_params_hmsao_slit_200um.csv` are placeholders. The lamp data file (`D300 HL2372 2025-09-11`, traceable to standard F-789) does not state an uncertainty. Lamp certificates of this type typically quote 2–5%, which would dominate the calibration error. Until they are filled in, `{win}_cal_err` covers only the position scatter.
2. **The distance values in the existing lamp L0 file appear rounded** (84, 99, 114 in., against directory names 84.5, 99.5, 114.5 in.). The current fit code parses the half-inches, so this disappears on reprocessing. The difference is up to 0.6% at the nearest position.
3. **Row-correlated read noise** is not modelled. The line error is unaffected (§9.5), but `bg_err` is 1.3–1.5× too small. Subtracting a per-frame row offset measured in unilluminated detector regions would remove it.
4. **The flat-field error is not propagated.** It is a fixed-pattern term, small per pixel at night, but it does not average down in time.
5. **The calibration factor is measured only on the lamp rows** (za ≈ −8.2° to −4.6°) and applied to all za. This relies on the flat field removing all za dependence. A lamp scan along the slit would test it.
6. **Per-pixel σ is an upper bound with correlated neighbours** (§6). This matters for any per-pixel spectral fitting.
7. **Daytime:** the scale factor $s(\lambda)$ is treated as exact, and the solar reference's alignment shift is fixed at −0.015 nm.
8. **The dark set reaches only 10 s.** A dark set spanning the sky exposures (up to 120 s) would let the per-pixel dark option be tested properly.
9. **Repository consistency:** the copy of `secondary_straightening` in `l1b_converter/secondary_straightening/src/` warps only `countrate`. The installed package used at run time warps both `countrate` and `noise`. A fresh install from the repository would silently stop straightening the noise, so the repository copy should be synced.

---

## 12. Reprocessing and acceptance checks

All upstream products must be rebuilt in order (flags in `pipeline.py`):

1. `RUN_CALIB_L0` (new fit, saturation flag, read-noise floor). Set `overwrite = 'True'` in `[calib_fits2ds]`.
2. `RUN_CALIB_L1A`
3. `RUN_L1A` (new noise model, read-noise map, dark model)
4. `RUN_LINEPROF_GEN` (all windows)
5. `RUN_CALIB` (shared flat norm, calibration errors)
6. `RUN_L1B`, `RUN_L1C`, `RUN_L2` (set L2 `overwrite = 'True'`)

Acceptance checks after reprocessing:

* line − background empirical/stored σ = 1.00 ± 0.05 at night (second-difference estimator, §9.5);
* about half of the night continuum pixels negative near zero signal, with the continuum median near 0;
* $k_p/\bar k$ without a trend in $p$, and the nearest-position excess reduced (§8.2);
* both L1B and calibration step 4 log the same `flatnorm` per window;
* night 557.7 nm brightness about 1/12 of the previous L2 value (÷8 binning, ×0.666 flat normalisation).

Tools: `l1a_converter/resampling_noise_mc.py` (resampling factors). The verification procedure in §9.5 uses the pipeline's own `pixel_signal_and_noise` on raw frames.
