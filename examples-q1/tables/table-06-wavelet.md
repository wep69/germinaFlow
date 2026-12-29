**Table 7. Example 6 (GF_wavelet()): wavelet coherence of germination increments with a periodic driver.**

| Quantity | Planted / declared | Estimate | 95% interval |
|---|---|---|---|
| Driver period (planted) | 4 days | — | — (planted constant) |
| Global-spectrum peak period of increments | 4 days | 4.00 days | [4.00, 4.00] days |
| Max coherence inside COI (declared 2-8 d band) | — | 0.997 | [0.996, 1.000] |
| Period at max coherence (2-8 d band) | 4 days | 4.00 days | [3.60, 4.00] days |
| Time at max coherence (2-8 d band) | — | 9.75 days | — (location, not an estimand) |
| Phase at max coherence (rad) | -1.178 rad (driver leads 3 intervals = 0.75 d) | -1.231 | [-1.385, -1.121] (at peak scale) |
| Implied driver lead at max coherence (days) | 0.75 days | 0.78 days | [0.71, 0.88] days (at peak scale) |
| Pointwise 95% AR(1) contour level at max cell | pointwise 95% under AR(1) null | 0.981 (median over COI 0.948) | — (null quantile) |
| COI cells above pointwise 95% AR(1) contour | pointwise 5% under AR(1) null | 21.9% of COI cells | — (share) |

*Note.* GF_wavelet() is exported in germinaFlow 0.7.0 (new export). Morlet (omega0 = 6) CWT on increments (never the cumulative curve), dt = 0.25 d, 96 intervals. 95% intervals are whole-dish (experimental-unit) bootstrap CIs (B = 399, t-inflated percentile; GF_wavelet(ci = TRUE, unit_series = units)); phase/lead intervals are at the peak scale. Lead intervals undercover with few units (calibration 0.850 at nominal 95%, 8 units). Contour uncertainty is the pointwise 95% AR(1) surrogate contour (199 surrogates, seed recorded), with no family-wise correction. Phase converts to days as lead = -phase/(2*pi)*period at the maximum. Arrows/contour only inside the cone of influence (COI); grey shading marks outside-COI cells in both surface panels. Association is not a causal effect.

