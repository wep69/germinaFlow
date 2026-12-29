**Table 7. Example 6 (GF_wavelet()): wavelet coherence of forest-tree germination increments with temperature over a 110-day assay (planted germination peak near day 80).**

| Quantity | Planted / declared | Estimate | 95% interval |
|---|---|---|---|
| Temperature cycle period (planted) | 20 days | — | — (planted constant) |
| Global-spectrum peak period of increments | 20 days | 20.75 days | [18.67, 20.75] days |
| Max coherence inside COI (declared 12-30 d band) | — | 0.992 | [0.985, 0.998] |
| Period at max coherence (12-30 d band) | 20 days | 17.45 days | [14.10, 23.70] days |
| Time at max coherence (12-30 d band) | — | 86.00 days | — (location, not an estimand) |
| Phase at max coherence (rad) | -1.571 rad (temperature leads 5 days = 5.00 d) | -1.535 | [-1.506, -1.283] (at peak scale) |
| Implied temperature lead at max coherence (days) | 5.00 days | 4.26 days | [4.24, 4.97] days (at peak scale) |
| Pointwise 95% AR(1) contour level at max cell | pointwise 95% under AR(1) null | 0.985 (median over COI 0.953) | — (null quantile) |
| COI cells above pointwise 95% AR(1) contour | pointwise 5% under AR(1) null | 7.8% of COI cells | — (share) |

*Note.* GF_wavelet() is exported in germinaFlow 0.7.0 (new export). Morlet (omega0 = 6) CWT on increments (never the cumulative curve), dt = 1 d, 110 daily intervals. 95% intervals are whole-tray (experimental-unit) bootstrap CIs (B = 399, t-inflated percentile; GF_wavelet(ci = TRUE, unit_series = units)); phase/lead intervals are at the peak scale. Lead intervals undercover with few units (calibration 0.850 at nominal 95%, 8 units). Contour uncertainty is the pointwise 95% AR(1) surrogate contour (199 surrogates, seed recorded), with no family-wise correction. Phase converts to days as lead = -phase/(2*pi)*period at the maximum. Arrows/contour only inside the cone of influence (COI); grey shading marks outside-COI cells in both surface panels. Association is not a causal effect.

