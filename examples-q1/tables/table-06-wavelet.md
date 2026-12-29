**Table 7. Example 6 (GF_wavelet()): wavelet coherence of germination increments with a periodic driver.**

| Quantity | Planted / declared | Estimate | 95% interval |
|---|---|---|---|
| Driver period (planted) | 4 days | — | — (none returned; see note) |
| Global-spectrum peak period of increments | 4 days | 4.00 days | — (none returned; see note) |
| Max coherence inside COI (declared 2-8 d band) | — | 0.995 | — (none returned; see note) |
| Period at max coherence (2-8 d band) | 4 days | 4.00 days | — (none returned; see note) |
| Time at max coherence (2-8 d band) | — | 9.50 days | — (none returned; see note) |
| Phase at max coherence (rad) | -1.178 rad (driver leads 3 intervals = 0.75 d) | -1.122 | — (none returned; see note) |
| Implied driver lead at max coherence (days) | 0.75 days | 0.71 days | — (none returned; see note) |
| Pointwise 95% AR(1) contour level at max cell | pointwise 95% under AR(1) null | 0.982 (median over COI 0.948) | — (none returned; see note) |
| COI cells above pointwise 95% AR(1) contour | pointwise 5% under AR(1) null | 12.8% of COI cells | — (none returned; see note) |

*Note.* GF_wavelet() is exported in germinaFlow 0.7.0 (new export). Morlet (omega0 = 6) CWT on increments (never the cumulative curve), dt = 0.25 d, 96 intervals. No confidence/credible interval is returned by the module for peak period, coherence, phase or lead, hence the interval column is explicitly empty rather than omitted; uncertainty is expressed only through the pointwise 95% AR(1) surrogate contour (199 surrogates, seed recorded), with no family-wise correction. Phase converts to days as lead = -phase/(2*pi)*period at the maximum. Arrows/contour only inside the cone of influence (COI); grey shading marks outside-COI cells in both surface panels. Association is not a causal effect.

