# Alt texts — dense English image infographics (germinaFlow 0.6.0)

All numbers in the panels are schematic/illustrative, not results from a
real assay. Function names in the main tables are the 16 exported `GF_`
functions; a small-print footnote on the overview panel cites illustrative
utility names that are not exported functions. Declared limitation:
`GF_report_bundle()` does not yet accept a `GF_bootstrap()` object.

1. **01_overview.png** — Overview: design-aware seed germination analysis,
   16 GF_ functions from data validation to report bundle.
2. **02_data_preflight.png** — GF_data() and GF_preflight(): counts,
   replicates, CRD/RCBD/factorial designs, censoring, audit trail; the
   replicate is the experimental unit.
3. **03_indices.png** — GF_indices(): germinability, mean germination
   time, t50, speed index, synchrony, with replicate variation.
4. **04_curves.png** — GF_curve(): cumulative germination curves,
   log-logistic/Weibull/log-normal, asymptotes, slope at t50, bands.
5. **05_time_to_event.png** — GF_tte(): interval and right censoring,
   cure fraction, t10/t50/t90, drcte/drcSeedGerm engines orchestrated.
6. **06_diagnostics.png** — GF_tte_diag(): observed vs fitted, residuals,
   family comparison, influential replicates, declared coverage limits.
7. **07_comparisons.png** — GF_compare(): t50 and final germination
   contrasts, multiplicity adjustment, effect sizes with intervals.
8. **08_bootstrap.png** — GF_bootstrap(): resampling replicates within
   design strata, percentile and t-inflated intervals, seed recorded.
9. **09_hydrothermal.png** — GF_hydrothermal(): base temperature, base
   water potential, hydrothermal time constant, predicted t50.
10. **10_vigor.png** — GF_vigor(): speed and uniformity as vigor
    estimands beyond final germination percentage.
11. **11_power.png** — GF_power(): simulation-based power under the
    declared design, replicates vs seeds, censoring included.
12. **12_plots_alt_text.png** — GF_plot(), GF_save_plot() and
    GF_plot_alt_text(): figures with bands, t50 markers and alt text.
13. **13_tables.png** — GF_table(): publication tables of indices,
    estimands and contrasts with intervals and design stated.
14. **14_report_bundle.png** — GF_report_bundle(): auditable report
    bundle; declared limitation with bootstrap objects (see note above).
15. **15_designs.png** — CRD, RCBD and factorial designs in detail and
    how each enters the model and the bootstrap strata.
16. **16_workflow.png** — Complete workflow from counts to report,
    with checks at each step.
