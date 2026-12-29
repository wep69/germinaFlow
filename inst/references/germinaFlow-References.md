# germinaFlow Reference Companion

All references cited by germinaFlow 0.5.0 (documentation and the
Phase 1 state-of-the-art report), with DOIs verified against
Crossref. The 16 Phase 1 DOIs (verified 2026-12-14) were
re-verified, and 5 further DOIs were verified for the first time
on 2026-12-14 (Turnbull 1976, Efron & Tibshirani 1993,
Benjamini & Hochberg 1995, Scott & Knott 1974, Clopper & Pearson
1934): **21 DOIs verified, 0 failures**. Seven references have
**no DOI located** in this verification and are cited without one
--- absence of a located DOI is not a claim that none exists, and
no DOI was attributed by analogy. The verification record is
`REFERENCES_VERIFIED.md`; raw Crossref responses are in
`working/logs/222-doi-crossref-fase7d.json`.

Since 0.6.0.9001 (Fase A) there is a single bibliography:
`germinaFlow-References.bib` here and `vignettes/references.bib`
are byte-identical copies (33 entries: the 28 companion references
plus the 5 software manuals cited by the vignettes), with the
vignette keys canonical; a packaging test enforces the
synchronisation in the source tree. The rendered
`germinaFlow-References.pdf` is kept in the source repository
only and is excluded from the built package tarball
(`.Rbuildignore`); the `.md`/`.bib`/`.ris` sources ship.

Bibliographic cautions carried from Phase 1: Maguire (1962) is
2(2), not 2(1) as part of the literature cites; Farooq et al.
(2005) is easily confused with Basra et al. (2005, *Seed Sci.
Technol.* 33(3): 623--628); Labouriau (1983) page counts diverge
(173/174 pp.) and Labouriau & Valadares (1976) pages diverge
(263--284 majority vs 174--186 in derivative sources).

## References

### 1. Ranal, M. A. and Santana, D. G. de (2006). How and why to measure the germination process?. *Revista Brasileira de Botanica 29(1): 1--11*. doi:10.1590/S0100-84042006000100002

BibTeX key: `ranalSantana2006`. Cited in: GF_data, GF_indices, package.

### 2. Maguire, J. D. (1962). Speed of germination --- aid in selection and evaluation for seedling emergence and vigor. *Crop Science 2(2): 176--177*. doi:10.2135/cropsci1962.0011183X000200020033x

BibTeX key: `maguire1962`. Cited in: GF_indices (Maguire speed index).

### 3. Timson, J. (1965). New method of recording germination data. *Nature 207(4993): 216--217*. doi:10.1038/207216a0

BibTeX key: `timson1965`. Cited in: GF_indices (Timson index).

### 4. Primack, R. B. (1980). Variation in the phenology of natural populations of montane shrubs in New Zealand. *Journal of Ecology 68(3): 849--862*. doi:10.2307/2259460

BibTeX key: `primack1980`. Cited in: GF_indices (synchrony Z, via Ranal & Santana 2006).

### 5. Labouriau, L. G. (1983). A germinacao das sementes. *Secretaria-Geral da OEA, Washington (book; page count diverges across citations, 173/174 pp. --- cite without pages)*. **No DOI located** (searched 2026-12-14).

BibTeX key: `labouriau1983`. Cited in: GF_indices (mean time/rate, variance).

### 6. Labouriau, L. G. and Valadares, M. E. B. (1976). On the germination of seeds of Calotropis procera (Ait.) Ait. f.. *Anais da Academia Brasileira de Ciencias 48: 263--284 (some derivative sources cite 48: 174--186; not confirmed)*. **No DOI located** (searched 2026-12-14).

BibTeX key: `labouriauValadares1976`. Cited in: GF_indices (uncertainty U).

### 7. Farooq, M., Basra, S. M. A., Ahmad, N. and Hafeez, K. (2005). Thermal hardening: a new seed vigor enhancement tool in rice. *Journal of Integrative Plant Biology 47(2): 187--193*. doi:10.1111/j.1744-7909.2005.00031.x

BibTeX key: `farooq2005`. Cited in: GF_indices / vigor context (Phase 1).

### 8. Sako, Y., McDonald, M. B., Fujimura, K., Evans, A. F. and Bennett, M. A. (2001). A system for automated seed vigour assessment. *Seed Science and Technology 29(3): 625--636*. **No DOI located** (searched 2026-12-14).

BibTeX key: `sako2001`. Cited in: GF_vigor (growth/uniformity/vigor indices).

### 9. Castan, D. O. C., Gomes-Junior, F. G. and Marcos-Filho, J. (2018). Vigor-S, a new system for evaluating the physiological potential of maize seeds. *Scientia Agricola 75(2): 167--172*. doi:10.1590/1678-992X-2016-0401

BibTeX key: `castan2018`. Cited in: GF_vigor.

### 10. El-Kassaby, Y. A., Moss, I., Kolotelo, D. and Stoehr, M. U. (2008). Seed germination: mathematical representation and parameters extraction. *Forest Science 54(2): 220--227*. doi:10.1093/forestscience/54.2.220

BibTeX key: `elKassaby2008`. Cited in: GF_curve (four-parameter Hill).

### 11. Lozano-Isla, F., Benites-Alfaro, O. E. and Pompelli, M. F. (2019). GerminaR: an R package for germination analysis with the interactive web application GerminaQuant for R. *Ecological Research 34(2): 339--346*. doi:10.1111/1440-1703.1275

BibTeX key: `lozanoIsla2019`. Cited in: package (complementary index calculator, not a dependency).

### 12. Farewell, V. T. (1982). The use of mixture models for the analysis of survival data with long-term survivors. *Biometrics 38(4): 1041--1046*. doi:10.2307/2529885

BibTeX key: `farewell1982`. Cited in: GF_tte (never-germinating fraction).

### 13. Turnbull, B. W. (1976). The empirical distribution function with arbitrarily grouped, censored and truncated data. *Journal of the Royal Statistical Society B 38(3): 290--295*. doi:10.1111/j.2517-6161.1976.tb01597.x

BibTeX key: `turnbull1976`. Cited in: GF_tte_diag.

### 14. Onofri, A., Gresta, F. and Tei, F. (2010). A new method for the analysis of germination and emergence data of weed species. *Weed Research 50(3): 187--198*. doi:10.1111/j.1365-3180.2010.00776.x

BibTeX key: `onofri2010`. Cited in: GF_tte.

### 15. McNair, J. N., Sunkara, A. and Frobish, D. (2012). How to analyse seed germination data using statistical time-to-event analysis: non-parametric and semi-parametric methods. *Seed Science Research 22(2): 77--95*. doi:10.1017/S0960258511000547

BibTeX key: `mcnair2012`. Cited in: GF_tte, GF_tte_diag.

### 16. Onofri, A., Mesgaran, M. B. and Ritz, C. (2022). A unified framework for the analysis of germination, emergence, and other time-to-event data in weed science. *Weed Science 70(3): 259--271*. doi:10.1017/wsc.2022.8

BibTeX key: `onofri2022`. Cited in: GF_tte, GF_compare, GF_power, package (drcte engine).

### 17. Kebreab, E. and Murdoch, A. J. (1999). Modelling the effects of water stress and temperature on germination rate of Orobanche aegyptiaca seeds. *Journal of Experimental Botany 50(334): 655--664*. doi:10.1093/jxb/50.334.655

BibTeX key: `kebreabMurdoch1999`. Cited in: GF_hydrothermal (Phase 1 context).

### 18. Bradford, K. J. (2002). Applications of hydrothermal time to quantifying and modeling seed germination and dormancy. *Weed Science 50(2): 248--260*. doi:10.1614/0043-1745(2002)050[0248:AOHTTQ]2.0.CO;2

BibTeX key: `bradford2002`. Cited in: GF_hydrothermal.

### 19. Alvarado, V. and Bradford, K. J. (2002). A hydrothermal time model explains the cardinal temperatures for seed germination. *Plant, Cell & Environment 25(8): 1061--1069*. doi:10.1046/j.1365-3040.2002.00894.x

BibTeX key: `alvaradoBradford2002`. Cited in: GF_hydrothermal.

### 20. Onofri, A., Benincasa, P., Mesgaran, M. B. and Ritz, C. (2018). Hydrothermal-time-to-event models for seed germination. *European Journal of Agronomy 101: 129--139*. doi:10.1016/j.eja.2018.08.011

BibTeX key: `onofri2018`. Cited in: GF_hydrothermal (drcSeedGerm engine).

### 21. Efron, B. and Tibshirani, R. J. (1993). An Introduction to the Bootstrap. *Chapman & Hall, New York (book)*. doi:10.1007/978-1-4899-4541-9

BibTeX key: `efron1993`. Cited in: GF_bootstrap, GF_indices.

### 22. Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics 6(2): 65--70*. **No DOI located** (searched 2026-12-14).

BibTeX key: `holm1979`. Cited in: GF_compare (adjust = "holm").

### 23. Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society B 57(1): 289--300*. doi:10.1111/j.2517-6161.1995.tb02031.x

BibTeX key: `bh1995`. Cited in: GF_compare (adjust = "BH").

### 24. Scott, A. J. and Knott, M. (1974). A cluster analysis method for grouping means in the analysis of variance. *Biometrics 30(3): 507--512*. doi:10.2307/2529204

BibTeX key: `scottknott1974`. Cited in: GF_compare (grouping letters, pending SK_estimands()).

### 25. Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or fiducial limits illustrated in the case of the binomial. *Biometrika 26(4): 404--413*. doi:10.1093/biomet/26.4.404

BibTeX key: `clopper1934`. Cited in: GF_power (Monte Carlo intervals).

### 26. Okabe, M. and Ito, K. (2008). Color Universal Design (CUD): how to make figures and presentations that are friendly to colorblind people. *J*FLY / color universal design guidelines (no journal DOI located)*. **No DOI located** (searched 2026-12-14).

BibTeX key: `okabe2008`. Cited in: GF_plot (Okabe-Ito palette).

### 27. International Seed Testing Association (2026). International Rules for Seed Testing, Chapter 5: The germination test. *ISTA, Wallisellen (2026 edition, effective 2026-01-01; official rules, no DOI located for Chapter 5)*. **No DOI located** (searched 2026-12-14).

BibTeX key: `ista2026`. Cited in: GF_data / GF_preflight (assay definitions; no compliance claim).

### 28. Ministerio da Agricultura e Pecuaria (MAPA), Brasil (2025). Regras para Analise de Sementes (RAS), Capitulo 4: Teste de Germinacao. *Official digital norm, in force since 2025-06-26 (Portaria SDA/MAPA 1.110/2024; no DOI --- official norm; primary MAPA/Wikisda page not retrieved in Phase 1, confirm before citing sections)*. **No DOI located** (searched 2026-12-14).

BibTeX key: `ras2025`. Cited in: GF_data / GF_preflight (assay definitions; no compliance claim).
