# germinaFlow --- Verificacao de DOIs (Fase 7D)

Verificacao contra o Crossref (`api.crossref.org`) em 2026-12-14:
os 16 DOIs da Fase 1 re-verificados + 5 novos (Turnbull 1976,
Efron & Tibshirani 1993, Benjamini & Hochberg 1995, Scott &
Knott 1974, Clopper & Pearson 1934). Registro bruto:
`working/logs/222-doi-crossref-fase7d.json` (+ `.log`).
Companheiro: `germinaFlow-References.md` (+ `.bib`/`.ris`/`.pdf`).

## DOIs verificados (21)

| # | Referencia | DOI | Status |
|---|---|---|---|
| 1 | Ranal (2006) | `10.1590/S0100-84042006000100002` | verified |
| 2 | Maguire (1962) | `10.2135/cropsci1962.0011183X000200020033x` | verified |
| 3 | Timson (1965) | `10.1038/207216a0` | verified |
| 4 | Primack (1980) | `10.2307/2259460` | verified |
| 5 | Farooq (2005) | `10.1111/j.1744-7909.2005.00031.x` | verified |
| 6 | Castan (2018) | `10.1590/1678-992X-2016-0401` | verified |
| 7 | El-Kassaby (2008) | `10.1093/forestscience/54.2.220` | verified |
| 8 | Lozano-Isla (2019) | `10.1111/1440-1703.1275` | verified |
| 9 | Farewell (1982) | `10.2307/2529885` | verified |
| 10 | Turnbull (1976) | `10.1111/j.2517-6161.1976.tb01597.x` | verified |
| 11 | Onofri (2010) | `10.1111/j.1365-3180.2010.00776.x` | verified |
| 12 | McNair (2012) | `10.1017/S0960258511000547` | verified |
| 13 | Onofri (2022) | `10.1017/wsc.2022.8` | verified |
| 14 | Kebreab (1999) | `10.1093/jxb/50.334.655` | verified |
| 15 | Bradford (2002) | `10.1614/0043-1745(2002)050[0248:AOHTTQ]2.0.CO;2` | verified |
| 16 | Alvarado (2002) | `10.1046/j.1365-3040.2002.00894.x` | verified |
| 17 | Onofri (2018) | `10.1016/j.eja.2018.08.011` | verified |
| 18 | Efron (1993) | `10.1007/978-1-4899-4541-9` | verified |
| 19 | Benjamini (1995) | `10.1111/j.2517-6161.1995.tb02031.x` | verified |
| 20 | Scott (1974) | `10.2307/2529204` | verified |
| 21 | Clopper (1934) | `10.1093/biomet/26.4.404` | verified |

Total: 21 DOIs verificados, 0 falhas.

## Sem DOI localizado (7)

Busca bibliografica no Crossref em 2026-12-14 sem resultado
correspondente; citados sem DOI, nunca com DOI atribuido por
analogia. Ausencia de DOI localizado nao e afirmacao de
inexistencia.

- Labouriau, L. G. (1983). A germinacao das sementes. *Secretaria-Geral da OEA, Washington (book; page count diverges across citations, 173/174 pp. --- cite without pages)*.
- Labouriau, L. G. and Valadares, M. E. B. (1976). On the germination of seeds of Calotropis procera (Ait.) Ait. f.. *Anais da Academia Brasileira de Ciencias 48: 263--284 (some derivative sources cite 48: 174--186; not confirmed)*.
- Sako, Y., McDonald, M. B., Fujimura, K., Evans, A. F. and Bennett, M. A. (2001). A system for automated seed vigour assessment. *Seed Science and Technology 29(3): 625--636*.
- Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal of Statistics 6(2): 65--70*.
- Okabe, M. and Ito, K. (2008). Color Universal Design (CUD): how to make figures and presentations that are friendly to colorblind people. *J*FLY / color universal design guidelines (no journal DOI located)*.
- International Seed Testing Association (2026). International Rules for Seed Testing, Chapter 5: The germination test. *ISTA, Wallisellen (2026 edition, effective 2026-01-01; official rules, no DOI located for Chapter 5)*.
- Ministerio da Agricultura e Pecuaria (MAPA), Brasil (2025). Regras para Analise de Sementes (RAS), Capitulo 4: Teste de Germinacao. *Official digital norm, in force since 2025-06-26 (Portaria SDA/MAPA 1.110/2024; no DOI --- official norm; primary MAPA/Wikisda page not retrieved in Phase 1, confirm before citing sections)*.

Nota: um DOI candidato para Holm (1979) retornou 404 no
Crossref e foi descartado --- registrado no log 222 como FAIL
do candidato, nao como falha de verificacao de DOI do pacote.
