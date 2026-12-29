# germinaFlow — Critérios de liberação (Fase 7C + Fase A)

Versão canónica: `criteria.csv` (25 critérios: 20 da Fase 7C + 5 da Fase A, 2026-12-28). Esta é a versão legível.
A versão do pacote é lida do `DESCRIPTION` (fonte única de verdade); o
executor `run_validation.R` nunca a tem hardcoded. Estado registado na
subfase 7C (2026-12-14/15, pacote ainda em 0.5.0 — o bump de versão e a
entrada no `NEWS.md` são da consolidação da Fase 7): executor nos
perfis static e smoke executados com logs numerados 200–219 em
`working/logs/`; o perfil full fica para a consolidação. Números
exatos no relatório `working/FASE7C-relatorio.md`.

| ID | Critério (resumo) | Estado 7C |
|---|---|---|
| INT-01 | `R CMD build` passa; tarball com SHA-256 registado | **PENDENTE consolidação** (perfil full) |
| INT-02 | `R CMD check --as-cran` 0 ERROR / 0 WARNING; NOTEs só os conhecidos | **PENDENTE consolidação** (0/0/3 NOTEs na Fase 6, 0.5.0) |
| INT-03 | R parseável; `@export` no NAMESPACE; `.Rd` por export; LICENSE na raiz e fora do tarball; sem `ACCOUNT` | **PASS** — executor static (log da corrida 7C) |
| EST-01 | testthat 0 falhas; warnings só os conhecidos | **PASS parcial** — arquivo novo `test-GF_report_bundle.R` 59 passadas / 0 falhas; suíte completa fica para o full da consolidação (613 asserções na Fase 6) |
| EST-02 | Valores congelados de verdade conhecida (semente 11): grp 61,25/83,25; tte d 0,6153/0,8923, e 4,049/7,049 | **PASS** — executor smoke |
| EST-03 | Incerteza entre unidades, nunca entre sementes; índices indefinidos NA com motivo | **PASS** — testes das Fases 2–6 + tabela do bundle |
| BOOT-01 | Bootstrap regista B/B.used/B.failed/semente/contexto; reproduzível | **PASS** — B.used 49 no smoke; metadados no bundle |
| BOOT-02 | Contextos não-inferenciais (seeds/permutation) sinalizados, nunca apresentados como inferência | **PASS** — flags/notes de `GF_table()` e do bundle |
| VIS-01 | `GF_plot()` nas 11 classes com alt text; `GF_table()` é a versão textual autoritativa | **PASS** — Fase 6 (auditoria visual 32 figuras) |
| VIS-02 | Paleta Okabe-Ito com redundância; >8 séries com warning, nunca reuso silencioso | **PASS** — Fase 6 |
| DOC-01 | 12 vinhetas (v00–v11) constroem | **PASS presença** (static); rebuild no check fica para o full |
| DOC-02 | Manual PDF; exemplos das páginas executam (3 por função) | **PASS exemplos novos** (16,2 s); manual PDF sem TeX neste ambiente = MISSING registado |
| DOC-03 | 24 infográficos SVG com atlas | **PASS presença** (static, 7C); **Fase A: `inst/infographics/` ausente na cópia de trabalho conferida em 2026-12-28 — confirmar se remoção intencional e rever o critério; não contado como PASS nesta fase** |
| DOC-04 | 8 cheatsheets + Cookbook | **PASS presença** (static) |
| DOC-05 | ZIP de documentação consolidada, 0 links quebrados | **PENDENTE consolidação** |
| PUB-01 | Autoria/ORCIDs/licença/URL sem placeholder | **PASS** — static |
| PUB-02 | `GF_report_bundle()` autocontido; sem dados brutos por padrão; anti-sobrescrita | **PASS** — 59 expectativas, smoke OK (fecha a lacuna L8) |
| PUB-03 | Validação multiplataforma (Windows 11, Linux, macOS) | **MANUAL — pendente**; guias dos três SO entregues (ver PUB-06); macOS ainda não executado |
| PUB-04 | Versão consistente em DESCRIPTION/NEWS; SHA do tarball registado | **PENDENTE consolidação** (bump + NEWS + SHA são dela) |
| PUB-05 | Nenhum número inventado; valores rastreáveis a logs | **PASS** — logs 200–219 da subfase 7C |
| VIS-03 | Compatibilidade ggplot2 4.x (`check_ggplot2_4x.R`: busca estática + 11 classes renderizadas PNG/PDF com alt text, 0 depreciações) | **PASS Fase A** — ggplot2 4.0.5, 16 PASS / 0 FAIL, 14 figuras, busca 0 ocorrências |
| DOC-06 | Cookbook reexecutável: 28 receitas exit 0 e conteúdo = outputs registados | **PASS Fase A** — 28/28 exit 0, 23 byte-idênticas, 5 só ordem stdout/stderr, conteúdo 28/28 |
| PUB-06 | Guias Linux/macOS com critérios L-01..L-09 / M-01..M-09 | **PASS guias entregues**; validação macOS **MANUAL** até execução num Mac |
| PUB-07 | Proposta CI/renv registada sem ligar nada | **PASS** — `ci-renv-proposal.md`; sem `.github/`, sem `renv.lock` |
| EST-04 | Cobertura covr medida e registada (total e por arquivo) | **Fase A** — **86,19%** total (covr 4.1.0, snapshot; 76,11–96,03% por arquivo, `covr.log`) |

## Limitações declaradas (não são FAIL escondidos)

- **Letras de agrupamento** aguardam um `SK_estimands()` público no
  ScottKnottX (decisão de Walter pendente); o bundle e as tabelas
  declaram a ausência em vez de a simular.
- **Padrão de IC percentil→t** em `GF_indices()`/`GF_tte()`: migração
  pendente de decisão de Walter; os métodos são reportados como os
  objetos os registam.
- Cobertura DBC/fatorial abaixo do nominal (0,906/0,874), variante
  hidrotermal HTTnorm.BS fracamente identificada e ausência de
  cobertura confirmatória Tb×Theta: herdadas das Fases 4–5, declaradas
  nos relatórios dessas fases.

## Regra de aprovação

- **PASS:** o critério foi executado e cumprido.
- **FAIL:** o critério foi executado e não foi cumprido (defeito real ou
  item pendente conhecido; o detalhe diz qual).
- **MISSING:** dependência ausente — o check não pôde correr; não é
  defeito do pacote por si só.
- **MANUAL:** não automatizável neste ambiente (Windows, inspeção
  visual, decisão humana).
- **ERROR:** falha do próprio executor.

Liberação (GO) exige 0 FAIL e 0 ERROR nos critérios executáveis;
itens MANUAL/MISSING ficam listados no resumo do executor e não contam
como passes. Na subfase 7C o GO completo depende da consolidação
(perfil full, ZIP, bump de versão) e da validação Windows (PUB-03),
que não é um defeito do pacote.
