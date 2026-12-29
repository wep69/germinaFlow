# germinaFlow cheatsheets — index

Eight thematic cheatsheets for germinaFlow (Markdown sources shipped
in the package tarball; compiled PDFs are source-repository only,
excluded from the tarball in 0.6.0.9001). Each cheatsheet is a
Markdown source (the source *is* the accessible alternative) with a
compiled PDF in the repository (1 page each, two columns). Build: `./build-cheatsheets.sh` (pandoc 3.7.0.2 +
TinyTeX xelatex, custom template `latex-template.tex`, shared
preamble `latex-preamble.tex`).

| # | File | Theme | Functions covered |
|---|---|---|---|
| 01 | `cheatsheet-01-data-preflight.md` / `.pdf` | Data declaration and pre-flight | `GF_data()`, `GF_preflight()` |
| 02 | `cheatsheet-02-indices.md` / `.pdf` | Classical indices | `GF_indices()` |
| 03 | `cheatsheet-03-tte.md` / `.pdf` | Time-to-event with never-germinating fraction | `GF_tte()`, `GF_curve()`, `GF_tte_diag()` |
| 04 | `cheatsheet-04-compare-bootstrap.md` / `.pdf` | Contrasts and bootstrap contexts | `GF_compare()`, `GF_bootstrap()` |
| 05 | `cheatsheet-05-hydrothermal.md` / `.pdf` | Hydro / thermal / hydrothermal time | `GF_hydrothermal()` |
| 06 | `cheatsheet-06-vigor-power.md` / `.pdf` | Vigor and assay planning | `GF_vigor()`, `GF_power()` |
| 07 | `cheatsheet-07-plots-tables.md` / `.pdf` | Graphics, tables, accessibility | `GF_plot()`, `GF_table()`, `GF_plot_alt_text()`, `GF_save_plot()` |
| 08 | `cheatsheet-08-workflow.md` / `.pdf` | The complete workflow | the workflow functions |

The exported functions appear in at least one cheatsheet.
Every number is an executed value: the evidence is
`../cookbook/evidence.json` (28 executed topics; frozen examples
on sheets 01 and 03 cite cookbook topics 05 and 11) and the
Phase 4–6 reports (percentile undercoverage; blocked/factorial
coverage 0.906/0.874). No value was invented.

Declared limitations are stated on the sheets where they bite:
grouping letters use the public `ScottKnottX::SK_estimands()`
(published dev 0.4.0.9001, declared direction; sheet 04) and degrade
gracefully when ScottKnottX is absent or too old, percentile intervals undercover at small unit counts
(sheets 02/04), blocked/factorial coverage below nominal
(sheet 04), `hydrothermal_normal_bs` weak identification and no
confirmatory `Tb` x `Theta` coverage (sheet 05).

Visual inspection: all 8 PDFs compiled (1 page each); sheets 03
and 08 rendered and inspected after fixing code-block overflow
(long lines wrapped); no text lost.
