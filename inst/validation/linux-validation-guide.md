---
title: "germinaFlow — Guia de validação no Linux"
subtitle: "Instalar o R, rodar R CMD check, testes, vinhetas, prova ggplot2 4.x e o GF_report_bundle() no Linux"
author: "germinaFlow (versão lida do DESCRIPTION)"
date: "2026-12-28"
geometry: "margin=2.5cm"
fontsize: 12pt
---

# 1. Âmbito

Este guia descreve como validar o pacote R **germinaFlow** num computador
com **Linux** (Debian/Ubuntu como referência; outras distribuições com os
comandos equivalentes), do zero até ao relatório de resultados. É o par
Linux do `windows-11-validation-guide.md` e do
`macos-validation-guide.md`, com os mesmos critérios de aprovação.

A versão do pacote é a declarada no `DESCRIPTION` do tarball/diretório
que receber (fonte única de verdade); nos comandos abaixo ela aparece
como `<versão>`.

Tudo o que é procedimento está marcado **[executar no Linux]**. O que já
foi verificado no ambiente de desenvolvimento está marcado
**[verificado em Linux]**: Ubuntu 24.04.5 LTS x86_64, R 4.6.2,
ggplot2 4.0.5 (prova `check_ggplot2_4x.R`, ver §6).

**Resultado esperado:** `R CMD check --as-cran` com **0 ERROR e
0 WARNING**. Os NOTEs esperados estão no §7. Qualquer ERROR, WARNING ou
NOTE fora desses é um achado e deve ser registado como tal (§8).

# 2. Programas necessários

1. **R 4.6.2 (ou superior)** — de <https://cran.r-project.org/> (binários
   CRAN para Debian/Ubuntu em `bin/linux/`, ou o repositório da
   distribuição se trouxer 4.6.x). Confirme: `R --version`.
2. **Ferramentas de compilação** — para instalar pacotes a partir do
   código-fonte (motores `drcte`/`drcSeedGerm` e dependências):
   `sudo apt install build-essential gfortran` e as bibliotecas de
   sistema que o R pede ao compilar (tipicamente
   `libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev
   libharfbuzz-dev libfribidi-dev libfreetype6-dev libpng-dev
   libtiff5-dev libjpeg-dev`). Se um `install.packages()` falhar a
   compilar, a mensagem nomeia a biblioteca em falta.
3. **Pandoc 3.7 ou superior** — `sudo apt install pandoc` ou
   <https://github.com/jgm/pandoc/releases>. Necessário para as
   vinhetas (`.Rmd`). Confirme com `pandoc --version`.
4. **TeX** (para o manual PDF) — dentro do R:
   `install.packages("tinytex"); tinytex::install_tinytex()`, ou
   `sudo apt install texlive-latex-recommended texlive-fonts-recommended`.
   Sem TeX, o manual PDF fica registado como MISSING, nunca como PASS.
5. **Git** (opcional) — só se for clonar o repositório.

```bash
R --version
pandoc --version
Rscript -e "cat(R.version.string, '\n')"
```

# 3. Obter o pacote e instalar as dependências

**[executar no Linux]** Copie o tarball validado
`germinaFlow_<versão>.tar.gz` (ou o diretório-fonte `pkg/`) para uma
pasta de trabalho, por exemplo `~/germinaFlow/`. Instale as dependências
a partir do CRAN (é preciso internet):

```bash
mkdir -p ~/germinaFlow/check-linux ~/germinaFlow/Rlib
Rscript -e "install.packages(c('ggplot2','survival','testthat','knitr','rmarkdown','roxygen2','pkgload'), repos='https://cloud.r-project.org')"
Rscript -e "install.packages(c('drcte','drcSeedGerm'), repos='https://cloud.r-project.org')"
```

Notas sobre os `Suggests`:

- `drcte` e `drcSeedGerm` são os motores validados orquestrados por
  `GF_tte()` e `GF_hydrothermal()`. **[verificado em Linux]** Sem eles,
  essas funções degradam graciosamente e os testes/exemplos que os
  exigem são pulados — comportamento documentado, não defeito. Tente
  instalá-los primeiro; registe qual dos dois casos ocorreu.
- `ScottKnottX` está em `Suggests` mas **não está no CRAN**: as letras
  de agrupamento aguardam um `SK_estimands()` público nesse pacote.
  Não tente instalá-lo para esta validação; a sua ausência gera apenas
  o NOTE conhecido do §7.
- Para a prova do §6 é preciso **ggplot2 4.x**. Se o CRAN já servir
  4.x, o comando acima basta; registe a versão instalada.

Guarde as versões:

```bash
Rscript -e "ip <- installed.packages()[, c('Package','Version')]; print(ip[rownames(ip) %in% c('ggplot2','survival','drcte','drcSeedGerm','testthat','knitr','rmarkdown'), ])" > ~/germinaFlow/check-linux/00-versions.txt
```

# 4. Instalar o pacote a partir do código-fonte

**[executar no Linux]** Numa biblioteca própria, para não misturar com
outras instalações:

```bash
R CMD INSTALL --library=~/germinaFlow/Rlib ~/germinaFlow/germinaFlow_<versão>.tar.gz
# ou, do diretório-fonte:
R CMD INSTALL --library=~/germinaFlow/Rlib ~/germinaFlow/pkg
```

O `R CMD INSTALL` deve terminar sem erro. Se falhar com
`files ... missing from 'Collate' field`, o `DESCRIPTION` está
inconsistente — registe o erro exato e pare aqui (defeito bloqueante,
não problema do Linux).

# 5. R CMD build e R CMD check

**[executar no Linux]**

```bash
cd ~/germinaFlow/check-linux
R CMD build ~/germinaFlow/pkg
sha256sum germinaFlow_<versão>.tar.gz | tee 01-tarball-sha256.txt
LC_ALL=C.utf8 R CMD check --as-cran germinaFlow_<versão>.tar.gz
```

Notas:

- `LC_ALL=C.utf8` evita um WARNING espúrio de locale em sistemas sem
  `en_US.UTF-8` gerado. Se o seu sistema tiver o locale, pode omitir e
  registar a escolha.
- Não defina `_R_CHECK_FORCE_SUGGESTS_=false` por rotina: os `Suggests`
  em falta geram o NOTE conhecido do §7, não um ERROR. Só use a
  variável se o check der ERROR exclusivamente por Suggests ausentes,
  e registe-o.
- Um warning `timedatectl` pode aparecer em contentores/VMs sem
  systemd; é ambiental, conhecido, e não é defeito do pacote.

No fim, copie literalmente a linha `Status:`. Esperado:

```text
Status: 0 ERROR, 0 WARNING, 3 NOTEs
```

Guarde o log completo (`germinaFlow.Rcheck/00check.log`). Um número de
NOTEs diferente não é automaticamente um problema: compare cada NOTE
com o §7 e registe os que sobram.

# 6. Testes, exemplos, prova ggplot2 4.x e GF_report_bundle()

**[executar no Linux]** Suíte diretamente, para a contagem detalhada:

```bash
R_LIBS=~/germinaFlow/Rlib Rscript -e "library(testthat); library(germinaFlow); test_dir('~/germinaFlow/pkg/tests/testthat', reporter='summary')"
```

Resultado esperado: **0 falhas**; warnings apenas os conhecidos
(células com poucas unidades, contraste degenerado de `b` comum,
contexto `seeds` diagnóstico, motor hidrotermal, paleta com >8 séries,
`timedatectl` ambiental). Testes que exigem `drcte`/`drcSeedGerm` ficam
pulados se esses pacotes não estiverem instalados — registe quantos.

Prova leve de compatibilidade com o ggplot2 4.x (busca estática de
padrões removidos/depreciados + construção/renderização PNG e PDF das
figuras `GF_plot()` das 11 classes, com alt text):

```bash
R_LIBS=~/germinaFlow/Rlib Rscript ~/germinaFlow/pkg/inst/validation/check_ggplot2_4x.R \
  --pkg=~/germinaFlow/pkg --outdir=~/germinaFlow/check-linux/ggplot2-4x --hydrothermal
```

Códigos de saída: 0 = PASS; 1 = FAIL; 2 = MISSING (ggplot2 ausente ou
< 4.0). Sem `--hydrothermal` corre o perfil leve (a figura hidrotermal
fica SKIP registado). **[verificado em Linux]** Com ggplot2 4.0.5:
16 PASS, 0 FAIL, 0 warnings de depreciação.

Verificação numérica rápida (valores congelados, semente 11 — ver o
guia Windows §12.2) e o bundle ponta a ponta:

```bash
R_LIBS=~/germinaFlow/Rlib Rscript ~/germinaFlow/pkg/inst/validation/run_validation.R \
  --profile smoke --pkg ~/germinaFlow/pkg --logdir ~/germinaFlow/check-linux/logs
R_LIBS=~/germinaFlow/Rlib Rscript -e "example('GF_report_bundle', package='germinaFlow')"
```

O resumo do executor deve terminar sem FAIL (MISSING/MANUAL registados
não são passes). Os três exemplos do bundle devem escrever os três HTML
em `tempdir()` sem erro.

Cobertura de testes (opcional, informativo — não é critério de
liberação): com o pacote `covr` instalado,
`covr::package_coverage("~/germinaFlow/pkg")`. Registe a percentagem
total e por arquivo; não compare com um limiar inventado.

# 7. Os NOTEs esperados (e o que NÃO é esperado)

Conhecidos e justificados (iguais no Windows; Fase 6 em 0.5.0:
0 ERROR / 0 WARNING / 3 NOTEs):

1. **CRAN incoming / New submission** — pacote ainda não submetido ao
   CRAN; `ScottKnottX` em `Suggests` não está no CRAN e a URL do
   repositório pode devolver 404 enquanto ele não existir.
2. **README/NEWS sem pandoc** — se o pandoc não estiver no `PATH` do
   check. Com pandoc instalado este NOTE pode desaparecer — registe-o,
   é melhor do que o esperado.
3. **Exemplos lentos (> 5 s)** — `GF_hydrothermal`, `GF_power`,
   `GF_tte`, `GF_compare`, `GF_plot` e `GF_report_bundle`, por desenho
   (três exemplos executados por função, motores reais).

**Não esperado:** qualquer ERROR ou WARNING; NOTEs sobre ficheiros em
falta, `Collate` incompleto, `.Rd` com problemas, exemplos que falham,
vinhetas que não constroem, URLs inválidas fora das acima. Cada NOTE
fora da lista é um achado: copie o texto exato do log.

# 8. Critérios de aprovação (L-01 a L-09)

| ID | Critério | Como verificar |
|---|---|---|
| L-01 | R 4.6.2+ e pandoc respondem | §2 |
| L-02 | Dependências instaladas; versões em `00-versions.txt`; caso `drcte`/`drcSeedGerm` registado | §3 |
| L-03 | `R CMD INSTALL` termina sem erro | §4 |
| L-04 | `R CMD build` gera o tarball com SHA-256 registado | §5 |
| L-05 | `R CMD check --as-cran`: 0 ERROR, 0 WARNING; NOTEs só os do §7 | §5, §7 |
| L-06 | testthat: 0 falhas; warnings só os conhecidos; pulados só por Suggests ausentes | §6 |
| L-07 | `check_ggplot2_4x.R` sai com código 0 (ou 2/MISSING registado se ggplot2 < 4.0) | §6 |
| L-08 | Exemplos de `GF_report_bundle()` correm e escrevem 3 HTML; executor smoke sem FAIL | §6 |
| L-09 | Evidências enviadas no formato do §9, com a linha `Status:` literal | §9 |

A validação Linux é **aprovada** quando L-01 a L-09 passam, ou quando
as falhas são NOTEs explicados no §7. As limitações declaradas do
pacote (letras de agrupamento pendentes do `SK_estimands()` público;
padrão de IC percentil→t pendente de decisão) **não** são falhas desta
validação: devem aparecer declaradas no HTML do `GF_report_bundle()`.

# 9. Formato de envio das evidências

Envie, numa pasta ou ZIP `check-linux/`:

- `00-versions.txt` e `01-tarball-sha256.txt`;
- `germinaFlow.Rcheck/00check.log` completo, com a linha `Status:`;
- saída da suíte testthat (contagem de passadas/falhas/pulados);
- saída completa do `check_ggplot2_4x.R` e o seu código de saída;
- logs do executor smoke (`logs/`);
- distribuição e versão do Linux (`cat /etc/os-release`), arquitetura
  (`uname -m`) e `sessionInfo()` de uma sessão com o pacote carregado;
- qualquer desvio deste guia, registado por escrito.

# 10. Diagnóstico de falhas comuns

- **Compilação de dependência falha** (`fatal error: ... .h: No such
  file`): falta a biblioteca de sistema do §2; instale-a e repita só
  esse pacote.
- **`en_US.UTF-8` não existe / WARNING de locale:** use
  `LC_ALL=C.utf8` (§5) ou gere o locale (`sudo locale-gen en_US.UTF-8`).
- **`timedatectl` warning:** ambiente sem systemd; ambiental, registe e
  siga.
- **Vinhetas não constroem:** confirme `pandoc --version` no mesmo
  `PATH` do check; sem pandoc é NOTE conhecido, com pandoc é achado.
- **Manual PDF não constrói:** sem TeX é MISSING registado; com TeX,
  copie o erro do log `germinaFlow-manual.log`.
- **ggplot2 < 4.0 na biblioteca:** a prova do §6 sai com código 2
  (MISSING). Atualize o ggplot2 ou registe que a prova 4.x não correu —
  nunca a registe como PASS.

# 11. O que este guia não cobre

Validação no Windows 11 e no macOS (guias próprios), submissão ao CRAN,
e decisões pendentes do mantenedor (letras `SK_estimands`, padrão
percentil→t, CI/renv). Este guia também não autoriza ligar CI nem
publicar releases: isso é decisão separada, registada à parte.
