---
title: "germinaFlow — Guia de validação no macOS"
subtitle: "Instalar o R, rodar R CMD check, testes, vinhetas, prova ggplot2 4.x e o GF_report_bundle() no macOS"
author: "germinaFlow (versão lida do DESCRIPTION)"
date: "2026-12-28"
geometry: "margin=2.5cm"
fontsize: 12pt
---

# 1. Âmbito

Este guia descreve como validar o pacote R **germinaFlow** num
**Mac** (Apple Silicon ou Intel), do zero até ao relatório de
resultados. É o par macOS do `windows-11-validation-guide.md` e do
`linux-validation-guide.md`, com os mesmos critérios de aprovação.

**Estado: MANUAL / por executar.** Ao contrário dos guias Windows
(executado pelo mantenedor) e Linux (ambiente de desenvolvimento), este
guia ainda **não foi executado num Mac**. Os comandos seguem a
documentação oficial do CRAN para macOS; qualquer desvio encontrado na
primeira execução deve ser registado e incorporado aqui. Até lá, a
validação macOS conta como pendente registada, nunca como PASS.

A versão do pacote é a declarada no `DESCRIPTION` do tarball/diretório
que receber (fonte única de verdade); nos comandos abaixo ela aparece
como `<versão>`.

**Resultado esperado:** `R CMD check --as-cran` com **0 ERROR e
0 WARNING**. Os NOTEs esperados estão no §7.

# 2. Programas necessários

1. **R 4.6.2 (ou superior)** — instalador oficial para macOS em
   <https://cran.r-project.org/bin/macosx/>. Escolha a variante da sua
   arquitetura: **arm64** (Apple Silicon, M1 ou posterior) ou
   **x86_64** (Intel). Não misture: um R arm64 com binários x86_64 (ou
   vice-versa) gera erros de arquitetura difíceis de diagnosticar.
   Confirme no Terminal: `R --version` e
   `Rscript -e "cat(R.version$arch, '\n')"` (`aarch64` ou `x86_64`).
2. **Xcode Command Line Tools** — necessárias para compilar pacotes a
   partir do código-fonte: `xcode-select --install`. Para os motores
   `drcte`/`drcSeedGerm`, se não houver binário CRAN para a sua
   arquitetura/versão de R, a instalação compila a partir da fonte e
   pode ainda pedir o **gfortran** indicado na página do CRAN para
   macOS (ferramentas em <https://cran.r-project.org/bin/macosx/tools/>).
3. **Pandoc 3.7 ou superior** — instalador em
   <https://github.com/jgm/pandoc/releases> (ou `brew install pandoc`
   se usar Homebrew). Necessário para as vinhetas. Confirme com
   `pandoc --version`. Nota: o RStudio traz um pandoc próprio, mas o
   `R CMD check` no Terminal usa o do `PATH` — confirme no Terminal.
4. **TinyTeX** (para o manual PDF) — dentro do R:
   `install.packages("tinytex"); tinytex::install_tinytex()`.
   Alternativa: MacTeX (<https://tug.org/mactex/>). Sem TeX, o manual
   PDF fica registado como MISSING, nunca como PASS.
5. **Git** (opcional) — vem com as Command Line Tools; só se for clonar
   o repositório.

```bash
R --version
pandoc --version
Rscript -e "cat(R.version.string, R.version\$arch, '\n')"
sw_vers
```

# 3. Obter o pacote e instalar as dependências

**[executar no Mac]** Copie o tarball validado
`germinaFlow_<versão>.tar.gz` (ou o diretório-fonte `pkg/`) para uma
pasta sem espaços nem acentos, por exemplo `~/germinaFlow/`. Caminhos
com espaços causam falhas intermitentes no `R CMD check` e no LaTeX.
Instale as dependências a partir do CRAN (é preciso internet; com
binários macOS disponíveis, a instalação é rápida e não compila):

```bash
mkdir -p ~/germinaFlow/check-macos ~/germinaFlow/Rlib
Rscript -e "install.packages(c('ggplot2','survival','testthat','knitr','rmarkdown','roxygen2','pkgload'), repos='https://cloud.r-project.org')"
Rscript -e "install.packages(c('drcte','drcSeedGerm'), repos='https://cloud.r-project.org')"
```

Notas sobre os `Suggests`:

- `drcte` e `drcSeedGerm` são os motores validados orquestrados por
  `GF_tte()` e `GF_hydrothermal()`. Se não houver binário para a sua
  combinação arquitetura/R, a instalação compila da fonte (precisa do
  §2.2). Sem eles, essas funções degradam graciosamente e os
  testes/exemplos que os exigem são pulados — comportamento
  documentado, não defeito. Tente instalá-los primeiro; registe qual
  dos dois casos ocorreu (binário, fonte, ou falhou — com o erro).
- `ScottKnottX` está em `Suggests` mas **não está no CRAN**: as letras
  de agrupamento aguardam um `SK_estimands()` público nesse pacote.
  Não tente instalá-lo para esta validação; a sua ausência gera apenas
  o NOTE conhecido do §7.
- Para a prova do §6 é preciso **ggplot2 4.x**; registe a versão
  instalada. Se o binário CRAN ainda servir 3.x para a sua versão de R,
  a prova sai MISSING (código 2) — registe, não force compilação só
  para isso sem registar a decisão.

Guarde as versões:

```bash
Rscript -e "ip <- installed.packages()[, c('Package','Version')]; print(ip[rownames(ip) %in% c('ggplot2','survival','drcte','drcSeedGerm','testthat','knitr','rmarkdown'), ])" > ~/germinaFlow/check-macos/00-versions.txt
```

# 4. Instalar o pacote a partir do código-fonte

**[executar no Mac]** Numa biblioteca própria:

```bash
R CMD INSTALL --library=~/germinaFlow/Rlib ~/germinaFlow/germinaFlow_<versão>.tar.gz
# ou, do diretório-fonte:
R CMD INSTALL --library=~/germinaFlow/Rlib ~/germinaFlow/pkg
```

O pacote é R puro (sem código compilado próprio), por isso a instalação
não deve pedir compilador. Se falhar com
`files ... missing from 'Collate' field`, o `DESCRIPTION` está
inconsistente — registe o erro exato e pare aqui (defeito bloqueante,
não problema do macOS).

# 5. R CMD build e R CMD check

**[executar no Mac]**

```bash
cd ~/germinaFlow/check-macos
R CMD build ~/germinaFlow/pkg
shasum -a 256 germinaFlow_<versão>.tar.gz | tee 01-tarball-sha256.txt
R CMD check --as-cran germinaFlow_<versão>.tar.gz
```

Notas:

- Não defina `_R_CHECK_FORCE_SUGGESTS_=false` por rotina: os `Suggests`
  em falta geram o NOTE conhecido do §7, não um ERROR. Só use a
  variável se o check der ERROR exclusivamente por Suggests ausentes,
  e registe-o.
- O sistema de ficheiros do macOS é, por omissão, insensível a
  maiúsculas/minúsculas: um erro de caixa num nome de ficheiro pode
  passar aqui e falhar no Linux/CRAN. Se o check acusar ficheiros em
  falta, copie o texto exato — é um achado real.
- Diferenças de locale (UTF-8 por omissão no macOS) não devem gerar
  WARNING; se gerarem, registe o texto e o `Sys.getlocale()`.

No fim, copie literalmente a linha `Status:`. Esperado:

```text
Status: 0 ERROR, 0 WARNING, 3 NOTEs
```

Guarde o log completo (`germinaFlow.Rcheck/00check.log`). Um número de
NOTEs diferente não é automaticamente um problema: compare cada NOTE
com o §7 e registe os que sobram.

# 6. Testes, exemplos, prova ggplot2 4.x e GF_report_bundle()

**[executar no Mac]** Suíte diretamente, para a contagem detalhada:

```bash
R_LIBS=~/germinaFlow/Rlib Rscript -e "library(testthat); library(germinaFlow); test_dir('~/germinaFlow/pkg/tests/testthat', reporter='summary')"
```

Resultado esperado: **0 falhas**; warnings apenas os conhecidos
(células com poucas unidades, contraste degenerado de `b` comum,
contexto `seeds` diagnóstico, motor hidrotermal, paleta com >8
séries). O warning `timedatectl` é do Linux e não se aplica. Testes
que exigem `drcte`/`drcSeedGerm` ficam pulados se esses pacotes não
estiverem instalados — registe quantos.

Prova leve de compatibilidade com o ggplot2 4.x (busca estática +
construção/renderização PNG e PDF das figuras `GF_plot()` das 11
classes, com alt text):

```bash
R_LIBS=~/germinaFlow/Rlib Rscript ~/germinaFlow/pkg/inst/validation/check_ggplot2_4x.R \
  --pkg=~/germinaFlow/pkg --outdir=~/germinaFlow/check-macos/ggplot2-4x --hydrothermal
```

Códigos de saída: 0 = PASS; 1 = FAIL; 2 = MISSING (ggplot2 ausente ou
< 4.0). Sem `--hydrothermal` corre o perfil leve (figura hidrotermal
SKIP registado). Referência Linux com ggplot2 4.0.5: 16 PASS, 0 FAIL.

Verificação numérica rápida (valores congelados, semente 11 — ver o
guia Windows §12.2) e o bundle ponta a ponta:

```bash
R_LIBS=~/germinaFlow/Rlib Rscript ~/germinaFlow/pkg/inst/validation/run_validation.R \
  --profile smoke --pkg ~/germinaFlow/pkg --logdir ~/germinaFlow/check-macos/logs
R_LIBS=~/germinaFlow/Rlib Rscript -e "example('GF_report_bundle', package='germinaFlow')"
```

O resumo do executor deve terminar sem FAIL (MISSING/MANUAL registados
não são passes). Os três exemplos do bundle devem escrever os três HTML
em `tempdir()` sem erro. Como o macOS usa outro motor de fontes/
dispositivos gráficos, compare as figuras geradas visualmente com as
de referência se as tiver: diferenças de fonte são aceitáveis,
diferenças de dados/alt text não são.

Cobertura de testes (opcional, informativo): com `covr` instalado,
`covr::package_coverage("~/germinaFlow/pkg")`.

# 7. Os NOTEs esperados (e o que NÃO é esperado)

Conhecidos e justificados (iguais no Linux/Windows; Fase 6 em 0.5.0:
0 ERROR / 0 WARNING / 3 NOTEs):

1. **CRAN incoming / New submission** — pacote ainda não submetido ao
   CRAN; `ScottKnottX` em `Suggests` não está no CRAN e a URL do
   repositório pode devolver 404 enquanto ele não existir.
2. **README/NEWS sem pandoc** — se o pandoc não estiver no `PATH` do
   check (atenção ao pandoc só-do-RStudio, §2.3). Com pandoc no `PATH`
   este NOTE pode desaparecer — registe-o.
3. **Exemplos lentos (> 5 s)** — `GF_hydrothermal`, `GF_power`,
   `GF_tte`, `GF_compare`, `GF_plot` e `GF_report_bundle`, por desenho.

**Não esperado:** qualquer ERROR ou WARNING; NOTEs sobre ficheiros em
falta, `Collate` incompleto, `.Rd` com problemas, exemplos que falham,
vinhetas que não constroem, URLs inválidas fora das acima. Cada NOTE
fora da lista é um achado: copie o texto exato do log.

# 8. Critérios de aprovação (M-01 a M-09)

| ID | Critério | Como verificar |
|---|---|---|
| M-01 | R 4.6.2+ na arquitetura certa e pandoc respondem no Terminal | §2 |
| M-02 | Dependências instaladas; versões em `00-versions.txt`; caso `drcte`/`drcSeedGerm` (binário/fonte/falha) registado | §3 |
| M-03 | `R CMD INSTALL` termina sem erro | §4 |
| M-04 | `R CMD build` gera o tarball com SHA-256 registado | §5 |
| M-05 | `R CMD check --as-cran`: 0 ERROR, 0 WARNING; NOTEs só os do §7 | §5, §7 |
| M-06 | testthat: 0 falhas; warnings só os conhecidos; pulados só por Suggests ausentes | §6 |
| M-07 | `check_ggplot2_4x.R` sai com código 0 (ou 2/MISSING registado se ggplot2 < 4.0) | §6 |
| M-08 | Exemplos de `GF_report_bundle()` correm e escrevem 3 HTML; executor smoke sem FAIL | §6 |
| M-09 | Evidências enviadas no formato do §9, com a linha `Status:` literal | §9 |

A validação macOS é **aprovada** quando M-01 a M-09 passam num Mac
real, ou quando as falhas são NOTEs explicados no §7. Até essa
execução, o estado é **MANUAL/pendente**. As limitações declaradas do
pacote (letras de agrupamento pendentes do `SK_estimands()` público;
padrão de IC percentil→t pendente de decisão) **não** são falhas desta
validação.

# 9. Formato de envio das evidências

Envie, numa pasta ou ZIP `check-macos/`:

- `00-versions.txt` e `01-tarball-sha256.txt`;
- `germinaFlow.Rcheck/00check.log` completo, com a linha `Status:`;
- saída da suíte testthat (passadas/falhas/pulados);
- saída completa do `check_ggplot2_4x.R` e o seu código de saída;
- logs do executor smoke (`logs/`);
- `sw_vers`, modelo/arquitetura do Mac (`uname -m`) e
  `sessionInfo()` de uma sessão com o pacote carregado;
- qualquer desvio deste guia, registado por escrito (é a primeira
  execução: os desvios melhoram o guia).

# 10. Diagnóstico de falhas comuns

- **`library not loaded ... incompatible architecture`:** binário da
  arquitetura errada (§2.1). Reinstale o pacote afetado com o R da
  arquitetura certa; não misture bibliotecas entre R arm64 e x86_64.
- **Compilação falha por falta de compilador/gfortran:** instale as
  Command Line Tools e, se preciso, as ferramentas do CRAN (§2.2);
  registe o erro exato antes de repetir.
- **Vinhetas não constroem:** confirme `pandoc --version` no Terminal
  (o pandoc do RStudio não conta para o `R CMD check` no Terminal).
- **Manual PDF não constrói:** sem TeX é MISSING registado; com
  TinyTeX/MacTeX, copie o erro de `germinaFlow-manual.log`.
- **ggplot2 < 4.0:** a prova do §6 sai com código 2 (MISSING). Registe;
  nunca a registe como PASS.
- **Gatekeeper/quarentena em ficheiros descarregados:** se o macOS
  bloquear um binário, registe a mensagem; não desative proteções do
  sistema para esta validação.

# 11. O que este guia não cobre

Validação no Windows 11 e no Linux (guias próprios), submissão ao
CRAN, e decisões pendentes do mantenedor (letras `SK_estimands`,
padrão percentil→t, CI/renv). Este guia também não autoriza ligar CI
nem publicar releases: isso é decisão separada, registada à parte.
