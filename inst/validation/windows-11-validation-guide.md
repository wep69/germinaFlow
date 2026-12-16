---
title: "germinaFlow — Guia de validação no Windows 11"
subtitle: "Fase 7C: instalar o R, rodar R CMD check, testes, vinhetas e o GF_report_bundle() no Windows"
author: "germinaFlow (versão lida do DESCRIPTION)"
date: "2026-12-14"
geometry: "margin=2.5cm"
fontsize: 12pt
---

# 1. Âmbito

Este guia descreve como validar o pacote R **germinaFlow** num computador
com **Windows 11**, do zero até ao relatório de resultados. O objetivo é
reproduzir no Windows o que o executor de validação
(`inst/validation/run_validation.R`, perfil `full`) faz no Linux:
`R CMD build`, `R CMD check --as-cran`, a suíte completa `testthat`,
as vinhetas e o `GF_report_bundle()` ponta a ponta.

A versão do pacote é a declarada no `DESCRIPTION` do tarball/diretório
que receber (fonte única de verdade); nos comandos abaixo ela aparece
como `<versão>` — substitua pela versão real (por exemplo
`germinaFlow_0.6.0.tar.gz`).

Tudo o que é procedimento Windows está marcado **[executar no Windows]**.
O que já foi verificado em Linux está marcado **[verificado em Linux]**.

**Resultado esperado no Windows:** `R CMD check --as-cran` com
**0 ERROR e 0 WARNING**. Os NOTEs esperados são os mesmos do Linux
(ver §7). Qualquer ERROR, WARNING ou NOTE fora desses é um achado e
deve ser registado como tal (§8).

# 2. Programas necessários

Instale, por esta ordem, com o instalador padrão (aceite as opções
predefinidas salvo indicação em contrário):

1. **R 4.6.2 (ou superior)** — <https://cran.r-project.org/bin/windows/base/>.
   Escolha "64-bit". Depois de instalar, confirme no PowerShell:
   `R --version` deve mostrar 4.6.x.
2. **Rtools 4.6** — <https://cran.r-project.org/bin/windows/Rtools/>.
   É obrigatório para instalar pacotes a partir do código-fonte
   (incluindo os motores `drcte`/`drcSeedGerm`, se não houver binário).
   Durante a instalação, marque a opção que adiciona o Rtools ao
   `PATH` do sistema.
3. **RStudio (opcional)** — <https://posit.co/download/rstudio-desktop/>.
   Útil, mas não necessário: todos os comandos deste guia correm no
   PowerShell ou no `Rgui`.
4. **Pandoc 3.7 ou superior** — <https://github.com/jgm/pandoc/releases>.
   Necessário para construir as vinhetas (`.Rmd`). Confirme com
   `pandoc --version`.
5. **TinyTeX** (para o manual PDF) — dentro do R, corra
   `install.packages("tinytex"); tinytex::install_tinytex()`.
   Alternativa: MiKTeX (<https://miktex.org/>).
6. **Git** — <https://git-scm.com/download/win> (só se for clonar o
   repositório; em alternativa, descarregue o `.tar.gz` do pacote).

**[executar no Windows]** Depois de instalar tudo, feche e reabra o
PowerShell e corra as verificações:

```powershell
R --version
pandoc --version
Rscript -e "cat(R.version.string, '\n')"
```

# 3. Obter o pacote e instalar as dependências

**[executar no Windows]** Copie o tarball validado
`germinaFlow_<versão>.tar.gz` (ou o diretório-fonte `pkg/`) para uma
pasta curta sem espaços nem acentos, por exemplo `C:\germinaFlow\`.
Caminhos com espaços (`C:\Users\Nome Com Espaço\...`) causam falhas
intermitentes no `R CMD check` e no LaTeX; evite-os.

Instale as dependências a partir do CRAN (é preciso internet):

```powershell
Rscript -e "install.packages(c('ggplot2','survival','testthat','knitr','rmarkdown','roxygen2','pkgload'), repos='https://cloud.r-project.org')"
Rscript -e "install.packages(c('drcte','drcSeedGerm'), repos='https://cloud.r-project.org')"
```

Notas sobre os `Suggests`:

- `drcte` e `drcSeedGerm` são os motores validados orquestrados por
  `GF_tte()` e `GF_hydrothermal()`. **[verificado em Linux]** Sem
  eles, essas funções degradam graciosamente e os testes/exemplos que
  os exigem são pulados (`skip_if_not_installed` / guarda
  `requireNamespace`), o que é o comportamento documentado, não um
  defeito. **Tente instalá-los primeiro** (comando acima); se
  instalarem, o check completo é mais forte. Registe qual dos dois
  casos ocorreu.
- `ScottKnottX` está em `Suggests` mas **não está no CRAN**: as letras
  de agrupamento aguardam um `SK_estimands()` público nesse pacote
  (decisão pendente do mantenedor). Não tente instalá-lo para esta
  validação; a sua ausência gera apenas o NOTE conhecido do §7 e os
  testes correspondentes ficam pulados ou declarados.

Confirme as versões instaladas e guarde a saída:

```powershell
mkdir C:\germinaFlow\check-windows
Rscript -e "ip <- installed.packages()[, c('Package','Version')]; print(ip[rownames(ip) %in% c('ggplot2','survival','drcte','drcSeedGerm','testthat','knitr','rmarkdown'), ])" > C:\germinaFlow\check-windows\00-versions.txt
```

# 4. Instalar o pacote a partir do código-fonte

**[executar no Windows]** A partir do tarball (crie a biblioteca antes,
se ela não existir):

```powershell
mkdir C:\germinaFlow\Rlib
R CMD INSTALL --library=C:\germinaFlow\Rlib C:\germinaFlow\germinaFlow_<versão>.tar.gz
```

Ou a partir do diretório-fonte (a pasta que contém o `DESCRIPTION`):

```powershell
cd C:\germinaFlow\pkg
R CMD INSTALL --library=C:\germinaFlow\Rlib .
```

O `R CMD INSTALL` deve terminar sem erro. Se falhar com
`files ... missing from 'Collate' field`, o `DESCRIPTION` está
inconsistente — registe o erro exato e pare aqui (é um defeito
bloqueante, não um problema do Windows).

# 5. R CMD build e R CMD check

**[executar no Windows]** Num PowerShell, na pasta `C:\germinaFlow`:

```powershell
cd C:\germinaFlow\check-windows
R CMD build C:\germinaFlow\pkg
Get-FileHash .\germinaFlow_<versão>.tar.gz -Algorithm SHA256
```

Registe o SHA-256. Depois, o check (a etapa principal; demora vários
minutos porque reconstrói as 12 vinhetas e corre os exemplos e os
testes):

```powershell
$env:LC_ALL="C.utf8"
R CMD check --as-cran .\germinaFlow_<versão>.tar.gz
```

**Notas sobre as variáveis de ambiente:**

- `LC_ALL=C.utf8` evita um WARNING espúrio de locale no Linux; no
  Windows o locale é gerido de outra forma e a variável é inócua —
  pode defini-la na mesma, para manter o procedimento idêntico, ou
  omiti-la e registar a escolha.
- Não defina `_R_CHECK_FORCE_SUGGESTS_=false` por rotina: os
  `Suggests` que faltam (`ScottKnottX`, e `drcte`/`drcSeedGerm` se não
  instalarem) geram o NOTE conhecido do §7, não um ERROR. Só use a
  variável se o check der ERROR exclusivamente por Suggests ausentes,
  e registe-o.

No fim, o `R CMD check` imprime uma linha `Status:`. Copie-a
literalmente para o relatório. O resultado esperado é:

```text
Status: 0 ERROR, 0 WARNING, 3 NOTEs
```

Guarde o log completo: ele fica em
`C:\germinaFlow\check-windows\germinaFlow.Rcheck\00check.log`.
Um número de NOTEs diferente não é automaticamente um problema:
compare cada NOTE com a lista do §7 e registe os que sobram.

# 6. Suíte testthat, exemplos e GF_report_bundle()

**[executar no Windows]** O `R CMD check` já corre os testes e os
exemplos, mas corra a suíte diretamente para obter a contagem detalhada
(útil se o check falhar antes dos testes):

```powershell
Rscript -e ".libPaths(c('C:/germinaFlow/Rlib', .libPaths())); library(testthat); library(germinaFlow); test_dir('C:/germinaFlow/pkg/tests/testthat', reporter='summary')"
```

Resultado esperado **[verificado em Linux, a confirmar no Windows]**:
**0 falhas**. Na Fase 6 (0.5.0) eram 613 asserções, 0 falhas e
4 warnings esperados (contexto `seeds` diagnóstico, 2 do motor
hidrotermal, warning de paleta com >8 séries); a Fase 7 acrescenta
`test-GF_report_bundle.R` (59 expectativas, 0 falhas) e os warnings
conhecidos de células com poucas unidades e de contraste degenerado
(`b` comum). Um warning adicional `timedatectl` pode aparecer no
Linux sem systemd; no Windows não se aplica. Testes que exigem
`drcte`/`drcSeedGerm` ficam pulados se esses pacotes não estiverem
instalados — registe quantos.

Verifique também os exemplos do `GF_report_bundle()`:

```powershell
Rscript -e ".libPaths(c('C:/germinaFlow/Rlib', .libPaths())); example('GF_report_bundle', package='germinaFlow')"
```

Os três exemplos (ecológico/dormência com índices, agronômico com
`GF_tte()` + `GF_compare()` — guardado por `requireNamespace("drcte")`
— e diagnóstico de poder) devem correr sem erro e escrever os três
ficheiros HTML em `tempdir()`. **[verificado em Linux]** Tempo total
dos três exemplos: 16,2 s; tamanhos gerados: ecológico 311.499 bytes,
agronômico 475.190 bytes, diagnóstico 9.210 bytes (os tamanhos podem
variar ligeiramente com a versão do ggplot2; a ordem de grandeza e as
secções é que importam).

Verificação numérica rápida (valores congelados, §12.2):

```powershell
Rscript C:\germinaFlow\pkg\inst\validation\run_validation.R --profile smoke --pkg C:\germinaFlow\pkg --logdir C:\germinaFlow\check-windows\logs
```

O resumo deve terminar sem FAIL (MISSING/MANUAL registados não são
passes).

# 7. Os NOTEs esperados (e o que NÃO é esperado)

Estes NOTEs são conhecidos, justificados e iguais no Linux
**[verificado em Linux, Fase 6 em 0.5.0: 0 ERROR / 0 WARNING /
3 NOTEs]**:

1. **CRAN incoming / New submission** — o pacote ainda não foi
   submetido ao CRAN; `ScottKnottX` em `Suggests` não está no CRAN e
   a URL do repositório pode devolver 404 enquanto ele não existir.
2. **README/NEWS sem pandoc** — se o pandoc não estiver no `PATH` do
   check, a renderização de README/NEWS é pulada com NOTE. Com o
   pandoc do §2 instalado e no `PATH`, este NOTE pode desaparecer —
   registe-o, é melhor do que o esperado.
3. **Exemplos lentos (> 5 s)** — `GF_hydrothermal`, `GF_power`,
   `GF_tte`, `GF_compare`, `GF_plot` e `GF_report_bundle` têm exemplos
   acima de 5 s por desenho (três exemplos executados por função,
   motores reais). É um NOTE de tempo, não de correção.

**Não esperado:** qualquer ERROR ou WARNING; NOTEs sobre ficheiros em
falta, `Collate` incompleto, documentação `.Rd` com problemas
(`checkRd`), exemplos que falham, vinhetas que não constroem, ou URLs
inválidas fora das acima. Cada NOTE fora da lista é um achado: copie o
texto exato do log para o relatório.

# 8. Critérios de aprovação (W-01 a W-08)

| ID | Critério | Como verificar |
|---|---|---|
| W-01 | R 4.6.2+ e Rtools instalados; `R --version` e `pandoc --version` respondem | §2 |
| W-02 | Dependências instaladas; versões registadas em `00-versions.txt`; caso `drcte`/`drcSeedGerm` registado | §3 |
| W-03 | `R CMD INSTALL` termina sem erro | §4 |
| W-04 | `R CMD build` gera o tarball com SHA-256 registado | §5 |
| W-05 | `R CMD check --as-cran`: 0 ERROR, 0 WARNING; NOTEs só os do §7 | §5, §7 |
| W-06 | testthat: 0 falhas; warnings só os conhecidos; pulados só por Suggests ausentes | §6 |
| W-07 | Exemplos de `GF_report_bundle()` correm e escrevem 3 HTML; executor smoke sem FAIL | §6 |
| W-08 | Evidências enviadas no formato do §9, com a linha `Status:` literal | §9 |

A validação Windows é **aprovada** quando W-01 a W-08 passam, ou
quando as falhas são NOTEs explicados no §7. Um ERROR ou WARNING não
explicado reprova a validação até ser corrigido e repetido. As
limitações declaradas do pacote (letras de agrupamento pendentes do
`SK_estimands()` público; padrão de IC percentil→t pendente de
decisão) **não** são falhas desta validação: devem aparecer declaradas
no HTML do `GF_report_bundle()`, e é isso que se verifica.

# 9. Formato de envio das evidências

**[executar no Windows]** Envie um `.zip` com:

- `00-versions.txt` — versões dos pacotes instalados (§3).
- `00check.log` — log completo do `R CMD check`
  (`germinaFlow.Rcheck\00check.log`).
- A linha `Status:` copiada literalmente, e o SHA-256 do tarball.
- A saída do `test_dir()`, do `example('GF_report_bundle')` e do
  resumo do executor smoke (§6).
- Uma tabela W-01 a W-08 com PASS/FAIL e, para cada FAIL, o texto
  exato do erro.
- A versão do Windows (`winver`), do R (`R.version.string`) e do
  Rtools, e se `drcte`/`drcSeedGerm` instalaram ou não.

Nomeie o ficheiro
`germinaFlow-<versão>-validacao-windows-11-AAAA-MM-DD.zip` e indique a
data da corrida. Guarde também uma cópia local em
`C:\germinaFlow\check-windows\`.

# 10. Diagnóstico de falhas comuns

| Sintoma | Causa provável | Ação |
|---|---|---|
| `R` não é reconhecido no PowerShell | R fora do `PATH` | Reinstale o R marcando "Add to PATH", ou use o caminho completo `C:\Program Files\R\R-4.6.2\bin\R.exe` |
| `R CMD check` falha: `pdflatex not found` | LaTeX ausente | Instale o TinyTeX (§2, passo 5) e repita |
| `R CMD check` falha: vinheta não constrói | Pandoc ausente ou velho | Instale o Pandoc 3.7+ (§2, passo 4) e confirme o `PATH` |
| `installation of package 'drcte' had non-zero exit status` | Rtools ausente ou fora do `PATH` | Instale o Rtools 4.6 com a opção de `PATH` (§2, passo 2); se persistir, registe e prossiga sem o motor (testes pulados) |
| `files ... missing from 'Collate' field` | `DESCRIPTION` inconsistente | Defeito bloqueante: registe e pare (§4) |
| Check dá ERROR só por Suggests ausentes | `ScottKnottX`/`drcte` em falta | Defina `_R_CHECK_FORCE_SUGGESTS_=false` e repita, registando o caso (§5) |
| `cannot open file '...germinaFlow.Rcheck\00check.log'` | Pasta de check removida | O log está em `germinaFlow.Rcheck\` dentro da pasta de trabalho; não apague antes de copiar |
| Teste falha só no Windows (caminhos) | Caminho com espaços ou acentos | Mova o pacote para `C:\germinaFlow\` (§3) e repita |
| `timedatectl` ou erros de `systemd` | Não se aplica ao Windows | Ignore: é um aviso ambiental do Linux |
| Exemplos lentos (`GF_tte`/`GF_hydrothermal`) | Bootstrap dos motores reais | Esperado (NOTE do §7); se um exemplo demorar mais de 5 minutos, registe o tempo e pare |
| HTML do bundle sem figuras | `figures = FALSE` ou falha registada | Verifique a secção "Computational failures" do HTML e registe o texto exato |
| `pandoc` devolve erro de codificação | Ficheiro `.Rmd` com BOM ou acentos mal codificados | Verifique que os `.Rmd` estão em UTF-8 sem BOM; registe o erro exato |

# 11. O que este guia não cobre

- Publicação no CRAN ou no GitHub (fora do âmbito da Fase 7C).
- Validação no macOS ou noutras distribuições Linux (o executor cobre
  o Linux; o macOS fica para trabalho futuro).
- As decisões pendentes do mantenedor (letras via `SK_estimands()`;
  migração do padrão percentil→t): o guia verifica que estão
  declaradas, não que foram tomadas.
- A auditoria visual das figuras (Fase 6, feita no Linux): se gerar
  figuras no Windows, compare visualmente uma amostra com as figuras
  de referência e registe divergências.

# 12. Exemplo de saída esperada

Use estes blocos como referência ao comparar a sua corrida. Os valores
numéricos são os valores congelados de referência, medidos no Linux
**[verificado em Linux]**; no Windows devem ser idênticos dentro das
tolerâncias indicadas, porque os motores e os dados (semente fixa) são
os mesmos.

## 12.1 Linha `Status:` do `R CMD check`

```text
Status: 0 ERROR, 0 WARNING, 3 NOTEs
```

Se der `0 ERROR, 0 WARNING, 2 NOTEs` (por exemplo, pandoc no `PATH`
elimina o NOTE de README/NEWS), registe-o: é melhor do que o esperado.
Se der 4 NOTEs, liste o NOTE extra — pode ser um aviso novo do R 4.6.x
no Windows.

## 12.2 Valores numéricos de referência (verdade conhecida, semente 11)

Ensaio simulado: A com d = 0,60 e mediana 4 dias, B com d = 0,90 e
mediana 7 dias, 8 unidades × 50 sementes, 12 dias.

```text
grp A: 61.25   B: 83.25
tte d A: 0.6153  B: 0.8923   e A: 4.049  B: 7.049
bootstrap B.used: 49
```

Estes valores vêm de `GF_table()` e são verificados pelo executor
(`smoke-r`). Se divergirem mais de 0,01 (grp) ou 0,001 (d/e), pare e
registe: é uma divergência numérica real, não arredondamento.

## 12.3 Resumo esperado do `test_dir()`

```text
[ FAIL 0 | WARN <conhecidos> | SKIP <só Suggests ausentes> | PASS ... ]
```

Os WARN esperados são os do §6; os SKIP são os testes que exigem
`drcte`/`drcSeedGerm` quando esses pacotes não estão instalados. Se os
dois motores instalarem no Windows, os SKIP caem e o PASS sobe em
conformidade — registe qual dos dois casos ocorreu.

## 12.4 `GF_report_bundle()` ponta a ponta

```r
f <- GF_report_bundle(data = gf, preflight = GF_preflight(gf),
                      indices = idx, tte = fit, compare = cmp,
                      file = "C:/germinaFlow/relatorio.html",
                      overwrite = TRUE)
file.exists(f)  # TRUE
attr(f, "failures")  # character(0)
```

O HTML gerado deve conter as secções "Metadata", "Declared
experimental design", uma secção por análise com "Consolidated table"
e figura embutida (`data:image/png;base64,`) com "Alt text:", "Known
limitations" (letras e padrão de IC declarados como pendentes),
"Raw data" a dizer que os dados brutos **não** estão incluídos,
"Computational failures: None." e "Reproducibility" com o
`sessionInfo()`. Não deve conter referências externas (`src="http` ou
`href="http`) nem os dados brutos, que só entram com
`include.raw = TRUE` e `raw.data`. Sem `overwrite = TRUE`, uma segunda
chamada para o mesmo ficheiro deve dar erro ("Output file already
exists") — é a proteção contra sobrescrita, não um defeito.

## 12.5 Checklist final antes de enviar

- [ ] `00-versions.txt` guardado (§3).
- [ ] `00check.log` copiado (§5).
- [ ] Linha `Status:` literal no relatório (§9).
- [ ] SHA-256 do tarball registado (§5).
- [ ] Tabela W-01 a W-08 preenchida (§8).
- [ ] Caso de `drcte`/`drcSeedGerm` registado (§3).
- [ ] Data da corrida e versões do Windows/R/Rtools indicadas (§9).
