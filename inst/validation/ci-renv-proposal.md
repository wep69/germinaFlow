# germinaFlow — Proposta de CI e renv (registada, NÃO ligada)

Data: 2026-12-28 · Estado: **proposta para decisão do mantenedor**.
Nada aqui foi ligado: não existe `.github/workflows/` criado por esta
proposta, nenhum `renv.lock` foi gerado, e nenhuma ação externa foi
executada. Ligar CI, gerar o lockfile e publicar são aprovações
separadas, como as restantes fases.

## 1. Porquê

Hoje a validação multiplataforma depende de execuções manuais guiadas
(`windows-11-validation-guide.md`, `linux-validation-guide.md`,
`macos-validation-guide.md`) e do executor local
(`run_validation.R`, perfis static/smoke/full). Isso apanha regressões
tarde e só nas máquinas disponíveis. Um CI mínimo daria, a cada push:

- `R CMD check --as-cran` em Linux, Windows e macOS, com a linha
  `Status:` comparável à dos guias (0 ERROR / 0 WARNING; NOTEs só os
  conhecidos);
- a prova leve `check_ggplot2_4x.R` contra o ggplot2 corrente (4.x) —
  é a dependência com maior risco de quebra silenciosa de figuras;
- registo versionado de versões (R, ggplot2, motores Suggests) por
  corrida, em vez de evidência avulsa.

O `renv` responde a outra pergunta — reprodutibilidade do ambiente de
desenvolvimento/validação (versões exatas das dependências) — e não
substitui o CI nem entra no tarball do pacote.

## 2. Proposta de CI (GitHub Actions, r-lib/actions)

Matriz proposta (mínima, para não gerar ruído nem custo):

| Job | SO | R | Objetivo |
|---|---|---|---|
| check-linux | ubuntu-latest | release | check completo + prova ggplot2 4.x |
| check-windows | windows-latest | release | par do guia Windows 11 (L/M/W-05) |
| check-macos | macos-latest (arm64) | release | primeira cobertura macOS automatizada |
| check-oldrel | ubuntu-latest | oldrel-1 | piso de compatibilidade declarado |
| (opcional) check-devel | ubuntu-latest | devel | aviso precoce, `continue-on-error: true` |

Decisões embutidas, para aprovar ou corrigir:

1. **Suggests fora do CRAN.** `ScottKnottX` não está no CRAN e
   `drcte`/`drcSeedGerm` podem não ter binário para todas as
   combinações. Sem tratamento, o check em CI dá NOTE/ERROR por
   Suggests ausentes e o sinal perde-se. Opções: (a)
   `_R_CHECK_FORCE_SUGGESTS_=false` no CI com registo explícito de
   quais Suggests estavam presentes (a degradação graciosa e os
   `skip_if_not_installed` já estão implementados e testados); ou
   (b) instalar `ScottKnottX` do GitHub (`wep69/ScottKnottX`) via
   `extra-packages` do `setup-r-dependencies`. Recomendação: começar
   com (a) + instalar `drcte`/`drcSeedGerm` do CRAN quando houver
   binário/fonte viável, e registar no log quais motores correram —
   um check verde sem motores não pode ser lido como check com motores.
2. **Pandoc e TeX.** `setup-pandoc` para as vinhetas; TinyTeX só se o
   manual PDF for critério no CI (senão, MISSING registado, como nos
   guias). Recomendação: pandoc sim, TeX não na primeira versão.
3. **Gatilhos.** `push` para a branch principal + `pull_request` +
   `workflow_dispatch` manual. Sem agendamento semanal até haver
   histórico de estabilidade.
4. **Falha = sinal, não bloqueio automático** na primeira fase: sem
   branch protection obrigatória até o mantenedor decidir. Um job
   vermelho é um achado para registar, nos termos dos guias §7/§8.
5. **Artefactos.** Guardar `00check.log`, saída do
   `check_ggplot2_4x.R` e `sessionInfo()` como artefactos da corrida
   (retenção curta), para a evidência não depender do log efémero.
6. **Cobertura (covr) e cookbook** ficam fora da primeira versão:
   são informativos/lentos (cookbook completo são dezenas de minutos)
   e entrariam como jobs manuais (`workflow_dispatch`) se aprovados.

Esboço do workflow (para revisão; **não** criar em `.github/` sem
aprovação):

```yaml
# .github/workflows/R-CMD-check.yaml  (ESBOÇO — não ligado)
on:
  push: { branches: [main, master] }
  pull_request:
  workflow_dispatch:
name: R-CMD-check
jobs:
  R-CMD-check:
    runs-on: ${{ matrix.config.os }}
    strategy:
      fail-fast: false
      matrix:
        config:
          - { os: ubuntu-latest,  r: release }
          - { os: windows-latest, r: release }
          - { os: macos-latest,   r: release }
          - { os: ubuntu-latest,  r: oldrel-1 }
    env:
      _R_CHECK_FORCE_SUGGESTS_: "false"   # ver decisão 1 acima
      LC_ALL: C.utf8
    steps:
      - uses: actions/checkout@v4
      - uses: r-lib/actions/setup-pandoc@v2
      - uses: r-lib/actions/setup-r@v2
        with: { r-version: ${{ matrix.config.r }}, use-public-rspm: true }
      - uses: r-lib/actions/setup-r-dependencies@v2
        with: { extra-packages: any::rcmdcheck, needs: check }
      - uses: r-lib/actions/check-r-package@v2
        with: { upload-snapshots: true }
      - name: Prova ggplot2 4.x (leve)
        if: matrix.config.os == 'ubuntu-latest'
        run: >
          Rscript inst/validation/check_ggplot2_4x.R
          --pkg=. --outdir=ggplot2-4x --hydrothermal
```

Notas ao esboço: versões das actions a confirmar na data de ligar;
`use-public-rspm` acelera binários no Linux/Windows; o passo da prova
ggplot2 assume o pacote instalado pelo passo anterior (confirmar a
biblioteca ativa; se não estiver, instalar antes com
`R CMD INSTALL .`). Se o ggplot2 servido for < 4.0, a prova sai com
código 2 (MISSING) — no CI isso deve ser registado como tal, não como
verde nem como vermelho do pacote; decidir se o job trata 2 como aviso.

## 3. Proposta de renv (ambiente de desenvolvimento/validação)

Estado atual: **sem renv** — não há `renv.lock`, `.Rprofile` de projeto
nem biblioteca isolada; e o `renv` nem está instalado no ambiente de
desenvolvimento atual. Proposta, por fases e só com aprovação:

1. **Âmbito:** apenas o ambiente de desenvolvimento/validação local
   (e, se um dia se quiser, um job de CI de reprodutibilidade). O
   `renv` **não** é dependência do pacote, não entra no `DESCRIPTION`
   e os seus ficheiros têm de ficar fora do tarball
   (`.Rbuildignore`: `^renv$`, `^renv\.lock$`, `^\.Rprofile$` — decisão
   de packaging, a aprovar em separado).
2. **Arranque:** `renv::init(bare = TRUE)` seguido de instalação das
   dependências de desenvolvimento (Imports + Suggests + ferramentas:
   testthat, roxygen2, pkgload, covr) e `renv::snapshot()`. Tipo de
   snapshot a decidir: `implicit` (a partir do código) tende a
   arrastar Suggests de ferramentas; para um pacote, `explicit` a
   partir do `DESCRIPTION` + lista de ferramentas é mais previsível.
3. **Motores e ScottKnottX:** o lockfile regista a origem de cada
   pacote; `ScottKnottX` viria do GitHub (commit registado), o que é
   uma vantagem de reprodutibilidade face ao estado atual — mas também
   fixa uma versão que pode ficar para trás do `SK_estimands()` que se
   aguarda. Registar a política de atualização (ex.: rever o lockfile
   a cada fase, nunca em silêncio).
4. **Riscos conhecidos:** `.Rprofile` do renv muda o comportamento de
   qualquer sessão R aberta na raiz do projeto (incluindo
   `R CMD check` corrido de lá dentro); bibliotecas isoladas por
   plataforma complicam a validação multiplataforma manual dos guias;
   e um lockfile desatualizado dá falsa sensação de reprodutibilidade.
   Mitigação: documentar no guia Linux como correr a validação com e
   sem renv ativo (`RENV_CONFIG_AUTOLOAD_ENABLED=false`).
5. **Alternativa mais leve:** sem renv, registar `sessionInfo()` +
   versões das dependências em cada relatório de validação (já é a
   prática dos guias e do executor). Se o objetivo for só rastrear
   versões, isto basta; o renv só se justifica se for preciso
   **recriar** o ambiente exato mais tarde.

Recomendação registada: CI primeiro (sinal multiplataforma contínuo),
renv só se surgir uma necessidade concreta de recriar ambientes; em
ambos os casos, ligar é decisão separada do mantenedor.

## 4. O que esta proposta não faz

Não cria `.github/workflows/`, não gera `renv.lock`, não altera
`DESCRIPTION`/`.Rbuildignore`, não instala pacotes e não liga nenhum
serviço externo. Qualquer um desses passos precisa de aprovação
expressa, com a matriz/decisões do §2 e o âmbito do §3 confirmados.
