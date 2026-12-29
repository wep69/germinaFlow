#!/usr/bin/env Rscript
# germinaFlow - protocolo leve de busca/prova ggplot2 4.x --------------------
#
# Objetivo: verificar, sem a suite completa, que o germinaFlow instalado
# funciona com ggplot2 4.x (a serie em que o objeto ggplot passou a ser
# S7 e varias APIs antigas foram removidas/depreciadas). Duas partes:
#
#   1. Busca estatica (opcional, --pkg=<dir>): procura nos R/*.R padroes
#      conhecidos por quebrar/avisar no ggplot2 >= 3.4/4.0
#      (aes_string, ..density.., fun.y/fun.ymin, guide = FALSE,
#      show.legend = NA, element_line/rect(size=), geom_line(size=) etc.).
#      E' uma busca textual: ocorrencias sao listadas para inspecao,
#      nao sao por si so FAIL (podem estar em comentarios/exemplos).
#   2. Prova em tempo de execucao: constroi figuras GF_plot() de todas
#      as classes baratas (data cumulative/partial, preflight, indices,
#      curve, tte_diag, compare, bootstrap, vigor, power) e, se os
#      motores Suggests existirem, tte (drcte). Para cada figura:
#      inherits "ggplot", ggplot_build() sem erro, alt text presente,
#      renderizacao real via GF_save_plot() (PNG) e ggplot2::ggsave()
#      (PDF), e editabilidade (p + geom_hline()). Qualquer warning de
#      depreciacao do ggplot2 e' FAIL; outros warnings sao registados.
#      Hydrothermal fica fora do perfil leve (--hydrothermal para incluir;
#      exige drcte + drcSeedGerm e e' o ajuste mais lento).
#
# Uso:
#   Rscript check_ggplot2_4x.R [--pkg=/caminho/do/pacote] [--hydrothermal]
#                              [--outdir=/caminho]   (default: tempdir())
#
# Codigos de saida: 0 = PASS; 1 = FAIL; 2 = MISSING (ggplot2 ausente ou
# < 4.0, ou germinaFlow nao instalado - a prova nao pode correr; nao e'
# defeito do pacote). Motores Suggests ausentes geram SKIP registado,
# nunca PASS fingido.
#
# Nao escreve nada fora de --outdir. Semente fixa; dados simulados com
# verdade conhecida (A d=0.60/mediana 4; B d=0.90/mediana 7).

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^--", name, "="), "", hit[1L]) else default
}
pkg.dir   <- opt("pkg", NULL)
outdir    <- opt("outdir", file.path(tempdir(), "gf-ggplot2-4x"))
do.hydro  <- "--hydrothermal" %in% args
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

results <- list()
note <- function(id, status, detail = "") {
  results[[id]] <<- list(status = status, detail = detail)
  cat(sprintf("[%s] %s: %s\n", status, id, detail))
}
finish <- function() {
  st <- vapply(results, `[[`, "", "status")
  cat(sprintf("\nResumo: %d PASS, %d FAIL, %d SKIP, %d MISSING\n",
              sum(st == "PASS"), sum(st == "FAIL"),
              sum(st == "SKIP"), sum(st == "MISSING")))
  quit(status = if (any(st == "FAIL")) 1L
                else if (any(st == "MISSING")) 2L else 0L)
}

cat("germinaFlow - prova ggplot2 4.x\n")
cat("R        :", R.version.string, "\n")
cat("outdir   :", outdir, "\n\n")

## ---- pre-condicoes -------------------------------------------------------
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  note("ggplot2-presente", "MISSING", "ggplot2 nao instalado.")
  finish()
}
gg.ver <- packageVersion("ggplot2")
cat("ggplot2  :", as.character(gg.ver), "\n")
if (gg.ver < "4.0.0") {
  note("ggplot2-4x", "MISSING",
       sprintf("ggplot2 %s < 4.0.0; instale a serie 4.x para esta prova.",
               gg.ver))
  finish()
}
note("ggplot2-4x", "PASS", sprintf("ggplot2 %s", gg.ver))

if (!requireNamespace("germinaFlow", quietly = TRUE)) {
  note("germinaFlow-presente", "MISSING",
       "germinaFlow nao instalado na biblioteca ativa.")
  finish()
}
suppressMessages(library(germinaFlow))
cat("germinaFlow:", as.character(packageVersion("germinaFlow")),
    "em", find.package("germinaFlow"), "\n\n")

## ---- 1. busca estatica (opcional) ----------------------------------------
if (!is.null(pkg.dir)) {
  rfiles <- sort(list.files(file.path(pkg.dir, "R"), pattern = "[.]R$",
                            full.names = TRUE))
  patterns <- c(
    "aes_string"            = "aes_string\\s*\\(",
    "dotdot-stat"           = "\\.\\.[a-z]+\\.\\.",
    "fun.y/fun.ymin"        = "fun\\.(y|ymin|ymax)\\s*=",
    "guide=FALSE"           = "guide\\s*=\\s*FALSE",
    "show.legend=NA"        = "show\\.legend\\s*=\\s*NA",
    "element_*(size=)"      = "element_(line|rect)\\([^)]*\\bsize\\s*=",
    "geom_line/errorbar/col(size=)" =
      "geom_(line|errorbar|col|step|vline|hline)\\([^)]*\\bsize\\s*=")
  hits <- character()
  for (f in rfiles) {
    x <- readLines(f, warn = FALSE)
    code <- sub("^\\s*#'.*$", "", x)          # ignora roxygen
    for (nm in names(patterns)) {
      w <- grep(patterns[[nm]], code)
      if (length(w))
        hits <- c(hits, sprintf("%s:%d [%s] %s", basename(f), w, nm,
                                trimws(x[w])))
    }
  }
  if (length(hits)) {
    cat("Ocorrencias da busca estatica (inspecionar; nao e' FAIL):\n")
    cat(paste0("  ", hits, collapse = "\n"), "\n")
    note("busca-estatica", "PASS",
         sprintf("%d ocorrencia(s) listada(s) para inspecao em %d arquivos R.",
                 length(hits), length(rfiles)))
  } else {
    note("busca-estatica", "PASS",
         sprintf("0 ocorrencias dos padroes 4.x em %d arquivos R.",
                 length(rfiles)))
  }
} else {
  note("busca-estatica", "SKIP", "sem --pkg=<dir>; busca nao executada.")
}

## ---- 2. prova em tempo de execucao ---------------------------------------
## Captura warnings/mensagens; depreciacao do ggplot2 => FAIL.
probe <- function(id, expr) {
  warns <- character(); msgs <- character()
  val <- tryCatch(
    withCallingHandlers(
      expr,
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }),
    error = function(e) e)
  if (inherits(val, "error")) {
    note(id, "FAIL", paste("erro:", conditionMessage(val)))
    return(invisible(NULL))
  }
  dep <- grep("deprecat|linewidth|size.*instead", warns,
              ignore.case = TRUE, value = TRUE)
  if (length(dep)) {
    note(id, "FAIL", paste("warning de depreciacao:",
                           paste(dep, collapse = " | ")))
    return(invisible(val))
  }
  extra <- if (length(warns))
    paste0(" [warnings nao-depreciacao: ",
           paste(unique(warns), collapse = " | "), "]") else ""
  attr(val, "gf_probe_extra") <- extra
  invisible(val)
}

check_plot <- function(id, p) {
  if (is.null(p)) return(invisible(NULL))   # probe() ja registou FAIL
  extra <- attr(p, "gf_probe_extra"); if (is.null(extra)) extra <- ""
  problems <- character()
  if (!inherits(p, "ggplot"))
    problems <- c(problems, sprintf("classe nao-ggplot: %s",
                                    paste(class(p), collapse = "/")))
  built <- tryCatch(ggplot2::ggplot_build(p), error = function(e) e)
  if (inherits(built, "error"))
    problems <- c(problems, paste("ggplot_build:", conditionMessage(built)))
  alt <- tryCatch(GF_plot_alt_text(p), error = function(e) e)
  if (inherits(alt, "error") || !is.character(alt) ||
      length(alt) != 1L || !nzchar(alt))
    problems <- c(problems, "alt text ausente/vazio")
  png <- file.path(outdir, paste0(id, ".png"))
  saved <- probe(paste0(id, "-save"), GF_save_plot(p, png, dpi = 150))
  if (is.null(saved) || !file.exists(png) || file.size(png) == 0)
    problems <- c(problems, "GF_save_plot(PNG) nao gerou arquivo")
  if (!file.exists(sub("[.]png$", ".alt.txt", png)))
    problems <- c(problems, "sidecar .alt.txt ausente")
  pdf <- file.path(outdir, paste0(id, ".pdf"))
  g <- probe(paste0(id, "-ggsave-pdf"),
             ggplot2::ggsave(pdf, p, width = 7, height = 5))
  if (is.null(g) || !file.exists(pdf) || file.size(pdf) == 0)
    problems <- c(problems, "ggsave(PDF) nao gerou arquivo")
  ed <- probe(paste0(id, "-editavel"),
              ggplot2::ggplot_build(p + ggplot2::geom_hline(yintercept = 0)))
  if (is.null(ed)) problems <- c(problems, "p + geom_hline() falhou")
  ## os sub-probes de save/ggsave/editavel registam o seu proprio PASS/FAIL
  ## apenas quando falham; aqui consolidamos num unico veredicto por figura.
  for (sub in paste0(id, c("-save", "-ggsave-pdf", "-editavel")))
    if (!is.null(results[[sub]]) && results[[sub]]$status != "FAIL")
      results[[sub]] <<- NULL
  if (length(problems)) {
    note(id, "FAIL", paste(problems, collapse = "; "))
  } else {
    note(id, "PASS",
         sprintf("ggplot (%s), %d camada(s), alt text %d caracteres, PNG+PDF renderizados%s",
                 paste(class(p), collapse = "/"), length(p$layers),
                 nchar(alt), extra))
  }
  invisible(p)
}

## dados simulados, verdade conhecida, semente fixa
sim <- function(seed = 11, d = c(A = 0.60, B = 0.90),
                med = c(A = 4, B = 7), units = 8, seeds = 50, days = 12) {
  set.seed(seed)
  do.call(rbind, lapply(names(d), function(tr)
    do.call(rbind, lapply(seq_len(units), function(u) {
      g <- rbinom(1, seeds, d[[tr]])
      tt <- ceiling(rlnorm(g, log(med[[tr]]), 0.35))
      data.frame(unit_id = paste(tr, u, sep = "-"), treatment = tr,
                 time = seq_len(days),
                 count = tabulate(tt[tt <= days], nbins = days),
                 n_seeds = seeds)
    }))))
}
gf <- probe("dados", GF_data(sim(), design = ~ treatment))
if (is.null(gf)) finish()

check_plot("plot-data-cumulative", probe("plot-data-cumulative-build",
                                         GF_plot(gf, type = "cumulative")))
check_plot("plot-data-partial",    probe("plot-data-partial-build",
                                         GF_plot(gf, type = "partial")))
pf <- probe("preflight", GF_preflight(gf))
if (!is.null(pf))
  check_plot("plot-preflight", probe("plot-preflight-build", GF_plot(pf)))
idx <- probe("indices", GF_indices(gf, B = 99, seed = 1))
if (!is.null(idx)) {
  check_plot("plot-indices", probe("plot-indices-build", GF_plot(idx)))
  check_plot("plot-indices-curves",
             probe("plot-indices-curves-build",
                   GF_plot(idx, type = "curves")))
  cmp <- probe("compare", GF_compare(idx))
  if (!is.null(cmp))
    check_plot("plot-compare", probe("plot-compare-build", GF_plot(cmp)))
}
cur <- probe("curve", GF_curve(gf, B = 19, seed = 1))
if (!is.null(cur))
  check_plot("plot-curve", probe("plot-curve-build", GF_plot(cur)))
diag <- probe("tte-diag", GF_tte_diag(gf))
if (!is.null(diag))
  check_plot("plot-tte-diag", probe("plot-tte-diag-build", GF_plot(diag)))
boot <- if (!is.null(idx))
  probe("bootstrap", GF_bootstrap(idx, context = "units", B = 49, seed = 1,
                                  estimands = c("grp", "mgt")))
if (!is.null(boot))
  check_plot("plot-bootstrap", probe("plot-bootstrap-build", GF_plot(boot)))

set.seed(7)
seedlings <- do.call(rbind, lapply(c("lotA", "lotB"), function(lot) {
  n <- 40
  total <- rlnorm(n, log(if (lot == "lotA") 12 else 9), 0.2)
  data.frame(unit_id = paste(lot, rep(1:4, each = 10), sep = "-"),
             lot = lot, shoot = total * 0.45, root = total * 0.55)
}))
vig <- probe("vigor", GF_vigor(seedlings, design = ~ lot, B = 99, seed = 2))
if (!is.null(vig))
  check_plot("plot-vigor", probe("plot-vigor-build", GF_plot(vig)))

pow <- probe("power", GF_power(d = 0.9, e = 4.5, b = 3.5, ratio_e = 0.75,
                               estimand = "e", units_per_cell = c(4, 8),
                               seeds_per_unit = 25, duration = 10,
                               method = "unit_t", NREP = 50, seed = 2))
if (!is.null(pow))
  check_plot("plot-power", probe("plot-power-build", GF_plot(pow)))

if (requireNamespace("drcte", quietly = TRUE)) {
  tte <- probe("tte", GF_tte(gf, B = 19, seed = 1))
  if (!is.null(tte)) {
    check_plot("plot-tte-curves",
               probe("plot-tte-curves-build", GF_plot(tte, type = "curves")))
    check_plot("plot-tte-estimands",
               probe("plot-tte-estimands-build",
                     GF_plot(tte, type = "estimands")))
  }
} else {
  note("plot-tte", "SKIP", "drcte (Suggests) ausente; figura tte nao provada.")
}

if (do.hydro) {
  if (requireNamespace("drcte", quietly = TRUE) &&
      requireNamespace("drcSeedGerm", quietly = TRUE)) {
    set.seed(20261215)
    eco <- do.call(rbind, lapply(c(0, -0.4, -0.8, -1.2), function(psi)
      do.call(rbind, lapply(1:4, function(u) {
        d <- 0.85 * (1 - exp(-(psi + 1.4) / 0.3)); e <- 1.5 / (psi + 1.4)
        uu <- runif(25)
        tt <- ifelse(uu < d, e * (uu / (d - uu))^(1 / 3), Inf)
        data.frame(unit_id = paste(psi, u, sep = "-"),
                   treatment = factor(psi), psi = psi, time = 1:14,
                   count = tabulate(ceiling(tt[tt <= 14]), nbins = 14),
                   n_seeds = 25)
      }))))
    hydro <- probe("hydrothermal",
                   GF_hydrothermal(GF_data(eco, design = ~ treatment),
                                   model = "hydrotime", B = 19, seed = 1))
    if (!is.null(hydro))
      check_plot("plot-hydrothermal",
                 probe("plot-hydrothermal-build", GF_plot(hydro)))
  } else {
    note("plot-hydrothermal", "SKIP",
         "drcte/drcSeedGerm (Suggests) ausentes.")
  }
} else {
  note("plot-hydrothermal", "SKIP",
       "fora do perfil leve; use --hydrothermal.")
}

cat("\nFiguras renderizadas em:", outdir, "\n")
print(sessionInfo())
finish()
