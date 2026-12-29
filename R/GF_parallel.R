## ---- internal: optional parallel replicates (Fase F) --------------------
## Design (no heavy dependency): base R `parallel` only, opt-in
## (`parallel = FALSE` is the default everywhere, so the serial path is
## the historical one and needs no backend at all). Unix-alikes use
## forked workers (`parallel::mclapply`); Windows uses a PSOCK cluster
## (`parallel::makeCluster`/`parLapply`), because fork is unavailable
## there. `future`/`mirai` are deliberately NOT required: they would add
## a Suggests/Imports burden for the same replicate map, and a user who
## already runs a future plan gets no benefit here because the map is
## internal -- the recorded backend is what actually ran.
##
## Reproducibility contract (the point of the design): replicate seeds
## are pre-generated ONCE in the master process
## (`.gf_replicate_seeds()`), and every replicate -- serial or on a
## worker -- starts with `set.seed(seeds[i])` before doing any random
## work (`.gf_map_replicates()` wraps the user function). The result of
## replicate i therefore depends only on (seed, i), never on which
## worker ran it, on chunking, or on completion order; results are
## reassembled in replicate order. Serial and parallel runs with the
## same `seed` are `identical()` in their replicate-level outputs
## (bootstrap replicates/summary; power table except the elapsed-time
## columns, which measure wall clock and legitimately differ).
## Consequence declared in NEWS: because seeds are now drawn per
## replicate instead of streaming from one RNG sequence, a given
## `seed` yields different (equally valid) replicates than in
## <= 0.6.0.9005. The per-replicate seeds are stored on the returned
## object (`$replicate_seeds`) so any single replicate can be replayed
## exactly, including when `seed = NULL` (seeds then come from the
## caller's RNG in the master and are recorded).

## Validate/normalise the public `parallel`/`workers` pair.
## `backend` is internal-only (validation scripts force "PSOCK" on Unix
## to exercise the Windows path); the public API never exposes it.
.gf_parallel_spec <- function(parallel = FALSE, workers = NULL,
                              backend = c("auto", "serial", "mclapply",
                                          "PSOCK")) {
  backend <- match.arg(backend)
  if (length(parallel) != 1L || !is.logical(parallel) || is.na(parallel))
    stop("`parallel` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(workers)) {
    if (length(workers) != 1L || is.na(workers) ||
        workers != round(workers) || workers < 1)
      stop("`workers` must be a single integer >= 1 (or NULL).",
           call. = FALSE)
    workers <- as.integer(workers)
    if (workers > 1L && !parallel)
      stop("`workers` > 1 needs `parallel = TRUE`; refusing to ",
           "silently run serially. Use parallel = TRUE, workers = ",
           workers, ", or drop `workers`.", call. = FALSE)
  }
  if (!parallel || identical(workers, 1L) || backend == "serial")
    return(list(parallel = FALSE, workers = 1L, backend = "serial"))
  if (is.null(workers)) {
    cores <- parallel::detectCores(logical = FALSE)
    if (is.na(cores) || cores < 1L)
      cores <- parallel::detectCores(logical = TRUE)
    if (is.na(cores) || cores < 1L) cores <- 1L
    ## Leave one physical core to the master/OS by default; the user
    ## can always declare more with `workers`.
    workers <- max(1L, as.integer(cores) - 1L)
  }
  if (workers == 1L)
    return(list(parallel = FALSE, workers = 1L, backend = "serial"))
  if (backend == "auto")
    backend <- if (.Platform$OS.type == "windows") "PSOCK" else "mclapply"
  list(parallel = TRUE, workers = workers, backend = backend)
}

## Pre-generate `n` distinct per-replicate seeds in the master. The
## caller seeds/guards the master RNG first (`.gf_seed_guard(seed)`);
## with `seed = NULL` the seeds are drawn from the caller's current
## RNG state and recorded on the object, so the run stays replayable.
.gf_replicate_seeds <- function(n) {
  n <- as.integer(n)
  if (n < 1L) return(integer())
  ## Distinct seeds: independent streams per replicate, no two
  ## replicates sharing a stream by construction.
  sample.int(.Machine$integer.max - 1L, n, replace = FALSE)
}

## Map `fun(i)` over replicates i = 1..length(seeds), setting
## `set.seed(seeds[i])` immediately before each call, in whichever
## process executes it. Returns a list in replicate order of
## list(value = <fun(i) result or NULL>, error = <message or NULL>):
## a failing replicate is data (bootstrap B.failed / power n_failed),
## never a crashed map. Chunking (at most 8 chunks per worker) keeps
## fork/socket overhead negligible for cheap replicates (indices)
## while still balancing uneven ones (time-to-event refits).
.gf_map_replicates <- function(seeds, fun, spec) {
  n <- length(seeds)
  if (!n) return(list())
  run_one <- function(i) {
    set.seed(seeds[i])
    tryCatch(list(value = fun(i), error = NULL),
             error = function(e) list(value = NULL,
                                      error = conditionMessage(e)))
  }
  run_chunk <- function(idx) lapply(idx, run_one)
  if (!isTRUE(spec$parallel) || spec$workers <= 1L || n == 1L)
    return(run_chunk(seq_len(n)))
  workers <- min(spec$workers, n)
  n_chunks <- min(n, workers * 8L)
  chunks <- split(seq_len(n),
                  cut(seq_len(n), breaks = n_chunks, labels = FALSE))
  pieces <- if (spec$backend == "mclapply") {
    parallel::mclapply(chunks, run_chunk, mc.cores = workers,
                       mc.set.seed = FALSE, mc.preschedule = TRUE)
  } else if (spec$backend == "PSOCK") {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    ## Fresh sessions do not inherit this session's library paths;
    ## without this a user-library install is invisible to workers
    ## (or, worse, an older system copy is found instead).
    parallel::clusterCall(cl, function(lp) .libPaths(lp), .libPaths())
    ## PSOCK workers are fresh R sessions: they must load the SAME
    ## germinaFlow version that built the closures, otherwise an old
    ## installed copy would silently compute with old code (the
    ## classic load_all()/dev-version trap). Refuse loudly instead.
    expected <- as.character(getNamespaceVersion("germinaFlow"))
    got <- parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages(
        library("germinaFlow", character.only = TRUE))
      as.character(utils::packageVersion("germinaFlow"))
    })
    if (!all(vapply(got, identical, logical(1), expected)))
      stop("Parallel PSOCK workers loaded germinaFlow ",
           paste(unique(unlist(got)), collapse = ", "),
           " but this session runs ", expected, ". Install the same ",
           "version (parallel workers cannot see a load_all() ",
           "development copy) or use parallel = FALSE.",
           call. = FALSE)
    ## Export seeds + replicate function explicitly and run a worker
    ## whose environment is the worker's global environment.
    ## Serialising the nested run_chunk closure instead loses the
    ## `fun` binding on PSOCK workers (verified empirically on
    ## R 4.6.2); the internal replicate functions are closures over
    ## function environments, which serialise by value here.
    export_env <- new.env(parent = emptyenv())
    export_env$.gf_worker_seeds <- seeds
    export_env$.gf_worker_fun <- fun
    parallel::clusterExport(
      cl, c(".gf_worker_seeds", ".gf_worker_fun"), envir = export_env)
    worker <- function(idx) lapply(idx, function(i) {
      set.seed(.gf_worker_seeds[i])
      tryCatch(list(value = .gf_worker_fun(i), error = NULL),
               error = function(e)
                 list(value = NULL, error = conditionMessage(e)))
    })
    environment(worker) <- .GlobalEnv
    parallel::parLapply(cl, chunks, worker)
  } else {
    stop("Unknown parallel backend: ", spec$backend, call. = FALSE)
  }
  ## A worker-level failure (e.g. a crashed fork) surfaces as a
  ## try-error chunk: turn its replicates into recorded failures
  ## instead of losing the whole run.
  out <- vector("list", n)
  for (ci in seq_along(chunks)) {
    piece <- pieces[[ci]]
    if (inherits(piece, "try-error") || length(piece) != length(chunks[[ci]])) {
      msg <- if (inherits(piece, "try-error"))
               as.character(piece)[1L] else "worker returned no result"
      for (i in chunks[[ci]])
        out[[i]] <- list(value = NULL,
                         error = paste0("parallel worker failure: ", msg))
    } else {
      for (j in seq_along(chunks[[ci]])) out[[chunks[[ci]][j]]] <- piece[[j]]
    }
  }
  out
}
