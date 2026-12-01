# Run with Rscript tests/test_runner_inputs.R; uses only base R.
local({
  files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
  }, character(1))
  files <- files[nzchar(files)]
  input <- if (length(files)) tail(files, 1L) else {
    arg <- grep("^--file=", commandArgs(), value = TRUE)
    if (!length(arg)) stop("Run this test with source() or Rscript.")
    sub("^--file=", "", arg[1L])
  }
  if (!file.exists(input) && file.exists(basename(input))) input <- basename(input)
  root <- dirname(dirname(normalizePath(input, mustWork = TRUE)))
  env <- new.env(parent = globalenv())
  sys.source(file.path(root, "R", "load_workflow.R"), env)
  env$slads_load_workflow("tables",
    file.path(root, "simulation", "kyfan_simulation.R"), envir = env)
  scratch <- tempfile("kyfan-runner-inputs-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  grid <- env$slads_grid("smoke")[1L, , drop = FALSE]
  grid$p <- 5L
  grid$m <- 8L
  grid$scenario <- "p5_m8_C1_N-N"
  defaults <- list(grid = grid, R = 2L, B = 19L, alpha = 0.05, seed = 42L,
    workers = 1L, checkpoint_every = 1L, resume = TRUE)
  invalid <- list(
    list(alpha = c(0.05, 0.10)), list(alpha = NA_real_), list(alpha = 1),
    list(seed = c(42L, 43L)), list(seed = -1L), list(seed = Inf),
    list(R = c(1L, 2L)), list(R = 0L), list(R = 1.5), list(R = NA_real_),
    list(B = c(19L, 39L)), list(B = 18L), list(B = Inf),
    list(workers = c(1L, 2L)), list(workers = 0L),
    list(checkpoint_every = 0L), list(checkpoint_every = 1.5),
    list(resume = NA), list(resume = c(TRUE, FALSE))
  )
  for (i in seq_along(invalid)) {
    bad <- invalid[[i]]
    destination <- file.path(scratch, paste0("invalid_", i))
    args <- modifyList(defaults, c(bad, list(output_root = destination)))
    error <- tryCatch(do.call(env$slads_run, args), error = identity)
    stopifnot(inherits(error, "error"),
      grepl(names(bad), conditionMessage(error), fixed = TRUE),
      !file.exists(destination))
  }
  for (bad in list("", NA_character_, c("a", "b"))) {
    error <- tryCatch(do.call(env$slads_run,
      c(defaults, list(output_root = bad))), error = identity)
    stopifnot(inherits(error, "error"),
      grepl("output_root", conditionMessage(error), fixed = TRUE))
  }
  run <- do.call(env$slads_run,
    c(defaults, list(output_root = file.path(scratch, "valid"))))
  stopifnot(nrow(run$raw) == 4L, nrow(run$summary) == 2L,
    !anyDuplicated(paste(run$summary$scenario, run$summary$method)),
    all(run$summary$alpha == 0.05), all(run$raw$status == "ok"),
    all(run$raw$data_seed == vapply(run$raw$replicate,
      function(r) env$slads_seed(42L, grid$scenario, r, "data"), integer(1))))
  cat("PASS: 22 invalid inputs rejected before output; small valid run completed.\n")
})
