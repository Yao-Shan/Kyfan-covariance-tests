# Compare Ky-Fan (k = 1, 3), LC, CLX, CZZW, and WZZ under H0.
# Edit parameters below; paths are relative to the project root.
params <- list(
  profile = "manuscript",
  R = 1000, # Repetitions per scenario.
  B = 1000, # Permutations or multiplier draws per test.
  alpha = 0.05,
  seed = 20260925,
  workers = 7, # Parallel workers (1-7).
  resume = TRUE, # Resume a matching run.
  checkpoint_every = 10, # Repetitions between checkpoints.
  output_root = "results/comparison"
)

# Locate this script when run with Rscript or source().
.slads_entry_file <- local({
  files <- vapply(sys.frames(), function(frame) {
    if (is.null(frame$ofile)) "" else as.character(frame$ofile)[1L]
  }, character(1))
  files <- files[nzchar(files)]
  if (length(files)) tail(files, 1L) else {
    arg <- grep("^--file=", commandArgs(), value = TRUE)
    if (!length(arg)) stop("Run this script with source() or Rscript.")
    sub("^--file=", "", arg[1L])
  }
})
# Support source(..., chdir = TRUE).
if (!file.exists(.slads_entry_file) && file.exists(basename(.slads_entry_file))) {
  .slads_entry_file <- basename(.slads_entry_file)
}
.slads_entry_file <- normalizePath(.slads_entry_file, winslash = "/", mustWork = TRUE)
source(file.path(dirname(.slads_entry_file), "..", "R", "entrypoint.R"), local = TRUE)
result <- slads_entry("comparison", params, .slads_entry_file)
