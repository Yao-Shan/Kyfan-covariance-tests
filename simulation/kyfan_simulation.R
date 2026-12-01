# Simulate fixed-order Ky-Fan tests for Tables 1-3.
# Edit parameters below; paths are relative to the project root.
params <- list(
  mode = "rerun", # Use "archived" to display saved results.
  profile = "manuscript",
  R = 1000, # Repetitions per scenario.
  B = 1000, # Permutations per test.
  alpha = 0.05,
  seed = 20260925,
  workers = 1,
  resume = TRUE, # Resume a matching run.
  output_root = "results/tables",
  reference_csv = "", # Optional reference CSV.
  reference_rate_column = "rejection_rate",
  reference_R = 1000 # Reference repetition count.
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
result <- slads_entry("tables", params, .slads_entry_file)
