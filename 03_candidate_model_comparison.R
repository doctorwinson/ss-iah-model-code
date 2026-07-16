# Candidate-model comparison entry point.
# The public repository uses one self-contained reproducibility script so that
# all outputs are generated from the same code path.
.script_dir <- function() {
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(files) > 0) return(dirname(normalizePath(tail(files, 1)[[1]])))
  normalizePath(getwd())
}
source(file.path(.script_dir(), "run_reproducible_analysis_public.R"))
