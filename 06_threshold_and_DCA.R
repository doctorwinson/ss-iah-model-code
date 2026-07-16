# Threshold metrics and decision-curve analysis entry point.
# The sourced script prints tables and displays figures before saving outputs.
.script_dir <- function() {
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(files) > 0) return(dirname(normalizePath(tail(files, 1)[[1]])))
  normalizePath(getwd())
}
source(file.path(.script_dir(), "run_reproducible_analysis_public.R"))
