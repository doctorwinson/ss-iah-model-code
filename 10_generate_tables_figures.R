# Table and figure generation entry point.
# The sourced script saves aggregate manuscript tables and high-resolution figures.
.script_dir <- function() {
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(files) > 0) return(dirname(normalizePath(tail(files, 1)[[1]])))
  normalizePath(getwd())
}
source(file.path(.script_dir(), "run_reproducible_analysis_public.R"))
