# Locked last-sodium model entry point.
# Running this file reproduces the model selection, refitting, and locked model.
.script_dir <- function() {
  files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  if (length(files) > 0) return(dirname(normalizePath(tail(files, 1)[[1]])))
  normalizePath(getwd())
}
source(file.path(.script_dir(), "run_reproducible_analysis_public.R"))
