source(".github/scripts/common.R")

withCallingHandlers(
  loadNamespace("SummarizedExperiment"),
  warning = function(condition) stop(condition)
)
original <- getExportedValue("S4Arrays", "makeNindexFromArrayViewport")
reexport <- getExportedValue("DelayedArray", "makeNindexFromArrayViewport")
stopifnot(identical(original, reexport))
record_environment()
writeLines("Bioconductor re-exports agree; SummarizedExperiment loads without warnings.",
           file.path(output, "dependency-preflight.txt"))
