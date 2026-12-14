BCMP_SELECTION_FIELDS <- c(
  "selected_k",
  "n_domains",
  "mixing_status",
  "n_evaluated_domains",
  "n_residual_domains",
  "n_residual_cells",
  "residual_cell_frac"
)

BCMP_SEARCH_TRACE_FIELDS <- c(
  "iter_id",
  "phase",
  "k",
  "mixing_status",
  "n_domains",
  "n_failed_domains",
  "n_residual_domains",
  "actual_residual_cell_frac"
)

new_bcmp_selection <- function(
  selected_k,
  n_domains,
  mixing_status,
  n_evaluated_domains,
  n_residual_domains,
  n_residual_cells,
  residual_cell_frac
) {
  list(
    selected_k = selected_k,
    n_domains = n_domains,
    mixing_status = mixing_status,
    n_evaluated_domains = n_evaluated_domains,
    n_residual_domains = n_residual_domains,
    n_residual_cells = n_residual_cells,
    residual_cell_frac = residual_cell_frac
  )
}

validate_result_contract <- function(selection, search_trace) {
  if (!is.list(selection) || !identical(names(selection), BCMP_SELECTION_FIELDS)) {
    stop("`selection` must use the stable BCMP selection field order.", call. = FALSE)
  }
  if (!is.data.frame(search_trace) ||
      !identical(names(search_trace), BCMP_SEARCH_TRACE_FIELDS)) {
    stop("`search_trace` must use the stable BCMP search-trace column order.", call. = FALSE)
  }
  invisible(NULL)
}

new_embedding_result <- function(labels, selection, search_trace) {
  validate_result_contract(selection, search_trace)
  structure(
    list(
      labels = labels,
      selection = selection,
      search_trace = search_trace
    ),
    class = "EmbeddingResult"
  )
}

new_embedding_debug_result <- function(labels, selection, search_trace, debug) {
  validate_result_contract(selection, search_trace)
  structure(
    list(
      labels = labels,
      selection = selection,
      search_trace = search_trace,
      debug = debug
    ),
    class = c("EmbeddingDebugResult", "EmbeddingResult")
  )
}

new_object_result <- function(object, selection, search_trace) {
  validate_result_contract(selection, search_trace)
  structure(
    list(
      object = object,
      selection = selection,
      search_trace = search_trace
    ),
    class = "ObjectResult"
  )
}

new_object_debug_result <- function(object, selection, search_trace, debug) {
  validate_result_contract(selection, search_trace)
  structure(
    list(
      object = object,
      selection = selection,
      search_trace = search_trace,
      debug = debug
    ),
    class = c("ObjectDebugResult", "ObjectResult")
  )
}
