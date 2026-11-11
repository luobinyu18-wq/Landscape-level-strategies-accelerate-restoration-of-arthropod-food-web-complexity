

extract_parameter_draws <- function(fit, variables = "^b_", regex = TRUE) {
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("The posterior package is required.", call. = FALSE)
  }
  if (!is.character(variables) || !length(variables) ||
      anyNA(variables) || any(!nzchar(variables))) {
    stop("variables must be a nonempty character vector of names or patterns.",
         call. = FALSE)
  }
  if (!is.logical(regex) || length(regex) != 1L || is.na(regex)) {
    stop("regex must be TRUE or FALSE.", call. = FALSE)
  }
  if (inherits(fit, "brmsfit") && !requireNamespace("brms", quietly = TRUE)) {
    stop("The brms package is required to read a brmsfit object.", call. = FALSE)
  }

  draws <- posterior::as_draws_df(fit, variable = variables, regex = regex)
  parameter_names <- setdiff(names(draws), c(".chain", ".iteration", ".draw"))

  
  
  
  if (regex) {
    selected <- parameter_names[vapply(parameter_names, function(name) {
      any(vapply(variables, function(pattern) grepl(pattern, name), logical(1)))
    }, logical(1))]
  } else {
    missing <- setdiff(variables, parameter_names)
    if (length(missing)) {
      stop("Requested parameters are absent: ", paste(missing, collapse = ", "),
           call. = FALSE)
    }
    selected <- parameter_names[parameter_names %in% variables]
  }
  if (!length(selected)) {
    stop("No model parameters matched the requested selection.", call. = FALSE)
  }
  if (!nrow(draws)) {
    stop("The posterior contains no draws.", call. = FALSE)
  }

  
  result <- as.data.frame(lapply(selected, function(name) draws[[name]]),
                          optional = TRUE, check.names = FALSE)
  names(result) <- selected
  stopifnot(nrow(result) == nrow(draws),
            !any(c(".chain", ".iteration", ".draw") %in% names(result)))
  result
}
