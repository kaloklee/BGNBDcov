# Time / period conversion and covariate design-matrix helpers

#' Convert dates or numeric times to numeric period axis
#'
#' Period k (k = 1, 2, ...) covers [k - 1, k) on the numeric time axis.
#' When input times are Date or POSIXt, `origin` is mapped to t = 0 and
#' divided by `time_unit` (default "week" = 7 days).
#'
#' @keywords internal
.to_numeric_time <- function(x, origin = NULL, time_unit = "week") {
  if (inherits(x, "Date") || inherits(x, "POSIXt")) {
    if (is.null(origin)) {
      origin <- min(x, na.rm = TRUE)
    }
    units_sec <- switch(
      tolower(time_unit),
      "day"   = 86400,
      "days"  = 86400,
      "d"     = 86400,
      "week"  = 7 * 86400,
      "weeks" = 7 * 86400,
      "w"     = 7 * 86400,
      "hour"  = 3600,
      "hours" = 3600,
      "h"     = 3600,
      stop("Unsupported `time_unit`: '", time_unit,
           "'. Use 'day', 'week', or 'hour' (or pass numeric times).", call. = FALSE)
    )
    if (inherits(x, "Date") && inherits(origin, "Date")) {
      diff_days <- as.numeric(difftime(x, origin, units = "days"))
      val <- diff_days / (units_sec / 86400)
    } else {
      val <- as.numeric(difftime(as.POSIXct(x), as.POSIXct(origin), units = "secs")) / units_sec
    }
    return(list(time = val, origin = origin, is_date = TRUE))
  }

  if (!is.numeric(x)) {
    stop("Time column must be numeric, Date, or POSIXt.", call. = FALSE)
  }
  origin_num <- if (is.null(origin)) 0 else as.numeric(origin)
  list(time = as.numeric(x) - origin_num, origin = origin_num, is_date = FALSE)
}

#' Build a no-intercept covariate design matrix from a formula or column names
#'
#' @keywords internal
.build_design_matrix <- function(df, spec, context = "covariates") {
  if (is.null(spec)) {
    return(matrix(numeric(0), nrow = nrow(df), ncol = 0L))
  }
  if (is.character(spec)) {
    missing_cols <- setdiff(spec, names(df))
    if (length(missing_cols) > 0L) {
      stop("Missing columns in ", context, ": ",
           paste(missing_cols, collapse = ", "), call. = FALSE)
    }
    if (length(spec) == 0L) {
      return(matrix(numeric(0), nrow = nrow(df), ncol = 0L))
    }
    fml <- stats::reformulate(spec, intercept = FALSE)
  } else if (inherits(spec, "formula")) {
    # Ensure no intercept (proportional hazards / cloglog baseline absorbs intercept)
    fml <- stats::update(spec, ~ . - 1)
  } else {
    stop("Covariate specification for ", context,
         " must be NULL, a character vector of column names, or a one-sided formula.",
         call. = FALSE)
  }

  mf <- stats::model.frame(fml, data = df, na.action = stats::na.fail)
  mm <- stats::model.matrix(fml, data = mf)
  # Strip any intercept column if user wrote ~ 1 + x
  ic <- colnames(mm) == "(Intercept)"
  if (any(ic)) {
    mm <- mm[, !ic, drop = FALSE]
  }
  if (any(!is.finite(mm))) {
    stop("Non-finite values found in ", context, " design matrix.", call. = FALSE)
  }
  mm
}

#' Numerically stable log(exp(a) + exp(b)) for equal-length numeric vectors
#'
#' @keywords internal
.log_sum_exp2 <- function(a, b) {
  m <- pmax(a, b)
  m + log1p(exp(-abs(a - b)))
}
