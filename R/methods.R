# Shared S3 methods for bgnbdcov model objects

#' @export
coef.bgnbdcov <- function(object, ...) {
  object$coefficients
}

#' @export
vcov.bgnbdcov <- function(object, ...) {
  if (is.null(object$vcov)) {
    warning("Variance-covariance matrix is not available (Hessian was not computed or was singular).",
            call. = FALSE)
  }
  object$vcov
}

#' @export
logLik.bgnbdcov <- function(object, ...) {
  val <- object$loglik
  attr(val, "df") <- object$npar
  attr(val, "nobs") <- object$nobs
  class(val) <- "logLik"
  val
}

#' @export
print.bgnbdcov <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Model: ", class(x)[1L], " (N = ", x$nobs, " customers)\n", sep = "")
  cat("Log-likelihood: ", formatC(x$loglik, format = "f", digits = 4L),
      " (df = ", x$npar, ", AIC = ", formatC(stats::AIC(x), format = "f", digits = 2L),
      ")\n", sep = "")
  if (x$convergence != 0L) {
    cat("WARNING: Optimizer did not converge (code = ", x$convergence, ").\n", sep = "")
  }
  cat("\nCoefficients:\n")
  print.default(format(stats::coef(x), digits = digits), print.gap = 2L, quote = FALSE)
  cat("\n")
  invisible(x)
}

#' @export
summary.bgnbdcov <- function(object, ...) {
  est <- stats::coef(object)
  se <- if (!is.null(object$vcov)) sqrt(pmax(diag(object$vcov), 0)) else rep(NA_real_, length(est))
  zval <- est / se
  pval <- 2 * stats::pnorm(-abs(zval))

  # For strictly positive base parameters (first 4), z-test against 0 is less meaningful,
  # but we report Estimate and Std. Error cleanly and z/p for covariate coefficients.
  tab <- cbind(
    Estimate = est,
    `Std. Error` = se,
    `z value` = zval,
    `Pr(>|z|)` = pval
  )
  tab[1:4, c("z value", "Pr(>|z|)")] <- NA_real_

  structure(
    list(
      call = object$call,
      model = class(object)[1L],
      coefficients = tab,
      loglik = object$loglik,
      aic = stats::AIC(object),
      bic = stats::BIC(object),
      nobs = object$nobs,
      npar = object$npar,
      convergence = object$convergence,
      trans_mode = object$trans_mode,
      drop_mode = object$drop_mode,
      drop_param = object$drop_param
    ),
    class = "summary.bgnbdcov"
  )
}

#' @export
print.summary.bgnbdcov <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\nCall:\n", paste(deparse(x$call), sep = "\n", collapse = "\n"), "\n\n", sep = "")
  cat("Model: ", x$model, " (N = ", x$nobs, " customers)\n", sep = "")
  if (!is.null(x$trans_mode)) {
    cat("Transaction covariates: ", x$trans_mode, "\n", sep = "")
  }
  if (!is.null(x$drop_mode)) {
    cat("Dropout covariates: ", x$drop_mode, "\n", sep = "")
  }
  if (!is.null(x$drop_param)) {
    cat("Dropout parameterization: ", x$drop_param, "\n", sep = "")
  }
  cat("Log-likelihood: ", formatC(x$loglik, format = "f", digits = 4L),
      " | AIC: ", formatC(x$aic, format = "f", digits = 2L),
      " | BIC: ", formatC(x$bic, format = "f", digits = 2L), "\n", sep = "")
  if (x$convergence != 0L) {
    cat("WARNING: Optimizer did not converge (code = ", x$convergence, ").\n", sep = "")
  }
  cat("\nCoefficients:\n")
  stats::printCoefmat(x$coefficients, digits = digits, na.print = "",
                      signif.stars = TRUE, has.Pvalue = TRUE)
  cat("\n")
  invisible(x)
}
