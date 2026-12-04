#' Fit BG/NBD Model with Time-Varying Purchase-Rate Covariates
#'
#' Fits the BG/NBD model with time-varying (or nested time-invariant) covariates
#' in the purchase-rate process (Fader, Hardie, and Huang 2020, Note #40) and
#' optional time-invariant covariates in the dropout process (Fader and Hardie
#' 2007, Note #19).
#'
#' @param transactions A `data.frame` of customer transactions containing at
#'   least customer ID and transaction time/date columns.
#' @param T_end End of the calibration period. Either a scalar `Date`/`POSIXt`,
#'   a numeric value on the period axis (or calibration length in `time_unit`s
#'   from `origin` when `transactions` uses dates), or a two-column `data.frame`
#'   with `id_col` and per-customer end times.
#' @param trans_cov Optional `data.frame` of covariates for the transaction
#'   rate process. May be:
#'   \itemize{
#'     \item Dynamic customer-specific (contains `id_col` and `period_col`),
#'     \item Dynamic shared calendar-level (contains `period_col`, no `id_col`), or
#'     \item Static / time-invariant (contains `id_col`, no `period_col`).
#'   }
#' @param trans_formula Optional one-sided formula or character vector of column
#'   names selecting covariates from `trans_cov` (intercept is always omitted).
#'   Defaults to all non-ID, non-period columns of `trans_cov`.
#' @param drop_cov Optional `data.frame` of **time-invariant** covariates for
#'   the dropout process (one row per customer with `id_col`).
#' @param drop_formula Optional one-sided formula or character vector of column
#'   names selecting covariates from `drop_cov`.
#' @param drop_param Parameterization for time-invariant dropout covariates
#'   (Fader & Hardie 2007, Note #19):
#'   \itemize{
#'     \item `"both"` (default): \eqn{a_i = a_0 \exp(\gamma_a' z_{2i})} and
#'       \eqn{b_i = b_0 \exp(\gamma_b' z_{2i})}.
#'     \item `"a_only"`: \eqn{a_i = a_0 \exp(\gamma_a' z_{2i})}, \eqn{b_i = b_0}.
#'     \item `"symmetric"`: \eqn{a_i = a_0 \exp(\gamma' z_{2i})},
#'       \eqn{b_i = b_0 \exp(-\gamma' z_{2i})}.
#'   }
#' @param id_col Name of the customer ID column (default `"Id"`).
#' @param time_col Name of the transaction time/date column (default `"Date"`).
#' @param period_col Optional name of the period/date column in dynamic
#'   `trans_cov`. Auto-detected if `NULL`.
#' @param time_unit Time unit when dates are used (`"week"`, `"day"`, `"hour"`).
#' @param origin Optional origin date/number corresponding to \eqn{t = 0}.
#' @param collapse_same_time Logical; if `TRUE` (default), exact duplicate
#'   `(id, time)` transactions are collapsed into a single event (matching
#'   `CLVTools` same-day aggregation).
#' @param start Optional named or unnamed numeric vector of starting values on
#'   the natural scale for `(r, alpha, a, b)` followed by covariate coefficients
#'   (default `c(1, 1, 1, 1, 0, ...)`).
#' @param method Optimization method passed to [stats::optim()] (default
#'   `"L-BFGS-B"`).
#' @param control List of control parameters passed to [stats::optim()].
#' @param hessian Logical; compute numerical Hessian at the MLE for standard
#'   errors (default `TRUE`).
#'
#' @return An S3 object of class `c("bgnbd_ratecov", "bgnbdcov")`.
#' @export
bgnbd_ratecov <- function(transactions,
                          T_end,
                          trans_cov = NULL,
                          trans_formula = NULL,
                          drop_cov = NULL,
                          drop_formula = NULL,
                          drop_param = c("both", "a_only", "symmetric"),
                          id_col = "Id",
                          time_col = "Date",
                          period_col = NULL,
                          time_unit = "week",
                          origin = NULL,
                          collapse_same_time = TRUE,
                          start = NULL,
                          method = "L-BFGS-B",
                          control = list(maxit = 2000),
                          hessian = TRUE) {
  cl <- match.call()
  drop_param <- match.arg(drop_param)

  prep <- .prep_ratecov_data(
    transactions = transactions,
    T_end = T_end,
    trans_cov = trans_cov,
    trans_formula = trans_formula,
    drop_cov = drop_cov,
    drop_formula = drop_formula,
    id_col = id_col,
    time_col = time_col,
    period_col = period_col,
    time_unit = time_unit,
    origin = origin,
    collapse_same_time = collapse_same_time
  )

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)
  n_drop_par <- if (K_drop == 0L) 0L else if (drop_param == "both") 2L * K_drop else K_drop

  par_names <- c("r", "alpha", "a", "b")
  if (K_trans > 0L) {
    par_names <- c(par_names, paste0("trans.", prep$trans_names))
  }
  if (K_drop > 0L) {
    if (drop_param == "both") {
      par_names <- c(par_names,
                     paste0("drop_a.", prep$drop_names),
                     paste0("drop_b.", prep$drop_names))
    } else {
      par_names <- c(par_names, paste0("drop.", prep$drop_names))
    }
  }
  n_par <- length(par_names)

  if (is.null(start)) {
    start_unconstrained <- c(log(c(1, 1, 1, 1)), rep(0, K_trans + n_drop_par))
  } else {
    if (length(start) != n_par) {
      stop("`start` must have length ", n_par, " (got ", length(start), ").",
           call. = FALSE)
    }
    if (any(start[1:4] <= 0)) {
      stop("First four starting values (r, alpha, a, b) must be strictly positive.",
           call. = FALSE)
    }
    start_unconstrained <- start
    start_unconstrained[1:4] <- log(start[1:4])
  }
  names(start_unconstrained) <- par_names

  if (is.null(control$fnscale)) {
    control$fnscale <- prep$N
  }

  opt_args <- list(
    par = start_unconstrained,
    fn = .bgnbd_ratecov_negll,
    prep = prep,
    drop_param = drop_param,
    method = method,
    control = control,
    hessian = hessian
  )
  if (method == "L-BFGS-B") {
    opt_args$lower <- rep(-18, n_par)
    opt_args$upper <- rep(18, n_par)
  }
  opt <- do.call(stats::optim, opt_args)

  # Back-transform base parameters to natural scale; delta-method vcov
  par_unconstrained <- opt$par
  names(par_unconstrained) <- par_names

  coefs <- par_unconstrained
  coefs[1:4] <- exp(par_unconstrained[1:4])
  names(coefs) <- par_names

  vcov_unconstrained <- NULL
  vcov_nat <- NULL
  if (isTRUE(hessian) && !is.null(opt$hessian)) {
    vcov_unconstrained <- tryCatch(solve(opt$hessian), error = function(e) NULL)
    if (!is.null(vcov_unconstrained)) {
      dimnames(vcov_unconstrained) <- list(par_names, par_names)
      # Delta method Jacobian J = diag(r, alpha, a, b, 1, ..., 1)
      jac <- rep(1, n_par)
      jac[1:4] <- coefs[1:4]
      vcov_nat <- (jac %o% jac) * vcov_unconstrained
      dimnames(vcov_nat) <- list(par_names, par_names)
    }
  }

  ll_ind <- .bgnbd_ratecov_ll_ind(par_unconstrained, prep, drop_param = drop_param)

  structure(
    list(
      call = cl,
      coefficients = coefs,
      par_unconstrained = par_unconstrained,
      vcov = vcov_nat,
      vcov_unconstrained = vcov_unconstrained,
      loglik = -opt$value,
      loglik_ind = ll_ind,
      nobs = prep$N,
      npar = n_par,
      convergence = opt$convergence,
      message = opt$message,
      counts = opt$counts,
      drop_param = drop_param,
      trans_mode = prep$trans_mode,
      trans_names = prep$trans_names,
      drop_names = prep$drop_names,
      prep = prep
    ),
    class = c("bgnbd_ratecov", "bgnbdcov")
  )
}

#' Simulate Data from the BG/NBD Purchase-Rate Covariate Model
#'
#' Exact NHPP time-rescaling simulator for [bgnbd_ratecov()] (Note #40 + Note #19).
#'
#' @param n Number of customers to simulate.
#' @param T_end End of observation period (integer number of periods, e.g. 52).
#' @param r,alpha Gamma shape and rate parameters for baseline purchase rate
#'   \eqn{\lambda_0}.
#' @param a,b Beta baseline parameters for dropout probability \eqn{p}.
#' @param beta_trans Optional numeric vector of transaction-rate covariate effects.
#' @param trans_cov Optional `data.frame` of transaction covariates:
#'   \itemize{
#'     \item Shared calendar covariates (`period` 1..`T_end` + covariate columns),
#'     \item Customer-specific dynamic covariates (`Id`, `period`, covariate columns), or
#'     \item Customer-specific static covariates (`Id`, covariate columns).
#'   }
#' @param gamma_a,gamma_b Optional numeric vectors of time-invariant dropout
#'   covariate effects on \eqn{a_i = a \exp(\gamma_a' z_{2i})} and
#'   \eqn{b_i = b \exp(\gamma_b' z_{2i})}.
#' @param drop_cov Optional `data.frame` of customer-level dropout covariates
#'   (`Id` + covariate columns).
#' @param t0 Numeric vector of length 1 or `n` giving each customer's initial
#'   acquisition time in `[0, T_end)`. Default `0`.
#' @param id_col Name of ID column (default `"Id"`).
#' @param period_col Name of period column for dynamic covariates (default `"period"`).
#'
#' @return A list with `transactions` (`Id`, `time`), `T_end`, `trans_cov`,
#'   `drop_cov`, and `latent` (`Id`, `lambda0`, `p`, `x`, `alive`).
#' @export
sim_bgnbd_ratecov <- function(n,
                              T_end,
                              r,
                              alpha,
                              a,
                              b,
                              beta_trans = NULL,
                              trans_cov = NULL,
                              gamma_a = NULL,
                              gamma_b = NULL,
                              drop_cov = NULL,
                              t0 = 0,
                              id_col = "Id",
                              period_col = "period") {
  ids <- as.character(seq_len(n))
  if (length(t0) == 1L) t0 <- rep(as.numeric(t0), n)
  if (length(t0) != n) stop("`t0` must have length 1 or `n`.", call. = FALSE)
  M <- as.integer(ceiling(T_end))

  # Latent lambda0
  lambda0 <- stats::rgamma(n, shape = r, rate = alpha)

  # Latent p (with optional static dropout covariates)
  a_i <- rep(a, n)
  b_i <- rep(b, n)
  if (!is.null(drop_cov)) {
    dc <- as.data.frame(drop_cov)
    dc[[id_col]] <- as.character(dc[[id_col]])
    m_id <- match(ids, dc[[id_col]])
    Z_d <- as.matrix(dc[m_id, setdiff(names(dc), id_col), drop = FALSE])
    if (!is.null(gamma_a)) a_i <- a * exp(as.numeric(Z_d %*% gamma_a))
    if (!is.null(gamma_b)) b_i <- b * exp(as.numeric(Z_d %*% gamma_b))
  }
  p_i <- stats::rbeta(n, shape1 = a_i, shape2 = b_i)

  # Transaction rate path A_i(1..M)
  mode <- "none"
  A_shared <- NULL
  A_static <- NULL
  A_cust_mat <- NULL
  if (!is.null(trans_cov) && !is.null(beta_trans) && length(beta_trans) > 0L) {
    tc <- as.data.frame(trans_cov)
    has_p <- period_col %in% names(tc)
    has_id <- id_col %in% names(tc)
    cov_cols <- setdiff(names(tc), c(id_col, period_col))
    if (!has_p) {
      mode <- "static"
      tc[[id_col]] <- as.character(tc[[id_col]])
      Z_s <- as.matrix(tc[match(ids, tc[[id_col]]), cov_cols, drop = FALSE])
      A_static <- exp(as.numeric(Z_s %*% beta_trans))
    } else if (!has_id) {
      mode <- "shared"
      tc <- tc[order(tc[[period_col]]), , drop = FALSE]
      Z_c <- as.matrix(tc[, cov_cols, drop = FALSE])
      A_shared <- exp(as.numeric(Z_c %*% beta_trans))
    } else {
      mode <- "cust_dyn"
      tc[[id_col]] <- as.character(tc[[id_col]])
      c_ord <- match(tc[[id_col]], ids)
      tc <- tc[order(c_ord, tc[[period_col]]), , drop = FALSE]
      Z_cd <- as.matrix(tc[, cov_cols, drop = FALSE])
      A_all <- exp(as.numeric(Z_cd %*% beta_trans))
      # Matrix M x n (column i is customer i's A(1..M))
      A_cust_mat <- matrix(A_all, nrow = M, ncol = n)
    }
  }

  # Helper: C(t) and C^{-1}(u) for piecewise-constant A of length M
  eval_C <- function(t, A, cs) {
    f <- as.integer(floor(t))
    frac <- t - f
    if (frac == 0) cs[f + 1L] else cs[f + 1L] + frac * A[f + 1L]
  }
  inv_C <- function(u, A, cs) {
    # Find largest k (1..M) with cs[k] <= u
    k <- findInterval(u, cs, rightmost.closed = TRUE)
    k <- min(max(k, 1L), length(A))
    (k - 1) + (u - cs[k]) / A[k]
  }

  if (mode == "shared") {
    cs_shared <- c(0, cumsum(A_shared))
  }

  tx_ids <- character(0L)
  tx_times <- numeric(0L)
  x_out <- integer(n)
  alive_out <- logical(n)

  for (i in seq_len(n)) {
    t_vec <- t0[i]
    alive <- TRUE

    if (mode == "none" || mode == "static") {
      rate <- if (mode == "none") lambda0[i] else lambda0[i] * A_static[i]
      t_cur <- t0[i]
      repeat {
        dt <- stats::rexp(1L, rate = rate)
        if (t_cur + dt > T_end) break
        t_cur <- t_cur + dt
        t_vec <- c(t_vec, t_cur)
        if (stats::runif(1L) < p_i[i]) {
          alive <- FALSE
          break
        }
      }
    } else {
      A_i <- if (mode == "shared") A_shared else A_cust_mat[, i]
      cs_i <- if (mode == "shared") cs_shared else c(0, cumsum(A_i))
      u0 <- eval_C(t0[i], A_i, cs_i)
      u_max <- eval_C(T_end, A_i, cs_i)
      u_cur <- u0
      repeat {
        du <- stats::rexp(1L, rate = lambda0[i])
        if (u_cur + du > u_max) break
        u_cur <- u_cur + du
        t_vec <- c(t_vec, inv_C(u_cur, A_i, cs_i))
        if (stats::runif(1L) < p_i[i]) {
          alive <- FALSE
          break
        }
      }
    }

    tx_ids <- c(tx_ids, rep(ids[i], length(t_vec)))
    tx_times <- c(tx_times, t_vec)
    x_out[i] <- length(t_vec) - 1L
    alive_out[i] <- alive
  }

  transactions <- data.frame(Id = tx_ids, time = tx_times, stringsAsFactors = FALSE)
  names(transactions)[1L] <- id_col

  list(
    transactions = transactions,
    T_end = T_end,
    trans_cov = trans_cov,
    drop_cov = drop_cov,
    latent = data.frame(
      Id = ids,
      lambda0 = lambda0,
      p = p_i,
      x = x_out,
      alive = alive_out,
      stringsAsFactors = FALSE
    )
  )
}
