#' Fit G2G/NBD Model with Transaction-Attribute Dropout Covariates
#'
#' Fits the Gamma-cloglog ("G2G/NBD") latent attrition model with
#' transaction-specific (or nested time-invariant) covariates in the dropout
#' process (Braun, Schweidel, and Stein 2015, *JMR*) and optional time-invariant
#' covariates in the purchase-rate process (Fader and Hardie 2007, Note #19).
#'
#' @param transactions A `data.frame` of customer transactions containing
#'   customer ID, transaction time/date, and any transaction-attribute columns
#'   referenced by `drop_formula`.
#' @param T_end End of the calibration period. Either a scalar `Date`/`POSIXt`,
#'   a numeric value on the period axis (or calibration length in `time_unit`s
#'   from `origin` when `transactions` uses dates), or a two-column `data.frame`
#'   with `id_col` and per-customer end times.
#' @param drop_formula Optional one-sided formula or character vector of column
#'   names specifying covariates in the dropout process
#'   \eqn{q_{ik} = \exp(\gamma_{\text{drop}}' z_{ik})} (intercept is always
#'   omitted). Variables may come from `transactions` (transaction-specific
#'   attributes), from `drop_cov` (customer-level time-invariant covariates),
#'   or both.
#' @param drop_cov Optional `data.frame` of **time-invariant** customer-level
#'   covariates for the dropout process (one row per customer with `id_col`).
#' @param trans_cov Optional `data.frame` of **time-invariant** customer-level
#'   covariates for the purchase-rate process
#'   \eqn{a_i = a_0 \exp(-\gamma_1' z_{1i})} (one row per customer with `id_col`).
#' @param trans_formula Optional one-sided formula or character vector of column
#'   names selecting covariates from `trans_cov`.
#' @param id_col Name of the customer ID column (default `"Id"`).
#' @param time_col Name of the transaction time/date column (default `"Date"`).
#' @param time_unit Time unit when dates are used (`"week"`, `"day"`, `"hour"`).
#' @param origin Optional origin date/number corresponding to \eqn{t = 0}.
#' @param collapse_same_time Logical; if `FALSE` (default), every row in
#'   `transactions` is kept as a distinct order with its own transaction
#'   attributes. Set to `TRUE` to drop duplicate `(id, time)` rows.
#' @param start Optional numeric vector of starting values on the natural scale
#'   for `(r, a, s, b)` followed by covariate coefficients
#'   (default `c(1, 1, 1, 1, 0, ...)`).
#' @param method Optimization method passed to [stats::optim()] (default
#'   `"L-BFGS-B"`).
#' @param control List of control parameters passed to [stats::optim()].
#' @param hessian Logical; compute numerical Hessian at the MLE for standard
#'   errors (default `TRUE`).
#'
#' @return An S3 object of class `c("bgnbd_dropcov", "bgnbdcov")`.
#' @export
bgnbd_dropcov <- function(transactions,
                          T_end,
                          drop_formula = NULL,
                          drop_cov = NULL,
                          trans_cov = NULL,
                          trans_formula = NULL,
                          id_col = "Id",
                          time_col = "Date",
                          time_unit = "week",
                          origin = NULL,
                          collapse_same_time = FALSE,
                          start = NULL,
                          method = "L-BFGS-B",
                          control = list(maxit = 2000),
                          hessian = TRUE) {
  cl <- match.call()

  prep <- .prep_dropcov_data(
    transactions = transactions,
    T_end = T_end,
    drop_formula = drop_formula,
    drop_cov = drop_cov,
    trans_cov = trans_cov,
    trans_formula = trans_formula,
    id_col = id_col,
    time_col = time_col,
    time_unit = time_unit,
    origin = origin,
    collapse_same_time = collapse_same_time
  )

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)

  par_names <- c("r", "a", "s", "b")
  if (K_trans > 0L) {
    par_names <- c(par_names, paste0("trans.", prep$trans_names))
  }
  if (K_drop > 0L) {
    par_names <- c(par_names, paste0("drop.", prep$drop_names))
  }
  n_par <- length(par_names)

  if (is.null(start)) {
    start_unconstrained <- c(log(c(1, 1, 1, 1)), rep(0, K_trans + K_drop))
  } else {
    if (length(start) != n_par) {
      stop("`start` must have length ", n_par, " (got ", length(start), ").",
           call. = FALSE)
    }
    if (any(start[1:4] <= 0)) {
      stop("First four starting values (r, a, s, b) must be strictly positive.",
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
    fn = .bgnbd_dropcov_negll,
    prep = prep,
    method = method,
    control = control,
    hessian = hessian
  )
  if (method == "L-BFGS-B") {
    opt_args$lower <- rep(-18, n_par)
    opt_args$upper <- rep(18, n_par)
  }
  opt <- do.call(stats::optim, opt_args)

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
      jac <- rep(1, n_par)
      jac[1:4] <- coefs[1:4]
      vcov_nat <- (jac %o% jac) * vcov_unconstrained
      dimnames(vcov_nat) <- list(par_names, par_names)
    }
  }

  ll_ind <- .bgnbd_dropcov_ll_ind(par_unconstrained, prep)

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
      drop_mode = prep$drop_mode,
      trans_mode = if (K_trans > 0L) "static" else "none",
      trans_names = prep$trans_names,
      drop_names = prep$drop_names,
      prep = prep
    ),
    class = c("bgnbd_dropcov", "bgnbdcov")
  )
}

#' Simulate Data from the G2G/NBD Dropout-Covariate Model
#'
#' Exact simulator for [bgnbd_dropcov()] (Braun, Schweidel, and Stein 2015 +
#' Note #19).
#'
#' @param n Number of customers to simulate.
#' @param T_end End of observation period (numeric).
#' @param r,a Gamma shape and rate parameters for baseline purchase rate
#'   \eqn{\lambda}.
#' @param s,b Gamma shape and rate parameters for baseline churn propensity
#'   \eqn{\theta}.
#' @param gamma_drop Optional named or unnamed numeric vector of dropout
#'   covariate effects entering \eqn{q_{ik} = \exp(\gamma_{\text{drop}}' z_{ik})}.
#' @param attr_gen Optional function taking `(n_tx)` (number of transactions)
#'   and returning a numeric matrix or `data.frame` of transaction-level
#'   attributes with `length(gamma_drop)` columns. If `NULL` and `gamma_drop`
#'   is non-null, independent standard normal attributes are generated.
#' @param gamma_trans Optional numeric vector of time-invariant transaction-rate
#'   covariate effects entering \eqn{a_i = a \exp(-\gamma_1' z_{1i})}.
#' @param trans_cov Optional `data.frame` of customer-level transaction
#'   covariates (`Id` + covariate columns).
#' @param t1 Numeric vector of length 1 or `n` giving each customer's initial
#'   order time in `[0, T_end)`. Default `0`.
#' @param id_col Name of ID column (default `"Id"`).
#'
#' @return A list with `transactions` (`Id`, `time`, plus attribute columns),
#'   `T_end`, `trans_cov`, and `latent` (`Id`, `lambda`, `theta`, `x`, `alive`).
#' @export
sim_bgnbd_dropcov <- function(n,
                              T_end,
                              r,
                              a,
                              s,
                              b,
                              gamma_drop = NULL,
                              attr_gen = NULL,
                              gamma_trans = NULL,
                              trans_cov = NULL,
                              t1 = 0,
                              id_col = "Id") {
  ids <- as.character(seq_len(n))
  if (length(t1) == 1L) t1 <- rep(as.numeric(t1), n)
  if (length(t1) != n) stop("`t1` must have length 1 or `n`.", call. = FALSE)

  a_i <- rep(a, n)
  if (!is.null(trans_cov) && !is.null(gamma_trans) && length(gamma_trans) > 0L) {
    tc <- as.data.frame(trans_cov)
    tc[[id_col]] <- as.character(tc[[id_col]])
    Z_t <- as.matrix(tc[match(ids, tc[[id_col]]), setdiff(names(tc), id_col), drop = FALSE])
    a_i <- a * exp(-as.numeric(Z_t %*% gamma_trans))
  }

  lambda <- stats::rgamma(n, shape = r, rate = a_i)
  theta  <- stats::rgamma(n, shape = s, rate = b)

  K_drop <- if (is.null(gamma_drop)) 0L else length(gamma_drop)
  if (K_drop > 0L && is.null(attr_gen)) {
    attr_names <- if (!is.null(names(gamma_drop))) {
      names(gamma_drop)
    } else {
      paste0("z", seq_len(K_drop))
    }
    attr_gen <- function(m) {
      mat <- matrix(stats::rnorm(m * K_drop), nrow = m, ncol = K_drop)
      colnames(mat) <- attr_names
      mat
    }
  }

  tx_ids_list   <- vector("list", n)
  tx_times_list <- vector("list", n)
  tx_attr_list  <- if (K_drop > 0L) vector("list", n) else NULL
  x_out <- integer(n)
  alive_out <- logical(n)

  for (i in seq_len(n)) {
    t_cur <- t1[i]
    t_vec <- t_cur
    attr_rows <- list()
    alive <- TRUE

    repeat {
      if (K_drop > 0L) {
        z_k <- as.matrix(attr_gen(1L))
        attr_rows[[length(attr_rows) + 1L]] <- z_k
        q_k <- exp(as.numeric(z_k %*% gamma_drop))
      } else {
        q_k <- 1
      }

      p_k <- -expm1(-theta[i] * q_k)
      if (stats::runif(1L) < p_k) {
        alive <- FALSE
        break
      }

      dt <- stats::rexp(1L, rate = lambda[i])
      if (t_cur + dt > T_end) break
      t_cur <- t_cur + dt
      t_vec <- c(t_vec, t_cur)
    }

    tx_ids_list[[i]]   <- rep(ids[i], length(t_vec))
    tx_times_list[[i]] <- t_vec
    if (K_drop > 0L) {
      tx_attr_list[[i]] <- do.call(rbind, attr_rows)
    }
    x_out[i] <- length(t_vec)
    alive_out[i] <- alive
  }

  transactions <- data.frame(
    Id = unlist(tx_ids_list, use.names = FALSE),
    time = unlist(tx_times_list, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  names(transactions)[1L] <- id_col
  if (K_drop > 0L) {
    attr_mat <- do.call(rbind, tx_attr_list)
    transactions <- cbind(transactions, as.data.frame(attr_mat))
  }

  list(
    transactions = transactions,
    T_end = T_end,
    trans_cov = trans_cov,
    latent = data.frame(
      Id = ids,
      lambda = lambda,
      theta = theta,
      x = x_out,
      alive = alive_out,
      stringsAsFactors = FALSE
    )
  )
}
