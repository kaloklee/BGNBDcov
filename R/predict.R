# Prediction methods for bgnbd_ratecov and bgnbd_dropcov

#' Evaluate 2F1(a, b; c; z) safely via gsl::hyperg_2F1
#'
#' @keywords internal
.safe_2f1 <- function(a, b, c, z) {
  n <- max(length(a), length(b), length(c), length(z))
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  c <- rep_len(c, n)
  z <- rep_len(z, n)

  out <- numeric(n)
  for (i in seq_len(n)) {
    if (z[i] == 0) {
      out[i] <- 1
    } else {
      res <- gsl::hyperg_2F1(a[i], b[i], c[i], z[i], give = TRUE, strict = FALSE)
      out[i] <- res$val
    }
  }
  out
}

#' Compute effective time C(T_cal, T_cal + horizon) from a dynamic future_cov table
#'
#' @keywords internal
.compute_future_C <- function(prep, beta, horizon, future_cov,
                              id_col = "Id", period_col = NULL) {
  if (!is.data.frame(future_cov)) {
    stop("`future_cov` must be a data.frame covering (T_end, T_end + horizon].",
         call. = FALSE)
  }
  fc <- as.data.frame(future_cov)
  if (is.null(period_col)) {
    cand <- intersect(c("Cov.Date", "period", "Period", "date", "Date", "time", "Time"),
                      names(fc))
    if (length(cand) == 0L) {
      stop("Could not auto-detect `period_col` in `future_cov`; please specify it.",
           call. = FALSE)
    }
    period_col <- cand[1L]
  }
  if (!(period_col %in% names(fc))) {
    stop("`period_col` ('", period_col, "') not found in `future_cov`.", call. = FALSE)
  }

  p_raw <- fc[[period_col]]
  if (inherits(p_raw, "Date") || inherits(p_raw, "POSIXt")) {
    p_num <- .to_numeric_time(p_raw, origin = prep$origin, time_unit = prep$time_unit)$time
    p_int <- as.integer(round(p_num)) + 1L
  } else {
    p_int <- as.integer(p_raw)
  }
  fc$.period <- p_int

  T1 <- prep$T_cal
  T2 <- prep$T_cal + horizon
  N  <- prep$N
  ids <- prep$id
  has_id <- id_col %in% names(fc)

  if (!has_id) {
    fc <- fc[order(fc$.period), , drop = FALSE]
    p_min <- fc$.period[1L]
    p_max <- fc$.period[nrow(fc)]
    if (nrow(fc) != (p_max - p_min + 1L)) {
      stop("Periods in `future_cov` must be consecutive without gaps.", call. = FALSE)
    }
    if (min(T1) < p_min - 1 - 1e-12 || max(T2) > p_max + 1e-12) {
      stop("`future_cov` periods [", p_min, ", ", p_max,
           "] do not cover all prediction intervals (T_end, T_end + horizon].",
           call. = FALSE)
    }
    Z_f <- .predict_design_matrix(fc, prep$trans_schema, prep$trans_names, "future_cov")
    eta_f <- as.numeric(Z_f %*% beta)
    A_f <- exp(eta_f)

    if ((max(eta_f) - min(eta_f)) > 30) {
      p_seq <- as.numeric(p_min:p_max)
      return(vapply(seq_len(N), function(i) {
        sum(pmax(0, pmin(p_seq, T2[i]) - pmax(p_seq - 1, T1[i])) * A_f)
      }, numeric(1L)))
    }

    cs  <- c(0, cumsum(A_f))
    A_pad <- c(A_f, 0)

    eval_vec <- function(t_vec) {
      f <- floor(t_vec)
      frac <- t_vec - f
      frac[abs(frac) < 1e-12] <- 0
      idx <- as.integer(f - (p_min - 1L)) + 1L
      cs[idx] + frac * A_pad[idx]
    }
    return(pmax(eval_vec(T2) - eval_vec(T1), 0))
  } else {
    fc[[id_col]] <- as.character(fc[[id_col]])
    c_ord_all <- match(fc[[id_col]], ids)
    keep_c <- !is.na(c_ord_all)
    fc <- fc[keep_c, , drop = FALSE]
    c_ord <- c_ord_all[keep_c]

    p_req_min <- as.integer(floor(T1)) + 1L
    T2_is_int <- abs(T2 - round(T2)) < 1e-12
    p_req_max <- ifelse(T2_is_int, pmax(as.integer(round(T2)), p_req_min),
                        as.integer(floor(T2)) + 1L)
    keep_p <- fc$.period >= p_req_min[c_ord] & fc$.period <= p_req_max[c_ord]
    fc <- fc[keep_p, , drop = FALSE]
    c_ord <- c_ord[keep_p]

    ord <- order(c_ord, fc$.period)
    fc <- fc[ord, , drop = FALSE]
    c_ord <- c_ord[ord]

    rl <- rle(c_ord)
    if (length(rl$values) != N || !all(rl$values == seq_len(N))) {
      stop("Some customers are missing from `future_cov`.", call. = FALSE)
    }
    row_end <- cumsum(rl$lengths)
    row_start <- row_end - rl$lengths + 1L
    p_min_i <- fc$.period[row_start]
    p_max_i <- fc$.period[row_end]
    if (any(rl$lengths != (p_max_i - p_min_i + 1L))) {
      stop("Periods in `future_cov` must be consecutive without gaps for every customer.",
           call. = FALSE)
    }
    if (any(T1 < p_min_i - 1 - 1e-12) || any(T2 > p_max_i + 1e-12)) {
      stop("`future_cov` periods do not cover (T_end, T_end + horizon] for all customers.",
           call. = FALSE)
    }

    Z_f <- .predict_design_matrix(fc, prep$trans_schema, prep$trans_names, "future_cov")
    A_f <- exp(as.numeric(Z_f %*% beta))

    # Subtraction-free per-customer accumulation via non-negative weights
    p_vec <- as.numeric(fc$.period)
    w_fut <- pmax(0, pmin(p_vec, T2[c_ord]) - pmax(p_vec - 1, T1[c_ord]))
    return(as.numeric(unname(rowsum(w_fut * A_f, c_ord, reorder = FALSE))))
  }
}

#' Predict P(alive) and Expected Future Transactions for bgnbd_ratecov
#'
#' Computes customer-level `P(alive)` at the end of calibration \eqn{T} and
#' conditional expected future transactions \eqn{E[X(T, T + \Delta t) \mid \text{history}]}
#' using Fader, Hardie, and Huang (2020, Note #40, Eq. 14) and Fader and Hardie
#' (2007, Note #19).
#'
#' @param object A fitted `bgnbd_ratecov` object.
#' @param horizon Numeric scalar or length-`N` vector specifying the forecast
#'   horizon \eqn{\Delta t \ge 0} in model time units (e.g., weeks). Required
#'   unless `type = "palive"`.
#' @param future_cov Optional `data.frame` of dynamic transaction covariates
#'   covering `(T_end, T_end + horizon]`. Required when the fitted model uses
#'   dynamic transaction covariates and `type` includes expected transactions.
#' @param type One of `"both"` (default; returns a `data.frame` with `Id`,
#'   `p_alive`, and `expected_tx`), `"expected_tx"`, or `"palive"`.
#' @param id_col Name of customer ID column in `future_cov` (default `"Id"`).
#' @param period_col Optional name of period/date column in `future_cov`.
#' @param ... Unused.
#'
#' @return A `data.frame` (if `type = "both"`) or a named numeric vector (if
#'   `type` is `"palive"` or `"expected_tx"`).
#' @export
predict.bgnbd_ratecov <- function(object,
                                  horizon = NULL,
                                  future_cov = NULL,
                                  type = c("both", "expected_tx", "palive"),
                                  id_col = "Id",
                                  period_col = NULL,
                                  ...) {
  type <- match.arg(type)
  prep <- object$prep
  params <- object$par_unconstrained

  r     <- exp(params[1L])
  alpha <- exp(params[2L])
  a0    <- exp(params[3L])
  b0    <- exp(params[4L])

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)
  pos <- 4L

  # Compute calibration effective times C(t0, tx) and C(t0, T)
  if (prep$trans_mode == "none") {
    beta <- numeric(0L)
    C_tx <- prep$t_x_rel
    C_T  <- prep$T_cal_rel
  } else {
    beta <- params[pos + seq_len(K_trans)]
    pos <- pos + K_trans
    if (prep$trans_mode == "static") {
      A_static <- exp(as.numeric(prep$Z_trans_static %*% beta))
      C_tx <- A_static * prep$t_x_rel
      C_T  <- A_static * prep$T_cal_rel
    } else {
      eta_dyn <- as.numeric(prep$Z_trans_dyn %*% beta)
      A_dyn <- exp(eta_dyn)
      c_res <- .eval_ratecov_dyn_C(prep, A_dyn, eta_dyn = eta_dyn)
      C_tx <- c_res$C_tx
      C_T  <- c_res$C_T
    }
  }

  # Dropout parameters a_i, b_i
  if (K_drop == 0L) {
    a <- rep(a0, prep$N)
    b <- rep(b0, prep$N)
  } else if (object$drop_param == "both") {
    g_a <- params[pos + seq_len(K_drop)]
    g_b <- params[pos + K_drop + seq_len(K_drop)]
    a <- a0 * exp(as.numeric(prep$Z_drop %*% g_a))
    b <- b0 * exp(as.numeric(prep$Z_drop %*% g_b))
  } else if (object$drop_param == "a_only") {
    g_a <- params[pos + seq_len(K_drop)]
    a <- a0 * exp(as.numeric(prep$Z_drop %*% g_a))
    b <- rep(b0, prep$N)
  } else {
    g_a <- params[pos + seq_len(K_drop)]
    eta_a <- as.numeric(prep$Z_drop %*% g_a)
    a <- a0 * exp(eta_a)
    b <- b0 * exp(-eta_a)
  }

  # P(alive at T): exact 1 when x == 0; plogis(log_t1 - log_t2) when x > 0
  x <- prep$x
  p_alive <- rep(1, prep$N)
  pos_x <- x > 0L
  if (any(pos_x)) {
    log_ratio <- log(a[pos_x]) - log(b[pos_x] + x[pos_x] - 1) +
      (r + x[pos_x]) * (log(alpha + C_T[pos_x]) - log(alpha + C_tx[pos_x]))
    p_alive[pos_x] <- stats::plogis(-log_ratio)
  }
  names(p_alive) <- prep$id

  if (type == "palive") {
    return(p_alive)
  }

  if (is.null(horizon) || any(!is.finite(horizon)) || any(horizon < 0)) {
    stop("`horizon` must be a non-negative numeric scalar or length-N vector.",
         call. = FALSE)
  }
  horizon <- rep_len(as.numeric(horizon), prep$N)

  # Future effective time C(T, T + horizon)
  if (prep$trans_mode == "none") {
    C_fut <- horizon
  } else if (prep$trans_mode == "static") {
    C_fut <- A_static * horizon
  } else {
    if (is.null(future_cov)) {
      stop("`future_cov` is required to forecast expected transactions for a dynamic `bgnbd_ratecov` model.",
           call. = FALSE)
    }
    C_fut <- .compute_future_C(prep, beta, horizon, future_cov,
                               id_col = id_col, period_col = period_col)
  }

  # Note #40 Eq. (14):
  #   E[X(T, T + dt) | hist] = p_alive * (a + b + x - 1) / (a - 1) * (1 - A * B)
  # where A = ((alpha + C_T) / (alpha + C_T + C_fut))^(r + x)
  #       B = 2F1(r + x, b + x; a + b + x - 1; C_fut / (alpha + C_T + C_fut))
  eval_ce <- function(a_val) {
    denom <- alpha + C_T + C_fut
    z_arg <- C_fut / denom
    A_term <- exp((r + x) * (log(alpha + C_T) - log(denom)))
    B_term <- .safe_2f1(r + x, b + x, a_val + b + x - 1, z_arg)
    p_alive * ((a_val + b + x - 1) / (a_val - 1)) * (1 - A_term * B_term)
  }

  # Guard both removable singularities: a == 1 and c = a + b + x - 1 == 0
  near_pole <- (abs(a - 1) < 1e-6) | (abs(a + b + x - 1) < 1e-6)
  if (any(near_pole)) {
    a_hi <- ifelse(near_pole, a + 1e-5, a)
    a_lo <- ifelse(near_pole, pmax(a - 1e-5, 1e-8), a)
    exp_tx <- 0.5 * (eval_ce(a_hi) + eval_ce(a_lo))
  } else {
    exp_tx <- eval_ce(a)
  }
  exp_tx[horizon == 0] <- 0
  exp_tx <- pmax(exp_tx, 0)
  names(exp_tx) <- prep$id

  if (type == "expected_tx") {
    return(exp_tx)
  }

  data.frame(
    Id = prep$id,
    p_alive = unname(p_alive),
    expected_tx = unname(exp_tx),
    stringsAsFactors = FALSE
  )
}

#' Predict P(alive) and Expected Future Transactions for bgnbd_dropcov
#'
#' Computes customer-level `P(alive)` at the end of calibration \eqn{T}
#' (Braun, Schweidel, and Stein 2015, Eq. 5) and conditional expected future
#' transactions \eqn{E[X(T, T + t^*) \mid \text{history}]} with an optional
#' future transaction-attribute covariate path:
#' \deqn{
#'   E[X(T, T + t^*) \mid \text{hist}, \tilde{z}_{1:\infty}]
#'   = P(A) \sum_{k=1}^{\infty}
#'     \left(\frac{b + B_x}{b + B_x + \tilde{B}_{k-1}}\right)^s
#'     I\!\left(\frac{t^*}{t^* + a_i + T - t_1};\; k,\; r + x - 1\right),
#' }
#' where \eqn{\tilde{B}_0 = 0} and
#' \eqn{\tilde{B}_{k-1} = \sum_{j=1}^{k-1} \tilde{q}_j} is the cumulative
#' dropout exposure across the first \eqn{k - 1} future orders.
#'
#' @details
#' Note that conditional on being alive at time \eqn{T} (having already
#' survived order \eqn{x}), a customer does not face another churn event before
#' placing their first future order (\eqn{k = 1}), so the survival factor uses
#' \eqn{\tilde{B}_{k-1}} with \eqn{\tilde{B}_0 = 0} (rather than
#' \eqn{\tilde{B}_k}). This matches the exact data-generating process and
#' reduces to the standard BG/NBD conditional expectation when \eqn{\tilde{q}_j}
#' is constant.
#'
#' @param object A fitted `bgnbd_dropcov` object.
#' @param horizon Numeric scalar or length-`N` vector specifying the forecast
#'   horizon \eqn{t^* \ge 0} in model time units. Required unless
#'   `type = "palive"`.
#' @param future_cov Optional specification of the future dropout covariate
#'   path for future orders \eqn{j = 1, 2, \dots}:
#'   \itemize{
#'     \item `NULL` (default): for no-covariate models uses \eqn{\tilde{q}_j = 1};
#'       for static dropout covariates continues each customer's static
#'       \eqn{q_i}; for transaction-level covariates uses each customer's
#'       empirical mean \eqn{\bar{q}_i = B_{ix} / x_i} across their calibration
#'       transactions (which preserves any nested time-invariant covariates
#'       identically).
#'     \item A `data.frame` **without** `id_col`: row \eqn{j} gives the
#'       covariates of the \eqn{j}-th future transaction (shared across all
#'       customers). Any static customer-level columns supplied via `drop_cov`
#'       at fit time and omitted from `future_cov` are automatically filled per
#'       customer. A 1-row `data.frame` applies the same scenario to all future
#'       transactions; if more terms are needed than `nrow(future_cov)`, the
#'       last row is carried forward.
#'     \item A `data.frame` **with** `id_col`: customer-specific sequence of
#'       future transaction covariates (in row order per customer; last row per
#'       customer is carried forward if more terms are needed).
#'   }
#' @param type One of `"both"` (default; returns a `data.frame` with `Id`,
#'   `p_alive`, and `expected_tx`), `"expected_tx"`, or `"palive"`.
#' @param id_col Name of customer ID column in `future_cov` (default `"Id"`).
#' @param max_k Maximum number of terms in the series summation (default `5000L`).
#' @param tol Convergence tolerance on the remaining infinite tail (default `1e-10`).
#' @param ... Unused.
#'
#' @return A `data.frame` (if `type = "both"`) or a named numeric vector.
#' @export
predict.bgnbd_dropcov <- function(object,
                                  horizon = NULL,
                                  future_cov = NULL,
                                  type = c("both", "expected_tx", "palive"),
                                  id_col = "Id",
                                  max_k = 5000L,
                                  tol = 1e-10,
                                  ...) {
  type <- match.arg(type)
  prep <- object$prep
  params <- object$par_unconstrained

  r  <- exp(params[1L])
  a0 <- exp(params[2L])
  s  <- exp(params[3L])
  b0 <- exp(params[4L])

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)
  pos <- 4L

  if (K_trans == 0L) {
    a <- rep(a0, prep$N)
  } else {
    g_trans <- params[pos + seq_len(K_trans)]
    pos <- pos + K_trans
    a <- a0 * exp(-as.numeric(prep$Z_trans %*% g_trans))
  }

  x <- prep$x
  if (prep$drop_mode == "none") {
    g_drop <- numeric(0L)
    B_prev <- as.numeric(x - 1L)
    q_last <- rep(1, prep$N)
    B_x    <- as.numeric(x)
    q_obs_mean <- rep(1, prep$N)
  } else {
    g_drop <- params[pos + seq_len(K_drop)]
    if (prep$drop_mode == "static") {
      q_i    <- exp(as.numeric(prep$Z_drop_static %*% g_drop))
      q_last <- q_i
      B_prev <- (x - 1L) * q_i
      B_x    <- x * q_i
      q_obs_mean <- q_i
    } else {
      q_all  <- exp(as.numeric(prep$Z_drop_tx %*% g_drop))
      b_res  <- .eval_dropcov_B(prep, q_all)
      B_prev <- b_res$B_prev
      q_last <- b_res$q_last
      B_x    <- b_res$B_x
      # Per-customer empirical mean preserves static-inside-transaction nesting
      q_obs_mean <- B_x / x
    }
  }

  # Exact P(alive at T) = Term 1 / (Term 1 + Term 2) = plogis(log_t1 - log_t2)
  log_b0 <- params[4L]
  log_t1 <- -(r + x - 1) * log(a + prep$T_cal_rel) + s * (log_b0 - log(b0 + B_x))
  u <- -s * log1p(q_last / (b0 + B_prev))
  neg_expm1_u <- -expm1(u)
  log_diff <- ifelse(neg_expm1_u > 0, log(neg_expm1_u), -Inf)
  log_t2 <- -(r + x - 1) * log(a + prep$t_x_rel) +
    s * (log_b0 - log(b0 + B_prev)) + log_diff

  p_alive <- stats::plogis(log_t1 - log_t2)
  names(p_alive) <- prep$id

  if (type == "palive") {
    return(p_alive)
  }

  if (is.null(horizon) || any(!is.finite(horizon)) || any(horizon < 0)) {
    stop("`horizon` must be a non-negative numeric scalar or length-N vector.",
         call. = FALSE)
  }
  horizon <- rep_len(as.numeric(horizon), prep$N)

  # Build future q_j helper: returns length-N vector of q_j for future order j >= 1
  if (is.null(future_cov) || prep$drop_mode == "none") {
    q_const <- rep_len(q_obs_mean, prep$N)
    get_q_j <- function(j) q_const
  } else {
    if (!is.data.frame(future_cov)) {
      stop("`future_cov` must be a data.frame.", call. = FALSE)
    }
    fc <- as.data.frame(future_cov)
    vars_needed <- if (!is.null(prep$drop_schema)) {
      all.vars(prep$drop_schema$terms)
    } else {
      prep$drop_names
    }
    missing_in_fc <- setdiff(vars_needed, names(fc))
    can_fill_static <- !is.null(prep$dc_static_cols) &&
      length(missing_in_fc) > 0L &&
      all(missing_in_fc %in% names(prep$dc_static_cols))

    if (!(id_col %in% names(fc)) && !can_fill_static) {
      # Purely shared future transaction path (row j = future order j)
      Z_f <- .predict_design_matrix(fc, prep$drop_schema, prep$drop_names, "future_cov")
      q_path <- exp(as.numeric(Z_f %*% g_drop))
      L_path <- length(q_path)
      get_q_j <- function(j) rep(q_path[min(j, L_path)], prep$N)
    } else if (!(id_col %in% names(fc)) && can_fill_static) {
      # Shared future transaction attributes + customer-specific static drop_cov
      L_path <- nrow(fc)
      rep_tx <- rep.int(seq_len(L_path), times = prep$N)
      rep_cu <- rep(seq_len(prep$N), each = L_path)
      fc_exp <- fc[rep_tx, , drop = FALSE]
      for (col_nm in missing_in_fc) {
        fc_exp[[col_nm]] <- prep$dc_static_cols[[col_nm]][rep_cu]
      }
      Z_f <- .predict_design_matrix(fc_exp, prep$drop_schema, prep$drop_names, "future_cov")
      q_all_f <- exp(as.numeric(Z_f %*% g_drop))
      # Matrix L_path x N -> transpose to N x L_path
      q_mat <- t(matrix(q_all_f, nrow = L_path, ncol = prep$N))
      get_q_j <- function(j) q_mat[, min(j, L_path)]
    } else {
      # Customer-specific future transaction path
      fc[[id_col]] <- as.character(fc[[id_col]])
      c_ord <- match(fc[[id_col]], prep$id)
      if (any(is.na(c_ord))) {
        fc <- fc[!is.na(c_ord), , drop = FALSE]
        c_ord <- c_ord[!is.na(c_ord)]
      }
      if (length(unique(c_ord)) != prep$N) {
        stop("Some customers are missing from `future_cov`.", call. = FALSE)
      }
      ord <- order(c_ord, seq_len(nrow(fc)))
      fc <- fc[ord, , drop = FALSE]
      c_ord <- c_ord[ord]

      if (can_fill_static) {
        for (col_nm in missing_in_fc) {
          fc[[col_nm]] <- prep$dc_static_cols[[col_nm]][c_ord]
        }
      }

      Z_f <- .predict_design_matrix(fc, prep$drop_schema, prep$drop_names, "future_cov")
      q_all_f <- exp(as.numeric(Z_f %*% g_drop))

      rl <- rle(c_ord)
      len_i <- rl$lengths
      max_len <- max(len_i)
      row_end <- cumsum(len_i)
      row_start <- row_end - len_i + 1L

      q_mat <- matrix(0, nrow = prep$N, ncol = max_len)
      for (i in seq_len(prep$N)) {
        v <- q_all_f[row_start[i]:row_end[i]]
        q_mat[i, seq_along(v)] <- v
        if (len_i[i] < max_len) {
          q_mat[i, (len_i[i] + 1L):max_len] <- v[len_i[i]]
        }
      }
      get_q_j <- function(j) q_mat[, min(j, max_len)]
    }
  }

  # Series summation:
  #   E[X(T, T + t*) | hist] = P(A) * sum_{k=1}^{inf} ((b0 + B_x)/(b0 + B_x + B_tilde_{k-1}))^s
  #                                                  * pbeta(z, k, r + x - 1)
  z_beta <- horizon / (horizon + a + prep$T_cal_rel)
  shape2 <- r + x - 1
  b_post <- b0 + B_x
  nb_mode <- shape2 * z_beta / pmax(1 - z_beta, 1e-12)

  total <- numeric(prep$N)
  B_tilde <- numeric(prep$N)  # B_tilde_0 = 0 for k = 1
  converged <- all(horizon == 0)

  if (!converged) {
    for (k in seq_len(max_k)) {
      if (k > 1L) {
        B_tilde <- B_tilde + get_q_j(k - 1L)
      }
      surv_k <- exp(s * (log(b_post) - log(b_post + B_tilde)))
      beta_k <- stats::pbeta(z_beta, shape1 = k, shape2 = shape2)
      term_k <- surv_k * beta_k
      total <- total + term_k

      # Geometric tail upper bound once k exceeds the negative-binomial mean
      if (k > max(nb_mode)) {
        rem_bound <- term_k / pmax(1 - z_beta, 1e-6)
        if (max(rem_bound) < tol) {
          converged <- TRUE
          break
        }
      }
    }
    if (!converged) {
      warning("Series in `predict.bgnbd_dropcov()` reached `max_k = ", max_k,
              "` before meeting `tol = ", tol,
              "`. Increase `max_k` for extreme horizons.", call. = FALSE)
    }
  }

  exp_tx <- p_alive * total
  exp_tx[horizon == 0] <- 0
  names(exp_tx) <- prep$id

  if (type == "expected_tx") {
    return(exp_tx)
  }

  data.frame(
    Id = prep$id,
    p_alive = unname(p_alive),
    expected_tx = unname(exp_tx),
    stringsAsFactors = FALSE
  )
}
