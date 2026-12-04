# Pure-R data preparation and log-likelihood for bgnbd_dropcov()
#
# Implements:
#   - Braun, Schweidel, & Stein (2015), JMR:
#     "Transaction Attributes and Customer Valuation" (Gamma-cloglog / G2G-NBD)
#   - Nested time-invariant covariates in both dropout (B_k = k * exp(gamma' z2))
#     and purchase rate (a_i = a_0 * exp(-gamma1' z1), Fader & Hardie 2007 Note #19).
#
# Convention (Braun et al. 2015):
#   - Customer i makes x_i >= 1 TOTAL orders at t_{i1} < t_{i2} < ... < t_{i,x_i} <= T_i.
#   - Customer can churn immediately after ANY order k = 1, ..., x_i (including k = 1)
#     with probability p_{ik} = 1 - exp(-theta_i * q_{ik}), q_{ik} = exp(gamma_drop' z_{ik}).
#   - lambda_i ~ Gamma(r, a_i), theta_i ~ Gamma(s, b_0).

#' Prepare internal data structure for bgnbd_dropcov()
#'
#' @keywords internal
.prep_dropcov_data <- function(transactions,
                               T_end,
                               drop_formula = NULL,
                               drop_cov = NULL,
                               trans_cov = NULL,
                               trans_formula = NULL,
                               id_col = "Id",
                               time_col = "Date",
                               time_unit = "week",
                               origin = NULL,
                               collapse_same_time = FALSE) {
  if (!is.data.frame(transactions)) {
    stop("`transactions` must be a data.frame.", call. = FALSE)
  }
  if (!all(c(id_col, time_col) %in% names(transactions))) {
    stop("`transactions` must contain columns '", id_col, "' and '", time_col, "'.",
         call. = FALSE)
  }

  tx <- as.data.frame(transactions)
  tx[[id_col]] <- as.character(tx[[id_col]])

  if (is.null(origin)) {
    if (inherits(tx[[time_col]], "Date") || inherits(tx[[time_col]], "POSIXt")) {
      origin <- min(tx[[time_col]], na.rm = TRUE)
    } else {
      origin <- 0
    }
  }

  t_conv <- .to_numeric_time(tx[[time_col]], origin = origin, time_unit = time_unit)
  tx$.t <- t_conv$time

  # Convert T_end
  if (is.data.frame(T_end)) {
    if (ncol(T_end) < 2L || !(id_col %in% names(T_end))) {
      stop("When `T_end` is a data.frame, it must contain `id_col` and a T_end column.",
           call. = FALSE)
    }
    t_end_col <- setdiff(names(T_end), id_col)[1L]
    T_end_df <- data.frame(
      id = as.character(T_end[[id_col]]),
      T_num = .to_numeric_time(T_end[[t_end_col]], origin = origin, time_unit = time_unit)$time,
      stringsAsFactors = FALSE
    )
    T_end_scalar <- NULL
  } else if (length(T_end) == 1L) {
    if (t_conv$is_date && is.numeric(T_end)) {
      T_end_scalar <- as.numeric(T_end)
    } else {
      T_end_scalar <- .to_numeric_time(T_end, origin = origin, time_unit = time_unit)$time
    }
    T_end_df <- NULL
  } else {
    stop("`T_end` must be a length-1 Date/POSIXt/numeric value or a data.frame.", call. = FALSE)
  }

  # Sort transactions by customer and time
  tx <- tx[order(tx[[id_col]], tx$.t), , drop = FALSE]
  if (collapse_same_time) {
    keep <- !duplicated(tx[, c(id_col, ".t"), drop = FALSE])
    tx <- tx[keep, , drop = FALSE]
  }

  # Filter transactions to <= T_end
  if (!is.null(T_end_scalar)) {
    tx <- tx[tx$.t <= T_end_scalar + 1e-12, , drop = FALSE]
  } else {
    m_idx <- match(tx[[id_col]], T_end_df$id)
    if (any(is.na(m_idx))) {
      stop("Some customer IDs in `transactions` are missing from `T_end`.", call. = FALSE)
    }
    tx <- tx[tx$.t <= T_end_df$T_num[m_idx] + 1e-12, , drop = FALSE]
  }

  if (nrow(tx) == 0L) {
    stop("No transactions remain on or before `T_end`.", call. = FALSE)
  }

  # Group by customer (already sorted by id_col, .t)
  rl <- rle(tx[[id_col]])
  ids <- rl$values
  N <- length(ids)
  x <- as.integer(rl$lengths)  # total orders >= 1 (Braun et al. 2015 convention)
  cust_end <- cumsum(x)
  cust_start <- cust_end - x + 1L
  cust_id_tx <- rep.int(seq_len(N), times = x)
  w_prev <- as.numeric(seq_len(nrow(tx)) != cust_end[cust_id_tx])

  t1  <- tx$.t[cust_start]
  t_x <- tx$.t[cust_end]
  if (!is.null(T_end_scalar)) {
    T_cal <- rep(T_end_scalar, N)
  } else {
    T_cal <- T_end_df$T_num[match(ids, T_end_df$id)]
  }

  if (any(T_cal < t_x - 1e-12)) {
    stop("`T_end` must be >= last transaction time for all customers.", call. = FALSE)
  }

  # ---- Dropout covariates (transaction-level and/or customer-level static) -
  drop_mode <- "none"
  drop_names <- character(0L)
  drop_schema <- NULL
  Z_drop_tx <- NULL
  Z_drop_static <- NULL
  dc_static_cols <- NULL

  if (!is.null(drop_cov) || !is.null(drop_formula)) {
    if (!is.null(drop_cov)) {
      dc <- as.data.frame(drop_cov)
      if (!(id_col %in% names(dc))) {
        stop("`drop_cov` must contain `id_col` ('", id_col, "').", call. = FALSE)
      }
      dc[[id_col]] <- as.character(dc[[id_col]])
      m_id <- match(ids, dc[[id_col]])
      if (any(is.na(m_id))) {
        stop("Some customer IDs are missing from `drop_cov`.", call. = FALSE)
      }
      dc_aligned <- dc[m_id, , drop = FALSE]
      dc_static_cols <- dc_aligned[, setdiff(names(dc_aligned), id_col), drop = FALSE]
    } else {
      dc_aligned <- NULL
    }

    if (is.null(drop_formula)) {
      drop_spec <- setdiff(names(dc_aligned), id_col)
      Z_drop_static <- .build_design_matrix(dc_aligned, drop_spec, "drop_cov")
      drop_schema <- attr(Z_drop_static, "schema")
      drop_names <- colnames(Z_drop_static)
      if (ncol(Z_drop_static) > 0L) {
        drop_mode <- "static"
      }
    } else {
      if (is.character(drop_formula)) {
        vars_needed <- drop_formula
      } else if (inherits(drop_formula, "formula")) {
        vars_needed <- all.vars(drop_formula)
      } else {
        stop("`drop_formula` must be NULL, a character vector, or a one-sided formula.",
             call. = FALSE)
      }

      in_dc <- !is.null(dc_aligned) && all(vars_needed %in% names(dc_aligned))
      in_tx <- all(vars_needed %in% names(tx))

      if (in_dc && !in_tx) {
        Z_drop_static <- .build_design_matrix(dc_aligned, drop_formula, "drop_cov")
        drop_schema <- attr(Z_drop_static, "schema")
        drop_names <- colnames(Z_drop_static)
        if (ncol(Z_drop_static) > 0L) {
          drop_mode <- "static"
        }
      } else {
        tx_work <- tx
        if (!is.null(dc_aligned)) {
          extra_cols <- setdiff(names(dc_aligned), c(id_col, names(tx_work)))
          if (length(extra_cols) > 0L) {
            for (col_nm in extra_cols) {
              tx_work[[col_nm]] <- dc_aligned[[col_nm]][cust_id_tx]
            }
          }
        }
        Z_drop_tx <- .build_design_matrix(tx_work, drop_formula, "transactions / drop_cov")
        drop_schema <- attr(Z_drop_tx, "schema")
        drop_names <- colnames(Z_drop_tx)
        if (ncol(Z_drop_tx) > 0L) {
          drop_mode <- "transaction"
        }
      }
    }
  }

  # ---- Time-invariant transaction-rate covariates (Note #19) ---------------
  Z_trans <- matrix(numeric(0), nrow = N, ncol = 0L)
  trans_names <- character(0L)
  trans_schema <- NULL
  if (!is.null(trans_cov)) {
    tc <- as.data.frame(trans_cov)
    if (!(id_col %in% names(tc))) {
      stop("`trans_cov` must contain `id_col` ('", id_col, "').", call. = FALSE)
    }
    tc[[id_col]] <- as.character(tc[[id_col]])
    m_id <- match(ids, tc[[id_col]])
    if (any(is.na(m_id))) {
      stop("Some customer IDs are missing from `trans_cov`.", call. = FALSE)
    }
    trans_spec <- if (is.null(trans_formula)) {
      setdiff(names(tc), id_col)
    } else {
      trans_formula
    }
    Z_trans <- .build_design_matrix(tc[m_id, , drop = FALSE], trans_spec, "trans_cov")
    trans_schema <- attr(Z_trans, "schema")
    trans_names <- colnames(Z_trans)
  }

  list(
    id = ids,
    N = N,
    x = x,
    t1 = t1,
    t_x = t_x,
    T_cal = T_cal,
    t_x_rel = t_x - t1,
    T_cal_rel = T_cal - t1,
    cust_start = cust_start,
    cust_end = cust_end,
    cust_id_tx = cust_id_tx,
    w_prev = w_prev,
    origin = origin,
    time_unit = time_unit,
    is_date = t_conv$is_date,
    drop_mode = drop_mode,
    drop_names = drop_names,
    drop_schema = drop_schema,
    dc_static_cols = dc_static_cols,
    Z_drop_tx = Z_drop_tx,
    Z_drop_static = Z_drop_static,
    trans_names = trans_names,
    trans_schema = trans_schema,
    Z_trans = Z_trans
  )
}

#' Compute per-customer B_prev, q_last, and B_x without cross-customer cancellation
#'
#' @keywords internal
.eval_dropcov_B <- function(prep, q_all) {
  if (!is.null(prep$cust_id_tx) && !is.null(prep$w_prev)) {
    B_prev <- as.numeric(rowsum(prep$w_prev * q_all, prep$cust_id_tx, reorder = FALSE))
    q_last <- q_all[prep$cust_end]
    B_x    <- B_prev + q_last
    return(list(B_prev = B_prev, q_last = q_last, B_x = B_x))
  }
  # Fallback if prep was constructed manually without cust_id_tx / w_prev
  B_prev <- numeric(prep$N)
  q_last <- q_all[prep$cust_end]
  for (i in seq_len(prep$N)) {
    if (prep$x[i] > 1L) {
      B_prev[i] <- sum(q_all[prep$cust_start[i]:(prep$cust_end[i] - 1L)])
    }
  }
  list(B_prev = B_prev, q_last = q_last, B_x = B_prev + q_last)
}

#' Individual-level log-likelihood for bgnbd_dropcov()
#'
#' Parameter vector layout (unconstrained scale):
#'   `c(log_r, log_a, log_s, log_b, gamma_trans..., gamma_drop...)`
#' where:
#'   - `lambda_i ~ Gamma(r, a_i)`,  `a_i = a * exp(-Z_trans %*% gamma_trans)`
#'   - `theta_i  ~ Gamma(s, b)`
#'   - `q_ik = exp(Z_drop_ik %*% gamma_drop)`,  `B_ik = sum_{j=1..k} q_ij`
#'
#' @keywords internal
.bgnbd_dropcov_ll_ind <- function(params, prep) {
  if (any(!is.finite(params)) || any(params[1:4] > 20) || any(params[1:4] < -20)) {
    return(rep(-Inf, prep$N))
  }
  r  <- exp(params[1L])
  a0 <- exp(params[2L])
  s  <- exp(params[3L])
  b0 <- exp(params[4L])

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)
  pos <- 4L

  # ---- Transaction-rate scale parameter a_i (Note #19) ---------------------
  if (K_trans == 0L) {
    a <- a0
    log_a <- params[2L]
  } else {
    g_trans <- params[pos + seq_len(K_trans)]
    pos <- pos + K_trans
    eta_t <- as.numeric(prep$Z_trans %*% g_trans)
    if (any(!is.finite(eta_t)) || max(abs(eta_t)) > 500) {
      return(rep(-Inf, prep$N))
    }
    log_a <- params[2L] - eta_t
    a <- exp(log_a)
  }

  # ---- Dropout cumulative weights B_{x-1}, B_x, and q_x --------------------
  x <- prep$x
  if (prep$drop_mode == "none") {
    B_prev <- as.numeric(x - 1L)
    q_last <- rep(1, prep$N)
    B_x    <- as.numeric(x)
  } else {
    g_drop <- params[pos + seq_len(K_drop)]
    if (prep$drop_mode == "static") {
      eta_d <- as.numeric(prep$Z_drop_static %*% g_drop)
      if (any(!is.finite(eta_d)) || max(abs(eta_d)) > 500) {
        return(rep(-Inf, prep$N))
      }
      q_i    <- exp(eta_d)
      q_last <- q_i
      B_prev <- (x - 1L) * q_i
      B_x    <- x * q_i
    } else {
      eta_d <- as.numeric(prep$Z_drop_tx %*% g_drop)
      if (any(!is.finite(eta_d)) || max(abs(eta_d)) > 500) {
        return(rep(-Inf, prep$N))
      }
      q_all  <- exp(eta_d)
      b_res  <- .eval_dropcov_B(prep, q_all)
      B_prev <- b_res$B_prev
      q_last <- b_res$q_last
      B_x    <- b_res$B_x
    }
  }

  # ---- Marginal log-likelihood (Braun et al. 2015, Eq. 3 / Appendix A) -----
  log_b0 <- params[4L]
  log_prefix <- lgamma(r + x - 1) - lgamma(r) + r * log_a

  log_t1 <- -(r + x - 1) * log(a + prep$T_cal_rel) + s * (log_b0 - log(b0 + B_x))

  u <- -s * log1p(q_last / (b0 + B_prev))
  neg_expm1_u <- -expm1(u)
  log_diff <- ifelse(neg_expm1_u > 0, log(neg_expm1_u), -Inf)

  log_t2 <- -(r + x - 1) * log(a + prep$t_x_rel) +
    s * (log_b0 - log(b0 + B_prev)) + log_diff

  log_prefix + .log_sum_exp2(log_t1, log_t2)
}

#' Negative total log-likelihood for optimizer
#'
#' @keywords internal
.bgnbd_dropcov_negll <- function(params, prep) {
  ll <- .bgnbd_dropcov_ll_ind(params, prep)
  val <- -sum(ll)
  if (!is.finite(val)) return(1e30)
  val
}
