# Pure-R data preparation and log-likelihood for bgnbd_ratecov()
#
# Implements:
#   - Fader, Hardie, & Huang (2020), Note #40:
#     "Incorporating Time-Varying Covariates in the BG/NBD Model"
#   - Nested time-invariant covariates via Fader & Hardie (2007), Note #19:
#     "Incorporating Time-Invariant Covariates into the Pareto/NBD and BG/NBD Models"
#
# Period convention:
#   Period k (k = 1, 2, ..., M) covers [k - 1, k) on the numeric period axis.
#   For t in [0, M]:
#     C(t) = int_0^t A(u) du = sum_{k=1}^{floor(t)} A(k) + (t - floor(t)) * A(floor(t) + 1)
#   For a repeat transaction at t_j in (t_0, T]:
#     period p(t_j) = floor(t_j) + 1  (clamped to M if t_j == M exactly).

#' Prepare internal data structure for bgnbd_ratecov()
#'
#' @keywords internal
.prep_ratecov_data <- function(transactions,
                               T_end,
                               trans_cov = NULL,
                               trans_formula = NULL,
                               drop_cov = NULL,
                               drop_formula = NULL,
                               id_col = "Id",
                               time_col = "Date",
                               period_col = NULL,
                               time_unit = "week",
                               origin = NULL,
                               collapse_same_time = TRUE) {
  if (!is.data.frame(transactions)) {
    stop("`transactions` must be a data.frame.", call. = FALSE)
  }
  if (!all(c(id_col, time_col) %in% names(transactions))) {
    stop("`transactions` must contain columns '", id_col, "' and '", time_col, "'.",
         call. = FALSE)
  }

  tx <- as.data.frame(transactions)
  tx[[id_col]] <- as.character(tx[[id_col]])

  # Determine origin: if dynamic covariates use dates, align origin to min covariate date
  is_dyn_trans <- FALSE
  if (!is.null(trans_cov)) {
    trans_cov <- as.data.frame(trans_cov)
    if (is.null(period_col)) {
      # Auto-detect common period column names
      cand <- intersect(c("Cov.Date", "period", "Period", "date", "Date", "time", "Time"),
                        names(trans_cov))
      if (length(cand) > 0L) {
        period_col <- cand[1L]
        is_dyn_trans <- TRUE
      }
    } else if (period_col %in% names(trans_cov)) {
      is_dyn_trans <- TRUE
    } else {
      stop("`period_col` ('", period_col, "') not found in `trans_cov`.", call. = FALSE)
    }
  }

  if (is.null(origin)) {
    if (is_dyn_trans && (inherits(trans_cov[[period_col]], "Date") ||
                         inherits(trans_cov[[period_col]], "POSIXt"))) {
      origin <- min(trans_cov[[period_col]], na.rm = TRUE)
    } else if (inherits(tx[[time_col]], "Date") || inherits(tx[[time_col]], "POSIXt")) {
      origin <- min(tx[[time_col]], na.rm = TRUE)
    } else {
      origin <- 0
    }
  }

  t_conv <- .to_numeric_time(tx[[time_col]], origin = origin, time_unit = time_unit)
  tx$.t <- t_conv$time

  # Convert T_end (scalar Date/POSIXt/numeric, or data.frame with id_col and T_end)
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
      # Allow numeric calibration length from origin (like CLVTools estimation.split = 37)
      T_end_scalar <- as.numeric(T_end)
    } else {
      T_end_scalar <- .to_numeric_time(T_end, origin = origin, time_unit = time_unit)$time
    }
    T_end_df <- NULL
  } else {
    stop("`T_end` must be a length-1 Date/POSIXt/numeric value or a data.frame.", call. = FALSE)
  }

  # Sort and optionally collapse exact same-timestamp transactions per customer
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

  # Build per-customer summary (id, x, t0, t_x, T_cal)
  ids <- unique(tx[[id_col]])
  N <- length(ids)
  cust_idx <- match(tx[[id_col]], ids)

  # Split transaction times by customer (already sorted within customer)
  t_list <- split(tx$.t, cust_idx)
  t0  <- vapply(t_list, `[`, numeric(1L), 1L)
  t_x <- vapply(t_list, function(v) v[length(v)], numeric(1L))
  x   <- vapply(t_list, function(v) length(v) - 1L, integer(1L))

  if (!is.null(T_end_scalar)) {
    T_cal <- rep(T_end_scalar, N)
  } else {
    m_idx <- match(ids, T_end_df$id)
    T_cal <- T_end_df$T_num[m_idx]
  }

  if (any(T_cal < t_x - 1e-12)) {
    stop("`T_end` must be >= last transaction time for all customers.", call. = FALSE)
  }

  # ---- Transaction covariates ----------------------------------------------
  trans_mode <- "none"
  trans_names <- character(0L)
  Z_trans_static <- NULL
  Z_trans_dyn <- NULL
  S_trans <- NULL
  shared_cal <- FALSE
  idx_t0 <- frac_t0 <- idx_tx <- frac_tx <- idx_T <- frac_T <- NULL

  if (!is.null(trans_cov)) {
    if (is.null(trans_formula)) {
      exclude <- unique(c(id_col, period_col))
      trans_spec <- setdiff(names(trans_cov), exclude)
    } else {
      trans_spec <- trans_formula
    }

    if (!is_dyn_trans) {
      # Static (time-invariant) transaction covariates
      if (!(id_col %in% names(trans_cov))) {
        stop("Static `trans_cov` must contain `id_col` ('", id_col, "').", call. = FALSE)
      }
      trans_cov[[id_col]] <- as.character(trans_cov[[id_col]])
      m_id <- match(ids, trans_cov[[id_col]])
      if (any(is.na(m_id))) {
        stop("Some customer IDs are missing from `trans_cov`.", call. = FALSE)
      }
      Z_trans_static <- .build_design_matrix(trans_cov[m_id, , drop = FALSE],
                                             trans_spec, "trans_cov")
      trans_names <- colnames(Z_trans_static)
      if (ncol(Z_trans_static) > 0L) {
        trans_mode <- "static"
      }
    } else {
      # Dynamic (time-varying) transaction covariates
      p_raw <- trans_cov[[period_col]]
      if (inherits(p_raw, "Date") || inherits(p_raw, "POSIXt")) {
        p_num <- .to_numeric_time(p_raw, origin = origin, time_unit = time_unit)$time
        p_int <- as.integer(round(p_num)) + 1L
        if (any(abs(p_num - round(p_num)) > 1e-6)) {
          stop("Dynamic covariate dates must align to integer `time_unit` steps from `origin`.",
               call. = FALSE)
        }
      } else {
        p_int <- as.integer(p_raw)
        if (any(abs(p_raw - p_int) > 1e-6)) {
          stop("Numeric `period_col` in `trans_cov` must contain integer period indices (1, 2, ...).",
               call. = FALSE)
        }
      }
      trans_cov$.period <- p_int

      has_id <- id_col %in% names(trans_cov)
      if (!has_id) {
        # Shared calendar-level covariates (same across all customers)
        shared_cal <- TRUE
        trans_cov <- trans_cov[order(trans_cov$.period), , drop = FALSE]
        if (any(duplicated(trans_cov$.period))) {
          stop("Duplicate periods in shared calendar `trans_cov`.", call. = FALSE)
        }
        p_min <- trans_cov$.period[1L]
        p_max <- trans_cov$.period[nrow(trans_cov)]
        if (nrow(trans_cov) != (p_max - p_min + 1L)) {
          stop("Periods in `trans_cov` must be consecutive without gaps.", call. = FALSE)
        }
        Z_trans_dyn <- .build_design_matrix(trans_cov, trans_spec, "trans_cov")
        trans_names <- colnames(Z_trans_dyn)
        K_trans <- ncol(Z_trans_dyn)

        if (K_trans > 0L) {
          trans_mode <- "dynamic"
          # Validate coverage
          if (min(t0) < p_min - 1 - 1e-12 || max(T_cal) > p_max + 1e-12) {
            stop("`trans_cov` periods [", p_min, ", ", p_max,
                 "] do not cover all customer [t0, T_end] intervals.", call. = FALSE)
          }

          # Index helpers for C(t) = cs[idx] + frac * A[idx]
          # For period p_min..p_max, row r corresponds to period (p_min + r - 1),
          # covering [p_min + r - 2, p_min + r - 1).
          # Completed integer periods since (p_min - 1) is floor(t) - (p_min - 1).
          comp_idx <- function(t_vec) {
            f <- floor(t_vec)
            frac <- t_vec - f
            # Snap tiny floating-point dust near integers
            near_int <- abs(frac) < 1e-12
            frac[near_int] <- 0
            idx <- as.integer(f - (p_min - 1L)) + 1L
            list(idx = idx, frac = frac)
          }
          i0 <- comp_idx(t0);  idx_t0 <- i0$idx; frac_t0 <- i0$frac
          ix <- comp_idx(t_x); idx_tx <- ix$idx; frac_tx <- ix$frac
          iT <- comp_idx(T_cal); idx_T <- iT$idx; frac_T <- iT$frac

          # Precompute S_trans[i, ] = sum_{j=1}^{x_i} Z[row(p(t_ij)), ]
          S_trans <- matrix(0, nrow = N, ncol = K_trans)
          colnames(S_trans) <- trans_names
          for (i in seq_len(N)) {
            if (x[i] > 0L) {
              t_rep <- t_list[[i]][-1L]
              p_rep <- pmin(as.integer(floor(t_rep)) + 1L, p_max)
              rows_rep <- p_rep - p_min + 1L
              S_trans[i, ] <- colSums(Z_trans_dyn[rows_rep, , drop = FALSE])
            }
          }
        }
      } else {
        # Customer-specific dynamic covariates
        shared_cal <- FALSE
        trans_cov[[id_col]] <- as.character(trans_cov[[id_col]])
        # Keep only customers present in transactions and active periods [p(t0), p(T_cal)]
        c_ord_all <- match(trans_cov[[id_col]], ids)
        keep_cust <- !is.na(c_ord_all)
        trans_cov <- trans_cov[keep_cust, , drop = FALSE]
        c_ord <- c_ord_all[keep_cust]

        p_req_min <- as.integer(floor(t0)) + 1L
        # If T_cal is an exact integer M, only periods up to M are needed for C(t0, T_cal)
        T_is_int <- abs(T_cal - round(T_cal)) < 1e-12
        p_req_max <- ifelse(T_is_int, pmax(as.integer(round(T_cal)), p_req_min),
                            as.integer(floor(T_cal)) + 1L)
        keep_per <- trans_cov$.period >= p_req_min[c_ord] &
          trans_cov$.period <= p_req_max[c_ord]
        trans_cov <- trans_cov[keep_per, , drop = FALSE]
        c_ord <- c_ord[keep_per]

        ord <- order(c_ord, trans_cov$.period)
        trans_cov <- trans_cov[ord, , drop = FALSE]
        c_ord <- c_ord[ord]

        Z_trans_dyn <- .build_design_matrix(trans_cov, trans_spec, "trans_cov")
        trans_names <- colnames(Z_trans_dyn)
        K_trans <- ncol(Z_trans_dyn)

        if (K_trans > 0L) {
          trans_mode <- "dynamic"
          # Determine per-customer row bounds using rle
          rl <- rle(c_ord)
          if (length(rl$values) != N || !all(rl$values == seq_len(N))) {
            stop("Some customers in `transactions` are missing from `trans_cov`.",
                 call. = FALSE)
          }
          row_end <- cumsum(rl$lengths)
          row_start <- row_end - rl$lengths + 1L
          p_min_i <- trans_cov$.period[row_start]
          p_max_i <- trans_cov$.period[row_end]

          # Verify consecutive periods per customer
          if (any(rl$lengths != (p_max_i - p_min_i + 1L))) {
            stop("Periods in `trans_cov` must be consecutive without gaps or duplicates for every customer.",
                 call. = FALSE)
          }
          if (any(t0 < p_min_i - 1 - 1e-12) || any(T_cal > p_max_i + 1e-12)) {
            stop("`trans_cov` periods do not cover [t0, T_end] for all customers.",
                 call. = FALSE)
          }

          comp_idx_cust <- function(t_vec) {
            f <- floor(t_vec)
            frac <- t_vec - f
            near_int <- abs(frac) < 1e-12
            frac[near_int] <- 0
            idx <- row_start + as.integer(f - (p_min_i - 1L))
            list(idx = idx, frac = frac)
          }
          i0 <- comp_idx_cust(t0);    idx_t0 <- i0$idx; frac_t0 <- i0$frac
          ix <- comp_idx_cust(t_x);   idx_tx <- ix$idx; frac_tx <- ix$frac
          iT <- comp_idx_cust(T_cal); idx_T  <- iT$idx; frac_T  <- iT$frac

          # Precompute S_trans[i, ] = sum_{j=1}^{x_i} Z[row(i, p(t_ij)), ]
          S_trans <- matrix(0, nrow = N, ncol = K_trans)
          colnames(S_trans) <- trans_names
          for (i in seq_len(N)) {
            if (x[i] > 0L) {
              t_rep <- t_list[[i]][-1L]
              p_rep <- pmin(as.integer(floor(t_rep)) + 1L, p_max_i[i])
              rows_rep <- row_start[i] + (p_rep - p_min_i[i])
              S_trans[i, ] <- colSums(Z_trans_dyn[rows_rep, , drop = FALSE])
            }
          }
        }
      }
    }
  }

  # ---- Time-invariant dropout covariates (Note #19) ------------------------
  Z_drop <- matrix(numeric(0), nrow = N, ncol = 0L)
  drop_names <- character(0L)
  if (!is.null(drop_cov)) {
    drop_cov <- as.data.frame(drop_cov)
    if (!(id_col %in% names(drop_cov))) {
      stop("`drop_cov` must contain `id_col` ('", id_col, "').", call. = FALSE)
    }
    drop_cov[[id_col]] <- as.character(drop_cov[[id_col]])
    m_id <- match(ids, drop_cov[[id_col]])
    if (any(is.na(m_id))) {
      stop("Some customer IDs are missing from `drop_cov`.", call. = FALSE)
    }
    drop_spec <- if (is.null(drop_formula)) {
      setdiff(names(drop_cov), id_col)
    } else {
      drop_formula
    }
    Z_drop <- .build_design_matrix(drop_cov[m_id, , drop = FALSE], drop_spec, "drop_cov")
    drop_names <- colnames(Z_drop)
  }

  list(
    id = ids,
    N = N,
    x = x,
    t0 = t0,
    t_x = t_x,
    T_cal = T_cal,
    t_x_rel = t_x - t0,
    T_cal_rel = T_cal - t0,
    origin = origin,
    time_unit = time_unit,
    is_date = t_conv$is_date,
    trans_mode = trans_mode,
    shared_cal = shared_cal,
    trans_names = trans_names,
    Z_trans_static = Z_trans_static,
    Z_trans_dyn = Z_trans_dyn,
    S_trans = S_trans,
    idx_t0 = idx_t0, frac_t0 = frac_t0,
    idx_tx = idx_tx, frac_tx = frac_tx,
    idx_T  = idx_T,  frac_T  = frac_T,
    drop_names = drop_names,
    Z_drop = Z_drop
  )
}

#' Individual-level log-likelihood for bgnbd_ratecov()
#'
#' Parameter vector layout (unconstrained scale):
#'   c(log_r, log_alpha, log_a, log_b, beta_trans..., gamma_drop...)
#' where gamma_drop has length:
#'   - 2 * K_drop if drop_param == "both" (gamma_a..., gamma_b... per Note #19)
#'   - K_drop     if drop_param %in% c("a_only", "symmetric")
#'
#' @keywords internal
.bgnbd_ratecov_ll_ind <- function(params, prep, drop_param = "both") {
  # Guard against float64 precision collapse in lgamma(r + x) - lgamma(r)
  # when base parameters exceed ~exp(20) (~4.85e8) or underflow below exp(-20)
  if (any(!is.finite(params)) || any(params[1:4] > 20) || any(params[1:4] < -20)) {
    return(rep(-Inf, prep$N))
  }
  r     <- exp(params[1L])
  alpha <- exp(params[2L])
  a0    <- exp(params[3L])
  b0    <- exp(params[4L])

  K_trans <- length(prep$trans_names)
  K_drop  <- length(prep$drop_names)
  pos <- 4L

  # ---- Transaction effective times C(t0, tx) and C(t0, T) ------------------
  if (prep$trans_mode == "none") {
    C_tx <- prep$t_x_rel
    C_T  <- prep$T_cal_rel
    sum_log_A <- numeric(prep$N)
  } else {
    beta <- params[pos + seq_len(K_trans)]
    pos <- pos + K_trans

    if (prep$trans_mode == "static") {
      eta <- as.numeric(prep$Z_trans_static %*% beta)
      if (any(!is.finite(eta)) || max(abs(eta)) > 500) {
        return(rep(-Inf, prep$N))
      }
      A <- exp(eta)
      C_tx <- A * prep$t_x_rel
      C_T  <- A * prep$T_cal_rel
      sum_log_A <- prep$x * eta
    } else {
      # Dynamic (time-varying) transaction covariates
      eta_dyn <- as.numeric(prep$Z_trans_dyn %*% beta)
      if (any(!is.finite(eta_dyn)) || max(abs(eta_dyn)) > 500) {
        return(rep(-Inf, prep$N))
      }
      A_dyn <- exp(eta_dyn)
      cs <- c(0, cumsum(A_dyn))
      # Guard against accessing A_dyn[length(A_dyn) + 1] when frac == 0 at exact right endpoint
      A_pad <- c(A_dyn, 0)

      val_t0 <- cs[prep$idx_t0] + prep$frac_t0 * A_pad[prep$idx_t0]
      val_tx <- cs[prep$idx_tx] + prep$frac_tx * A_pad[prep$idx_tx]
      val_T  <- cs[prep$idx_T]  + prep$frac_T  * A_pad[prep$idx_T]

      C_tx <- val_tx - val_t0
      C_T  <- val_T  - val_t0
      # Numerical guard against tiny negative dust from subtraction when tx == t0
      C_tx <- pmax(C_tx, 0)
      C_T  <- pmax(C_T, 0)
      sum_log_A <- as.numeric(prep$S_trans %*% beta)
    }
  }

  # ---- Dropout parameters a_i, b_i (Note #19) ------------------------------
  if (K_drop == 0L) {
    a <- a0
    b <- b0
  } else if (drop_param == "both") {
    g_a <- params[pos + seq_len(K_drop)]
    g_b <- params[pos + K_drop + seq_len(K_drop)]
    eta_a <- as.numeric(prep$Z_drop %*% g_a)
    eta_b <- as.numeric(prep$Z_drop %*% g_b)
    if (any(!is.finite(eta_a)) || any(!is.finite(eta_b)) ||
        max(abs(eta_a)) > 500 || max(abs(eta_b)) > 500) {
      return(rep(-Inf, prep$N))
    }
    a <- a0 * exp(eta_a)
    b <- b0 * exp(eta_b)
  } else if (drop_param == "a_only") {
    g_a <- params[pos + seq_len(K_drop)]
    eta_a <- as.numeric(prep$Z_drop %*% g_a)
    if (any(!is.finite(eta_a)) || max(abs(eta_a)) > 500) {
      return(rep(-Inf, prep$N))
    }
    a <- a0 * exp(eta_a)
    b <- b0
  } else if (drop_param == "symmetric") {
    g_a <- params[pos + seq_len(K_drop)]
    eta_a <- as.numeric(prep$Z_drop %*% g_a)
    if (any(!is.finite(eta_a)) || max(abs(eta_a)) > 500) {
      return(rep(-Inf, prep$N))
    }
    a <- a0 * exp(eta_a)
    b <- b0 * exp(-eta_a)
  } else {
    stop("Unknown `drop_param`: '", drop_param, "'.", call. = FALSE)
  }

  # ---- Log-likelihood (Note #40 Eq. 6 + Note #19) --------------------------
  x <- prep$x
  log_prefix <- sum_log_A + lgamma(r + x) - lgamma(r) + r * log(alpha)
  lbeta_ab <- lbeta(a, b)

  log_t1 <- lbeta(a, b + x) - lbeta_ab - (r + x) * log(alpha + C_T)

  ll <- log_prefix + log_t1
  pos_x <- x > 0L
  if (any(pos_x)) {
    a_p <- if (length(a) == 1L) a else a[pos_x]
    b_p <- if (length(b) == 1L) b else b[pos_x]
    lbeta_ab_p <- if (length(lbeta_ab) == 1L) lbeta_ab else lbeta_ab[pos_x]
    x_p <- x[pos_x]

    log_t2 <- lbeta(a_p + 1, b_p + x_p - 1) - lbeta_ab_p -
      (r + x_p) * log(alpha + C_tx[pos_x])
    ll[pos_x] <- log_prefix[pos_x] + .log_sum_exp2(log_t1[pos_x], log_t2)
  }
  ll
}

#' Negative total log-likelihood for optimizer
#'
#' @keywords internal
.bgnbd_ratecov_negll <- function(params, prep, drop_param = "both") {
  ll <- .bgnbd_ratecov_ll_ind(params, prep, drop_param = drop_param)
  val <- -sum(ll)
  if (!is.finite(val)) return(1e30)
  val
}
