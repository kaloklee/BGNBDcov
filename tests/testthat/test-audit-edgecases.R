test_that("Fix 1: predict.bgnbd_dropcov preserves static-inside-transaction nesting when future_cov = NULL", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelStaticCov", package = "CLVTools", envir = environment())

  tx_aug <- merge(as.data.frame(apparelTrans), as.data.frame(apparelStaticCov),
                  by = "Id", sort = FALSE)

  prep_static <- BGNBDcov:::.prep_dropcov_data(
    transactions = apparelTrans, T_end = 37,
    drop_cov = apparelStaticCov, drop_formula = ~ Gender + Channel,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )
  prep_tx <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx_aug, T_end = 37,
    drop_formula = ~ Gender + Channel,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )

  par_test <- c(log(c(0.9, 20, 1.4, 5.0)), 0.45, -0.60)
  fit_s <- structure(list(par_unconstrained = par_test, prep = prep_static),
                     class = c("bgnbd_dropcov", "bgnbdcov"))
  fit_t <- structure(list(par_unconstrained = par_test, prep = prep_tx),
                     class = c("bgnbd_dropcov", "bgnbdcov"))

  p_s <- predict(fit_s, horizon = 20)
  p_t <- predict(fit_t, horizon = 20)

  expect_equal(p_t$p_alive, p_s$p_alive, tolerance = 1e-12)
  expect_equal(p_t$expected_tx, p_s$expected_tx, tolerance = 1e-12)
})

test_that("Fix 2: predict handles formula transforms, 1-row factor levels, and auto-filled static drop_cov", {
  tx <- data.frame(
    Id    = c("1", "1", "2", "2", "3", "3"),
    time  = c(0, 2, 0, 3, 0, 4),
    price = c(10, 25, 15, 40, 8, 12),
    tier  = c("A", "B", "C", "A", "B", "C"),
    stringsAsFactors = FALSE
  )
  static_dc <- data.frame(
    Id = c("1", "2", "3"),
    vip = c(0, 1, 0),
    stringsAsFactors = FALSE
  )

  fit <- bgnbd_dropcov(
    transactions = tx, T_end = 10,
    drop_formula = ~ log1p(price) + tier + vip,
    drop_cov = static_dc,
    id_col = "Id", time_col = "time"
  )

  # 1-row future_cov with single factor level "B" and omitted static `vip`
  p_auto <- predict(fit, horizon = 8, future_cov = data.frame(price = 20, tier = "B"))

  # Compare against explicitly passing customer-specific `vip`
  fc_explicit <- data.frame(
    Id = c("1", "2", "3"),
    price = c(20, 20, 20),
    tier = c("B", "B", "B"),
    vip = c(0, 1, 0),
    stringsAsFactors = FALSE
  )
  p_exp <- predict(fit, horizon = 8, future_cov = fc_explicit)

  expect_equal(p_auto$expected_tx, p_exp$expected_tx, tolerance = 1e-12)
  expect_true(all(is.finite(p_auto$expected_tx)))
})

test_that("Fix 3: extreme covariate on customer 1 causes zero precision loss for customer 2", {
  # Customer 1 has z = 45 (exp(1 * 45) ~ 3.5e19); Customer 2 has z = 0.2
  tx <- data.frame(
    Id   = c("1", "1", "2", "2", "2"),
    time = c(0, 2, 0, 1.5, 4.0),
    z    = c(45, 45, 0.2, -0.1, 0.3),
    stringsAsFactors = FALSE
  )
  prep_both <- BGNBDcov:::.prep_dropcov_data(
    tx, T_end = 6, drop_formula = ~ z, id_col = "Id", time_col = "time"
  )
  prep_c2 <- BGNBDcov:::.prep_dropcov_data(
    tx[tx$Id == "2", ], T_end = 6, drop_formula = ~ z, id_col = "Id", time_col = "time"
  )

  par_test <- c(log(c(1.2, 3.0, 1.1, 2.5)), 1.0)
  ll_both <- BGNBDcov:::.bgnbd_dropcov_ll_ind(par_test, prep_both)
  ll_c2   <- BGNBDcov:::.bgnbd_dropcov_ll_ind(par_test, prep_c2)
  expect_equal(ll_both[2L], ll_c2[1L], tolerance = 1e-12)

  # Same check for customer-specific dynamic covariates in bgnbd_ratecov
  dyn_cov <- data.frame(
    Id     = rep(c("1", "2"), each = 6L),
    period = rep(1:6, times = 2L),
    z      = c(rep(45, 6L), c(0.1, 0.2, -0.1, 0.3, 0.0, 0.2)),
    stringsAsFactors = FALSE
  )
  prep_r_both <- BGNBDcov:::.prep_ratecov_data(
    tx[, c("Id", "time")], T_end = 6, trans_cov = dyn_cov, trans_formula = ~ z,
    id_col = "Id", time_col = "time", period_col = "period"
  )
  prep_r_c2 <- BGNBDcov:::.prep_ratecov_data(
    tx[tx$Id == "2", c("Id", "time")], T_end = 6,
    trans_cov = dyn_cov[dyn_cov$Id == "2", ], trans_formula = ~ z,
    id_col = "Id", time_col = "time", period_col = "period"
  )
  ll_r_both <- BGNBDcov:::.bgnbd_ratecov_ll_ind(par_test, prep_r_both)
  ll_r_c2   <- BGNBDcov:::.bgnbd_ratecov_ll_ind(par_test, prep_r_c2)
  expect_equal(ll_r_both[2L], ll_r_c2[1L], tolerance = 1e-12)
})

test_that("Fix 4: integer right-endpoint transaction matches between shared and customer-specific trans_cov", {
  tx <- data.frame(
    Id   = c("1", "1", "2"),
    time = c(0.0, 5.0, 1.0),  # Customer 1 has repeat tx at exact integer T_end = 5.0
    stringsAsFactors = FALSE
  )
  cal_cov <- data.frame(
    period = 1:8,
    promo  = c(0, 0, 0, 0, 0, 1, 0, 0)  # Period 5 has 0, Period 6 has 1!
  )
  cust_cov <- rbind(
    cbind(Id = "1", cal_cov, stringsAsFactors = FALSE),
    cbind(Id = "2", cal_cov, stringsAsFactors = FALSE)
  )

  prep_sh <- BGNBDcov:::.prep_ratecov_data(
    tx, T_end = 5.0, trans_cov = cal_cov, trans_formula = ~ promo,
    id_col = "Id", time_col = "time", period_col = "period"
  )
  prep_cu <- BGNBDcov:::.prep_ratecov_data(
    tx, T_end = 5.0, trans_cov = cust_cov, trans_formula = ~ promo,
    id_col = "Id", time_col = "time", period_col = "period"
  )

  par_test <- c(log(c(1.1, 2.5, 0.9, 3.0)), 0.85)
  expect_equal(
    BGNBDcov:::.bgnbd_ratecov_ll_ind(par_test, prep_cu),
    BGNBDcov:::.bgnbd_ratecov_ll_ind(par_test, prep_sh),
    tolerance = 1e-12
  )
})

test_that("Fix 5: removable poles at a = 1 and a + b + x = 1 in predict.bgnbd_ratecov, plus max_k warning", {
  tx <- data.frame(Id = c("1", "2", "2"), time = c(0, 0, 3), stringsAsFactors = FALSE)
  prep <- BGNBDcov:::.prep_ratecov_data(tx, T_end = 10, id_col = "Id", time_col = "time")

  # Pole 1: a = 0.5, b = 0.5, x = 0 (c = a + b + x - 1 = 0 for customer 1)
  fit_c0 <- structure(
    list(par_unconstrained = log(c(1.2, 4.0, 0.5, 0.5)), drop_param = "both", prep = prep),
    class = c("bgnbd_ratecov", "bgnbdcov")
  )
  p_c0 <- predict(fit_c0, horizon = 5)
  expect_true(all(is.finite(p_c0$expected_tx)))

  # Verify customer 1 (x = 0) against exact 1D quadrature
  integrand <- function(p) {
    ((1 - ((4 + 10) / (4 + 10 + p * 5))^1.2) / p) * stats::dbeta(p, 0.5, 0.5)
  }
  ex_val <- stats::integrate(integrand, 0, 1, rel.tol = 1e-10)$value
  expect_equal(p_c0$expected_tx[1L], ex_val, tolerance = 1e-6)

  # Pole 2: a = 1.0 exact
  fit_a1 <- structure(
    list(par_unconstrained = log(c(1.2, 4.0, 1.0, 2.5)), drop_param = "both", prep = prep),
    class = c("bgnbd_ratecov", "bgnbdcov")
  )
  p_a1 <- predict(fit_a1, horizon = 5)
  expect_true(all(is.finite(p_a1$expected_tx)))

  # Truncation warning when max_k is set artificially tiny
  prep_d <- BGNBDcov:::.prep_dropcov_data(tx, T_end = 10, id_col = "Id", time_col = "time")
  fit_d <- structure(
    list(par_unconstrained = log(c(1.2, 4.0, 1.0, 2.5)), prep = prep_d),
    class = c("bgnbd_dropcov", "bgnbdcov")
  )
  expect_warning(predict(fit_d, horizon = 20, max_k = 2L), "reached `max_k")
})
