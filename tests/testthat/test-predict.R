test_that("predict.bgnbd_ratecov (no covariates) matches CLVTools::predict", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())

  clv <- CLVTools::clvdata(
    apparelTrans,
    date.format = "ymd",
    time.unit = "w",
    estimation.split = 37,
    name.id = "Id",
    name.date = "Date",
    name.price = "Price"
  )
  fit_clv <- CLVTools::bgnbd(clv, verbose = FALSE)
  pred_clv <- CLVTools::predict(fit_clv, prediction.end = 20, verbose = FALSE)

  fit_pkg <- bgnbd_ratecov(
    transactions = apparelTrans,
    T_end = 37,
    id_col = "Id",
    time_col = "Date",
    time_unit = "week"
  )
  # Inject CLVTools' exact MLE parameters so we compare prediction formulas directly
  fit_pkg$par_unconstrained <- log(unname(coef(fit_clv)))
  fit_pkg$coefficients <- coef(fit_clv)

  pred_pkg <- predict(fit_pkg, horizon = 20)
  m_idx <- match(pred_pkg$Id, as.character(pred_clv$Id))

  expect_equal(pred_pkg$p_alive, pred_clv$PAlive[m_idx], tolerance = 1e-6)
  expect_equal(pred_pkg$expected_tx, pred_clv$CET[m_idx], tolerance = 1e-5)
})

test_that("predict.bgnbd_ratecov works with dynamic future_cov (shared & customer-specific)", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelDynCov", package = "CLVTools", envir = environment())

  cal_cov <- unique(as.data.frame(apparelDynCov)[, c("Cov.Date", "High.Season")])

  fit_shared <- bgnbd_ratecov(
    transactions = apparelTrans,
    T_end = 37,
    trans_cov = cal_cov,
    trans_formula = ~ High.Season,
    id_col = "Id",
    time_col = "Date",
    period_col = "Cov.Date",
    time_unit = "week"
  )

  p_shared <- predict(fit_shared, horizon = 20, future_cov = cal_cov, period_col = "Cov.Date")
  p_cust   <- predict(fit_shared, horizon = 20, future_cov = apparelDynCov, period_col = "Cov.Date")

  expect_equal(p_shared$p_alive, p_cust$p_alive, tolerance = 1e-12)
  expect_equal(p_shared$expected_tx, p_cust$expected_tx, tolerance = 1e-11)
  expect_true(all(p_shared$p_alive >= 0 & p_shared$p_alive <= 1))
  expect_true(all(p_shared$expected_tx >= 0))

  # Zero horizon returns exact 0 expected transactions
  p0 <- predict(fit_shared, horizon = 0, future_cov = cal_cov, period_col = "Cov.Date")
  expect_equal(p0$expected_tx, rep(0, nrow(p0)))
})

test_that("predict.bgnbd_dropcov matches exact posterior Monte Carlo under a varying future covariate path", {
  set.seed(123)
  # Single customer with known history: x = 3 orders at t = 0, 2, 5; T = 8
  tx <- data.frame(
    Id   = c("1", "1", "1"),
    time = c(0.0, 2.0, 5.0),
    z    = c(0.0, 1.0, -0.5),
    stringsAsFactors = FALSE
  )
  T_end <- 8.0
  horizon <- 10.0

  # True model parameters
  r <- 1.5; a <- 4.0; s <- 1.2; b <- 3.0; g_drop <- 0.8

  # Construct a fitted-like bgnbd_dropcov object with exact known parameters
  prep <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx, T_end = T_end,
    drop_formula = ~ z, id_col = "Id", time_col = "time"
  )
  fake_fit <- structure(
    list(
      coefficients = c(r = r, a = a, s = s, b = b, drop.z = g_drop),
      par_unconstrained = c(log(c(r, a, s, b)), g_drop),
      prep = prep
    ),
    class = c("bgnbd_dropcov", "bgnbdcov")
  )

  # Varying future covariate path: future order 1 has z = 1.2, order 2 has z = -0.8,
  # order 3+ has z = 0.3
  fut_path <- data.frame(z = c(1.2, -0.8, 0.3))
  pred <- predict(fake_fit, horizon = horizon, future_cov = fut_path)

  # Exact posterior simulation given alive at T:
  # lambda | alive, hist ~ Gamma(r + x - 1, a + T - t1)
  # theta  | alive, hist ~ Gamma(s, b + B_x)
  B_x <- sum(exp(g_drop * tx$z))
  q_fut <- exp(g_drop * fut_path$z)

  M <- 60000L
  lam_draw <- stats::rgamma(M, shape = r + 3 - 1, rate = a + T_end - 0)
  th_draw  <- stats::rgamma(M, shape = s, rate = b + B_x)

  cnt <- integer(M)
  for (m in seq_len(M)) {
    t_cur <- 0
    k <- 0L
    repeat {
      dt <- stats::rexp(1L, rate = lam_draw[m])
      if (t_cur + dt > horizon) break
      t_cur <- t_cur + dt
      k <- k + 1L
      q_k <- q_fut[min(k, length(q_fut))]
      if (stats::runif(1L) < -expm1(-th_draw[m] * q_k)) break
    }
    cnt[m] <- k
  }

  mc_mean <- pred$p_alive * mean(cnt)
  mc_se   <- pred$p_alive * stats::sd(cnt) / sqrt(M)
  expect_lt(abs(pred$expected_tx - mc_mean), 3.0 * mc_se)
})

test_that("predict.bgnbd_dropcov supports shared and customer-specific future paths and intervention monotonicity", {
  set.seed(42)
  tx <- data.frame(
    Id   = c("1", "1", "2", "2", "2", "3"),
    time = c(0, 3, 0, 1.5, 4, 1),
    miss = c(0, 1, 0, 0, 1, 0),
    stringsAsFactors = FALSE
  )
  prep <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx, T_end = 10,
    drop_formula = ~ miss, id_col = "Id", time_col = "time"
  )
  fake_fit <- structure(
    list(
      coefficients = c(r = 1.2, a = 3.0, s = 1.0, b = 3.0, drop.miss = 0.9),
      par_unconstrained = c(log(c(1.2, 3.0, 1.0, 3.0)), 0.9),
      prep = prep
    ),
    class = c("bgnbd_dropcov", "bgnbdcov")
  )

  # Better future service (miss = 0) yields strictly higher expected_tx than worse (miss = 1)
  p_good <- predict(fake_fit, horizon = 12, future_cov = data.frame(miss = 0))
  p_bad  <- predict(fake_fit, horizon = 12, future_cov = data.frame(miss = 1))
  expect_true(all(p_good$expected_tx > p_bad$expected_tx))

  # Customer-specific future path matches shared path when identical across customers
  shared_path <- data.frame(miss = c(1, 0, 0))
  cust_path <- data.frame(
    Id   = rep(c("1", "2", "3"), each = 3L),
    miss = rep(c(1, 0, 0), times = 3L),
    stringsAsFactors = FALSE
  )
  p_sh <- predict(fake_fit, horizon = 12, future_cov = shared_path)
  p_cu <- predict(fake_fit, horizon = 12, future_cov = cust_path)
  expect_equal(p_sh$expected_tx, p_cu$expected_tx, tolerance = 1e-12)
})
