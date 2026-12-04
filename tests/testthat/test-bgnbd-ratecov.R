test_that("bgnbd_ratecov (no covariates) matches CLVTools::bgnbd on apparelTrans", {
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

  fit_pkg <- bgnbd_ratecov(
    transactions = apparelTrans,
    T_end = 37,
    id_col = "Id",
    time_col = "Date",
    time_unit = "week"
  )

  expect_equal(fit_pkg$convergence, 0L)
  expect_equal(fit_pkg$nobs, 600L)
  expect_equal(as.numeric(logLik(fit_pkg)), as.numeric(logLik(fit_clv)), tolerance = 1e-3)

  # Exact log-likelihood match when evaluated at CLVTools' exact MLE parameters
  clv_par_log <- log(unname(coef(fit_clv)))
  ll_at_clv <- sum(BGNBDcov:::.bgnbd_ratecov_ll_ind(clv_par_log, fit_pkg$prep))
  expect_equal(ll_at_clv, as.numeric(logLik(fit_clv)), tolerance = 1e-7)
})

test_that("static trans_cov nests identically inside dynamic trans_cov", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelStaticCov", package = "CLVTools", envir = environment())
  data("apparelDynCov", package = "CLVTools", envir = environment())

  prep_static <- BGNBDcov:::.prep_ratecov_data(
    transactions = apparelTrans,
    T_end = 37,
    trans_cov = apparelStaticCov,
    trans_formula = ~ Gender + Channel,
    id_col = "Id",
    time_col = "Date",
    time_unit = "week"
  )
  prep_dyn <- BGNBDcov:::.prep_ratecov_data(
    transactions = apparelTrans,
    T_end = 37,
    trans_cov = apparelDynCov,
    trans_formula = ~ Gender + Channel,
    id_col = "Id",
    time_col = "Date",
    period_col = "Cov.Date",
    time_unit = "week"
  )

  test_par <- c(log(c(0.7, 24, 20, 95)), 0.4, -0.3)
  ll_static <- BGNBDcov:::.bgnbd_ratecov_ll_ind(test_par, prep_static)
  ll_dyn    <- BGNBDcov:::.bgnbd_ratecov_ll_ind(test_par, prep_dyn)

  expect_equal(ll_dyn, ll_static, tolerance = 1e-12)
})

test_that("shared calendar dynamic covariates match customer-specific dynamic covariates", {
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
  fit_cust <- bgnbd_ratecov(
    transactions = apparelTrans,
    T_end = 37,
    trans_cov = apparelDynCov,
    trans_formula = ~ High.Season,
    id_col = "Id",
    time_col = "Date",
    period_col = "Cov.Date",
    time_unit = "week"
  )

  expect_equal(fit_shared$convergence, 0L)
  expect_equal(fit_cust$convergence, 0L)
  # Exact individual log-likelihood identity at the same parameters
  ll_s <- BGNBDcov:::.bgnbd_ratecov_ll_ind(fit_shared$par_unconstrained, fit_shared$prep)
  ll_c <- BGNBDcov:::.bgnbd_ratecov_ll_ind(fit_shared$par_unconstrained, fit_cust$prep)
  expect_equal(ll_s, ll_c, tolerance = 1e-11)
  expect_equal(as.numeric(logLik(fit_shared)), as.numeric(logLik(fit_cust)), tolerance = 1e-3)
  expect_equal(coef(fit_shared)["trans.High.Season"],
               coef(fit_cust)["trans.High.Season"], tolerance = 1e-2)
})

test_that("zero dynamic coefficients reduce exactly to no-covariate BG/NBD", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelDynCov", package = "CLVTools", envir = environment())

  prep0 <- BGNBDcov:::.prep_ratecov_data(
    transactions = apparelTrans, T_end = 37,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )
  prep_dyn <- BGNBDcov:::.prep_ratecov_data(
    transactions = apparelTrans, T_end = 37,
    trans_cov = apparelDynCov,
    trans_formula = ~ High.Season + Gender + Channel,
    id_col = "Id", time_col = "Date", period_col = "Cov.Date", time_unit = "week"
  )

  par0 <- log(c(0.7, 24, 20, 95))
  ll0 <- BGNBDcov:::.bgnbd_ratecov_ll_ind(par0, prep0)
  ll_dyn0 <- BGNBDcov:::.bgnbd_ratecov_ll_ind(c(par0, 0, 0, 0), prep_dyn)
  expect_equal(ll_dyn0, ll0, tolerance = 1e-12)
})

test_that("sim_bgnbd_ratecov + bgnbd_ratecov recovers true parameters", {
  set.seed(2026)
  n <- 1500L
  T_end <- 40

  # Shared calendar time-varying covariate (e.g. promo/season indicator)
  cal_cov <- data.frame(
    period = seq_len(T_end),
    promo = as.numeric(seq_len(T_end) %% 4 == 0)
  )
  # Time-invariant dropout covariate
  drop_cov <- data.frame(
    Id = as.character(seq_len(n)),
    x_drop = stats::rbinom(n, 1, 0.5)
  )

  true_r <- 1.2
  true_alpha <- 4.0
  true_a <- 0.8
  true_b <- 2.5
  true_beta <- 0.6
  true_ga <- 0.5
  true_gb <- -0.4

  sim <- sim_bgnbd_ratecov(
    n = n, T_end = T_end,
    r = true_r, alpha = true_alpha, a = true_a, b = true_b,
    beta_trans = true_beta, trans_cov = cal_cov,
    gamma_a = true_ga, gamma_b = true_gb, drop_cov = drop_cov,
    t0 = stats::runif(n, 0, 10)
  )

  fit <- bgnbd_ratecov(
    transactions = sim$transactions,
    T_end = T_end,
    trans_cov = cal_cov,
    trans_formula = ~ promo,
    drop_cov = drop_cov,
    drop_formula = ~ x_drop,
    drop_param = "both",
    id_col = "Id",
    time_col = "time",
    period_col = "period"
  )

  expect_equal(fit$convergence, 0L)
  est <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  true_vec <- c(true_r, true_alpha, true_a, true_b, true_beta, true_ga, true_gb)
  z_diff <- abs(est - true_vec) / se
  expect_true(all(z_diff < 3.5))

  # S3 methods smoke test
  s <- summary(fit)
  expect_s3_class(s, "summary.bgnbdcov")
  expect_true(is.finite(AIC(fit)))
  expect_true(is.finite(BIC(fit)))
})
