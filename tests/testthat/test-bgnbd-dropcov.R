test_that("bgnbd_dropcov log-likelihood matches Braun et al. (2015) Eq. 3 verbatim", {
  # Hand-crafted dataset covering x = 1, x = 2, x = 4 and non-zero t1
  tx <- data.frame(
    Id   = c("1", "2", "2", "3", "3", "3", "3"),
    time = c(1.0, 0.5, 4.2, 0.0, 2.0, 5.5, 8.1),
    z1   = c(0.5, -0.3, 1.2, 0.0, 0.8, -0.5, 0.2),
    stringsAsFactors = FALSE
  )
  T_end <- 10.0

  prep <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx, T_end = T_end,
    drop_formula = ~ z1, id_col = "Id", time_col = "time"
  )

  r <- 1.3; a <- 3.2; s <- 0.9; b <- 2.4; g <- 0.65
  ll_pkg <- BGNBDcov:::.bgnbd_dropcov_ll_ind(c(log(c(r, a, s, b)), g), prep)

  # Direct evaluation of Braun, Schweidel, & Stein (2015) Eq. (3)
  ll_eq3 <- vapply(unique(tx$Id), function(id) {
    sub <- tx[tx$Id == id, ]
    x <- nrow(sub)
    t1 <- sub$time[1L]
    t_x <- sub$time[x]
    q <- exp(g * sub$z1)
    B_x <- sum(q)
    B_prev <- if (x == 1L) 0 else sum(q[-x])

    L <- (gamma(r + x - 1) / gamma(r)) *
      (a^r / (a + t_x - t1)^(r + x - 1)) *
      (b / (b + B_prev))^s *
      (1 - ((b + B_prev) / (b + B_x))^s *
         (1 - ((a + t_x - t1) / (a + T_end - t1))^(r + x - 1)))
    log(L)
  }, numeric(1L))

  expect_equal(ll_pkg, unname(ll_eq3), tolerance = 1e-12)
})

test_that("static drop_cov nests identically inside transaction-level drop_formula", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelStaticCov", package = "CLVTools", envir = environment())

  # Merge static covariates onto every transaction row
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

  expect_equal(prep_static$drop_mode, "static")
  expect_equal(prep_tx$drop_mode, "transaction")

  par_test <- c(log(c(0.8, 20, 1.5, 6.0)), 0.35, -0.45)
  ll_static <- BGNBDcov:::.bgnbd_dropcov_ll_ind(par_test, prep_static)
  ll_tx     <- BGNBDcov:::.bgnbd_dropcov_ll_ind(par_test, prep_tx)
  expect_equal(ll_tx, ll_static, tolerance = 1e-12)
})

test_that("zero dropout coefficients reduce exactly to no-covariate G2G/NBD", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())

  tx_aug <- as.data.frame(apparelTrans)
  tx_aug$log_price <- as.numeric(scale(log1p(pmax(tx_aug$Price, 0))))

  prep0 <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx_aug, T_end = 37,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )
  prep1 <- BGNBDcov:::.prep_dropcov_data(
    transactions = tx_aug, T_end = 37,
    drop_formula = ~ log_price,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )

  par0 <- log(c(0.8, 20, 1.5, 6.0))
  expect_equal(
    BGNBDcov:::.bgnbd_dropcov_ll_ind(c(par0, 0), prep1),
    BGNBDcov:::.bgnbd_dropcov_ll_ind(par0, prep0),
    tolerance = 1e-12
  )
})

test_that("sim_bgnbd_dropcov + bgnbd_dropcov recovers true parameters", {
  set.seed(2026)
  n <- 1500L
  T_end <- 40

  trans_cov <- data.frame(
    Id = as.character(seq_len(n)),
    x_trans = stats::rbinom(n, 1, 0.5)
  )

  # Transaction attributes: service shortfall (increases churn) & exceed (reduces churn)
  attr_gen <- function(m) {
    u <- stats::runif(m)
    cbind(
      miss   = as.numeric(u < 0.20),
      exceed = as.numeric(u > 0.75)
    )
  }

  true_r <- 1.2
  true_a <- 4.0
  true_s <- 1.1
  true_b <- 3.5
  true_gt <- 0.45
  true_gd <- c(miss = 0.70, exceed = -0.50)

  sim <- sim_bgnbd_dropcov(
    n = n, T_end = T_end,
    r = true_r, a = true_a, s = true_s, b = true_b,
    gamma_drop = true_gd, attr_gen = attr_gen,
    gamma_trans = true_gt, trans_cov = trans_cov,
    t1 = stats::runif(n, 0, 10)
  )

  fit <- bgnbd_dropcov(
    transactions = sim$transactions,
    T_end = T_end,
    drop_formula = ~ miss + exceed,
    trans_cov = trans_cov,
    trans_formula = ~ x_trans,
    id_col = "Id",
    time_col = "time"
  )

  expect_equal(fit$convergence, 0L)
  est <- coef(fit)
  se <- sqrt(diag(vcov(fit)))
  true_vec <- c(true_r, true_a, true_s, true_b, true_gt, true_gd)
  z_diff <- abs(est - true_vec) / se
  expect_true(all(z_diff < 3.5))

  s <- summary(fit)
  expect_s3_class(s, "summary.bgnbdcov")
  expect_true(is.finite(AIC(fit)))
  expect_true(is.finite(BIC(fit)))
})

test_that("bgnbd_dropcov fits cleanly on modified apparelTrans (Price + static covariates)", {
  skip_if_not_installed("CLVTools")
  data("apparelTrans", package = "CLVTools", envir = environment())
  data("apparelStaticCov", package = "CLVTools", envir = environment())

  tx_aug <- as.data.frame(apparelTrans)
  tx_aug$log_price <- as.numeric(scale(log1p(pmax(tx_aug$Price, 0))))

  fit0 <- bgnbd_dropcov(
    transactions = tx_aug, T_end = 37,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )
  fit1 <- bgnbd_dropcov(
    transactions = tx_aug, T_end = 37,
    drop_formula = ~ log_price + Gender,
    drop_cov = apparelStaticCov,
    trans_cov = apparelStaticCov,
    trans_formula = ~ Gender + Channel,
    id_col = "Id", time_col = "Date", time_unit = "week"
  )

  expect_equal(fit0$convergence, 0L)
  expect_equal(fit1$convergence, 0L)
  expect_gt(as.numeric(logLik(fit1)), as.numeric(logLik(fit0)))
})
