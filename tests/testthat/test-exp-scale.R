test_that("an exponential residual slope matches the integrated Gaussian posterior", {
  set.seed(891)
  x <- seq(-3, 1, length.out = 51)
  x0 <- -1
  dat <- data.frame(x = x, y = rnorm(length(x), 1.4, 0.7 * exp(0.35 * (x - x0))))
  form <- y ~ resid(scale_by = exp_scale(x, reference = x0))
  fit <- stLMM(form, dat, priors = list(resid = list(slope = normal(0, 0.7), tau_sq = ig(3, 1))),
               n_samples = 16000, verbose = FALSE)

  # Integrate the flat intercept and IG baseline variance at each slope.
  grid <- seq(-2, 2, by = 0.005)
  shape <- 3 + (nrow(dat) - 1) / 2
  lp <- vapply(grid, function(b){
    w <- exp(-2 * b * (x - x0))
    rate <- 1 + sum(w * (dat$y - weighted.mean(dat$y, w))^2) / 2
    dnorm(b, 0, 0.7, log = TRUE) + sum(log(w))/2 - log(sum(w))/2 - shape * log(rate)
  }, numeric(1))
  draws <- as_samples(fit, burn = 1000)
  expect_identical(colnames(fit$samples$scale), "resid_slope")
  expect_lt(abs(mean(draws$resid_slope) - weighted.mean(grid, exp(lp - max(lp)))), 0.015)
  expect_equal(draws$resid_slope, fit$samples$scale[draws$.iteration, "resid_slope"])
  expect_equal(fit$term_description$global$residual$scale_by$reference, x0)

  run <- function(formula, start){
    set.seed(892)
    stLMM(formula, dat, starting = start, n_samples = 30, verbose = FALSE)
  }
  zero <- run(form, list(resid = list(slope = fixed(0))))
  ordinary <- run(y ~ 1, NULL)
  expect_identical(zero$beta_samples, ordinary$beta_samples)
  expect_identical(zero$tau_sq_samples, ordinary$tau_sq_samples)
  dat$v <- 0.49 * exp(2 * 0.35 * (x - x0))
  known <- run(y ~ resid(model = "fixed", variance = v), NULL)
  scaled <- run(form, list(resid = list(tau_sq = fixed(0.49), slope = fixed(0.35))))
  expect_equal(log_lik(known), log_lik(scaled))
  expect_equal(scaled$beta_samples, known$beta_samples)
})

test_that("shared exponential and private term slopes follow both IID strategies", {
  d <- data.frame(x = c(-2, -1, 0, 1, 0, -1), g = rep(letters[1:3], 2),
                  s = 1:6, y = c(0.3, -0.2, 1, NA, 0, 0.7))
  nd <- data.frame(x = c(-1, 0, 2), g = c("a", "new", "new"), s = c(2, 7, 7))
  run <- function(exponential, collapse, reject = FALSE){
    # Both curves give exactly the same row multiplier on these covariates.
    d$h <- exp(d$x + 1)
    nd$h <- exp(nd$x + 1)
    if(exponential){
      shared <- exp_scale(x, -1, share = "exposure")
      private <- exp_scale(x, -1)
      name <- "slope"
    } else {
      shared <- power_scale(h, 1, share = "exposure")
      private <- power_scale(h, 1)
      name <- "delta"
    }
    start <- list(resid = list(tau_sq = fixed(0.5)),
                  gp_1 = list(sigma_sq = fixed(0.8), phi = fixed(0.4)))
    prior <- list(iid_1 = list(sigma_sq = ig(3, 1)))
    prior$iid_1[[paste0("scale_", name)]] <- normal(0, 0.4)
    prior$scale$exposure[[name]] <- normal(0, 0.6)
    tune <- list()
    if(reject) tune$scale$exposure[[name]] <- 1e8
    set.seed(893)
    rec <- recover(stLMM(y ~ gp(s, scale_by = shared) + resid(scale_by = shared) +
                           iid(g, scale_by = private), d, starting = start, priors = prior,
                         tuning = tune, collapse_iid = collapse, metropolis = "by_term",
                         warmup = FALSE, n_samples = 120, verbose = FALSE),
                   sub_sample = list(start = 2L, thin = 3L))
    key <- paste0("shared_exposure_", name)
    iid_key <- paste0("iid_1_scale_", name)
    expect_setequal(colnames(rec$samples$scale), c(key, iid_key))
    if(reject) expect_true(all(rec$samples$scale[, key] == 0))
    set.seed(894)
    pred <- predict(rec, nd, joint = TRUE, y_samples = TRUE, allow_new_levels = TRUE)
    list(coef = unname(rec$samples$scale), fitted = fitted(rec, summary = FALSE),
         ll = log_lik(rec), mean = pred$mu_samples, response = pred$y_samples)
  }
  for(collapse in c(FALSE, TRUE)){
    for(reject in c(FALSE, TRUE)){
      expect_equal(run(TRUE, collapse, reject), run(FALSE, collapse, reject), tolerance = 1e-10)
    }
  }
})

test_that("scale functions validate observed inputs, sharing and residual controls", {
  expect_error(exp_scale(x), "reference")
  expect_error(exp_scale(x, Inf), "reference")
  expect_error(exp_scale(log(x), 0), "bare column")
  sc <- exp_scale(x, 0)
  expect_error(resid(group = g, scale_by = sc), "group")
  expect_error(resid(variance = v, scale_by = sc), "variance")
  expect_error(resid(vhat = v, scale_by = sc), "vhat")
  d <- data.frame(y = c(1, -1, 0), x = c(-1, 0, 2))
  d$g <- c("slope", "delta", "slope")
  grouped <- stLMM(y ~ resid(model = "group", group = g), d,
                   priors = list(resid = list(slope = ig(3, 1), delta = ig(3, 2))),
                   n_samples = 10, verbose = FALSE)
  expect_identical(grouped$backend$residual_model$type, "group_ig_variance")
  expect_error(stLMM(y ~ resid(scale_by = sc), d,
                     priors = list(resid = list(delta = normal()))), "requires scale_by")
  expect_error(stLMM(y ~ 1, d, starting = list(resid = list(slope = fixed(0)))), "requires scale_by")
  expect_error(stLMM(y ~ resid(scale_by = sc), transform(d, x = Inf),
                     priors = list(resid = list(slope = normal()))), "finite")
  expect_error(stLMM(y ~ gp(x, scale_by = power_scale(x, 1, "t")) +
                       resid(scale_by = exp_scale(x, 1, "t")), d), "conflicting")
})
