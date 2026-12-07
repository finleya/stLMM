test_that("a signed residual power matches an integrated Gaussian posterior", {
  set.seed(651)
  dat <- data.frame(x = exp(seq(-1.5, 1.5, length.out = 60)))
  dat$y <- 1.2 + rnorm(nrow(dat), sd = 0.7 * dat$x^(-0.6))
  fit <- stLMM(y ~ resid(scale_by = power_scale(x, reference = 1)), dat,
               priors = list(resid = list(delta = normal(0.2, 0.7), tau_sq = ig(3, 1))),
               n_samples = 16000, verbose = FALSE)

  # Integrate the flat intercept and IG variance analytically at each power.
  grid <- seq(-3, 3, by = 0.005)
  shape <- 3 + (nrow(dat) - 1) / 2
  reference <- vapply(grid, function(d){
    w <- dat$x^(-2 * d)
    center <- weighted.mean(dat$y, w)
    rate <- 1 + sum(w * (dat$y - center)^2) / 2
    log_mass <- dnorm(d, 0.2, 0.7, log = TRUE) + sum(log(w))/2 -
      log(sum(w))/2 - shape * log(rate)
    c(log_mass = log_mass, variance = rate / (shape - 1))
  }, numeric(2))
  mass <- exp(reference[1, ] - max(reference[1, ]))
  draws <- as_samples(fit, burn = 1000)
  expect_equal(colnames(fit$samples$scale), "resid_delta")
  expect_equal(draws$resid_delta, fit$samples$scale[draws$.iteration, "resid_delta"])
  expect_null(fit$samples$residual_variance)
  spec <- fit$term_description$global$residual$scale_by
  expect_equal(spec$parameter, "resid_delta")
  expect_equal(spec$column, "x")
  expect_equal(spec$reference, 1)
  expect_lt(abs(mean(draws$resid_delta) - weighted.mean(grid, mass)), 0.015)
  expect_lt(abs(mean(draws$tau_sq) - weighted.mean(reference[2, ], mass)), 0.02)
  expect_lt(max(abs(quantile(draws$resid_delta, c(.1, .9)) -
                      approx(cumsum(mass)/sum(mass), grid, c(.1, .9), ties = "ordered")$y)), 0.03)
})

test_that("likelihood, recovery and prediction use the power from each selected draw", {
  set.seed(652)
  dat <- data.frame(site = rep(letters[1:4], each = 4), x = rep(c(1, 2, 4, 8), 4))
  dat$y <- rnorm(16, as.integer(factor(dat$site)), sqrt(dat$x / 2))
  dat$y[16] <- dat$x[16] <- NA_real_
  for(collapse in c(FALSE, TRUE)){
    fit <- stLMM(y ~ iid(site) + resid(scale_by = power_scale(x, reference = 2)), dat,
                 priors = list(iid_1 = list(sigma_sq = ig(3, 2)),
                               resid = list(delta = normal(0, 1))),
                 collapse_iid = collapse, n_samples = 2000, verbose = FALSE)
    subset <- list(start = 101L, thin = 3L)
    if(collapse) fit <- recover(fit, sub_sample = subset)
    draws <- as_samples(fit)
    mu <- fitted(fit, summary = FALSE, sub_sample = subset)
    idx <- attr(mu, "draw_index")
    obs <- which(!is.na(dat$y))
    delta <- fit$samples$scale[idx, "resid_delta"]
    tau <- sqrt(fit$tau_sq_samples[idx])
    sd <- tau * exp(outer(delta, log(dat$x[obs] / 2)))
    expected <- vapply(obs, function(i) dnorm(dat$y[i], mu[, i], sd[, i], log = TRUE),
                       numeric(length(idx)))
    ll <- log_lik(fit, sub_sample = subset)
    expect_equal(as.vector(ll), as.vector(expected))
    expect_equal(draws$resid_delta, fit$samples$scale[draws$.iteration, "resid_delta"])

    if(collapse){
      # Each recovered group coefficient has a known conditional Gaussian law.
      first <- which(dat$site == "a")
      w <- 1 / sd[, first]^2
      variance <- 1 / (1 / fit$iid_sigma_sq_samples[idx, 1] + rowSums(w))
      center <- variance * rowSums(w * (rep(dat$y[first], each = length(idx)) - fit$beta_samples[idx, 1]))
      z <- (fit$alpha_samples[, 1] - center) / sqrt(variance)
      expect_lt(abs(mean(z)), 0.15)
      expect_lt(abs(mean(z^2) - 1), 0.2)
    }

    newdat <- data.frame(site = c("b", "a"), x = c(2, 9))
    set.seed(653)
    pred <- predict(fit, newdat, sub_sample = subset, y_samples = TRUE)
    set.seed(653)
    noise <- matrix(rnorm(2 * length(idx)), ncol = 2, byrow = TRUE)
    expect_equal(as.vector(pred$y_samples - pred$mu_samples),
                 as.vector(noise * tau * exp(outer(delta, log(newdat$x / 2)))))
  }
})

test_that("residual powers validate prior, identifiability and extreme proposals", {
  dat <- data.frame(x = c(0.5, 1, 2), y = c(-1, 0, 1))
  run <- function(x, prior, start = NULL, tune = 0.1){
    stLMM(y ~ resid(scale_by = power_scale(x, reference = 1)), data.frame(x = x, y = dat$y),
          priors = list(resid = list(delta = prior)), starting = list(resid = start),
          tuning = list(resid = list(delta = tune)), n_samples = 15,
          warmup = FALSE, verbose = FALSE)
  }
  expect_error(run(dat$x, ig(2, 1)), "normal")
  expect_error(run(dat$x, normal(0, -1)), "positive")
  expect_error(run(rep(2, 3), normal()), "identify")
  expect_error(run(rep(1, 3), normal(), list(tau_sq = fixed(1))), "identify")
  expect_error(run(dat$x, normal(), tune = 0), "fixed")
  set.seed(654)
  fit <- run(dat$x, normal(), list(tau_sq = fixed(1), delta = -0.1), tune = 1e7)
  expect_equal(unname(fit$samples$scale[, 1]), rep(-0.1, 15))
})
