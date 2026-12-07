test_that("both IID samplers match a dense random-intercept and slope posterior", {
  d <- data.frame(g = rep(letters[1:4], each = 2), x = c(.3, 2.5, .6, 1.4, 2.3, .4, 1.3, 3),
                  z = c(-1, 1, .5, 0, -1, .3, 0, 1), y = c(1.5, -.2, .8, .2, .1, -.9, .4, -.2))
  S <- matrix(c(3, .7, .7, 2), 2)
  tau_sq <- .35
  # Integrate b exactly. Each group contributes a bivariate Gaussian density.
  # Integrate over the remaining parameters with independent prior draws.
  set.seed(2947)
  N <- 60000
  delta <- rnorm(N, -.15, .5)
  P <- rWishart(N, 8, solve(S))
  determinant <- P[1,1,] * P[2,2,] - P[1,2,]^2
  v0 <- P[2,2,] / determinant
  v1 <- P[1,1,] / determinant
  cov01 <- -P[1,2,] / determinant
  logw <- numeric(N)
  for(i in seq(1L, nrow(d), 2L)){
    j <- i + 1L
    h <- d$x[i]^delta
    k <- d$x[j]^delta
    a <- h^2 * (tau_sq + v0 + 2*d$z[i]*cov01 + d$z[i]^2*v1)
    b <- k^2 * (tau_sq + v0 + 2*d$z[j]*cov01 + d$z[j]^2*v1)
    c12 <- h*k * (v0 + (d$z[i] + d$z[j])*cov01 + d$z[i]*d$z[j]*v1)
    detV <- a*b - c12^2
    logw <- logw - (log(detV) + (b*d$y[i]^2 - 2*c12*d$y[i]*d$y[j] + a*d$y[j]^2)/detV)/2
  }
  weights <- exp(logw - max(logw))
  target <- apply(cbind(delta, v0, cov01, v1, delta^2), 2, weighted.mean, w = weights)
  expect_gt(sum(weights)^2/sum(weights^2), 5000)
  sc <- power_scale(x, 1, share = "amplitude")
  form <- y ~ 0 + iid(g, ~ 1 + z, scale_by = sc) + resid(scale_by = sc)
  pr <- list(iid_1 = list(covariance = iw(8, S)), scale = list(amplitude = list(delta = normal(-.15, .5))))
  for(collapse in c(FALSE, TRUE)){
    set.seed(2974)
    fit <- stLMM(form, d, priors = pr, starting = list(resid = list(tau_sq = fixed(tau_sq))),
                 collapse_iid = collapse, n_samples = 16000, verbose = FALSE)
    p <- fit$samples$scale[, "shared_amplitude_delta"]
    keep <- 1001:16000
    means <- colMeans(cbind(p, fit$iid_covariance_samples, p^2)[keep, ])
    expect_lt(max(abs(unname(means) - unname(target))), .035)

    subset <- list(start = 101L, thin = 9L)
    if(collapse) fit <- recover(fit, sub_sample = subset)
    idx <- seq.int(101L, 16000L, 9L)
    alpha <- if(collapse) fit$alpha_samples else fit$alpha_samples[idx, , drop = FALSE]
    loading <- exp(outer(p[idx], log(d$x)))
    mean_ref <- as.matrix(alpha %*% Matrix::t(fit$backend$Z)) * loading
    expect_equal(as.vector(fitted(fit, sub_sample = subset, summary = FALSE)), as.vector(mean_ref))
    pred <- predict(fit, d, sub_sample = subset)
    expect_equal(as.vector(pred$mu_samples), as.vector(mean_ref))
    ll <- dnorm(rep(d$y, each = length(idx)), mean_ref, sqrt(tau_sq)*loading, log = TRUE)
    expect_equal(as.vector(log_lik(fit, sub_sample = subset)), as.vector(ll))

    # The same new group gets one coefficient vector per draw, with three different loadings.
    nd <- data.frame(g = rep("new", 3), x = c(.5, 2, 3), z = c(0, 1, 2))
    new <- predict(fit, nd, sub_sample = subset, allow_new_levels = TRUE)$mu_samples
    base <- new / exp(outer(p[idx], log(nd$x)))
    expect_equal(base[, 3] - base[, 1], 2 * (base[, 2] - base[, 1]), ignore_attr = TRUE)
    intercept <- base[, 1]
    slope <- base[, 2] - intercept
    covar <- fit$iid_covariance_samples[idx, ]
    z0 <- intercept / sqrt(covar[, 1])
    z1 <- (slope - intercept * covar[, 2]/covar[, 1]) /
      sqrt(covar[, 3] - covar[, 2]^2/covar[, 1])
    expect_lt(max(abs(cov(cbind(z0, z1)) - diag(2))), .1)
    expect_error(predict(fit, nd[c("g", "z")], sub_sample = subset, allow_new_levels = TRUE), "numeric column")
  }
})

test_that("a fixed whole-IID power reproduces transformed random slopes", {
  d <- expand.grid(g = letters[1:3], stand = c("north", "south"), occasion = 1:3)
  d$x <- exp(sin(seq_len(nrow(d))))
  d$z <- rep(c(0, -2, 1), 6)
  d$m <- (d$x/2)^(-.4)
  d$mz <- d$m * d$z
  d$y <- cos(seq_len(nrow(d))); d$y[7] <- NA
  for(collapsed in c(FALSE, TRUE)){
    base <- y ~ 0 + iid(g, ~ 0 + m + mz, by = stand, cov_params = "separate", cov_model = "independent")
    scaled <- y ~ 0 + iid(g, ~ 1 + z, by = stand, cov_params = "separate", cov_model = "independent",
                          scale_by = power_scale(x, 2))
    run <- function(form, power){
      set.seed(2147)
      st <- list(tau_sq = fixed(.4))
      if(power) st$iid_1 <- list(scale_delta = fixed(-.4))
      fit <- stLMM(form, d, starting = st, priors = list(iid_1 = list(sigma_sq = ig(4, 1))),
                   collapse_iid = collapsed, n_samples = 40, verbose = FALSE)
      if(collapsed) recover(fit) else fit
    }
    ref <- run(base, FALSE)
    fit <- run(scaled, TRUE)
    expect_null(fit$samples$scale)
    expect_equal(unname(fit$alpha_samples), unname(ref$alpha_samples), tolerance = 1e-11)
    expect_equal(as.vector(predict(fit, d)$mu_samples), as.vector(predict(ref, d)$mu_samples))
    nd <- d[c(3, 6, 10), ]; nd$g <- "new"
    set.seed(554)
    a <- predict(fit, nd, allow_new_levels = TRUE)$mu_samples
    set.seed(554)
    b <- predict(ref, nd, allow_new_levels = TRUE)$mu_samples
    expect_equal(a, b, tolerance = 1e-11)
  }
})

test_that("a private IID power with a GP matches the integrated Gaussian likelihood", {
  d <- data.frame(s = c(0, .3, .85, 1, 1.35, 2), x = c(.2, 2.1, .6, 3, .35, 1.8),
                  g = rep(letters[1:3], 2), y = c(.2, 1.4, -.2, -.6, .4, -1.2))
  G <- outer(d$g, d$g, "==")
  V0 <- .6 * exp(-.7 * as.matrix(dist(d$s))) + diag(.3, 6)
  grid <- expand.grid(delta = seq(-2.8, 2.8, by = .06), log_var = seq(-5, 3, by = .1))
  logw <- mapply(function(delta, lv){
    V <- V0 + exp(lv) * G * tcrossprod(d$x^delta)
    L <- chol(V)
    -sum(log(diag(L))) - sum(forwardsolve(t(L), d$y)^2)/2 +
      dnorm(delta, 0, .55, log = TRUE) - 4*lv - exp(-lv)
  }, grid$delta, grid$log_var)
  mass <- exp(logw - max(logw))
  target <- weighted.mean(grid$delta, mass)
  for(collapsed in c(FALSE, TRUE)){
    set.seed(2949)
    fit <- stLMM(y ~ 0 + gp(s) + iid(g, scale_by = power_scale(x, 1)), d,
                 priors = list(iid_1 = list(sigma_sq = ig(4, 1), scale_delta = normal(0, .55))),
                 starting = list(tau_sq = fixed(.3), gp_1 = list(phi = fixed(.7), sigma_sq = fixed(.6))),
                 collapse_iid = collapsed, n_samples = 13000, verbose = FALSE)
    p <- fit$samples$scale[, "iid_1_scale_delta"]
    expect_lt(abs(mean(p[1001:13000]) - target), .025)
    expect_lt(abs(mean(fit$iid_sigma_sq_samples[1001:13000, 1]) - weighted.mean(exp(grid$log_var), mass)), .035)
    rec <- recover(fit, sub_sample = list(start = 101, thin = 13))
    idx <- rec$recover_iter
    b <- if(collapsed) rec$alpha_samples else rec$alpha_samples[idx, , drop = FALSE]
    y <- sweep(-as.matrix(b %*% Matrix::t(fit$backend$Z)) * exp(outer(p[idx], log(d$x))), 2, d$y, "+")
    # Conditional on group effects and power, the GP has a known Gaussian law.
    K <- V0 - diag(.3, 6)
    L <- chol(solve(K) + diag(1/.3, 6))
    z <- rec$w_samples$gp_1 %*% t(L) - t(forwardsolve(t(L), t(y)/.3))
    expect_lt(max(abs(colMeans(z))), .12)
    expect_lt(max(abs(cov(z) - diag(6))), .16)
  }
})

test_that("IID power identification accounts for independent parent baselines", {
  d <- data.frame(y = 1:6, g = rep(letters[1:3], 2), stand = rep(c("A", "B"), each = 3),
                  x = rep(c(1, 2), each = 3))
  pr <- list(iid_1 = list(sigma_sq = ig(4, 1), scale_delta = normal()))
  f <- y ~ iid(g, by = stand, cov_params = "separate", scale_by = power_scale(x, 1))
  expect_error(stLMM(f, d, priors = pr, n_samples = 5, verbose = FALSE), "identify")
  d$x[2] <- 1.5
  fit <- stLMM(f, d, priors = pr, n_samples = 8, verbose = FALSE)
  expect_equal(colnames(fit$samples$scale), "iid_1_scale_delta")
  expect_length(fit$term_description$random_effects$terms, 2L)
})

test_that("private IID powers follow covariance ownership under by_term", {
  d <- expand.grid(g = letters[1:3], stand = c("a", "b"), t = 1:2)
  d$x <- seq(.4, 2.6, length.out = nrow(d)); d$y <- sin(d$x)
  pr <- list(iid_1 = list(sigma_sq = log_normal(-.3, .6), scale_delta = normal()))
  for(collapsed in c(FALSE, TRUE)){
    for(by in c(FALSE, TRUE)){
      f <- if(by) y ~ iid(g, by = stand, cov_params = "separate", scale_by = power_scale(x, 1)) else
        y ~ iid(g, scale_by = power_scale(x, 1))
      fit <- stLMM(f, d, priors = pr, n_samples = 25, collapse_iid = collapsed,
                   metropolis = "by_term", warmup = FALSE, verbose = FALSE)
      blocks <- lapply(fit$adaptive_metropolis$blocks, "[[", "parameter_labels")
      power_block <- blocks[[which(vapply(blocks, function(b) "iid_1_scale_delta" %in% b, logical(1)))]]
      expect_length(power_block, if(by) 1L else 2L)
      expect_equal(sum(unlist(blocks) == "iid_1_scale_delta"), 1)
    }
  }
})
