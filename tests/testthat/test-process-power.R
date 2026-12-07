test_that("separate and shared GP powers give the dense conditional prediction law", {
  dat <- data.frame(s = c(0, 0.3, 1, 1.7), x = c(0.4, 1.2, 2.1, 0.7),
                    y = c(0.7, -0.3, 1.1, 0.2))
  newdat <- data.frame(s = c(0.1, 1.3), x = c(0.65, 1.8))
  sites <- rbind(dat[c("s", "x")], newdat)
  K <- 1.3 * exp(-0.9 * as.matrix(dist(sites$s)))
  for(shared in c(FALSE, TRUE)){
    d_gp <- -0.4
    d_eps <- if(shared) d_gp else 0.55
    start <- list(gp_1 = list(sigma_sq = fixed(1.3), phi = fixed(0.9)),
                  resid = list(tau_sq = fixed(0.35)))
    if(shared){
      river <- power_scale(x, reference = 1, share = "river")
      model <- y ~ 0 + gp(s, scale_by = river) + resid(scale_by = river)
      start$scale <- list(river = list(delta = fixed(d_gp)))
    } else {
      model <- y ~ 0 + gp(s, scale_by = power_scale(x, reference = 1)) +
        resid(scale_by = power_scale(x, reference = 1))
      start$gp_1$scale_delta <- fixed(d_gp)
      start$resid$delta <- fixed(d_eps)
    }
    set.seed(657)
    fit <- stLMM(model, dat, starting = start, n_samples = 5000, verbose = FALSE)
    pred <- predict(recover(fit), newdat, joint = TRUE, y_samples = TRUE)
    V <- K * outer(sites$x^d_gp, sites$x^d_gp) + diag(0.35 * sites$x^(2 * d_eps))
    train <- seq_len(nrow(dat))
    test <- nrow(dat) + seq_len(nrow(newdat))
    B <- V[test, train] %*% solve(V[train, train])
    mu <- drop(B %*% dat$y)
    S <- V[test, test] - B %*% V[train, test]
    z <- sweep(pred$y_samples, 2, mu) %*% solve(chol(S))
    expect_lt(max(abs(colMeans(z))), 0.06)
    expect_lt(max(abs(cov(z) - diag(2))), 0.09)
    expect_equal(fit$term_description$process_terms$gp_1$scale_by$fixed, d_gp)
    expect_null(fit$samples$scale)
  }
})

test_that("estimated GP and residual powers match the dense posterior", {
  dat <- data.frame(s = c(0, 0, 0.4, 1.1, 2, 2),
                    x = c(0.25, 1.5, 0.6, 2.4, 0.4, 3),
                    z = c(1, -1, 0.5, -0.7, 0, 1),
                    y = c(1.5, 0.1, -0.2, 1.3, 0.2, -0.6))
  K <- 1.3 * exp(-0.9 * as.matrix(dist(dat$s))) * tcrossprod(dat$z)
  loglik <- function(p, q){
    V <- K * tcrossprod(dat$x^p) + diag(0.35 * dat$x^(2*q))
    L <- chol(V)
    -sum(log(diag(L))) - sum(forwardsolve(t(L), dat$y)^2) / 2
  }
  grid <- seq(-2.5, 2.5, by = 0.05)
  for(shared in c(FALSE, TRUE)){
    start <- list(gp_1 = list(sigma_sq = fixed(1.3), phi = fixed(0.9)),
                  resid = list(tau_sq = fixed(0.35)))
    if(shared){
      scale <- power_scale(x, 1, share = "river")
      prior <- list(scale = list(river = list(delta = normal(-0.2, 0.5))))
      points <- data.frame(p = grid, q = grid)
      lp <- dnorm(grid, -0.2, 0.5, log = TRUE)
    } else {
      scale <- power_scale(x, 1)
      prior <- list(gp_1 = list(scale_delta = normal(-0.2, 0.5)),
                    resid = list(delta = normal(0.3, 0.45)))
      points <- expand.grid(p = grid, q = grid)
      lp <- dnorm(points$p, -0.2, 0.5, log = TRUE) + dnorm(points$q, 0.3, 0.45, log = TRUE)
    }
    lp <- lp + mapply(loglik, points$p, points$q)
    mass <- exp(lp - max(lp))
    set.seed(6543)
    expect_warning(fit <- stLMM(y ~ 0 + z:gp(s, scale_by = scale) + resid(scale_by = scale),
                                dat, starting = start, priors = prior, n_samples = 14000,
                                verbose = FALSE), "duplicated coordinates")
    power <- fit$samples$scale
    expect_equal(ncol(power), if(shared) 1L else 2L)
    gp_key <- fit$term_description$process_terms$gp_1$scale_by$parameter
    resid_key <- fit$term_description$global$residual$scale_by$parameter
    expect_identical(gp_key == resid_key, shared)
    keep <- 1001:nrow(power)
    expect_lt(abs(mean(power[keep, gp_key]) - weighted.mean(points$p, mass)), 0.025)
    expect_lt(abs(mean(power[keep, resid_key]) - weighted.mean(points$q, mass)), 0.025)
    expect_lt(abs(mean(power[keep, gp_key] * power[keep, resid_key]) -
                    weighted.mean(points$p * points$q, mass)), 0.035)

    subset <- list(start = 101L, thin = 19L)
    rec <- recover(fit, sub_sample = subset)
    mu <- fitted(rec, sub_sample = subset, summary = FALSE)
    idx <- attr(mu, "draw_index")
    pred <- predict(rec, dat, sub_sample = subset, return_w_samples = TRUE)
    w <- pred$w_samples$gp_1
    loading <- sweep(exp(outer(power[idx, gp_key], log(dat$x))), 2, dat$z, `*`)
    expect_equal(as.vector(mu), as.vector(w * loading))
    expect_equal(as.vector(pred$mu_samples), as.vector(mu))

    nd <- data.frame(s = 0.8, z = -0.6, x = 1.75)
    pred <- predict(rec, nd, sub_sample = subset, return_w_samples = TRUE)
    expect_equal(as.vector(pred$mu_samples), as.vector(pred$w_samples$gp_1) *
                   nd$z * nd$x^power[idx, gp_key])
    expect_error(predict(rec, nd[c("s", "z")], sub_sample = subset), "numeric column")
  }
})

test_that("both scale functions reproduce explicit row loadings for every structured term", {
  ids <- letters[1:4]
  g <- car_graph(Matrix::sparseMatrix(i = c(1:3, 2:4), j = c(2:4, 1:3),
                                      x = 1, dims = c(4, 4), dimnames = list(ids, ids)))
  dat <- expand.grid(area = ids, time = 1:3)
  dat$step <- seq_len(nrow(dat))
  dat$s <- dat$step / 4
  dat$u <- sin(dat$s) - 0.5
  dat$x <- exp(dat$u + 0.5)
  dat$z <- rep(c(-1, 0, 1), 4)
  dat$loading <- dat$z * dat$x^(-0.5)
  dat$y <- cos(dat$s)
  dat$y[5] <- NA
  forms <- c(gp = "gp(s)", nngp = "nngp(s, m = 2)", ar1 = "ar1(step)", car = "car(area, graph = g)",
             dagar = "dagar(area, graph = g)", car_time = "car_time(area, time, graph = g)",
             dagar_time = "dagar_time(area, time, graph = g)")
  for(type in names(forms)){
    term <- forms[[type]]
    form <- as.formula(paste("y ~ 0 + loading:", term))
    owner <- paste0(type, "_1")
    start <- list(tau_sq = fixed(.35))
    ctrl <- list(sigma_sq = fixed(.7))
    if(type %in% c("car", "dagar", "car_time", "dagar_time")) ctrl$rho <- fixed(.3)
    if(type %in% c("gp", "nngp", "ar1", "car_time", "dagar_time")) ctrl$phi <- fixed(.4)
    start[[owner]] <- ctrl
    run <- function(form, start){
      set.seed(6931)
      fit <- stLMM(form, dat, starting = start, n_samples = 25, verbose = FALSE)
      recover(fit)
    }
    ref <- run(form, start)
    specs <- list(scale_delta = power_scale(x, 1), scale_slope = exp_scale(u, -0.5))
    for(field in names(specs)){
      sc <- specs[[field]]
      scaled <- sub("[)]$", ", scale_by = sc)", term)
      scaled_start <- start
      scaled_start[[owner]][[field]] <- fixed(-0.5)
      fit <- run(as.formula(paste("y ~ 0 + z:", scaled)), scaled_start)
      expect_equal(fitted(fit, summary = FALSE), fitted(ref, summary = FALSE), tolerance = 1e-12)
      expect_equal(predict(fit, dat)$mu_samples, predict(ref, dat)$mu_samples, tolerance = 1e-12)
      expect_identical(fit$backend$graphs, ref$backend$graphs)
    }
  }
})

test_that("a GP power uses the selected draw in both IID strategies", {
  dat <- data.frame(s = seq(0, 2, length.out = 6), x = c(.4, 2, 1.3, 3, .5, 1),
                    group = rep(letters[1:2], 3), y = c(0, 1, .4, -.7, NA, 1))
  Z <- model.matrix(~ group - 1, dat)
  K <- exp(-.8 * as.matrix(dist(dat$s)))
  obs <- which(!is.na(dat$y))
  Kinv <- solve(K)
  for(collapsed in c(FALSE, TRUE)){
    set.seed(6755)
    fit <- stLMM(y ~ 0 + gp(s, scale_by = power_scale(x, 1)) + iid(group), dat,
                 starting = list(tau_sq = fixed(.4), gp_1 = list(sigma_sq = fixed(1), phi = fixed(.8))),
                 priors = list(gp_1 = list(scale_delta = normal(0, .5)), iid_1 = list(sigma_sq = ig(3, 1))),
                 collapse_iid = collapsed, n_samples = 4000, verbose = FALSE)
    rec <- recover(fit, sub_sample = list(start = 101, thin = 3))
    idx <- rec$recover_iter
    key <- fit$term_description$process_terms$gp_1$scale_by$parameter
    delta <- fit$samples$scale[idx, key]
    w <- rec$w_samples$gp_1
    alpha <- if(collapsed) rec$alpha_samples else rec$alpha_samples[idx, , drop = FALSE]
    y <- sweep(-alpha %*% t(Z[obs, , drop = FALSE]), 2, dat$y[obs], `+`)
    # Whiten each recovered w conditional on the same iteration's group effects and power.
    z <- t(vapply(seq_along(idx), function(i){
      loading <- dat$x^delta[i]
      prec <- numeric(nrow(dat))
      prec[obs] <- loading[obs]^2 / .4
      rhs <- numeric(nrow(dat))
      rhs[obs] <- loading[obs] * y[i, ] / .4
      L <- chol(Kinv + diag(prec))
      drop(L %*% w[i, ]) - forwardsolve(t(L), rhs)
    }, numeric(nrow(dat))))
    expect_lt(max(abs(colMeans(z))), .11)
    expect_lt(max(abs(cov(z) - diag(nrow(dat)))), .15)
  }
})

test_that("named powers validate their owners and the Gneiting delta stays independent", {
  dat <- data.frame(s = 1:4, t = c(1, 2, 1, 2), x = c(.5, 1, 2, 3), y = c(1, 0, 2, 1))
  spec <- power_scale(x, 1, share = "north")
  f <- y ~ 0 + gp(s, scale_by = spec) + resid(scale_by = spec)
  start <- list(gp_1 = list(sigma_sq = fixed(1), phi = fixed(.5)), resid = list(tau_sq = fixed(.4)))
  expect_error(stLMM(f, dat, starting = start, priors = list(resid = list(delta = normal()))),
               "specify the shared exponent once")
  expect_error(stLMM(update(f, . ~ . - resid(scale_by = spec) +
                       resid(scale_by = power_scale(x, 2, share = "north"))), dat),
               "conflicting")
  expect_error(stLMM(f, dat, starting = start, priors = list(scale = list(east = list(delta = normal())))),
               "share used in the model")
  dat$ypos <- c(3, 1, 2, 4)
  form <- y ~ nngp(s, ypos, t, m = 2, cov_model = "gneiting", scale_by = spec)
  start <- list(nngp_1 = list(sigma_sq = fixed(1), a = fixed(.8), c = fixed(2.5),
                alpha = fixed(1), beta = fixed(0), gamma = fixed(.5), delta = fixed(0)))
  fit <- stLMM(form, dat, starting = start, priors = list(scale = list(north = list(delta = normal()))),
               n_samples = 25, verbose = FALSE)
  expect_equal(colnames(fit$samples$scale), "shared_north_delta")
  expect_equal(unname(fit$theta_samples[, "nngp_1_delta"]), rep(0, 25))
  spec <- power_scale(x, 1)
  fit <- stLMM(form, dat, starting = start, priors = list(nngp_1 = list(scale_delta = normal())),
               n_samples = 25, verbose = FALSE)
  expect_true(all(c("nngp_1_delta", "nngp_1_scale_delta") %in% names(as_samples(fit))))
})

test_that("by_term updates a shared power once and a private power with its term", {
  dat <- data.frame(s = 1:5, x = c(.5, 1, 2, 1.5, 3), y = c(.2, -.2, 0, 1, -1))
  river <- power_scale(x, 1, share = "river")
  f <- y ~ gp(s, scale_by = river) + ar1(s, scale_by = power_scale(x, 1)) + resid(scale_by = river)
  pr <- list(gp_1 = list(sigma_sq = ig(3, 1)), scale = list(river = list(delta = normal())),
             ar1_1 = list(sigma_sq = ig(3, 1), scale_delta = normal()))
  start <- list(ar1_1 = list(phi = fixed(.4)), gp_1 = list(phi = fixed(.5)))
  fit <- stLMM(f, dat, priors = pr, starting = start, metropolis = "by_term",
               warmup = FALSE, n_samples = 30, verbose = FALSE)
  joint <- stLMM(f, dat, priors = pr, starting = start, warmup = FALSE, n_samples = 30, verbose = FALSE)
  expect_length(joint$adaptive_metropolis$blocks, 1L)
  labels <- lapply(fit$adaptive_metropolis$blocks, "[[", "parameter_labels")
  expect_setequal(joint$adaptive_metropolis$blocks[[1]]$parameter_labels, unlist(labels))
  expect_true(any(vapply(labels, identical, logical(1), "shared_river_delta")))
  expect_true(any(vapply(labels, setequal, logical(1), c("ar1_1_scale_delta", "log(ar1_1_sigma_sq)"))))
  expect_equal(sum(unlist(labels) == "shared_river_delta"), 1)
})

test_that("process controls resolve in the formula environment alongside scale_by", {
  keys <- 2L
  dat <- data.frame(y = cos(1:12), s = 1:12)
  plain <- y ~ nngp(s, m = keys)
  scaled <- y ~ nngp(s, m = keys, scale_by = power_scale(s, 1))
  fit <- function(form, start){
    set.seed(7319)
    stLMM(form, dat, starting = list(nngp_1 = start), n_samples = 6, verbose = FALSE)
  }
  start <- list(sigma_sq = fixed(1), phi = fixed(0.5))
  baseline <- fit(y ~ nngp(s, m = 2), start)
  expect_identical(fit(plain, start)$beta_samples, baseline$beta_samples)
  expect_identical(fit(scaled, c(start, list(scale_delta = fixed(0))))$beta_samples,
                   baseline$beta_samples)
})
