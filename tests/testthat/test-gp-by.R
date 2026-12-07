test_that("one stand reproduces ordinary spatial and space-time GP draws", {
  d <- data.frame(response = sin(1:6), x = c(2, 1, 3, 2, 2, 1), y = c(1, 3, 2, 2, 0, 3),
                  time = c(0, 1, 0, 2, 3, 4), stand = "north", z = 1:6)
  nd <- d[c(3, 1, 4), ]
  nd$time[1:2] <- c(3, 5)
  for(model in c("exp", "matern", "sep_exp", "multi_res_sep_exp", "gneiting")){
    theta <- switch(model, exp = c(phi = .6), matern = c(phi = .6, nu = 1.5),
                    sep_exp = c(phi = .6, lambda = .3),
                    multi_res_sep_exp = c(alpha = .4, phi_1 = .3, phi_2 = 1.2, lambda_1 = .2, lambda_2 = .8),
                    gneiting = c(a = .5, c = .9, alpha = .7, beta = .6, gamma = .8, delta = .4))
    run <- function(form){
      set.seed(9024)
      f <- stLMM(form, d, starting = list(gp_1 = lapply(theta, fixed)),
                 priors = list(gp_1 = list(sigma_sq = ig(3, 1))), n_samples = 25, verbose = FALSE)
      r <- recover(f, sub_sample = list(start = 3, thin = 4))
      p <- lapply(c(FALSE, TRUE), function(j) predict(r, nd, joint = j)$mu_samples)
      list(f$beta_samples, unname(f$sigma_sq_samples), unname(f$theta_samples), r$w_samples, p, .Random.seed)
    }
    ordinary <- run(response ~ z:gp(x, y, time, cov_model = model))
    expect_identical(ordinary, run(response ~ z:gp(x, y, time, by = stand, cov_model = model)), info = model)
    expect_identical(ordinary, run(response ~ z:gp(x, y, time, by = stand, cov_model = model,
                                                   cov_params = "separate")), info = model)
  }
})

test_that("grouped GP distinguishes overlapping supports and predicts independent new fields", {
  d <- data.frame(z = c(.7, -1, NA, .4, 1.1, -.3),
                  x = c(0, 0, 2, 0, 1, 0), y = c(0, 0, 0, 0, 1, 2),
                  time = c(0, 0, 0, 0, 3, 5), stand = c("a","b","b","a","b","b"))
  start <- list(tau_sq = fixed(.3), gp_1 = list(sigma_sq = fixed(1.2), phi = fixed(.6),
                                                lambda = fixed(.3)))
  set.seed(2134)
  expect_warning(f <- stLMM(z ~ 0 + gp(x, y, time, by = stand, cov_model = "sep_exp"),
                            d, starting = start, n_samples = 1200, verbose = FALSE), "within stand")
  g <- f$backend$graphs[[1]]
  expect_identical(g$group_index, c(1L, rep(2L, 4)))
  expect_identical(g$coord_names, c("x", "y", "time"))
  desc <- f$term_description$process_terms$gp_1
  expect_identical(desc$cov_params, "shared")
  expect_equal(desc$diagnostics$prior_precision_nnz, 11)
  expect_equal(ncol(f$sigma_sq_samples), 1L)
  expect_equal(colnames(f$theta_samples), c("gp_1_phi", "gp_1_lambda"))
  r <- recover(f)
  nd <- data.frame(x = c(0, 0, .4, .4, .4, 0, .4, 0, .4),
                   y = 0, time = c(0, 0, 0, 1, 1, 0, 1, 0, 0),
                   stand = c("a","b","a","a","a","d","d","e","b"))
  expect_error(predict(r, nd), "new GP group.*allow_new_levels")
  expect_error(predict(r, subset(nd, select = -stand)), "grouping column.*missing")
  observed <- d[!is.na(d$z), ]
  K <- function(a, b){
    h <- sqrt(outer(a$x, b$x, "-")^2 + outer(a$y, b$y, "-")^2)
    1.2 * exp(-.6 * h - .3 * abs(outer(a$time, b$time, "-"))) * outer(a$stand, b$stand, "==")
  }
  C <- K(nd, observed)
  A <- C %*% solve(K(observed, observed) + diag(.3, nrow(observed)))
  target <- K(nd, nd) - A %*% t(C)
  for(joint in c(FALSE, TRUE)){
    p <- predict(r, nd, joint = joint, allow_new_levels = TRUE)$mu_samples
    expect_equal(unname(p[, 1:2]), unname(r$w_samples$gp_1[, 1:2]))
    expect_identical(p[, 4], p[, 5])
    expect_lt(max(abs(colMeans(p) - drop(A %*% observed$z))), .11)
    if(joint) expect_lt(max(abs(cov(p) - target)), .15)
    else {
      expect_lt(abs(cov(p[, 6], p[, 7])), .12)
      expect_lt(max(abs(apply(p, 2, var) - diag(target))), .15)
    }
  }
})

test_that("GP graphs use the grouping column and share geometry across kernels", {
  d <- data.frame(y = 0, x = 1:6, z = 1:6, a = rep(1:2, 3), b = rep(1:3, 2))
  build <- function(form) stLMM:::build_process_components(form, d)
  p <- build(y ~ gp(x) + gp(x, by = a) + z:gp(x, by = a, cov_params = "shared",
                                              cov_model = "matern") + gp(x, by = b))
  expect_length(p$graphs, 3)
  expect_error(build(y ~ gp(x, by = factor(a))), "grouping column name")
  expect_error(build(y ~ gp(x, by = a, cov_params = "unknown")), "shared")
  expect_error(build(y ~ gp(x, cov_params = "shared")), "requires by")
  d$a[2] <- NA
  expect_error(build(y ~ gp(x, by = a)), "missing values")
})

test_that("a numerically singular GP proposal leaves the current fields usable", {
  d <- data.frame(y = c(0, 1, 2), x = c(0, 0, 1), stand = c("a","b","b"))
  set.seed(12478)
  f <- stLMM(y ~ 0 + gp(x, by = stand), d, starting = list(tau_sq = fixed(.5),
    gp_1 = list(sigma_sq = fixed(1), phi = .7)), priors = list(gp_1 = list(phi = uniform(1e-22, 1))),
    tuning = list(gp_1 = list(sigma_sq = 0, phi = 40)), n_samples = 80, warmup = FALSE, verbose = FALSE)
  expect_true(all(is.finite(recover(f)$w_samples$gp_1)))
  expect_gt(length(unique(f$theta_samples[, 1L])), 1)
})

test_that("grouped GP loadings follow recovered and augmented draw indices", {
  d <- data.frame(y = c(1,0,1,0,1,0), s = rep(1:3,2), x = 1:6, stand = rep(c("a","b"), each = 3))
  nd <- data.frame(s = c(2,4,4,4), stand = c("b","b","c","c"), x = 1:4)
  for(family in c("gaussian","binomial")){
    st <- list(gp_1 = list(sigma_sq = fixed(.7), phi = fixed(.4)))
    form <- y ~ 0 + x:gp(s, by = stand)
    if(family == "gaussian"){
      form <- y ~ 0 + x:gp(s, by = stand, scale_by = power_scale(x, 1))
      st$gp_1$scale_delta <- fixed(1)
    }
    f <- stLMM(form, d, family = family, starting = st, n_samples = 31, verbose = FALSE)
    r <- recover(f, sub_sample = list(start = 3, thin = 4))
    p <- predict(r, nd, return_w_samples = TRUE, scale = "link", allow_new_levels = TRUE)
    w <- p$w_samples$gp_1
    expect_equal(w[,1], r$w_samples$gp_1[,5], ignore_attr = TRUE)
    expect_identical(w[,3], w[,4])
    loading <- if(family == "gaussian") nd$x^2 else nd$x
    expect_equal(p$mu_samples, sweep(w, 2, loading, "*"))
  }
})
