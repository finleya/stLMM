test_that("separate NNGP prediction uses each stand's retained covariance draw", {
  d <- data.frame(z = c(.4, -.8, 1, NA, .6), x = c(0, 0, 1, 2, .5),
                  t = c(1, 1, 3, 4, 2), g = c("b", "a", "b", "b", "a"))
  form <- z ~ 0 + nngp(x, t, by = g, cov_model = "sep_exp", cov_params = "separate", m = 3)
  pr <- list(sigma_sq = ig(3, 1), phi = uniform(.2, .6), lambda = uniform(.1, .4),
             by = list(b = list(phi = uniform(1.5, 3), lambda = uniform(.8, 1.2))))
  fit <- stLMM(form, d, priors = list(nngp_1 = pr), starting = list(tau_sq = fixed(.4)),
               n_samples = 65, chains = 2, chain_control = list(seed = 3821),
               metropolis = "by_term", verbose = FALSE)
  nd <- data.frame(x = c(.6, .6, .6, 2), t = c(2, 2, 2, 4), g = c("b", "a", "b", "b"))
  for(chain in fit$chains){
    labels <- c('nngp_1[g="a"]', 'nngp_1[g="b"]')
    expect_identical(colnames(chain$sigma_sq_samples), paste0(labels, "_sigma_sq"))
    expect_identical(colnames(chain$theta_samples), paste0(rep(labels, each = 2), "_", c("phi", "lambda")))
    expect_equal(chain$adaptive_metropolis$blocks[[1]]$dimension, 6L)
    r <- recover(chain, sub_sample = list(start = 3, thin = 5))
    # All fitted sites are eligible. Form the conditional independently using
    # observation coordinates and recovered values in original support order.
    iter <- r$recover_iter
    set.seed(198)
    expected <- matrix(0, length(iter), 2)
    for(group in 1:2){
      rows <- which(d$g == c("a", "b")[group])
      x <- d$x[rows]
      time <- d$t[rows]
      for(i in seq_along(iter)){
        k <- iter[i]
        v <- chain$sigma_sq_samples[k, group]
        phi <- chain$theta_samples[k, 2 * group - 1]
        lambda <- chain$theta_samples[k, 2 * group]
        C <- exp(-phi * abs(outer(x, x, "-")) - lambda * abs(outer(time, time, "-")))
        cross <- exp(-phi * abs(x - .6) - lambda * abs(time - 2))
        weight <- solve(C, cross)
        expected[i, group] <- rnorm(1, sum(weight * r$w_samples$nngp_1[i, rows]),
                                     sqrt(v * (1 - sum(weight * cross))))
      }
    }
    for(method in c("none", "full", "vecchia")){
      set.seed(198)
      p <- suppressMessages(predict(r, nd, joint = method != "none",
                            joint_method = if(method == "none") "vecchia" else method))
      expect_equal(unname(p$mu_samples[, 1:3]), expected[, c(2, 1, 2)], tolerance = 1e-8)
      expect_equal(p$mu_samples[, 4], r$w_samples$nngp_1[, 4], ignore_attr = TRUE)
    }
  }
})

test_that("an unseen NNGP stand uses one prior draw per iteration for all its sites", {
  d <- data.frame(z = sin(1:6), x = rep(1:3, 2), t = rep(c(2, 3, 1), 2),
                  g = rep(c("a", "b"), each = 3))
  form <- z ~ 0 + nngp(x, t, by = g, cov_model = "sep_exp", cov_params = "separate", m = 1)
  prior <- list(sigma_sq = ig(3, 1), phi = uniform(.1, .5),
                by = list(a = list(phi = uniform(1, 2)), b = list(phi = uniform(2, 3))))
  fit <- function(pr) stLMM(form, d, priors = list(nngp_1 = pr),
    starting = list(nngp_1 = list(lambda = fixed(.2))), n_samples = 60, verbose = FALSE)
  set.seed(18235)
  r <- recover(fit(prior), sub_sample = list(start = 2, thin = 3))
  nd <- data.frame(x = c(1, 2, 2, 1, 2), t = c(1, 3, 3, 1, 3),
                   g = c("newA", "newA", "newA", "newB", "newB"))
  expect_error(predict(r, nd), "allow_new_levels")
  path <- function(method){
    n <- length(r$recover_iter)
    sd <- sqrt(1 / rgamma(n, 3, rate = 1))
    cor <- exp(-runif(n, .1, .5) - 2 * .2)
    z <- matrix(rnorm(n * 2), n, 2, byrow = method != "vecchia")
    if(method != "none") z[, 2] <- cor * z[, 1] + sqrt(1 - cor^2) * z[, 2]
    sd * z
  }
  for(method in c("none", "full", "vecchia")){
    set.seed(52)
    expected <- cbind(path(method)[, c(1, 2, 2)], path(method))
    set.seed(52)
    p <- suppressMessages(predict(r, nd, joint = method != "none", pred_ordering = "coord",
                  joint_method = if(method == "none") "vecchia" else method, allow_new_levels = TRUE))
    expect_equal(unname(p$mu_samples), expected, tolerance = 1e-10)
  }
  prior$phi <- NULL
  r <- recover(fit(prior))
  expect_error(predict(r, nd, allow_new_levels = TRUE), "new NNGP group newA.*term-wide prior.*phi")
})

test_that("Matern NNGP workers accommodate smoothness in every stand", {
  d <- data.frame(z = sin(1:12), x = rep(c(0, .4, .8, 1, 2, 3), 2),
                  g = rep(c("a", "b"), each = 6))
  prior <- list(nu = uniform(.15, .85), by = list(b = list(nu = uniform(3.5, 5.5))))
  fit <- function(threads){
    set.seed(526)
    stLMM(z ~ 0 + nngp(x, by = g, m = 3, cov_model = "matern", cov_params = "separate"),
          d, starting = list(nngp_1 = list(sigma_sq = fixed(.8), phi = fixed(1.2))),
          priors = list(nngp_1 = prior), n_samples = 80, n_omp_threads = threads, verbose = FALSE)
  }
  one <- fit(1L)
  two <- fit(2L)
  expect_identical(one$theta_samples, two$theta_samples)
  expect_true(all(two$theta_samples[, 'nngp_1[g="b"]_nu'] > 3.5))
  set.seed(138)
  r <- recover(two)
  nd <- expand.grid(g = c("a", "b", "new"), x = seq(.2, 1.6, length.out = 8))
  for(joint in c(FALSE, TRUE)){
    set.seed(856)
    a <- predict(r, nd, joint = joint, allow_new_levels = TRUE, n_omp_threads = 1L)
    set.seed(856)
    b <- predict(r, nd, joint = joint, allow_new_levels = TRUE, n_omp_threads = 2L)
    expect_identical(a$mu_samples, b$mu_samples)
    expect_true(all(is.finite(b$mu_samples)))
  }
})
