test_that("grouped AR1 uses each stand's controls and the formula proposal block", {
  set.seed(1782)
  d <- data.frame(t = rep(c(0, 2, 5), 2), stand = rep(c("South", "North"), each = 3),
                  y = c(.8, NA, -.5, .3, .7, -.1))
  form <- y ~ ar1(t) + ar1(t, by = stand, cov_params = "separate")
  pr <- list(ar1_2 = list(sigma_sq = ig(3, 1), phi = uniform(.3, .7),
                           by = list(North = list(phi = uniform(-.8, -.4)))))
  st <- list(tau_sq = fixed(.3), ar1_1 = list(sigma_sq = fixed(.2), phi = fixed(.5)))
  fit <- suppressWarnings(stLMM(form, d, priors = pr, starting = st, chains = 2, n_samples = 120,
                                metropolis = "by_term", chain_control = list(seed = 111), verbose = FALSE))
  labels <- c("ar1_1", 'ar1_2[stand="North"]', 'ar1_2[stand="South"]')
  for(chain in fit$chains){
    expect_identical(colnames(chain$sigma_sq_samples), paste0(labels, "_sigma_sq"))
    expect_identical(colnames(chain$theta_samples), paste0(labels, "_phi"))
    expect_equal(vapply(chain$adaptive_metropolis$blocks, "[[", 1L, "dimension"), c(block_1 = 4L),
                 ignore_attr = TRUE)
    expect_true(all(chain$theta_samples[, 2] < -.4 & chain$theta_samples[, 3] > .3))
    desc <- chain$term_description$process_terms$ar1_2
    expect_identical(desc$cov_params, "separate")
    expect_equal(unname(desc$group_covariance$North), unname(c(chain$sigma_sq_samples[120,2], chain$theta_samples[120,2])))
    rec <- recover(chain, sub_sample = list(start = 5, thin = 4))
    nd <- data.frame(t = c(1, 1, 6), stand = c("North", "North", "South"))
    pred <- predict(rec, nd, return_w_samples = TRUE)
    expect_identical(pred$draw_index, rec$recover_iter)
    expect_equal(pred$w_samples$ar1_2[,1], pred$w_samples$ar1_2[,2])
    # Reproduce the within-gap bridge and the one-step forecast for this draw.
    term <- chain$backend$process_terms[[2]]
    graph <- chain$backend$graphs[[term$graph_index]]
    idx <- rec$recover_iter
    w <- rec$w_samples_ordered$ar1_2
    path <- function(group, column, time){
      nodes <- which(graph$group_index == group)
      simulate_ar1_path(chain$sigma_sq_samples[idx,column], chain$theta_samples[idx,column],
                        graph$support[nodes], w[,nodes,drop = FALSE], time)
    }
    set.seed(88)
    expected <- cbind(path(1L, 2L, 1), path(2L, 3L, 6))
    set.seed(88)
    actual <- simulate_ar1_prediction_nodes(chain, term, graph, seq_along(idx), idx, list(
      list(group = "North", nodes = 1:3, times = 1), list(group = "South", nodes = 4:6, times = 6)),
      rec$w_samples_ordered)
    expect_identical(actual, expected)
  }
})

test_that("a new AR1 stand uses one independent term-prior draw per iteration and path", {
  d <- data.frame(t = rep(1:3, 2), g = rep(c("a","b"), each = 3), y = sin(1:6))
  f <- y ~ 0 + ar1(t, by = g, cov_params = "separate")
  pr <- list(ar1_1 = list(sigma_sq = ig(3, .8), phi = uniform(-.7, .7),
                           by = list(a = list(phi = uniform(.2, .5)), b = list(phi = uniform(-.5, -.2)))))
  set.seed(313)
  r <- recover(stLMM(f, d, priors = pr, n_samples = 80, verbose = FALSE), sub_sample = list(start = 2, thin = 3))
  nd <- data.frame(t = c(2, 2, 4, 2, 4), g = c("new1", "new1", "new1", "new2", "new2"))
  expect_error(predict(r, nd), "new AR1 group")
  n <- length(r$recover_iter)
  path <- function(){
    v <- 1 / rgamma(n, 3, rate = .8)
    phi <- runif(n, -.7, .7)
    w <- rnorm(n, sd = sqrt(v))
    cbind(w, rnorm(n, phi^2 * w, sqrt(v * (1 - phi^2) * (1 + phi^2))))
  }
  set.seed(77)
  expected <- cbind(path()[,c(1,1,2)], path())
  set.seed(77)
  pred <- predict(r, nd, allow_new_levels = TRUE)
  expect_equal(unname(pred$mu_samples), unname(expected))
  pr$ar1_1$phi <- NULL
  r <- recover(stLMM(f, d, priors = pr, n_samples = 10, verbose = FALSE))
  expect_error(predict(r, nd, allow_new_levels = TRUE), "new1.*term-wide prior.*phi")
  st <- list(ar1_1 = list(phi = fixed(-.3)))
  pr$ar1_1$by <- NULL
  r <- recover(stLMM(f, d, starting = st, priors = pr, n_samples = 10, verbose = FALSE))
  expect_true(all(r$theta_samples == -.3))
  expect_true(all(is.finite(predict(r, nd, allow_new_levels = TRUE)$mu_samples)))
  expect_error(stLMM(f, d, priors = list(ar1_1 = list(by = list(typo = list(phi = uniform(.1,.8))))),
                     n_samples = 1), "distinct fitted groups")
  expect_error(stLMM(y ~ ar1(t, by = g), d, priors = list(ar1_1 = list(by = list(a = list()))),
                     n_samples = 1), 'requires cov_params')
})

test_that("separate AR1 variances determine within-group scale identification", {
  d <- data.frame(t = rep(1:3, 2), g = rep(c("a","b"), each = 3), x = rep(c(1,2), each = 3), y = sin(1:6))
  f <- y ~ ar1(t, by = g, cov_params = "separate", scale_by = power_scale(x, 1))
  pr <- list(ar1_1 = list(sigma_sq = ig(3, 1), phi = uniform(-.8,.8), scale_delta = normal()))
  expect_error(stLMM(f, d, priors = pr, n_samples = 1), "do not identify")
  d$x[2] <- 1.3
  expect_true(is.matrix(stLMM(f, d, priors = pr, n_samples = 12, verbose = FALSE)$samples$scale))
  d$y <- as.numeric(d$y > 0)
  pr$ar1_1$scale_delta <- NULL
  fit <- stLMM(y ~ x:ar1(t, by = g, cov_params = "separate"), d, family = "binomial",
               priors = pr, n_samples = 50, verbose = FALSE)
  rec <- recover(fit, sub_sample = list(start = 3, thin = 2))
  nd <- data.frame(t = c(0,0), g = "new", x = c(1,2))
  pred <- predict(rec, nd, allow_new_levels = TRUE, scale = "link", return_w_samples = TRUE)
  expect_equal(pred$w_samples$ar1_1[,1], pred$w_samples$ar1_1[,2])
  expect_identical(pred$draw_index, rec$recover_iter)
})

test_that("shared and separate AR1 terms reuse geometry and retain full group labels", {
  long <- paste0(strrep("z", 260), '"oak"')
  d <- data.frame(t = rep(1:2, 2), g = rep(c("a", long), each = 2), y = c(.1,-.5,NA,NA))
  form <- y ~ 0 + ar1(t, by = g) + ar1(t, by = g, cov_params = "separate")
  st <- list(tau_sq = fixed(.2), ar1_1 = list(sigma_sq = fixed(.3), phi = fixed(.1)),
             ar1_2 = list(phi = fixed(-.4)))
  groups <- setNames(list(list(sigma_sq = ig(3,1)), list(sigma_sq = ig(4,2))), c("a",long))
  f <- stLMM(form, d, starting = st, priors = list(ar1_2 = list(by = groups)),
             n_samples = 20, verbose = FALSE)
  label <- paste0("ar1_2[g=", encodeString(long, quote = '"'), "]_sigma_sq")
  expect_length(f$backend$graphs, 1)
  expect_true(label %in% colnames(f$sigma_sq_samples))
  expect_true(paste0("log(", label, ")") %in% f$adaptive_metropolis$parameter_labels)
  r <- recover(f)
  expect_true(all(is.finite(predict(r, data.frame(t = 3, g = long))$mu_samples)))
  expect_error(predict(r, data.frame(t = 3, g = "new"), allow_new_levels = TRUE),
               "new.*term-wide prior.*sigma_sq")
})
