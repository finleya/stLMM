test_that("process covariance draws follow set order through sampling and prediction", {
  d <- data.frame(t = c(1L, 2L, 5L, 6L), x = c(0, 1, 2, 4), y = c(.2, -.6, .3, .9))
  set.seed(8134)
  fit <- stLMM(y ~ ar1(t) + gp(x, cov_model = "matern"), d,
               starting = list(tau_sq = fixed(.4), ar1_1 = list(sigma_sq = fixed(1), phi = fixed(-.3)),
                               gp_1 = list(phi = fixed(.8), nu = fixed(1.5))),
               priors = list(gp_1 = list(sigma_sq = ig(3, 1))), metropolis = "by_term",
               n_samples = 80, warmup = FALSE, verbose = FALSE)
  other <- fit
  for(field in c("process_terms", "process_terms_obs")){
    terms <- other$backend[[field]]
    for(i in seq_along(terms)){
      terms[[i]]$covariance_set <- list(index = 3L - i, name = paste0("set", i))
    }
    other$backend[[field]] <- terms
  }
  sample_backend <- function(object){
    set.seed(8135)
    .Call("stLMM_collapsed_sampler", object$backend, PACKAGE = "stLMM")
  }
  a <- sample_backend(fit)
  b <- sample_backend(other)
  expect_identical(a$beta_samples, b$beta_samples)
  expect_identical(b$sigma_sq_samples, a$sigma_sq_samples[, 2:1, drop = FALSE])
  # GP has two correlation parameters, AR(1) has one.
  terms <- fit$backend$process_terms
  columns <- split(seq_len(ncol(a$theta_samples)),
                   rep(seq_along(terms), lengths(lapply(terms, "[[", "theta_names"))))
  theta_order <- unlist(rev(columns), use.names = FALSE)
  expect_identical(b$theta_samples, a$theta_samples[, theta_order, drop = FALSE])
  gp_term <- match("gp_1", vapply(terms, "[[", "", "name"))
  gp_set <- other$backend$process_terms[[gp_term]]$covariance_set$index
  expect_gt(length(unique(b$sigma_sq_samples[, gp_set])), 1L)

  # Relabel the stored draws as a fit with this internal layout would.
  other$sigma_sq_samples <- fit$sigma_sq_samples[, 2:1, drop = FALSE]
  other$theta_samples <- fit$theta_samples[, theta_order, drop = FALSE]
  columns <- process_covariance_sample_names(other$backend$process_terms)
  expect_identical(columns$sigma_sq, c("set2_sigma_sq", "set1_sigma_sq"))
  colnames(other$sigma_sq_samples) <- columns$sigma_sq
  colnames(other$theta_samples) <- columns$theta
  predict_draws <- function(object){
    set.seed(9983)
    r <- recover(object, sub_sample = list(start = 5, thin = 3))
    p <- predict(r, data.frame(t = c(3L, 8L), x = c(.4, 5)), joint = TRUE)
    list(w = r$w_samples_stacked, prediction = p$mu_samples)
  }
  expect_identical(predict_draws(other), predict_draws(fit))
  other$backend$process_terms_obs[[1]]$covariance_set$index <-
    other$backend$process_terms_obs[[2]]$covariance_set$index
  expect_error(sample_backend(other), "duplicate process covariance set index")
})
