## ---- companion-introduction
# Biometry examples with stLMM
# Bayesian crosswalk for Mehtätalo and Lappi (2020).
# Original book and R scripts: https://cs.uef.fi/~lamehtat/textbook.htm
#
# Run a worked example from the directory containing this file:
#   Rscript biometry-examples.R 4.3
#   Rscript biometry-examples.R 4.7
#   Rscript biometry-examples.R 4.9
#   Rscript biometry-examples.R 4.14
#   Rscript biometry-examples.R 4.22
#   Rscript biometry-examples.R 5.1
#   Rscript biometry-examples.R 5.2
#   Rscript biometry-examples.R 5.3
#   Rscript biometry-examples.R 5.4
#   Rscript biometry-examples.R 5.10
#   Rscript biometry-examples.R 5.17
#   Rscript biometry-examples.R 5.19
#   Rscript biometry-examples.R 5.20   # also covers 5.21
#   Rscript biometry-examples.R 5.22   # also covers 5.25 and 5.26
#   Rscript biometry-examples.R 6.6
#   Rscript biometry-examples.R 8.2
#   Rscript biometry-examples.R 8.7
#   Rscript biometry-examples.R 8.9
#   Rscript biometry-examples.R 8.13
#   Rscript biometry-examples.R 8.14
# The optional simulation from Example 4.4 is available with argument 4.4.
# Or run one in R and keep the fit:
#   source("biometry-examples.R")
#   barley <- example_4_3()
#   summary(barley$fit, burn = 1000)
#   stumps <- example_4_7()
#   stumps$plot
#
# Each example loads its own data. Rscript uses R's default graphics device for figures (normally Rplots.pdf). The named chunks also supply the code for the Quarto article.

# Examples 4.3, 4.6, 4.18 and 4.20 — Barley varieties across six farms ----
example_4_3 <- function() {

  library(stLMM)

## ---- barley-setup
  barley <- transform(MASS::immer, Y = (Y1 + Y2) / 2)
  contrasts(barley$Var) <- contr.treatment(levels(barley$Var))
  contrasts(barley$Loc) <- contr.treatment(levels(barley$Loc))
  stopifnot(all(table(barley$Var, barley$Loc) == 1),
            levels(barley$Var)[1] == "M", levels(barley$Loc)[1] == "C")

## ---- barley-book
  book_fit <- stats::lm(Y ~ Var + Loc, data = barley)
  print(coef(book_fit)[c("(Intercept)", "VarP")])

## ---- barley-fit
  set.seed(1)
  barley_fit <- stLMM(Y ~ Var + Loc, data = barley, n_samples = 20000)

## ---- barley-summary
  barley_summary <- summary(barley_fit, burn = 1000)
  print(round(barley_summary$parameters$beta[c("(Intercept)", "VarP"), ], 2))

## ---- barley-comparison
  barley_draws <- as_samples(barley_fit, burn = 1000)
  book_coef <- coef(book_fit)
  sd_ci <- sqrt(deviance(book_fit) / qchisq(c(.975, .025), df.residual(book_fit)))
  book_ci <- rbind(confint(book_fit), sd_ci)
  draws <- barley_draws[names(book_coef)]
  draws[["Residual SD"]] <- sqrt(barley_draws$tau_sq)
  cri <- t(vapply(draws, quantile, numeric(2), probs = c(.025, .975)))
  format_interval <- function(est, lo, hi) sprintf("%.2f [%.2f, %.2f]", est, lo, hi)
  comparison <- data.frame(
    Quantity = names(draws),
    "Book (OLS)" = format_interval(c(book_coef, sigma(book_fit)), book_ci[, 1], book_ci[, 2]),
    "stLMM (posterior)" = format_interval(colMeans(draws), cri[, 1], cri[, 2]),
    check.names = FALSE
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- barley-contrast
  others <- c("VarP", "VarS", "VarT", "VarV")
  book_contrast <- mean(coef(book_fit)[others])
  contrast_draws <- rowMeans(barley_draws[others])
  contrast_interval <- quantile(contrast_draws, c(.025, .975))
  print(round(c(OLS = book_contrast, posterior = mean(contrast_draws),
                contrast_interval), 2))

## ---- barley-prediction
  farm_d <- subset(MASS::immer, Loc == "D", select = c(Var, Loc))
  book_pred <- predict(book_fit, newdata = farm_d, interval = "prediction")
  pred <- predict(barley_fit, newdata = farm_d, y_samples = TRUE,
                  sub_sample = list(start = 1001))
  y <- summary(pred)$y
  prediction_table <- data.frame(
    Variety = farm_d$Var,
    "Book prediction [95% PI]" = format_interval(book_pred[, "fit"], book_pred[, "lwr"], book_pred[, "upr"]),
    "stLMM prediction [95% PI]" = format_interval(y[, "mean"], y[, "q2.5"], y[, "q97.5"]),
    check.names = FALSE
  )
  print(knitr::kable(prediction_table, row.names = FALSE))

## ---- barley-check
  X <- model.matrix(book_fit)
  ols <- coef(book_fit)
  a <- 2 + df.residual(book_fit) / 2
  b <- 1 + deviance(book_fit) / 2
  coef_scale <- sqrt((b / a) * diag(chol2inv(chol(crossprod(X)))))
  all_draws <- barley_draws[names(ols)]
  sample_ci <- t(vapply(all_draws, quantile, numeric(2), probs = c(.025, .975)))
  exact_ci <- cbind(ols - qt(.975, 2 * a) * coef_scale,
                    ols + qt(.975, 2 * a) * coef_scale)
  stopifnot(nrow(X) == 30, qr(X)$rank == 10, nrow(all_draws) == 19000,
            abs(ols["(Intercept)"] - 102.202) < .001,
            abs(ols["VarP"] - 8.150) < .001,
            max(abs(colMeans(all_draws) - ols) / coef_scale) < .05,
            max(abs(sample_ci - exact_ci) / coef_scale) < .10)

## ---- barley-return
  invisible(list(fit = barley_fit, book_fit = book_fit, comparison = comparison,
                 contrast = contrast_draws, prediction = pred, prediction_table = prediction_table))
}

# Example 4.4 — Simulating stump processing times ----
example_4_4 <- function() {

  library(stLMM)
  library(ggplot2)

## ---- stump-setup
  data("stumplift", package = "lmfor")
  stumps <- stumplift[c("Machine", "Diameter")]

## ---- stump-simulation
  book_time <- function(d, machine) {
    m2 <- as.numeric(machine == "2")
    m3 <- as.numeric(machine == "3")
    X <- cbind(1, d, d^2, m2, m2*d, m2*d^2, m3, m3*d, m3*d^2)
    beta <- c(-30, 3, 0, 100, -5, 0.1, 50, -5, 0.1)
    drop(X %*% beta)
  }

  set.seed(1234)
  stumps$sim_time <- with(stumps, book_time(Diameter, Machine)) +
    rnorm(nrow(stumps), sd = 25)

## ---- stump-fit
  stumps$d30 <- stumps$Diameter - 30
  set.seed(1)
  stump_fit <- stLMM(sim_time ~ Machine * (d30 + I(d30^2)),
                     data = stumps, n_samples = 20000)

## ---- stump-summary
  stump_summary <- summary(stump_fit, burn = 1000, parameters = "tau_sq")
  print(round(stump_summary$parameters$tau_sq, 2))

## ---- stump-means
  curves <- unique(stumps[c("Machine", "Diameter", "d30")])
  curves <- curves[order(curves$Machine, curves$Diameter), ]
  pred <- predict(stump_fit, newdata = curves, sub_sample = list(start = 1001))
  mean_summary <- summary(pred)$mu
  curves$truth <- with(curves, book_time(Diameter, Machine))
  curves$estimate <- mean_summary[, "mean"]
  curves$lower <- mean_summary[, "q2.5"]
  curves$upper <- mean_summary[, "q97.5"]

  at30 <- subset(curves, Diameter == 30)
  comparison <- data.frame(
    Machine = at30$Machine, "Generating mean" = at30$truth,
    "Posterior mean" = round(at30$estimate, 1),
    "95% credible interval" = sprintf("[%.1f, %.1f]", at30$lower, at30$upper),
    check.names = FALSE
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- fig-stump-curves
  curve_plot <- ggplot(mapping = aes(x = Diameter)) +
    geom_ribbon(data = curves, aes(ymin = lower, ymax = upper), fill = "#bdd9eb") +
    geom_point(data = stumps, aes(y = sim_time), size = 0.8, alpha = 0.45) +
    geom_line(data = curves, aes(y = estimate), colour = "#12618a", linewidth = 0.9) +
    geom_line(data = curves, aes(y = truth), linetype = "dashed", linewidth = 0.65) +
    facet_wrap(~ Machine, nrow = 1, labeller = label_both) +
    labs(x = "Stump diameter (cm)", y = "Processing time (s)") +
    theme_minimal(base_size = 11)
  print(curve_plot)

## ---- stump-contrasts
  mu <- as_samples(pred, sample = "mu", metadata = FALSE)
  means_at_30 <- mu[curves$Diameter == 30]
  names(means_at_30) <- as.character(at30$Machine)
  diff_23 <- means_at_30[["2"]] - means_at_30[["3"]]
  diff_ci <- quantile(diff_23, c(.025, .975))
  stump_draws <- as_samples(stump_fit, burn = 1000)
  sigma_draws <- sqrt(stump_draws$tau_sq)
  sigma_ci <- quantile(sigma_draws, c(.025, .975))

## ---- stump-return
  intervals <- rbind(
    "Residual SD (s)" = c(mean(sigma_draws), sigma_ci),
    "Machine 2 minus 3 at 30 cm (s)" = c(mean(diff_23), diff_ci)
  )
  colnames(intervals) <- c("mean", "2.5%", "97.5%")
  print(round(intervals, 2))
  invisible(list(fit = stump_fit, prediction = pred, plot = curve_plot,
                 comparison = comparison, difference = diff_23, sigma = sigma_draws))
}

# Example 4.7 — Measured stump processing times ----
example_4_7 <- function() {

  library(stLMM)
  library(ggplot2)

## ---- measured-setup
  data("stumplift", package = "lmfor")

## ---- measured-book
  book_fit <- nlme::gls(Time ~ Diameter + Machine * Diameter + Machine * I(Diameter^2),
                        data = stumplift)
  machine1 <- c("(Intercept)", "Diameter", "I(Diameter^2)")
  print(round(summary(book_fit)$tTable[machine1, c("Value", "Std.Error")], 3))

## ---- measured-fit
  set.seed(1)
  fit <- stLMM(Time ~ Machine * (Diameter + I(Diameter^2)),
               data = stumplift, n_samples = 20000)

## ---- measured-summary
  beta <- summary(fit, burn = 1000)$parameters$beta
  print(round(beta[machine1, ], 3))

## ---- measured-comparison
  curves <- unique(stumplift[c("Machine", "Diameter")])
  curves <- curves[order(curves$Machine, curves$Diameter), ]
  curves$book <- as.numeric(predict(book_fit, newdata = curves))
  pred <- predict(fit, newdata = curves, sub_sample = list(start = 1001))
  mu <- summary(pred)$mu
  curves$estimate <- mu[, "mean"]
  curves$lower <- mu[, "q2.5"]
  curves$upper <- mu[, "q97.5"]

  at30 <- subset(curves, Diameter == 30)
  comparison <- data.frame(
    Machine = at30$Machine, "Book GLS (s)" = round(at30$book, 1),
    "stLMM mean (s)" = round(at30$estimate, 1),
    "95% credible interval (s)" = sprintf("[%.1f, %.1f]", at30$lower, at30$upper),
    check.names = FALSE
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- measured-sigma
  residual_sd <- sqrt(as_samples(fit, burn = 1000)$tau_sq)
  print(round(c(GLS = book_fit$sigma, posterior = mean(residual_sd),
                quantile(residual_sd, c(.025, .975))), 2))

## ---- fig-measured-stumps
  curve_plot <- ggplot(mapping = aes(x = Diameter)) +
    geom_ribbon(data = curves, aes(ymin = lower, ymax = upper), fill = "#c1dcea") +
    geom_point(data = stumplift, aes(y = Time), size = 0.8, alpha = 0.4) +
    geom_line(data = curves, aes(y = estimate), colour = "#12618a", linewidth = 1) +
    geom_line(data = curves, aes(y = book), linetype = "dashed", linewidth = 0.55) +
    facet_wrap(~ Machine, nrow = 1, labeller = label_both) +
    labs(x = "Stump diameter (cm)", y = "Processing time (s)") +
    theme_minimal(base_size = 11)
  print(curve_plot)

## ---- measured-return
  invisible(list(fit = fit, book_fit = book_fit, prediction = pred, curves = curves,
                 comparison = comparison, residual_sd = residual_sd, plot = curve_plot))
}

# Example 4.9 — Alternative covariance structures for measured stump times ----
example_4_9 <- function() {

  library(stLMM)

## ---- covariance-setup
  data("stumplift", package = "lmfor")
  stumps <- transform(stumplift, visit = ave(seq_along(Time), Machine, FUN = seq_along))
  curve <- Time ~ Machine * (Diameter + I(Diameter^2))

## ---- covariance-book
  diameter_variance <- nlme::varFixed(~ I(Diameter^2.2))
  book_ar1 <- nlme::corAR1(value = 0.9, form = ~ visit | Machine, fixed = TRUE)
  book <- list(
    V1 = nlme::gls(curve, data = stumps, weights = diameter_variance),
    V2 = nlme::gls(curve, data = stumps, correlation = book_ar1),
    V3 = nlme::gls(curve, data = stumps, correlation = book_ar1, weights = diameter_variance)
  )

## ---- covariance-v1
  diameter_scale <- power_scale(Diameter, reference = 30, share = "diameter")
  known_power <- list(scale = list(diameter = list(delta = fixed(2.2 / 2))))
  sd_prior <- half_t(df = 3, scale = 25)
  residual_prior <- list(resid = list(tau_sq = sd_prior))

  set.seed(1)
  v1 <- stLMM(update(curve, . ~ . + resid(scale_by = diameter_scale)),
              data = stumps, starting = known_power, priors = residual_prior,
              chains = 2, n_samples = 10000, verbose = FALSE)

## ---- covariance-v2
  known_phi <- list(ar1_1 = list(phi = fixed(0.9)))
  process_priors <- c(residual_prior, list(ar1_1 = list(sigma_sq = sd_prior)))
  v2 <- stLMM(update(curve, . ~ . + ar1(visit, by = Machine)),
              data = stumps, starting = known_phi, priors = process_priors,
              chains = 2, n_samples = 10000, verbose = FALSE)

## ---- covariance-v3
  v3 <- stLMM(update(curve, . ~ . + ar1(visit, by = Machine, scale_by = diameter_scale) +
                       resid(scale_by = diameter_scale)),
              data = stumps, starting = c(known_power, known_phi), priors = process_priors,
              chains = 2, n_samples = 10000, verbose = FALSE)

## ---- covariance-comparison
  fits <- list(V1 = v1, V2 = v2, V3 = v3)
  draws <- lapply(fits, as_samples, burn = 1000)
  at30 <- data.frame(Machine = factor(levels(stumps$Machine)), Diameter = 30)
  X30 <- model.matrix(delete.response(terms(curve)), at30)
  L <- rbind("Machine 1" = X30[1, ],
             "Machine 2 minus 1" = X30[2, ] - X30[1, ],
             "Machine 3 minus 1" = X30[3, ] - X30[1, ])
  terms_used <- colnames(L)
  contrasts_30 <- do.call(rbind, lapply(names(book), function(v) {
    gls_beta <- coef(book[[v]])[terms_used]
    gls_cov <- vcov(book[[v]])[terms_used, terms_used]
    post <- as.matrix(draws[[v]][terms_used]) %*% t(L)
    data.frame(model = v, quantity = rownames(L), gls = drop(L %*% gls_beta),
               se = sqrt(diag(L %*% gls_cov %*% t(L))),
               posterior = colMeans(post), sd = apply(post, 2, sd), row.names = NULL)
  }))
  at30_labels <- c(
    "Machine 1" = "β₁ + 30β₂ + 30²β₃ (machine 1 mean)",
    "Machine 2 minus 1" = "β₄ + 30β₅ + 30²β₆ (machine 2 minus 1)",
    "Machine 3 minus 1" = "β₇ + 30β₈ + 30²β₉ (machine 3 minus 1)"
  )
  comparison <- data.frame(
    Model = contrasts_30$model, "At 30 cm" = unname(at30_labels[contrasts_30$quantity]),
    "Book GLS (SE)" = with(contrasts_30, sprintf("%.1f (%.1f)", gls, se)),
    "stLMM mean (SD)" = with(contrasts_30, sprintf("%.1f (%.1f)", posterior, sd)),
    check.names = FALSE
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- covariance-correlation
  lag_one <- lapply(draws[c("V2", "V3")], function(d) {
    with(d, ar1_1_phi * ar1_1_sigma_sq / (ar1_1_sigma_sq + tau_sq))
  })
  total_sd <- list(V1 = sqrt(draws$V1$tau_sq),
                   V2 = with(draws$V2, sqrt(ar1_1_sigma_sq + tau_sq)),
                   V3 = with(draws$V3, sqrt(ar1_1_sigma_sq + tau_sq)))
  book_sd <- vapply(book, sigma, numeric(1)) * c(V1 = 30^1.1, V2 = 1, V3 = 30^1.1)
  posterior_interval <- function(x, digits) {
    values <- c(mean(x), quantile(x, c(.025, .975)))
    formatted <- formatC(values, digits = digits, format = "f")
    paste0(formatted[1], " [", formatted[2], ", ", formatted[3], "]")
  }
  covariance_table <- data.frame(
    Model = names(book), "GLS SD (s)" = round(book_sd, 1),
    "stLMM SD (s)" = vapply(total_sd, posterior_interval, character(1), digits = 1),
    "Book lag-one correlation" = c(0, .9, .9),
    "stLMM lag-one correlation" = c("0", vapply(lag_one, posterior_interval, character(1), digits = 3)),
    row.names = NULL, check.names = FALSE
  )
  print(knitr::kable(covariance_table, row.names = FALSE))

## ---- covariance-return
  coefficients <- do.call(rbind, lapply(names(book), function(v) {
    gls_coef <- summary(book[[v]])$tTable
    beta <- draws[[v]][rownames(gls_coef)]
    data.frame(model = v, term = names(beta), gls = gls_coef[, "Value"],
               se = gls_coef[, "Std.Error"], posterior = colMeans(beta),
               sd = vapply(beta, sd, numeric(1)), row.names = NULL)
  }))
  m1 <- subset(contrasts_30, quantity == "Machine 1" & model %in% c("V2", "V3"))
  machine1_30 <- cbind(GLS = m1$gls, stLMM = m1$posterior)
  rownames(machine1_30) <- m1$model
  invisible(list(fits = fits, book = book, coefficients = coefficients,
                 contrasts_30 = contrasts_30, lag_one = lag_one, machine1_30 = machine1_30,
                 total_sd = total_sd))
}

# Example 4.14 — Zinc concentrations along the Meuse ----
## ---- meuse-transforms
meuse_distance <- function(sites, river) {
  points <- spatstat.geom::ppp(sites$x, sites$y, window = river$window)
  (spatstat.geom::nncross(points, river)$dist + 10) / 1000
}

meuse_spline <- function(r, k) {
  cube <- function(knot) pmax(r - knot, 0)^3
  cube(k[1]) - (k[3] - k[1]) / (k[3] - k[2]) * cube(k[2]) +
    (k[2] - k[1]) / (k[3] - k[2]) * cube(k[3])
}

## ---- meuse-entry
example_4_14 <- function() {
  library(stLMM)
  library(ggplot2)

## ---- meuse-setup
  data("meuse", package = "sp")
  data("meuse.riv", package = "sp")
  window <- spatstat.geom::owin(range(c(meuse$x, meuse.riv[, 1])) + c(-10, 10),
                                range(c(meuse$y, meuse.riv[, 2])) + c(-10, 10))
  from <- head(meuse.riv, -1)
  to <- tail(meuse.riv, -1)
  river <- spatstat.geom::psp(from[, 1], from[, 2], to[, 1], to[, 2], window = window)
  meuse$r <- meuse_distance(meuse, river)
  k <- as.numeric(quantile(meuse$r, c(.1, .5, .9)))
  meuse$a1 <- meuse_spline(meuse$r, k)

## ---- meuse-book
  book_ind <- nlme::gls(zinc ~ r + a1, data = meuse, weights = nlme::varPower(-0.5, ~ r))
  book_smooth <- update(book_ind, correlation = nlme::corExp(form = ~ x + y))
  book_final <- update(book_ind, correlation = nlme::corExp(form = ~ x + y, nugget = TRUE))
  print(round(coef(book_final), 1))

## ---- meuse-independent
  sd_prior <- half_t(df = 3, scale = 150)
  power_prior <- normal(0, 0.5)
  set.seed(1)
  independent <- stLMM(zinc ~ r + a1 + resid(scale_by = power_scale(r, reference = 1)),
                       data = meuse, priors = list(resid = list(tau_sq = sd_prior, delta = power_prior)),
                       chains = 2, n_samples = 20000, verbose = FALSE)
  ind_delta <- as_samples(independent, burn = 2000)$resid_delta

## ---- meuse-spatial
  river_scale <- power_scale(r, reference = 1, share = "river")
  priors <- list(
    resid = list(tau_sq = sd_prior),
    gp_1 = list(sigma_sq = sd_prior,
                phi = log_normal(-log(300), 1, support = c(1/30000, 1/3))),
    scale = list(river = list(delta = power_prior))
  )
  spatial <- stLMM(zinc ~ r + a1 + gp(x, y, scale_by = river_scale) + resid(scale_by = river_scale),
                   data = meuse, priors = priors, metropolis = "by_term",
                   chains = 2, n_samples = 20000, verbose = FALSE)

## ---- meuse-comparison
  draws <- as_samples(spatial, burn = 2000)
  total <- draws$gp_1_sigma_sq + draws$tau_sq
  parameters <- data.frame(draws[names(coef(book_final))], check.names = FALSE)
  parameters$delta <- draws$shared_river_delta
  parameters$total_sd <- sqrt(total)
  parameters$range_m <- 1 / draws$gp_1_phi
  parameters$nugget_fraction <- draws$tau_sq / total

  correlation <- coef(book_final$modelStruct$corStruct, unconstrained = FALSE)
  gls <- c(coef(book_final), coef(book_final$modelStruct$varStruct), sigma(book_final),
           correlation[c("range", "nugget")])
  comparison <- data.frame(
    Quantity = c("Intercept", "River distance", "Spline coefficient", "SD power",
                 "Total SD at 1 km (mg/kg)", "Exponential range (m)", "Nugget fraction"),
    "Book GLS" = unname(gls),
    "stLMM median" = vapply(parameters, median, numeric(1)),
    "2.5%" = vapply(parameters, quantile, numeric(1), probs = .025),
    "97.5%" = vapply(parameters, quantile, numeric(1), probs = .975),
    row.names = NULL, check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 3, row.names = FALSE))

## ---- fig-meuse-trend
  trend <- meuse[order(meuse$r), c("r", "a1")]
  X <- model.matrix(~ r + a1, trend)
  mu <- as.matrix(draws[colnames(X)]) %*% t(X)
  trend$estimate <- colMeans(mu)
  trend$lower <- apply(mu, 2, quantile, probs = .025)
  trend$upper <- apply(mu, 2, quantile, probs = .975)
  trend$gls <- as.numeric(predict(book_final, newdata = trend))
  curve_plot <- ggplot(trend, aes(x = r)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#c1dcea") +
    geom_point(data = meuse, aes(y = zinc), size = 1, alpha = 0.5) +
    geom_line(aes(y = estimate), colour = "#12618a", linewidth = 1) +
    geom_line(aes(y = gls), linetype = "dashed", linewidth = 0.6) +
    labs(x = "Distance to the Meuse (km, including 10 m offset)", y = "Soil zinc (mg/kg)") +
    theme_minimal(base_size = 11)
  print(curve_plot)

## ---- meuse-return
  invisible(list(independent = independent, spatial = spatial, book_ind = book_ind,
                 book_smooth = book_smooth, book_final = book_final,
                 comparison = comparison, plot = curve_plot, data = meuse,
                 bank = meuse.riv, river = river, knots = k,
                 priors = priors, river_scale = river_scale))
}

# Example 4.22 — Predicting soil zinc along the Meuse ----
## ---- meuse-prediction-entry
example_4_22 <- function(fit = example_4_14()) {
  library(stLMM)
  library(ggplot2)
  meuse <- fit$data
  meuse.riv <- fit$bank
  river <- fit$river
  k <- fit$knots
  book_final <- fit$book_final
  spatial <- fit$spatial
  river_scale <- fit$river_scale
  priors <- fit$priors

## ---- meuse-grid
  area <- meuse.riv[50:59, ]
  area <- rbind(area, c(max(area[, 1]), 330500), c(min(area[, 1]), 330500))
  axis_grid <- function(a, n) seq(min(a) + 100, max(a) - 100, length.out = n)
  grid <- expand.grid(x = axis_grid(area[, 1], 10), y = axis_grid(area[, 2], 7))
  grid <- grid[sp::point.in.polygon(grid$x, grid$y, area[, 1], area[, 2]) > 0, ]
  grid$r <- meuse_distance(grid, river)
  grid$a1 <- meuse_spline(grid$r, k)

## ---- meuse-kriging
  X <- model.matrix(~ r + a1, meuse)
  X0 <- model.matrix(~ r + a1, grid)
  all_sites <- rbind(meuse[c("x", "y", "r")], grid[c("x", "y", "r")])
  distance <- as.matrix(dist(all_sites[c("x", "y")]))
  cor_par <- coef(book_final$modelStruct$corStruct, unconstrained = FALSE)
  delta <- coef(book_final$modelStruct$varStruct)
  site_sd <- sigma(book_final) * all_sites$r^delta
  corr <- (1 - cor_par["nugget"]) * exp(-distance / cor_par["range"])
  diag(corr) <- 1
  V <- corr * tcrossprod(site_sd)

  obs <- seq_len(nrow(meuse))
  new <- nrow(meuse) + seq_len(nrow(grid))
  B <- t(solve(V[obs, obs], V[obs, new]))
  gls_trend <- drop(X0 %*% coef(book_final))
  gls_mean <- gls_trend + drop(B %*% residuals(book_final, type = "response"))
  A <- X0 - B %*% X
  S <- V[new, new] - B %*% V[obs, new] + A %*% vcov(book_final) %*% t(A)

## ---- meuse-gp-predict
  keep <- list(start = 2001L, thin = 360L)  # 50 draws from each chain
  set.seed(1)
  recovered <- recover(spatial, sub_sample = keep)
  gp_joint <- predict(recovered, grid, joint = TRUE, y_samples = TRUE, sub_sample = keep)
  gp_sitewise <- predict(recovered, grid, joint = FALSE, y_samples = TRUE, sub_sample = keep)

## ---- meuse-nngp
  nngp_priors <- list(resid = priors$resid, nngp_1 = priors$gp_1, scale = priors$scale)
  set.seed(1)
  neighbor_fit <- stLMM(zinc ~ r + a1 + nngp(x, y, m = 15, scale_by = river_scale) +
                          resid(scale_by = river_scale),
                        data = meuse, priors = nngp_priors, metropolis = "by_term",
                        chains = 2, n_samples = 20000, verbose = FALSE)
  neighbor_recovered <- recover(neighbor_fit, sub_sample = keep)
  neighbor_joint <- predict(neighbor_recovered, grid, joint = TRUE, y_samples = TRUE,
                            sub_sample = keep)

## ---- meuse-grid-summary
  gp_mu <- colMeans(as_samples(gp_joint, sample = "mu", metadata = FALSE))
  nn_mu <- colMeans(as_samples(neighbor_joint, sample = "mu", metadata = FALSE))
  gp_y <- as_samples(gp_joint, sample = "y", metadata = FALSE)
  nn_y <- as_samples(neighbor_joint, sample = "y", metadata = FALSE)
  sitewise_y <- as_samples(gp_sitewise, sample = "y", metadata = FALSE)
  center <- which.min((grid$x - mean(grid$x))^2 + (grid$y - mean(grid$y))^2)
  targets <- c("Central site", "34-site average")
  gls_est <- c(gls_mean[center], mean(gls_mean))
  gls_se <- sqrt(c(S[center, center], mean(S)))
  book_rows <- data.frame(Target = targets, Method = "Book GLS", Estimate = gls_est,
                          uncertainty = gls_se)
  prediction_rows <- function(method, mu, y) {
    values <- cbind(y[[center]], rowMeans(y))
    data.frame(Target = targets, Method = method, Estimate = c(mu[center], mean(mu)),
               uncertainty = apply(values, 2, sd), row.names = NULL)
  }
  predictions <- rbind(book_rows, prediction_rows("stLMM GP", gp_mu, gp_y),
                       prediction_rows("stLMM NNGP", nn_mu, nn_y))
  predictions <- predictions[order(match(predictions$Target, targets)), ]
  names(predictions)[4] <- "Standard error (GLS) / Posterior predictive SD (stLMM)"
  print(knitr::kable(predictions, digits = 0, row.names = FALSE))

## ---- fig-meuse-kriging
  trend_at_grid <- function(fit) {
    beta <- as_samples(fit, burn = 2000)[colnames(X0)]
    drop(X0 %*% colMeans(beta))
  }
  adjustments <- rbind(
    transform(grid, method = "Book GLS", change = gls_mean - gls_trend),
    transform(grid, method = "stLMM GP", change = gp_mu - trend_at_grid(spatial)),
    transform(grid, method = "stLMM NNGP", change = nn_mu - trend_at_grid(neighbor_fit))
  )
  bank <- data.frame(x = meuse.riv[, 1], y = meuse.riv[, 2])
  adjustment_plot <- ggplot(adjustments, aes(x, y)) +
    geom_path(data = bank, colour = "grey45") +
    geom_point(data = meuse, shape = 3, size = 1.5, colour = "grey30") +
    geom_point(aes(fill = change), shape = 22, size = 3.5, stroke = .2) +
    facet_wrap(~ method, nrow = 1) +
    scale_fill_gradient2(low = "#27658c", mid = "white", high = "#a43e29",
                         name = "Adjustment (mg/kg)") +
    coord_equal(xlim = range(grid$x) + c(-100, 100), ylim = range(grid$y) + c(-130, 130),
                expand = FALSE) +
    labs(x = "Easting (m)", y = "Northing (m)") +
    theme_minimal(base_size = 10) + theme(legend.position = "bottom") +
    scale_x_continuous(n.breaks = 3)
  print(adjustment_plot)

## ---- meuse-prediction-return
  invisible(list(grid = grid, gls_mean = gls_mean, gls_cov = S, gp = gp_joint,
                 gp_sitewise = gp_sitewise, nngp_fit = neighbor_fit, nngp = neighbor_joint,
                 comparison = predictions, plot = adjustment_plot))
}

# Example 5.1 — Tree height across Scots pine plots ----
## ---- height-entry
example_5_1 <- function() {
  library(stLMM)

## ---- height-setup
  data("spati2", package = "lmfor")
  spati2$plot <- factor(spati2$plot)

## ---- height-book
  book_pooled <- nlme::gls(h ~ 1, data = spati2)
  book_fixed <- nlme::gls(h ~ 0 + plot, data = spati2)
  book_mixed <- nlme::lme(h ~ 1, random = ~ 1 | plot, data = spati2)

## ---- height-stlmm
  set.seed(1)
  pooled <- stLMM(h ~ 1, data = spati2, chains = 2, n_samples = 12000, verbose = FALSE)
  fixed_plots <- stLMM(h ~ 0 + plot, data = spati2, chains = 2, n_samples = 12000, verbose = FALSE)
  set.seed(1)
  mixed <- stLMM(h ~ 1 + iid(plot), data = spati2,
                 priors = list(iid_1 = list(sigma_sq = half_t(df = 3, scale = 5))),
                 collapse_iid = TRUE, chains = 2, n_samples = 12000, verbose = FALSE)

## ---- height-comparison
  pooled_draws <- as_samples(pooled, burn = 2000)
  fixed_draws <- as_samples(fixed_plots, burn = 2000)
  mixed_draws <- as_samples(mixed, burn = 2000)
  plot_coefficients <- names(coef(book_fixed))
  comparison <- data.frame(
    Model = c("Pooled", "Pooled", "Fixed plots", "Fixed plots",
              "Random intercept", "Random intercept", "Random intercept"),
    Quantity = c("Mean across trees", "Residual SD", "Average of plot means", "Within-plot SD",
                 "Population mean", "Between-plot SD", "Within-plot SD"),
    Book = unname(c(coef(book_pooled), sigma(book_pooled), mean(coef(book_fixed)),
                    sigma(book_fixed), nlme::fixef(book_mixed),
                    as.numeric(nlme::VarCorr(book_mixed)[1, "StdDev"]), sigma(book_mixed))),
    "stLMM posterior mean" = c(mean(pooled_draws[["(Intercept)"]]), mean(sqrt(pooled_draws$tau_sq)),
                               mean(colMeans(fixed_draws[plot_coefficients])), mean(sqrt(fixed_draws$tau_sq)),
                               mean(mixed_draws[["(Intercept)"]]), mean(sqrt(mixed_draws$iid_1_sigma_sq)),
                               mean(sqrt(mixed_draws$tau_sq))),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 2, row.names = FALSE))

## ---- height-plot-predictions
  plots <- head(levels(spati2$plot), 5)
  newdata <- data.frame(plot = factor(plots, levels = levels(spati2$plot)))
  keep <- list(start = 2001L)
  recovered <- recover(mixed, sub_sample = keep)
  prediction <- predict(recovered, newdata, sub_sample = keep)
  plot_means <- colMeans(as_samples(prediction, sample = "mu", metadata = FALSE))

## ---- height-plot-table
  plot_table <- data.frame(
    Plot = plots,
    Trees = as.integer(table(spati2$plot)[plots]),
    "Observed mean" = as.numeric(tapply(spati2$h, spati2$plot, mean)[plots]),
    "Book lme" = coef(book_mixed)[plots, "(Intercept)"],
    "stLMM posterior mean" = unname(plot_means),
    check.names = FALSE
  )
  print(knitr::kable(plot_table, digits = 2, row.names = FALSE))

## ---- height-return
  invisible(list(pooled = pooled, fixed_plots = fixed_plots, mixed = mixed,
                 book_pooled = book_pooled, book_fixed = book_fixed, book_mixed = book_mixed,
                 comparison = comparison, plot_table = plot_table))
}

# Examples 5.20 and 5.21 — Partial pooling as plot sample size changes ----
## ---- height-shrinkage-entry
example_5_20 <- function() {
  library(stLMM)
  data("spati2", package = "lmfor")
  spati2$plot <- factor(spati2$plot)
  book_mixed <- nlme::lme(h ~ 1, random = ~ 1 | plot, data = spati2)
  set.seed(1)
  mixed <- stLMM(h ~ 1 + iid(plot), data = spati2,
                 priors = list(iid_1 = list(sigma_sq = half_t(df = 3, scale = 5))),
                 collapse_iid = TRUE, chains = 2, n_samples = 12000, verbose = FALSE)

## ---- height-shrinkage
  mixed_draws <- as_samples(mixed, burn = 2000)
  shrinkage <- function(n, between, within) {
    weight <- n * between / (within + n * between)
    conditional_sd <- sqrt(between * within / (within + n * between))
    c(weight = mean(weight), sd = mean(conditional_sd))
  }
  n <- c(0, 1, 5, 20)
  book_shrinkage <- sapply(n, shrinkage, between = as.numeric(nlme::getVarCov(book_mixed)),
                           within = sigma(book_mixed)^2)
  bayes_shrinkage <- sapply(n, shrinkage, between = mixed_draws$iid_1_sigma_sq,
                            within = mixed_draws$tau_sq)
  shrinkage_table <- data.frame(
    Trees = n, "Book weight" = book_shrinkage["weight", ], "stLMM weight" = bayes_shrinkage["weight", ],
    "Book SD (m)" = book_shrinkage["sd", ], "stLMM SD (m)" = bayes_shrinkage["sd", ],
    check.names = FALSE
  )
  print(knitr::kable(shrinkage_table, digits = 3, row.names = FALSE))

## ---- height-shrinkage-return
  invisible(list(book = book_mixed, fit = mixed, shrinkage = shrinkage_table))
}

# Example 5.2 — Height and diameter with a common slope ----
## ---- diameter-entry
example_5_2 <- function() {
  library(stLMM)
  library(ggplot2)

## ---- diameter-setup
  data("spati2", package = "lmfor")
  spati2 <- transform(spati2, plot = factor(plot), y = d / sqrt(h - 1.3))

## ---- diameter-book
  book_diameter <- nlme::lme(y ~ d, random = ~ 1 | plot, data = spati2)

## ---- diameter-stlmm
  set.seed(1)
  diameter_fit <- stLMM(y ~ d + iid(plot), data = spati2,
                        priors = list(iid_1 = list(sigma_sq = half_t(df = 3, scale = 1))),
                        collapse_iid = TRUE, chains = 2, n_samples = 12000, verbose = FALSE)

## ---- diameter-coefficients
  draws <- as_samples(diameter_fit, burn = 2000)
  recovered <- recover(diameter_fit, sub_sample = list(start = 2001L, thin = 5L))
  combined <- summary(recovered, type = "combined", coefficients = "(Intercept)", terms = "iid_1")
  intercepts <- setNames(combined$parameters[, "mean"], combined$quantities$group_plot)

## ---- diameter-comparison
  first <- head(levels(spati2$plot), 3)
  book_sd <- as.numeric(nlme::VarCorr(book_diameter)[1, "StdDev"])
  book_resid <- sigma(book_diameter)
  book_fraction <- book_sd^2 / (book_sd^2 + book_resid^2)
  fraction <- draws$iid_1_sigma_sq / (draws$iid_1_sigma_sq + draws$tau_sq)
  comparison <- data.frame(
    Quantity = c("Population intercept", "Diameter slope", "Between-plot SD", "Within-plot SD",
                 paste("Plot", first, "intercept")),
    "Book lme" = unname(c(nlme::fixef(book_diameter), book_sd, book_resid,
                          coef(book_diameter)[first, "(Intercept)"])),
    "stLMM posterior mean" = unname(c(mean(draws[["(Intercept)"]]), mean(draws$d),
                                      mean(sqrt(draws$iid_1_sigma_sq)), mean(sqrt(draws$tau_sq)),
                                      intercepts[first])),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 3, row.names = FALSE))

## ---- fig-diameter-slopes
  endpoints <- do.call(rbind, lapply(split(spati2, spati2$plot), function(trees) {
    trees[c(which.min(trees$d), which.max(trees$d)), c("plot", "d")]
  }))
  endpoints$y <- intercepts[as.character(endpoints$plot)] + mean(draws$d) * endpoints$d
  endpoints$model <- "Shared slope (stLMM)"
  population <- data.frame(model = "Shared slope (stLMM)", intercept = mean(draws[["(Intercept)"]]),
                           slope = mean(draws$d))
  slope_plot <- ggplot(spati2, aes(d, y)) +
    geom_point(size = 0.6, colour = "grey70", alpha = 0.6) +
    geom_smooth(data = transform(spati2, model = "Separate plot regressions"), aes(group = plot),
                method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.4, colour = "grey40") +
    geom_line(data = endpoints, aes(group = plot), linewidth = 0.4, colour = "grey40") +
    geom_abline(data = population, aes(intercept = intercept, slope = slope),
                colour = "#12618a", linewidth = 0.9) +
    facet_wrap(~ model) + labs(x = "Diameter at breast height (cm)", y = expression(d / sqrt(h - 1.3))) +
    theme_minimal(base_size = 11)
  print(slope_plot)

## ---- diameter-return
  invisible(list(book = book_diameter, fit = diameter_fit, comparison = comparison,
                 plot = slope_plot, between_fraction = mean(fraction)))
}

# Example 5.3 — Plot-specific height–diameter slopes ----
## ---- plot-slopes-entry
example_5_3 <- function() {
  library(stLMM)
  library(ggplot2)

## ---- plot-slopes-setup
  data("spati2", package = "lmfor")
  spati2 <- transform(spati2, plot = factor(plot), y = d / sqrt(h - 1.3))

## ---- plot-slopes-book
  book_slopes <- nlme::lme(y ~ d, random = ~ 1 + d | plot, data = spati2)

## ---- plot-slopes-stlmm
  priors <- list(iid_1 = list(covariance = iw(df = 4, scale = diag(c(1, 0.01)))),
                 resid = list(tau_sq = half_t(df = 3, scale = 1)))
  set.seed(1)
  slope_fit <- stLMM(y ~ d + iid(plot, ~ 1 + d), data = spati2, priors = priors,
                     collapse_iid = TRUE, metropolis = "by_term",
                     chains = 2, n_samples = 20000, verbose = FALSE)

## ---- plot-slopes-comparison
  draws <- as_samples(slope_fit, burn = 3000)
  intercept_sd <- sqrt(draws[["iid_1_cov[(Intercept),(Intercept)]"]])
  slope_sd <- sqrt(draws[["iid_1_cov[d,d]"]])
  rho <- draws[["iid_1_cov[d,(Intercept)]"]] / (intercept_sd * slope_sd)
  D <- as.matrix(nlme::getVarCov(book_slopes))
  comparison <- data.frame(
    Quantity = c("Population intercept", "Population slope", "Between-plot intercept SD",
                 "Between-plot slope SD", "Intercept–slope correlation", "Within-plot SD"),
    "Book lme" = unname(c(nlme::fixef(book_slopes), sqrt(diag(D)), cov2cor(D)[1, 2], sigma(book_slopes))),
    "stLMM posterior mean" = c(mean(draws[["(Intercept)"]]), mean(draws$d), mean(intercept_sd),
                               mean(slope_sd), mean(rho), mean(sqrt(draws$tau_sq))),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 3, row.names = FALSE))

## ---- plot-slopes-coefficients
  recovered <- recover(slope_fit, sub_sample = list(start = 3001L, thin = 5L))
  combined <- summary(recovered, type = "combined", coefficients = c("(Intercept)", "d"),
                      terms = "iid_1")
  groups <- combined$quantities
  by_coefficient <- split(setNames(combined$parameters[, "mean"], groups$group_plot),
                          groups$coefficient)
  book_coef <- coef(book_slopes)
  plots <- rownames(book_coef)
  plot_coefficients <- data.frame(
    plot = plots,
    book_intercept = book_coef[["(Intercept)"]], st_intercept = unname(by_coefficient[["(Intercept)"]][plots]),
    book_slope = book_coef$d, st_slope = unname(by_coefficient[["d"]][plots])
  )
  print(knitr::kable(head(plot_coefficients, 3), digits = 3, row.names = FALSE,
                     col.names = c("Plot", "Book intercept", "stLMM intercept", "Book slope", "stLMM slope")))

## ---- fig-plot-slopes
  coefs <- plot_coefficients[match(spati2$plot, plot_coefficients$plot), ]
  lines <- rbind(
    transform(spati2, method = "Book lme", fit = coefs$book_intercept + coefs$book_slope * d),
    transform(spati2, method = "stLMM", fit = coefs$st_intercept + coefs$st_slope * d)
  )
  population <- data.frame(method = c("Book lme", "stLMM"),
                           intercept = c(nlme::fixef(book_slopes)[1], mean(draws[["(Intercept)"]])),
                           slope = c(nlme::fixef(book_slopes)[2], mean(draws$d)))
  slope_plot <- ggplot(spati2, aes(d, y)) +
    geom_point(size = 0.6, colour = "grey70", alpha = 0.6) +
    geom_line(data = lines, aes(y = fit, group = plot), colour = "grey40", linewidth = 0.4) +
    geom_abline(data = population, aes(intercept = intercept, slope = slope),
                colour = "#12618a", linewidth = 0.9) +
    facet_wrap(~ method) +
    labs(x = "Diameter at breast height (cm)", y = expression(d / sqrt(h - 1.3))) +
    theme_minimal(base_size = 11)
  print(slope_plot)

## ---- plot-slopes-return
  invisible(list(book = book_slopes, fit = slope_fit, comparison = comparison,
                 plot_coefficients = plot_coefficients, plot = slope_plot))
}

# Example 5.10 — Residual variation with tree diameter ----
## ---- diameter-power-entry
example_5_10 <- function() {
  library(stLMM)

## ---- diameter-power-setup
  data("spati2", package = "lmfor")
  spati2 <- transform(spati2, plot = factor(plot), y = d / sqrt(h - 1.3))

## ---- diameter-power-book
  book_constant <- nlme::lme(y ~ d, random = ~ 1 + d | plot, data = spati2)
  book_power <- nlme::lme(y ~ d, random = ~ 1 + d | plot, data = spati2,
                          weights = nlme::varPower(form = ~ d))
  book_delta <- unname(coef(book_power$modelStruct$varStruct))

## ---- diameter-power-stlmm
  priors <- list(iid_1 = list(covariance = iw(df = 4, scale = diag(c(1, 0.01)))),
                 resid = list(tau_sq = half_t(df = 3, scale = 1), delta = normal(0, 0.5)))
  set.seed(1)
  diameter_power_fit <- stLMM(
    y ~ d + iid(plot, ~ 1 + d) + resid(scale_by = power_scale(d, reference = 20)),
    data = spati2, priors = priors, collapse_iid = TRUE, metropolis = "by_term",
    chains = 2, n_samples = 20000, verbose = FALSE
  )

## ---- diameter-power-comparison
  draws <- as_samples(diameter_power_fit, burn = 3000)
  posterior <- data.frame(delta = draws$resid_delta, sd_at_20 = sqrt(draws$tau_sq),
                          doubling_ratio = 2^draws$resid_delta)
  comparison <- data.frame(
    Quantity = c("Diameter exponent", "Residual SD at 20 cm", "SD ratio for double the diameter"),
    "Book lme" = c(book_delta, sigma(book_power) * 20^book_delta, 2^book_delta),
    "stLMM posterior mean" = unname(colMeans(posterior)),
    "95% credible interval" = vapply(posterior, function(x) {
      interval <- quantile(x, c(.025, .975))
      sprintf("[%.3f, %.3f]", interval[1], interval[2])
    }, character(1), USE.NAMES = FALSE),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 3, row.names = FALSE))

## ---- fig-diameter-power
  plot_residuals <- function(d, errors) {
    old <- par(no.readonly = TRUE)
    on.exit(par(old))
    breaks <- seq(0, ceiling(max(d) / 5) * 5, by = 5)
    layout(matrix(1:2, ncol = 1), heights = c(2.1, 1.15))
    par(mar = c(0.7, 4.4, 0.8, 1), mgp = c(2.6, 0.7, 0))
    plot(d, errors, pch = 16, cex = 0.55, col = "grey70", xlim = range(breaks),
         xaxs = "i", xaxt = "n", las = 1, xlab = "", ylab = "Within-plot residual")
    abline(h = 0, lty = 3, col = "grey45")
    whiskers <- lmfor::mywhiskers(d, errors, add = TRUE, se = FALSE, lwd = 2)
    par(mar = c(3.6, 4.4, 0.3, 1))
    counts <- hist(d, breaks = breaks, plot = FALSE)
    plot(counts, freq = TRUE, col = "#9ec4d8", border = "white", main = "", xaxs = "i",
         xlim = range(breaks), ylim = c(0, 1.45 * max(counts$counts)), yaxt = "n",
         xlab = "Diameter at breast height (cm)", ylab = "Trees")
    axis(2, at = pretty(c(0, max(counts$counts)), n = 2), las = 1)
    text(counts$mids, counts$counts, counts$counts, pos = 3, cex = 0.75)
    invisible(list(whiskers = whiskers, counts = counts))
  }
  diagnostic <- plot_residuals(spati2$d, residuals(book_constant, level = 1, type = "response"))

## ---- diameter-power-return
  invisible(list(book_constant = book_constant, book = book_power, fit = diameter_power_fit,
                 comparison = comparison, diagnostic = diagnostic))
}

# Example 5.17 — Comparing two Bayesian random-slope fits ----
## ---- bayes-slopes-entry
example_5_17 <- function() {
  library(stLMM)

## ---- bayes-slopes-setup
  data("spati2", package = "lmfor")
  spati2 <- transform(spati2, plot = factor(plot), y = d / sqrt(h - 1.3))

## ---- bayes-slopes-book
  book_prior <- list(R = list(V = 1, nu = 0.002),
                     G = list(G1 = list(V = diag(2), nu = 0.02)))
  set.seed(1)
  book_bayes <- MCMCglmm::MCMCglmm(y ~ d, random = ~ us(1 + d):plot, family = "gaussian",
                                   data = spati2, prior = book_prior, nitt = 60000,
                                   burnin = 10000, thin = 25, verbose = FALSE)

## ---- bayes-slopes-stlmm
  priors <- list(beta = normal(0, 1e5), resid = list(tau_sq = ig(0.001, 0.001)),
                 iid_1 = list(covariance = iw(df = 4, scale = diag(c(1, 0.01)))))
  set.seed(1)
  bayes_slopes <- stLMM(y ~ d + iid(plot, ~ 1 + d), data = spati2, priors = priors,
                        collapse_iid = TRUE, metropolis = "by_term",
                        chains = 2, n_samples = 20000, verbose = FALSE)

## ---- bayes-slopes-comparison
  G <- as.matrix(book_bayes$VCV)
  book_draws <- cbind(as.matrix(book_bayes$Sol)[, c("(Intercept)", "d")],
                      intercept_var = G[, "(Intercept):(Intercept).plot"], slope_var = G[, "d:d.plot"],
                      covariance = G[, "d:(Intercept).plot"], residual_var = G[, "units"])
  st <- as_samples(bayes_slopes, burn = 3000)
  st_draws <- cbind(as.matrix(st[c("(Intercept)", "d")]),
                    intercept_var = st[["iid_1_cov[(Intercept),(Intercept)]"]],
                    slope_var = st[["iid_1_cov[d,d]"]], covariance = st[["iid_1_cov[d,(Intercept)]"]],
                    residual_var = st$tau_sq)
  posterior_summary <- function(x) {
    rho <- x[, "covariance"] / sqrt(x[, "intercept_var"] * x[, "slope_var"])
    apply(cbind(x, correlation = rho), 2, function(v) {
      bounds <- quantile(v, c(.025, .975))
      sprintf("%.4f [%.4f, %.4f]", mean(v), bounds[1], bounds[2])
    })
  }
  comparison <- data.frame(
    Quantity = c("Population intercept", "Population slope", "Plot intercept variance",
                 "Plot slope variance", "Intercept–slope covariance", "Residual variance",
                 "Intercept–slope correlation"),
    MCMCglmm = unname(posterior_summary(book_draws)),
    stLMM = unname(posterior_summary(st_draws))
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- bayes-slopes-return
  invisible(list(book = book_bayes, fit = bayes_slopes, comparison = comparison))
}

# Example 5.19 — Calibrating a height–diameter curve on a new plot ----
## ---- calibration-entry
example_5_19 <- function() {
  library(stLMM)

## ---- calibration-setup
  data("spati2", package = "lmfor")
  trees <- transform(spati2[c("plot", "d", "h")], plot = as.character(plot))
  measured <- data.frame(plot = "calibration", d = c(2.7, 10.8), h = c(2.3, 5.7))
  trees$y <- with(trees, d / sqrt(h - 1.3))
  measured$y <- with(measured, d / sqrt(h - 1.3))

## ---- calibration-book
  book <- nlme::lme(y ~ d, random = ~ 1 + d | plot, data = trees)
  beta <- nlme::fixef(book)
  D <- as.matrix(nlme::getVarCov(book))
  Z <- model.matrix(~ d, measured)
  cross_cov <- D %*% t(Z)
  V <- Z %*% cross_cov + diag(sigma(book)^2, nrow(Z))
  local <- beta + drop(cross_cov %*% solve(V, measured$y - Z %*% beta))
  local_cov <- D - cross_cov %*% solve(V, t(cross_cov))
  book_lines <- rbind(Population = beta, Calibrated = local)
  print(round(book_lines, 3))

## ---- calibration-stlmm
  augmented <- rbind(trees, measured)
  augmented$plot <- factor(augmented$plot)
  priors <- list(iid_1 = list(covariance = iw(df = 4, scale = diag(c(1, 0.01)))),
                 resid = list(tau_sq = half_t(df = 3, scale = 1)))
  set.seed(1)
  fit <- stLMM(y ~ d + iid(plot, ~ 1 + d), data = augmented, priors = priors,
               collapse_iid = TRUE, metropolis = "by_term",
               chains = 2, n_samples = 20000, verbose = FALSE)
  keep <- list(start = 3001L, thin = 10L)
  recovered <- recover(fit, sub_sample = keep)
  combined <- summary(recovered, type = "combined", terms = "iid_1",
                      coefficients = c("(Intercept)", "d"), diagnostics = FALSE)
  rows <- combined$quantities$group_plot == "calibration"
  calibrated <- setNames(combined$parameters[rows, "mean"], combined$quantities$coefficient[rows])
  coef_names <- names(beta)
  draws <- as_samples(fit, burn = 3000)
  bayes_lines <- rbind(Population = colMeans(draws[coef_names]), Calibrated = calibrated[coef_names])
  print(round(bayes_lines, 3))

## ---- calibration-height
  diameter <- 10
  z <- c(1, diameter)
  eta <- drop(book_lines %*% z)
  v <- sigma(book)^2 + c(drop(z %*% D %*% z), drop(z %*% local_cov %*% z))
  direct <- 1.3 + diameter^2 / eta^2
  taylor <- direct + 3 * diameter^2 * v / eta^4
  newtrees <- data.frame(d = diameter, plot = c("unsampled", "calibration"))
  pred <- predict(recovered, newtrees, allow_new_levels = TRUE, y_samples = TRUE, sub_sample = keep)
  y <- as.matrix(as_samples(pred, sample = "y", metadata = FALSE))
  height <- 1.3 + diameter^2 / y^2
  q <- apply(height, 2, quantile, probs = c(.025, .5, .975))
  height_table <- data.frame(
    Plot = c("Unsampled", "Calibrated"),
    "Book direct (m)" = direct, "Book Taylor (m)" = taylor,
    "stLMM median [95% predictive interval] (m)" = sprintf("%.2f [%.2f, %.2f]", q[2, ], q[1, ], q[3, ]),
    check.names = FALSE
  )
  print(knitr::kable(height_table, digits = 2, row.names = FALSE))

## ---- calibration-return
  invisible(list(book = book, fit = fit, book_lines = book_lines, bayes_lines = bayes_lines,
                 height_table = height_table))
}

# Examples 5.22, 5.25 and 5.26 — Explaining plot slopes and reporting the final model ----
## ---- plot-predictors-entry
example_5_22 <- function() {
  library(stLMM)

## ---- plot-predictors-setup
  data("spati2", package = "lmfor")
  trees <- transform(spati2, plot = factor(plot), y = d / sqrt(h - 1.3),
                     dmean = ave(d, plot, FUN = mean))

## ---- plot-predictors-book
  base_model <- nlme::lme(y ~ d, random = ~ 1 + d | plot, data = trees)
  mean_model <- nlme::lme(y ~ d + d:dmean, random = ~ 1 + d | plot, data = trees)
  book_final <- nlme::lme(y ~ d + d:dmean + d:n, random = ~ 1 + d | plot, data = trees)

## ---- plot-predictors-diagnostics
  plots <- unique(trees[c("plot", "dmean", "n")])
  slope_association <- function(fit) {
    slopes <- nlme::ranef(fit)
    departures <- slopes[match(plots$plot, rownames(slopes)), "d"]
    c(cor(departures, plots$dmean), cor(departures, plots$n))
  }
  associations <- t(vapply(list("Diameter alone" = base_model, "Add d × plot mean diameter" = mean_model,
                                "Also add d × tree count" = book_final), slope_association, numeric(2)))
  colnames(associations) <- c("Plot mean diameter", "Tree count")
  print(knitr::kable(associations, digits = 2))

## ---- plot-predictors-stlmm
  priors <- list(iid_1 = list(covariance = iw(df = 4, scale = diag(c(1, 0.01)))),
                 resid = list(tau_sq = half_t(df = 3, scale = 1)))
  set.seed(1)
  fit <- stLMM(y ~ d + d:dmean + d:n + iid(plot, ~ 1 + d), data = trees, priors = priors,
               collapse_iid = TRUE, metropolis = "by_term",
               chains = 2, n_samples = 20000, verbose = FALSE)

## ---- plot-predictors-intervals
  ci <- nlme::intervals(book_final)
  book_ci <- rbind(ci$fixed, ci$reStruct$plot, ci$sigma)
  draws <- as_samples(fit, burn = 3000)
  values <- draws[rownames(ci$fixed)]
  values$intercept_sd <- sqrt(draws[["iid_1_cov[(Intercept),(Intercept)]"]])
  values$slope_sd <- sqrt(draws[["iid_1_cov[d,d]"]])
  values$rho <- draws[["iid_1_cov[d,(Intercept)]"]] / (values$intercept_sd * values$slope_sd)
  values$residual_sd <- sqrt(draws$tau_sq)
  band <- function(est, lower, upper) {
    digits <- c(3, 3, 5, 5, 3, 3, 3, 3)
    sprintf("%.*f [%.*f, %.*f]", digits, est, digits, lower, digits, upper)
  }
  post_ci <- vapply(values, quantile, numeric(2), probs = c(.025, .975))
  comparison <- data.frame(
    Quantity = c("Population intercept", "Diameter coefficient", "d × plot mean diameter", "d × tree count",
                 "Plot intercept SD", "Plot slope SD", "Intercept–slope correlation", "Residual SD"),
    "Book REML [95% confidence interval]" = band(book_ci[, "est."], book_ci[, "lower"], book_ci[, "upper"]),
    "stLMM mean [95% credible interval]" = band(colMeans(values), post_ci[1, ], post_ci[2, ]),
    check.names = FALSE
  )
  print(knitr::kable(comparison, row.names = FALSE))

## ---- plot-predictors-return
  invisible(list(book = book_final, fit = fit, associations = associations, comparison = comparison))
}

# Example 5.4 — Breaking resistance across ring classes ----
## ---- ring-entry
example_5_4 <- function() {
  library(stLMM)

## ---- ring-setup
  data("BrkRes", package = "lmfor")
  wood <- transform(BrkRes, Tree = factor(Tree),
                    RC1 = as.numeric(RingClass == "1"),
                    RC2 = as.numeric(RingClass == "2"),
                    RC3 = as.numeric(RingClass == "3"))

## ---- ring-book
  book_class <- nlme::lme(Resistance ~ RingClass + Density, random = ~ 0 + RingClass | Tree, data = wood)
  book_contrast <- nlme::lme(Resistance ~ RingClass + Density, random = ~ 1 + RingClass | Tree, data = wood)

## ---- ring-stlmm
  to_contrasts <- rbind(c(1, 0, 0), c(-1, 1, 0), c(-1, 0, 1))
  class_scale <- diag(10^2, 3)
  contrast_scale <- to_contrasts %*% class_scale %*% t(to_contrasts)
  tree_priors <- function(scale) {
    list(iid_1 = list(covariance = iw(df = 5, scale = scale)),
         resid = list(tau_sq = half_t(df = 3, scale = 10)))
  }
  set.seed(1)
  class_fit <- stLMM(Resistance ~ RingClass + Density + iid(Tree, ~ 0 + RC1 + RC2 + RC3),
                     data = wood, priors = tree_priors(class_scale), collapse_iid = TRUE,
                     metropolis = "by_term", chains = 2, n_samples = 20000, verbose = FALSE)
  contrast_fit <- stLMM(Resistance ~ RingClass + Density + iid(Tree, ~ 1 + RC2 + RC3),
                        data = wood, priors = tree_priors(contrast_scale), collapse_iid = TRUE,
                        metropolis = "by_term", chains = 2, n_samples = 20000, verbose = FALSE)

## ---- ring-comparison
  to_classes <- solve(to_contrasts)
  class_stats <- function(G) c(sqrt(diag(G)), cov2cor(G)[lower.tri(G)])
  book_stats <- function(fit, map) {
    G <- map %*% as.matrix(nlme::getVarCov(fit)) %*% t(map)
    c(unname(nlme::fixef(fit)), class_stats(G), sigma(fit))
  }
  posterior_stats <- function(fit, coefficients, map) {
    draws <- as_samples(fit, burn = 3000)
    G <- matrix(0, 3, 3)
    lower <- lower.tri(G, diag = TRUE)
    ij <- which(lower, arr.ind = TRUE)
    columns <- sprintf("iid_1_cov[%s,%s]", coefficients[ij[, 1]], coefficients[ij[, 2]])
    stats <- apply(as.matrix(draws[columns]), 1, function(entries) {
      G[lower] <- entries
      G[upper.tri(G)] <- t(G)[upper.tri(G)]
      class_stats(map %*% G %*% t(map))
    })
    c(colMeans(draws[names(nlme::fixef(book_class))]), rowMeans(stats), mean(sqrt(draws$tau_sq)))
  }
  comparison <- data.frame(
    Quantity = c("Fixed intercept", "Class 2 minus 1 (MPa)", "Class 3 minus 1 (MPa)",
                 "Density slope", "Class 1 SD (MPa)", "Class 2 SD (MPa)", "Class 3 SD (MPa)",
                 "Correlation 1, 2", "Correlation 1, 3", "Correlation 2, 3", "Within-class residual SD (MPa)"),
    "lme classes" = unname(book_stats(book_class, diag(3))),
    "lme contrasts" = unname(book_stats(book_contrast, to_classes)),
    "stLMM classes" = unname(posterior_stats(class_fit, c("RC1", "RC2", "RC3"), diag(3))),
    "stLMM contrasts" = unname(posterior_stats(contrast_fit, c("(Intercept)", "RC2", "RC3"), to_classes)),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 2, row.names = FALSE))

## ---- ring-return
  invisible(list(book_class = book_class, book_contrast = book_contrast, class_fit = class_fit,
                 contrast_fit = contrast_fit, comparison = comparison))
}

# Web Example 6.6 — Predicting growth without thinning ----
## ---- untreated-entry
example_6_6 <- function() {
  library(stLMM)
  library(ggplot2)

## ---- untreated-setup
  data("patti", package = "lmfor")
  growth <- droplevels(subset(patti, Year > 1982))
  knots <- unname(quantile(growth$CA, c(.1, .5, .9)))
  hinge <- function(knot) pmax(growth$CA - knot, 0)^3
  basis <- hinge(knots[1]) - hinge(knots[2]) * (knots[3] - knots[1]) / (knots[3] - knots[2]) +
    hinge(knots[3]) * (knots[2] - knots[1]) / (knots[3] - knots[2])
  growth$e1 <- basis / 1000
  baseline <- subset(growth, SDClass == "1" | Year < 1987)

## ---- untreated-book
  book <- lme4::lmer(log(RBA) ~ CA + e1 + (1 | Tree) + (1 | Year), data = baseline)
  logpred <- predict(book, newdata = growth, re.form = NULL)
  book_untreated <- (exp(logpred + sigma(book)) + exp(logpred - sigma(book))) / 2

## ---- untreated-stlmm
  sd_prior <- half_t(df = 3, scale = 1)
  priors <- list(iid_1 = list(sigma_sq = sd_prior), iid_2 = list(sigma_sq = sd_prior),
                 resid = list(tau_sq = sd_prior))
  set.seed(1)
  fit <- stLMM(log(RBA) ~ CA + e1 + iid(Tree) + iid(Year), data = baseline, priors = priors,
               collapse_iid = TRUE, chains = 2, n_samples = 12000, verbose = FALSE)

## ---- untreated-prediction
  keep <- list(start = 2001L, thin = 50L)
  recovered <- recover(fit, sub_sample = keep)
  pred <- predict(recovered, newdata = growth, sub_sample = keep)
  mu <- as_samples(pred, sample = "mu")
  draws <- as_samples(fit, burn = keep$start - 1L, thin = keep$thin)
  stopifnot(identical(mu$.chain, draws$.chain), identical(mu$.iteration, draws$.iteration))
  eta <- as.matrix(mu[setdiff(names(mu), c(".chain", ".iteration"))])
  untreated <- exp(sweep(eta, 1, draws$tau_sq / 2, "+"))

## ---- untreated-comparison
  treatment <- factor(growth$SDClass, levels = 1:4, labels = c("Control", "Light", "Moderate", "Heavy"))
  held_out <- which(growth$Year >= 1987 & treatment != "Control")
  groups <- split(held_out, treatment[held_out], drop = TRUE)
  averages <- lapply(groups, function(rows) {
    observed <- mean(growth$RBA[rows])
    reference <- mean(book_untreated[rows])
    baseline_draws <- rowMeans(untreated[, rows, drop = FALSE])
    excess <- observed - baseline_draws
    ci <- quantile(excess, c(.025, .5, .975))
    data.frame("Tree-years" = length(rows), Observed = observed, "Book untreated" = reference,
               "stLMM untreated" = median(baseline_draws), "Book excess" = observed - reference,
               "stLMM excess [95% CrI]" = sprintf("%.1f [%.1f, %.1f]", ci[2], ci[1], ci[3]),
               check.names = FALSE)
  })
  comparison <- cbind(Treatment = names(averages), do.call(rbind, averages))
  print(knitr::kable(comparison, digits = 1, row.names = FALSE))

## ---- fig-untreated-excess
  posterior_untreated <- apply(untreated, 2, median)
  effects <- data.frame(Year = growth$Year, Treatment = treatment,
                        Book = growth$RBA - book_untreated, stLMM = growth$RBA - posterior_untreated)
  curves <- rbind(transform(effects, Method = "Book", excess = Book),
                  transform(effects, Method = "stLMM", excess = stLMM))
  effect_plot <- ggplot(curves, aes(Year, excess, colour = Treatment)) +
    geom_hline(yintercept = 0, colour = "grey65") +
    geom_vline(xintercept = 1987, linetype = "dotted", colour = "grey45") +
    geom_smooth(method = "loess", formula = y ~ x, span = 0.5, n = 30, se = FALSE) +
    facet_wrap(~ Method) + scale_colour_viridis_d(end = 0.85) +
    labs(x = "Calendar year", y = "Observed minus predicted untreated RBA (mm²)") +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  print(effect_plot)

## ---- untreated-return
  predictions <- data.frame(growth[c("Tree", "Year", "SDClass", "RBA")], book_untreated,
                            stLMM_untreated = posterior_untreated, row.names = NULL)
  invisible(list(book = book, fit = fit, knots = knots, predictions = predictions,
                 comparison = comparison, plot = effect_plot))
}

# Example 8.2 — Fungal presence on bark beetles ----
## ---- beetles-entry
example_8_2 <- function() {
  library(stLMM)

## ---- beetles-setup
  data("ips", package = "lmfor")
  ips$FBin <- as.integer(ips$Fungi > 0)
  ips$Season <- relevel(ips$Season, ref = "Summer")

## ---- beetles-book
  book <- glm(FBin ~ Season + Mites, data = ips, family = binomial())
  print(round(coef(book), 5))

## ---- beetles-stlmm
  set.seed(1)
  fit <- stLMM(FBin ~ Season + Mites, data = ips, family = "binomial",
               chains = 2, n_samples = 12000, verbose = FALSE)
  beta <- as_samples(fit, burn = 2000)[names(coef(book))]
  print(round(vapply(beta, median, numeric(1)), 3))

## ---- beetles-grouped
  groups <- aggregate(cbind(Success = FBin, Failure = 1L - FBin) ~ Season + Mites,
                      data = ips, FUN = sum)
  groups$Total <- groups$Success + groups$Failure
  book_grouped <- glm(cbind(Success, Failure) ~ Season + Mites, data = groups, family = binomial())
  grouped <- stLMM(Success ~ Season + Mites, data = groups, family = "binomial", trials = "Total",
                   chains = 2, n_samples = 12000, verbose = FALSE)

## ---- beetles-odds
  slopes <- c("SeasonSpring", "SeasonFall", "Mites")
  odds <- exp(beta[slopes])
  grouped_beta <- as_samples(grouped, burn = 2000)
  intervals <- vapply(odds, quantile, numeric(3), probs = c(.025, .5, .975))
  comparison <- data.frame(
    Contrast = c("Spring vs. summer", "Fall vs. summer", "One additional mite"),
    "GLM odds ratio" = unname(exp(coef(book)[slopes])),
    "stLMM median [95% CrI]" = sprintf("%.3f [%.3f, %.3f]", intervals[2, ], intervals[1, ], intervals[3, ]),
    "stLMM grouped median" = vapply(exp(grouped_beta[slopes]), median, numeric(1)),
    check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 3, row.names = FALSE))

## ---- beetles-probability
  new_beetles <- data.frame(Season = factor(c("Summer", "Summer", "Spring"), levels = levels(ips$Season)),
                            Mites = c(0, 1, 0))
  pred <- predict(fit, newdata = new_beetles, sub_sample = list(start = 2001L, thin = 10L))
  p <- as_samples(pred, sample = "mu", metadata = FALSE)
  probabilities <- data.frame(new_beetles, GLM = predict(book, new_beetles, type = "response"),
                              "stLMM median" = unname(vapply(p, median, numeric(1))), check.names = FALSE)
  print(knitr::kable(probabilities, digits = 3, row.names = FALSE))

## ---- beetles-return
  invisible(list(book = book, fit = fit, groups = groups, book_grouped = book_grouped, grouped = grouped,
                 comparison = comparison, probabilities = probabilities))
}

# Example 8.9 — Mite presence by season ----
## ---- mites-entry
example_8_9 <- function() {
  library(stLMM)

## ---- mites-setup
  data("ips", package = "lmfor")
  tab <- with(ips, table(Season, MitesB = Mites > 0))
  counts <- data.frame(Season = factor(rownames(tab), levels = rownames(tab)),
                       with_mites = as.integer(tab[, "TRUE"]), total = as.integer(rowSums(tab)))

## ---- mites-book
  cells <- as.data.frame(tab, responseName = "Beetles")
  cells$Season <- relevel(cells$Season, ref = "Summer")
  independent <- glm(Beetles ~ MitesB + Season, family = poisson(), data = cells)
  interaction_fit <- update(independent, . ~ MitesB * Season)
  print(chisq.test(tab, correct = FALSE))
  print(anova(independent, interaction_fit, test = "Rao"))

## ---- mites-stlmm
  set.seed(1)
  fit <- stLMM(with_mites ~ 0 + Season, data = counts, trials = "total",
               family = "binomial", chains = 2, n_samples = 8000, verbose = FALSE)

## ---- mites-comparison
  draws <- as_samples(fit, burn = 1000)
  log_odds <- as.matrix(draws[paste0("Season", counts$Season)])
  intervals <- apply(100 * plogis(log_odds), 2, quantile, probs = c(.025, .5, .975))
  comparison <- data.frame(
    Season = counts$Season, "With mites / sampled" = paste(counts$with_mites, counts$total, sep = " / "),
    "Observed (%)" = 100 * counts$with_mites / counts$total, "stLMM median (%)" = intervals[2, ],
    "2.5%" = intervals[1, ], "97.5%" = intervals[3, ], check.names = FALSE
  )
  odds <- tab[, "TRUE"] / tab[, "FALSE"]
  book_ratio <- unname(odds["Fall"] / odds["Spring"])
  ratio_interval <- quantile(exp(draws$SeasonFall - draws$SeasonSpring), c(.025, .5, .975))
  print(knitr::kable(comparison, digits = c(0, 0, 1, 1, 2, 2), row.names = FALSE))

## ---- mites-return
  cat("Fall-to-spring odds ratio, book estimate and stLMM posterior quantiles\n")
  print(round(c(Book = book_ratio, ratio_interval), 2))
  invisible(list(book = interaction_fit, fit = fit, comparison = comparison,
                 book_ratio = book_ratio, ratio_interval = ratio_interval))
}

# Example 8.7 — Overdispersion in spruce sapling counts ----
## ---- sapling-count-entry
example_8_7 <- function() {
  library(stLMM)
  library(ggplot2)

## ---- sapling-count-setup
  data("plants2", package = "lmfor")
  saplings <- transform(plants2, count = planted + spruces)

## ---- sapling-count-book
  book <- MASS::glm.nb(count ~ hdecid, data = saplings)
  print(c(coef(book), theta = book$theta))

## ---- sapling-count-stlmm
  set.seed(1)
  fit <- stLMM(count ~ hdecid, data = saplings, family = "negative_binomial",
               priors = list(size = gamma_dist(shape = 2, rate = 0.2)),
               chains = 2, n_samples = 12000, verbose = FALSE)

## ---- sapling-count-comparison
  draws <- as_samples(fit, burn = 2000)
  heights <- c(100, 200)
  beta <- coef(book)
  book_mu <- predict(book, newdata = data.frame(hdecid = heights), type = "response")
  mu100 <- exp(draws[["(Intercept)"]] + 100 * draws$hdecid)
  mu200 <- exp(draws[["(Intercept)"]] + 200 * draws$hdecid)
  ratio <- exp(100 * draws$hdecid)
  values <- cbind(draws[["(Intercept)"]], draws$hdecid, draws$size, mu100, mu200, ratio)
  ref <- unname(c(beta, book$theta, book_mu, exp(100 * beta["hdecid"])))
  comparison <- data.frame(
    Quantity = c("Log intercept", "Height slope (per cm)", "Size (theta)",
                 "Mean count at 100 cm", "Mean count at 200 cm", "Mean count ratio per 100 cm"),
    GLM = ref, "stLMM median" = apply(values, 2, median),
    "2.5%" = apply(values, 2, quantile, probs = .025),
    "97.5%" = apply(values, 2, quantile, probs = .975), check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 4, row.names = FALSE))

## ---- fig-sapling-dispersion
  limits <- quantile(saplings$hdecid, seq(0, 1, by = .2))
  bands <- split(saplings, findInterval(saplings$hdecid, limits, all.inside = TRUE))
  empirical <- do.call(rbind, lapply(bands, function(band) {
    data.frame(height = mean(band$hdecid), statistic = c("Mean", "Variance"),
               value = c(mean(band$count), var(band$count)))
  }))
  grid <- seq(min(saplings$hdecid), max(saplings$hdecid), length.out = 60)
  curves <- do.call(rbind, lapply(grid, function(h) {
    mu <- exp(draws[["(Intercept)"]] + h * draws$hdecid)
    data.frame(height = h, statistic = c("Mean", "Variance"),
               value = c(median(mu), median(mu + mu^2 / draws$size)))
  }))
  dispersion_plot <- ggplot(curves, aes(height, value, colour = statistic)) +
    geom_line() +
    geom_point(data = empirical, aes(shape = statistic), size = 2.5) +
    scale_colour_manual(values = c(Mean = "#12618a", Variance = "#a34f23")) +
    labs(x = "Mean height of deciduous trees (cm)", y = "Sapling count mean or variance",
         colour = NULL, shape = NULL) +
    theme_minimal(base_size = 11) + theme(legend.position = "bottom")
  print(dispersion_plot)

## ---- sapling-count-fixed
  book_fixed <- glm(count ~ hdecid, data = saplings, family = MASS::negative.binomial(5.6665))
  fixed_fit <- stLMM(count ~ hdecid, data = saplings, family = "negative_binomial", size = 5.6665,
                     chains = 2, n_samples = 12000, verbose = FALSE)
  fixed_draws <- as_samples(fixed_fit, burn = 2000)
  fixed_slopes <- c(GLM = unname(coef(book_fixed)["hdecid"]), stLMM = median(fixed_draws$hdecid))
  print(round(fixed_slopes, 5))

## ---- sapling-count-return
  invisible(list(book = book, fit = fit, book_fixed = book_fixed, fixed_fit = fixed_fit,
                 comparison = comparison, empirical = empirical, plot = dispersion_plot))
}

# Example 8.13 — Spruce sapling counts within stands ----
## ---- stand-count-entry
example_8_13 <- function() {
  library(stLMM)

## ---- stand-count-setup
  data("plants", package = "lmfor")
  plants$stand <- factor(plants$stand)

## ---- stand-count-book
  book <- glmmTMB::glmmTMB(spruces ~ hdecid + prepar + stones + wet + (1 | stand),
                           data = plants, family = glmmTMB::nbinom2(link = "log"))
  book_beta <- glmmTMB::fixef(book)$cond
  book_sd <- unname(attr(glmmTMB::VarCorr(book)$cond$stand, "stddev"))
  print(round(c(book_beta, stand_SD = book_sd, theta = sigma(book)), 4))

## ---- stand-count-stlmm
  set.seed(1)
  fit <- stLMM(spruces ~ hdecid + prepar + stones + wet + iid(stand), data = plants,
               family = "negative_binomial",
               priors = list(iid_1 = list(sigma_sq = half_t(df = 3, scale = 1)),
                             size = gamma_dist(shape = 1, rate = 1)),
               collapse_iid = TRUE, chains = 2, n_samples = 3000, verbose = FALSE)

## ---- stand-count-comparison
  draws <- as_samples(fit, burn = 750)
  values <- draws[names(book_beta)]
  values$stand_SD <- sqrt(draws$iid_1_sigma_sq)
  values$theta <- draws$size
  q <- vapply(values, quantile, numeric(3), probs = c(.025, .5, .975))
  comparison <- data.frame(
    Quantity = c("Log intercept", "Height slope (per cm)", "Preparation 1 vs. 0",
                 "Preparation 2 vs. 0", "Preparation 3 vs. 0", "Stony vs. nonstony",
                 "Wet vs. dry", "Stand SD", "Negative-binomial size"),
    glmmTMB = unname(c(book_beta, book_sd, sigma(book))),
    "stLMM median" = q[2, ], "2.5%" = q[1, ], "97.5%" = q[3, ], check.names = FALSE
  )
  print(knitr::kable(comparison, digits = 4, row.names = FALSE))

## ---- stand-count-return
  invisible(list(book = book, fit = fit, comparison = comparison))
}

# Example 8.14 — Predicting spruce counts for a new plot ----
## ---- stand-prediction-entry
example_8_14 <- function(models = example_8_13()) {
  library(stLMM)
  book <- models$book
  fit <- models$fit

## ---- stand-prediction-plot
  new_plot <- data.frame(stand = "230", hdecid = 50, prepar = "2", stones = "0", wet = "0")

## ---- stand-prediction-book
  known_mean <- predict(book, newdata = new_plot, type = "response")
  eta0 <- predict(book, newdata = new_plot, type = "link", re.form = NA)
  stand_var <- glmmTMB::VarCorr(book)$cond$stand[1, 1]
  book_means <- c(known_mean, exp(eta0 + stand_var / 2), exp(eta0))

## ---- stand-prediction-stlmm
  pred <- predict(fit, newdata = new_plot, sub_sample = list(start = 751L))
  stand_230 <- as_samples(pred, sample = "mu", metadata = FALSE)[[1L]]
  draws <- as_samples(fit, burn = 750)
  eta0 <- draws[["(Intercept)"]] + new_plot$hdecid * draws$hdecid + draws$prepar2
  means <- data.frame(stand_230 = stand_230,
                      across_stands = exp(eta0 + draws$iid_1_sigma_sq / 2),
                      zero_intercept = exp(eta0))

## ---- stand-prediction-comparison
  intervals <- vapply(means, quantile, numeric(3), probs = c(.025, .5, .975))
  comparison <- data.frame(
    "Expected saplings per plot" = c("Stand 230", "Averaged over stands", "Stand effect set to zero"),
    glmmTMB = unname(book_means), "stLMM median" = intervals[2, ],
    "2.5%" = intervals[1, ], "97.5%" = intervals[3, ], check.names = FALSE
  )
  print(knitr::kable(comparison, digits = c(0, 2, 3, 2, 2), row.names = FALSE))

## ---- stand-prediction-return
  invisible(list(means = means, comparison = comparison))
}

## ---- companion-command-line
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  usage <- "Choose a barley example (4.3, 4.6, 4.18, 4.20), measured stumps (4.7, 4.9), simulated stumps (4.4), Meuse zinc (4.14, 4.22), tree height (5.1, 5.2, 5.3, 5.10, 5.17, 5.19–5.22, 5.25, 5.26), wood strength (5.4), growth without thinning (6.6), fungal presence (8.2), mite presence (8.9), or spruce sapling counts (8.7, 8.13, 8.14)."
  if (length(args) != 1L) stop(usage, call. = FALSE)
  switch(args[[1]], "4.3" = , "4.6" = , "4.18" = , "4.20" = example_4_3(),
         "4.7" = example_4_7(), "4.9" = example_4_9(), "4.4" = example_4_4(),
         "4.14" = example_4_14(), "4.22" = example_4_22(), "5.1" = example_5_1(),
         "5.2" = example_5_2(), "5.3" = example_5_3(), "5.4" = example_5_4(), "5.10" = example_5_10(),
         "5.17" = example_5_17(), "5.19" = example_5_19(),
         "5.20" = , "5.21" = example_5_20(), "5.22" = , "5.25" = , "5.26" = example_5_22(),
         "6.6" = example_6_6(), "8.2" = example_8_2(), "8.7" = example_8_7(), "8.9" = example_8_9(), "8.13" = example_8_13(),
         "8.14" = example_8_14(),
         stop(usage, call. = FALSE))
}
