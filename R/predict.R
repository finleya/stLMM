process_sigma_sq_draws <- function(object, term, draw_index){
  if(is.null(object$sigma_sq_samples))
    stop("error: process variance samples are missing from fitted object")

  sigma_names <- colnames(object$sigma_sq_samples)
  sigma_col <- process_covariance_columns(term, "sigma_sq")

  if(!is.null(sigma_names) && sigma_col %in% sigma_names)
    return(object$sigma_sq_samples[draw_index, sigma_col])

  ## Backward compatibility for older fitted objects saved before process
  ## variance columns were named <term>_sigma_sq.
  if(!is.null(sigma_names) && term$name %in% sigma_names)
    return(object$sigma_sq_samples[draw_index, term$name])

  term_index <- term$covariance_set$index
  if(is.null(term_index)){
    term_names <- vapply(object$backend$process_terms, `[[`, character(1), "name")
    term_index <- match(term$name, term_names)
  }
  if(!is.na(term_index) && term_index <= ncol(object$sigma_sq_samples))
    return(object$sigma_sq_samples[draw_index, term_index])

  stop("error: process variance samples are missing for ", term$name)
}

resolve_n_omp_threads <- function(object, n_omp_threads = NULL){
  if(is.null(n_omp_threads))
    n_omp_threads <- object$backend$n_omp_threads %||% 1L

  if(!is.numeric(n_omp_threads) || length(n_omp_threads) != 1L ||
     is.na(n_omp_threads) || !is.finite(n_omp_threads) ||
     n_omp_threads < 1L || abs(n_omp_threads - round(n_omp_threads)) > 0)
    stop("error: n_omp_threads must be a positive integer")

  as.integer(n_omp_threads)
}

stlmm_progress <- function(verbose, ...){
  if(isTRUE(verbose))
    message(...)
}

prediction_residual_sd <- function(object, newdata, n0, where, rows = seq_len(n0)){
  residual_model <- object$backend$residual_model
  if(is.null(residual_model) || identical(residual_model$type, "global_tau"))
    return(NULL)
  if(!identical(residual_model$type, "fixed_variance"))
    stop("error: unsupported residual model type in fitted object")

  if(is.null(newdata)){
    variance <- residual_model$variance
    if(length(variance) != n0)
      stop("error: fitted fixed residual variance has incompatible length")
  } else {
    dat <- if(is.data.frame(newdata)) newdata else as.data.frame(newdata)
    residual <- structure(
      list(
        type = "fixed_variance",
        variance_expr = residual_model$variance_expr,
        variance_label = residual_model$variance_label,
        env = parent.frame()
      ),
      class = "stLMM_residual"
    )
    variance <- eval_residual_variance(
      residual = residual,
      data = dat,
      n_expected = n0,
      where = where
    )
  }

  variance <- variance[rows]
  if(anyNA(variance) || any(!is.finite(variance)) || any(variance <= 0))
    stop("error: fixed residual variance must be finite and positive for ", where)

  sqrt(as.double(variance))
}

prediction_residual_sd_samples <- function(object, newdata, n0, draw_index, where,
                                           rows = seq_len(n0)){
  residual_model <- object$backend$residual_model
  if(is.null(residual_model) || identical(residual_model$type, "global_tau"))
    return(NULL)
  if(!is.null(residual_model$scale_by)){
    parameter <- residual_model$scale_by$parameter
    if(!is.null(parameter)){
      ratio <- if(is.null(newdata)) residual_model$log_ratio else
        scale_basis(residual_model$scale_by, newdata, n0)
      delta <- object$samples$scale[draw_index, parameter]
      log_sd <- 0.5 * log(object$tau_sq_samples[draw_index]) + outer(delta, ratio[rows])
      sd <- exp(log_sd)
      if(any(!is.finite(sd) | sd <= 0))
        stop("error: scale_by gives a missing or invalid residual SD for ", where)
      return(sd)
    }
    multiplier <- if(is.null(newdata)) residual_model$sd_multiplier else {
      coefficient <- residual_model$scale_by$fixed %||% residual_model[["delta"]]
      exp(coefficient * scale_basis(residual_model$scale_by, newdata, n0))
    }
    multiplier <- multiplier[rows]
    if(any(!is.finite(multiplier) | multiplier <= 0))
      stop("error: scale_by requires a valid covariate and a positive finite SD multiplier for ", where)
    return(outer(sqrt(object$tau_sq_samples[draw_index]), multiplier))
  }
  if(identical(residual_model$type, "fixed_variance")){
    sd <- prediction_residual_sd(object, newdata, n0, where, rows)
    return(matrix(rep(sd, each = length(draw_index)), nrow = length(draw_index)))
  }
  if(identical(residual_model$type, "scaled_variance")){
    if(is.null(object$residual_variance_samples))
      stop("error: residual variance samples are missing from fitted object")
    if(is.null(newdata)){
      vhat <- residual_model$vhat
      weight <- residual_model$weight
      if(length(vhat) != n0 || length(weight) != n0)
        stop("error: fitted scaled residual metadata has incompatible length")
    } else {
      dat <- if(is.data.frame(newdata)) newdata else as.data.frame(newdata)
      vhat <- eval_residual_expr(residual_model$vhat_expr, dat, parent.frame())
      if(!is.numeric(vhat) || length(vhat) != n0)
        stop("error: prediction residual vhat must be numeric with length ", n0)
      if(anyNA(vhat) || any(!is.finite(vhat)) || any(vhat <= 0))
        stop("error: prediction residual vhat must be finite and positive for ", where)
      if(isTRUE(residual_model$has_n)){
        n_eff <- eval_residual_expr(residual_model$n_expr, dat, parent.frame())
        if(!is.numeric(n_eff) || length(n_eff) != n0)
          stop("error: prediction residual n must be numeric with length ", n0)
        if(anyNA(n_eff) || any(!is.finite(n_eff)) || any(n_eff <= 1))
          stop("error: prediction residual n must be finite and greater than 1 for ", where)
        weight <- n_eff / (n_eff + residual_model$shrinkage)
      } else {
        weight <- rep(1, n0)
      }
    }

    vhat <- vhat[rows]
    weight <- weight[rows]
    params <- object$residual_variance_samples[draw_index, , drop = FALSE]
    if(ncol(params) == 1L){
      variance <- params[, 1L, drop = FALSE] %*% t(as.double(vhat))
    } else {
      kappa <- params[, 1L]
      tau0_sq <- params[, 2L]
      base <- exp(matrix(rep(weight * log(vhat), each = length(draw_index)), nrow = length(draw_index)) +
                  matrix(rep((1 - weight), each = length(draw_index)), nrow = length(draw_index)) *
                    log(tau0_sq))
      variance <- base * kappa
    }
    if(anyNA(variance) || any(!is.finite(variance)) || any(variance <= 0))
      stop("error: scaled residual variance must be finite and positive for ", where)
    return(sqrt(variance))
  }
  if(!identical(residual_model$type, "group_ig_variance"))
    stop("error: unsupported residual model type in fitted object")
  if(is.null(object$residual_variance_samples))
    stop("error: residual variance samples are missing from fitted object")

  if(is.null(newdata)){
    group_index <- residual_model$group_index_full
    if(length(group_index) != n0)
      stop("error: fitted residual group index has incompatible length")
  } else {
    dat <- if(is.data.frame(newdata)) newdata else as.data.frame(newdata)
    group <- eval_residual_expr(residual_model$group_expr, dat, parent.frame())
    group_index <- match(as.character(group), residual_model$groups)
    if(length(group_index) != n0)
      stop("error: prediction residual group has incompatible length")
  }
  group_index <- group_index[rows]
  if(anyNA(group_index))
    stop("error: prediction rows include residual groups not present in the fitted residual model")

  variance <- object$residual_variance_samples[draw_index, group_index, drop = FALSE]
  if(anyNA(variance) || any(!is.finite(variance)) || any(variance <= 0))
    stop("error: sampled residual variance must be finite and positive for ", where)
  sqrt(variance)
}

prediction_trials <- function(object, newdata, n0){
  if(!identical(object$backend$family, "binomial"))
    return(NULL)

  if(is.null(newdata)){
    trials <- object$backend$trials
    if(is.null(trials))
      trials <- object$backend$likelihood$trials
    if(is.null(trials))
      trials <- rep.int(1L, n0)
  } else {
    dat <- if(is.data.frame(newdata)) newdata else as.data.frame(newdata)
    trials <- if("trials" %in% names(dat)) dat$trials else rep.int(1L, n0)
  }

  if(length(trials) != n0)
    stop("error: prediction trials must have length matching prediction rows")
  if(!is.numeric(trials) && !is.integer(trials))
    stop("error: prediction trials must be numeric or integer")
  trials_num <- as.numeric(trials)
  if(anyNA(trials_num) || any(!is.finite(trials_num)) || any(trials_num <= 0))
    stop("error: prediction trials must be finite positive counts")
  if(any(abs(trials_num - round(trials_num)) > sqrt(.Machine$double.eps)))
    stop("error: prediction trials must be integer-valued counts")

  as.integer(round(trials_num))
}

prediction_nb_size <- function(object, draw_index = NULL){
  if(!is.null(object$size_samples)){
    size <- object$size_samples
    if(!is.numeric(size) || !is.null(dim(size)) ||
       length(size) != object$backend$n_samples || anyNA(size) ||
       any(!is.finite(size)) || any(size <= 0))
      stop("error: fitted negative-binomial size draws are missing or invalid")
    if(is.null(draw_index)) return(size)
    if(anyNA(draw_index) || any(draw_index < 1L | draw_index > length(size)))
      stop("error: size draw indices do not match posterior draws")
    return(size[draw_index])
  }
  if(isTRUE(object$backend$likelihood$size_estimated))
    stop("error: fitted negative-binomial size draws are missing or invalid")
  size <- object$backend$nb_size
  if(is.null(size))
    size <- object$backend$likelihood$size
  if(is.null(size) || length(size) != 1L || is.na(size) ||
     !is.finite(size) || size <= 0)
    stop("error: fitted negative-binomial size is missing or invalid")
  if(is.null(draw_index)) as.double(size) else rep(as.double(size), length(draw_index))
}

finish_prediction_samples <- function(object,
                                      eta,
                                      y_samples,
                                      scale,
                                      trials,
                                      draw_index,
                                      newdata,
                                      joint,
                                      joint_method = NULL,
                                      w_samples = NULL,
                                      gaussian_y_sampler){
  n_draw <- nrow(eta)
  n0 <- ncol(eta)

  if(identical(object$backend$family, "binomial")){
    prob <- stats::plogis(eta)
    mu <- if(identical(scale, "response")) prob else eta
    out <- list(
      mu_samples = mu,
      y_samples = NULL,
      draw_index = as.integer(draw_index),
      newdata = !is.null(newdata),
      joint = isTRUE(joint),
      joint_method = joint_method,
      scale = scale,
      w_samples = w_samples
    )
    if(isTRUE(y_samples)){
      y <- matrix(0L, nrow = n_draw, ncol = n0)
      colnames(y) <- colnames(eta)
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rbinom(n0, size = trials, prob = prob[i, ])
      out$y_samples <- y
    }
    class(out) <- "stLMM_prediction"
    return(out)
  }

  if(identical(object$backend$family, "probit")){
    prob <- stats::pnorm(eta)
    mu <- if(identical(scale, "response")) prob else eta
    out <- list(
      mu_samples = mu,
      y_samples = NULL,
      draw_index = as.integer(draw_index),
      newdata = !is.null(newdata),
      joint = isTRUE(joint),
      joint_method = joint_method,
      scale = scale,
      w_samples = w_samples
    )
    if(isTRUE(y_samples)){
      y <- matrix(0L, nrow = n_draw, ncol = n0)
      colnames(y) <- colnames(eta)
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rbinom(n0, size = 1L, prob = prob[i, ])
      out$y_samples <- y
    }
    class(out) <- "stLMM_prediction"
    return(out)
  }

  if(identical(object$backend$family, "negative_binomial")){
    mean <- exp(eta)
    mu <- if(identical(scale, "response")) mean else eta
    out <- list(
      mu_samples = mu,
      y_samples = NULL,
      draw_index = as.integer(draw_index),
      newdata = !is.null(newdata),
      joint = isTRUE(joint),
      joint_method = joint_method,
      scale = scale,
      w_samples = w_samples
    )
    if(isTRUE(y_samples)){
      size <- prediction_nb_size(object, draw_index)
      y <- matrix(0L, nrow = n_draw, ncol = n0)
      colnames(y) <- colnames(eta)
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rnbinom(n0, size = size[i], mu = mean[i, ])
      out$y_samples <- y
    }
    class(out) <- "stLMM_prediction"
    return(out)
  }

  out <- list(
    mu_samples = eta,
    y_samples = NULL,
    draw_index = as.integer(draw_index),
    newdata = !is.null(newdata),
    joint = isTRUE(joint),
    joint_method = joint_method,
    w_samples = w_samples
  )

  if(isTRUE(y_samples))
    out$y_samples <- gaussian_y_sampler(eta)

  class(out) <- "stLMM_prediction"
  out
}

predict.stLMM <- function(object,
                         newdata = NULL,
                         y_samples = FALSE,
                         n_omp_threads = NULL,
                         verbose = FALSE,
                         sub_sample = list(start = 1L, thin = 1L),
                         scale = c("response", "link"),
                         allow_new_levels = FALSE,
                         ...){

  if(!is.logical(allow_new_levels) || length(allow_new_levels) != 1L || is.na(allow_new_levels))
    stop("error: allow_new_levels must be TRUE or FALSE")

  if(!is.list(object) || is.null(object$backend))
    stop("error: object must be an stLMM fit")
  n_omp_threads <- resolve_n_omp_threads(object, n_omp_threads)
  if(isTRUE(object$backend$defer_iid_recovery))
    iid_sample_rows(object, integer(0))
  if(length(object$backend$process_terms) > 0L || isTRUE(object$backend$defer_iid_recovery)){
    if(!is.null(object$recover_iter) && length(object$recover_iter) > 0L &&
       !is.null(object$w_samples))
      return(predict.stLMM_recovery(
        object,
        newdata = newdata,
        y_samples = y_samples,
        n_omp_threads = n_omp_threads,
        verbose = verbose,
        sub_sample = sub_sample,
        scale = scale,
        allow_new_levels = allow_new_levels,
        ...
      ))
    stop("error: prediction with process terms requires saved or recovered latent process samples; call recover() on the fitted object first")
  }
  if(!is.list(sub_sample))
    stop("error: sub_sample must be a list with optional entries 'start' and 'thin'")

  scale <- match.arg(scale)
  start <- sub_sample$start
  thin <- sub_sample$thin
  if(is.null(start)) start <- 1L
  if(is.null(thin)) thin <- 1L

  if(!is.numeric(start) || length(start) != 1L || is.na(start) || start < 1)
    stop("error: sub_sample$start must be a positive integer")
  if(!is.numeric(thin) || length(thin) != 1L || is.na(thin) || thin < 1)
    stop("error: sub_sample$thin must be a positive integer")

  start <- as.integer(start)
  thin <- as.integer(thin)
  n_samples <- if(!is.null(object$beta_samples)) nrow(object$beta_samples) else length(object$tau_sq_samples)
  draw_index <- seq.int(start, n_samples, by = thin)
  if(length(draw_index) == 0L)
    stop("error: sub_sample selects no posterior draws")

  if(is.null(newdata)){
    X0 <- object$backend$X
    Z0 <- object$backend$Z
    offset0 <- object$backend$offset
    if(is.null(offset0))
      offset0 <- rep(0, nrow(X0))
    n0 <- as.integer(object$backend$n)
    row_names <- rownames(X0)
  } else {
    stlmm_progress(verbose, "predict: building prediction design matrices")
    pred_backend <- build_existing_support_prediction_backend(
      object,
      newdata,
      allow_new_levels = allow_new_levels,
      st_scale = NULL,
      n_omp_threads = n_omp_threads,
      verbose = verbose
    )
    X0 <- pred_backend$X
    Z0 <- pred_backend$Z
    offset0 <- pred_backend$offset
    n0 <- nrow(X0)
    row_names <- rownames(X0)
  }

  n_draw <- length(draw_index)
  mu <- matrix(0.0, nrow = n_draw, ncol = n0)
  colnames(mu) <- row_names
  stlmm_progress(
    verbose,
    "predict: assembling ", n_draw, " posterior draw(s) for ", n0,
    " prediction row(s) using ", n_omp_threads, " OpenMP thread(s)"
  )

  if(!is.null(object$beta_samples) && ncol(object$beta_samples) > 0L){
    stlmm_progress(verbose, "predict: adding fixed effects")
    beta_draws <- object$beta_samples[draw_index, , drop = FALSE]
    mu <- mu + beta_draws %*% t(X0)
  }

  if(!is.null(object$alpha_samples) && ncol(object$alpha_samples) > 0L){
    stlmm_progress(verbose, "predict: adding grouped random effects")
    mu <- mu + iid_mean_draws(object, Z0, draw_index, newdata)
  }
  if(!is.null(newdata) && allow_new_levels)
    mu <- add_new_iid_prediction(mu, object, newdata, draw_index)


  if(!is.null(offset0)){
    if(length(offset0) != n0)
      stop("error: prediction offset length does not match prediction rows")
    mu <- sweep(mu, 2L, as.numeric(offset0), `+`)
  }

  trials <- prediction_trials(object, newdata, n0)
  gaussian_y_sampler <- function(eta){
    stlmm_progress(verbose, "predict: simulating observation-level predictive samples")
    residual_sd <- prediction_residual_sd_samples(
      object = object,
      newdata = newdata,
      n0 = n0,
      draw_index = draw_index,
      where = "prediction rows"
    )
    y <- eta
    if(is.null(residual_sd)){
      tau <- sqrt(object$tau_sq_samples[draw_index])
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rnorm(n0, mean = eta[i, ], sd = tau[i])
    } else {
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rnorm(n0, mean = eta[i, ], sd = residual_sd[i, ])
    }
    y
  }

  out <- finish_prediction_samples(
    object = object,
    eta = mu,
    y_samples = y_samples,
    scale = scale,
    trials = trials,
    draw_index = draw_index,
    newdata = newdata,
    joint = FALSE,
    gaussian_y_sampler = gaussian_y_sampler
  )
  stlmm_progress(verbose, "predict: done")
  out
}

predict.stLMM_chains <- function(object,
                                 newdata = NULL,
                                 y_samples = FALSE,
                                 n_omp_threads = NULL,
                                 verbose = FALSE,
                                 sub_sample = list(start = 1L, thin = 1L),
                                 scale = c("response", "link"),
                                 allow_new_levels = FALSE,
                                 ...){

  scale <- match.arg(scale)
  pred <- vector("list", length(object$chains))
  for(i in seq_along(object$chains)){
    stlmm_progress(verbose, "predict: chain ", i, " of ", length(object$chains))
    pred[[i]] <- predict(
      object$chains[[i]],
      newdata = newdata,
      y_samples = y_samples,
      n_omp_threads = n_omp_threads,
      verbose = verbose,
      sub_sample = sub_sample,
      scale = scale,
      allow_new_levels = allow_new_levels,
      ...
    )
  }
  out <- list(
    chains = pred,
    n_chains = object$n_chains,
    call = match.call(),
    fit_call = object$call
  )
  class(out) <- "stLMM_prediction_chains"
  out
}

predict.stLMM_recovery <- function(object,
                                  newdata = NULL,
                                  y_samples = FALSE,
                                  joint = FALSE,
                                  joint_method = c("vecchia", "full"),
                                  pred_m = NULL,
                                  pred_ordering = "maxmin",
                                  st_scale = NULL,
                                  return_w_samples = TRUE,
                                  n_omp_threads = NULL,
                                  verbose = FALSE,
                                  sub_sample = list(start = 1L, thin = 1L),
                                  scale = c("response", "link"),
                                  allow_new_levels = FALSE,
                                  ...){

  if(!is.logical(allow_new_levels) || length(allow_new_levels) != 1L || is.na(allow_new_levels))
    stop("error: allow_new_levels must be TRUE or FALSE")

  predict_timing <- identical(Sys.getenv("STLMM_PREDICT_TIMING"), "1")

  if(!is.list(object) || is.null(object$backend))
    stop("error: object must be a recovered stLMM fit")
  n_omp_threads <- resolve_n_omp_threads(object, n_omp_threads)

  w_samples_ordered <- object$w_samples_ordered
  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples

  if(is.null(object$recover_iter) || length(object$recover_iter) == 0L ||
     is.null(w_samples_ordered) || !is.list(w_samples_ordered))
    stop("error: prediction with process terms requires saved or recovered latent process samples; call recover() on the fitted object first")
  if(!identical(joint, FALSE) && !identical(joint, TRUE))
    stop("error: joint must be TRUE or FALSE")
  if(!identical(return_w_samples, FALSE) && !identical(return_w_samples, TRUE))
    stop("error: return_w_samples must be TRUE or FALSE")
  joint_method <- match.arg(joint_method)
  if(!isTRUE(joint))
    joint_method <- "none"

  if(!is.null(pred_m)){
    if(!is.numeric(pred_m) || length(pred_m) != 1L || is.na(pred_m) ||
       pred_m < 1L || abs(pred_m - round(pred_m)) > 0)
      stop("error: pred_m must be a positive integer")
    pred_m <- as.integer(pred_m)
  }

  if(!is.list(sub_sample))
    stop("error: sub_sample must be a list with optional entries 'start' and 'thin'")

  scale <- match.arg(scale)
  start <- sub_sample$start
  thin <- sub_sample$thin
  if(is.null(start)) start <- 1L
  if(is.null(thin)) thin <- 1L

  if(!is.numeric(start) || length(start) != 1L || is.na(start) || start < 1)
    stop("error: sub_sample$start must be a positive integer")
  if(!is.numeric(thin) || length(thin) != 1L || is.na(thin) || thin < 1)
    stop("error: sub_sample$thin must be a positive integer")

  start <- as.integer(start)
  thin <- as.integer(thin)
  recover_row <- which(object$recover_iter >= start & ((object$recover_iter - start) %% thin) == 0L)
  if(length(recover_row) == 0L)
    stop("error: sub_sample selects no recovered latent process draws")

  draw_index <- as.integer(object$recover_iter[recover_row])

  if(is.null(newdata)){
    X0 <- object$backend$X
    Z0 <- object$backend$Z
    offset0 <- object$backend$offset
    if(is.null(offset0))
      offset0 <- rep(0, nrow(X0))
    process_maps <- lapply(object$backend$process_terms, function(term){
      list(map = as.integer(term$map), scale = if(is.null(term$x)) NULL else as.numeric(term$x))
    })
    n0 <- as.integer(object$backend$n)
    row_names <- rownames(X0)
  } else {
    stlmm_progress(
      verbose,
      "predict: building prediction backend using ", n_omp_threads,
      " OpenMP thread(s)"
    )
    if(predict_timing)
      t0 <- proc.time()[["elapsed"]]
    pred_backend <- build_existing_support_prediction_backend(
      object,
      newdata,
      allow_new_levels = allow_new_levels,
      st_scale = st_scale,
      joint_method = joint_method,
      pred_m = pred_m,
      pred_ordering = pred_ordering,
      n_omp_threads = n_omp_threads,
      verbose = verbose
    )
    if(predict_timing)
      message("predict timing: prediction backend = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")
    X0 <- pred_backend$X
    Z0 <- pred_backend$Z
    offset0 <- pred_backend$offset
    process_maps <- pred_backend$process_maps
    n0 <- nrow(X0)
    row_names <- rownames(X0)
  }

  n_draw <- length(draw_index)
  mu <- matrix(0.0, nrow = n_draw, ncol = n0)
  colnames(mu) <- row_names
  stlmm_progress(
    verbose,
    "predict: assembling ", n_draw, " recovered draw(s) for ", n0,
    " prediction row(s) using ", n_omp_threads, " OpenMP thread(s)"
  )

  if(!is.null(object$beta_samples) && ncol(object$beta_samples) > 0L){
    stlmm_progress(verbose, "predict: adding fixed effects")
    if(predict_timing)
      t0 <- proc.time()[["elapsed"]]
    beta_draws <- object$beta_samples[draw_index, , drop = FALSE]
    mu <- mu + beta_draws %*% t(X0)
    if(predict_timing)
      message("predict timing: fixed-effect assembly = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")
  }

  if(!is.null(object$alpha_samples) && ncol(object$alpha_samples) > 0L){
    stlmm_progress(verbose, "predict: adding grouped random effects")
    if(predict_timing)
      t0 <- proc.time()[["elapsed"]]
    mu <- mu + iid_mean_draws(object, Z0, draw_index, newdata)
    if(predict_timing)
      message("predict timing: random-effect assembly = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")
  }
  if(!is.null(newdata) && allow_new_levels)
    mu <- add_new_iid_prediction(mu, object, newdata, draw_index)


  process_names <- vapply(object$backend$process_terms, `[[`, character(1), "name")
  prediction_w_samples <- if(isTRUE(return_w_samples)) {
    out <- vector("list", length(process_names))
    names(out) <- process_names
    out
  } else {
    NULL
  }

  for(i in seq_along(object$backend$process_terms)){
    term <- object$backend$process_terms[[i]]
    term_name <- process_names[i]
    stlmm_progress(
      verbose,
      "predict: processing ", term_name, " (", i, " of ",
      length(object$backend$process_terms), ")"
    )
    w_i <- w_samples_ordered[[term_name]]
    if(is.null(w_i))
      stop("error: saved or recovered latent process samples missing for ", term_name)

    map <- process_maps[[i]]$map
    process_scale <- process_maps[[i]]$scale
    power <- if(!is.null(term$scale_by)) term_scale_draws(term, object, draw_index, newdata, n0)
    if(!is.null(power) && !is.matrix(power))
      process_scale <- (process_scale %||% 1) * power
    if(predict_timing)
      t0_term <- proc.time()[["elapsed"]]

    term_w_samples <- if(isTRUE(return_w_samples)) {
      out <- matrix(0.0, nrow = n_draw, ncol = n0)
      colnames(out) <- row_names
      out
    } else {
      NULL
    }

    existing_col <- which(!is.na(map))
    if(length(existing_col)){
      existing_w <- w_i[recover_row, map[existing_col], drop = FALSE]
      if(isTRUE(return_w_samples))
        term_w_samples[, existing_col] <- existing_w
      existing_mu <- existing_w
      if(is.matrix(power)) existing_mu <- existing_mu * power[, existing_col, drop = FALSE]
      if(!is.null(process_scale))
        existing_mu <- sweep(existing_mu, 2L, process_scale[existing_col], `*`)
      mu[, existing_col] <- mu[, existing_col, drop = FALSE] + existing_mu
    }

    new_col <- which(is.na(map))
    if(length(new_col)){
      if(term$term_type == "ar1"){
        new_w <- simulate_ar1_prediction_nodes(
          object = object,
          term = term,
          graph = object$backend$graphs[[term$graph_index]],
          w_samples_ordered = w_samples_ordered,
          recover_row = recover_row,
          draw_index = draw_index,
          new_values = process_maps[[i]]$new_values
        )
      } else if(term$term_type == "gp"){
        new_w <- simulate_gp_prediction_nodes(
          object = object,
          term = term,
          graph = object$backend$graphs[[term$graph_index]],
          w_samples_ordered = w_samples_ordered,
          recover_row = recover_row,
          draw_index = draw_index,
          new_coords = process_maps[[i]]$new_coords,
          new_group = process_maps[[i]]$new_group,
          joint = isTRUE(joint)
        )
      } else if(term$term_type == "nngp"){
        if(predict_timing)
          t0 <- proc.time()[["elapsed"]]
        if(identical(joint_method, "full")){
          message(
            "joint = TRUE for NNGP prediction builds a dense covariance over unique new prediction nodes; ",
            "memory use can be large, and joint = FALSE is recommended for large prediction sets."
          )
          new_w <- simulate_nngp_prediction_nodes_joint(
            object = object,
            term = term,
            graph = object$backend$graphs[[term$graph_index]],
            w_samples_ordered = w_samples_ordered,
            recover_row = recover_row,
            draw_index = draw_index,
            new_coords = process_maps[[i]]$new_coords,
            neighbor_index = process_maps[[i]]$neighbor_index,
            n_omp_threads = n_omp_threads
          )
        } else if(identical(joint_method, "vecchia")){
          stlmm_progress(verbose, "predict: simulating ", term_name, " Vecchia joint NNGP new nodes")
          new_w_ordered <- simulate_nngp_prediction_nodes_vecchia(
            object = object,
            term = term,
            graph = object$backend$graphs[[term$graph_index]],
            w_samples_ordered = w_samples_ordered,
            recover_row = recover_row,
            draw_index = draw_index,
            coords_all = process_maps[[i]]$vecchia_coords_all,
            neighbor_index = process_maps[[i]]$vecchia_neighbor_index,
            neighbor_count = process_maps[[i]]$vecchia_neighbor_count,
            n_omp_threads = n_omp_threads
          )
          new_w <- matrix(0.0, nrow = nrow(new_w_ordered), ncol = ncol(new_w_ordered))
          new_w[, process_maps[[i]]$vecchia_ord] <- new_w_ordered
        } else {
          stlmm_progress(verbose, "predict: simulating ", term_name, " independent NNGP new nodes")
          new_w <- simulate_nngp_prediction_nodes(
            object = object,
            term = term,
            graph = object$backend$graphs[[term$graph_index]],
            w_samples_ordered = w_samples_ordered,
            recover_row = recover_row,
            draw_index = draw_index,
            new_coords = process_maps[[i]]$new_coords,
            neighbor_index = process_maps[[i]]$neighbor_index,
            n_omp_threads = n_omp_threads
          )
        }
        if(predict_timing)
          message("predict timing: ", term_name, " NNGP new-node simulation = ",
                  round(proc.time()[["elapsed"]] - t0, 3), " sec")
      } else {
        stop("error: new-node prediction is not implemented for ", term$term_type)
      }

      new_w_rows <- new_w[, process_maps[[i]]$new_id[new_col], drop = FALSE]
      if(isTRUE(return_w_samples))
        term_w_samples[, new_col] <- new_w_rows
      new_mu <- new_w_rows
      if(is.matrix(power)) new_mu <- new_mu * power[, new_col, drop = FALSE]
      if(!is.null(process_scale))
        new_mu <- sweep(new_mu, 2L, process_scale[new_col], `*`)
      mu[, new_col] <- mu[, new_col, drop = FALSE] + new_mu
    }

    if(isTRUE(return_w_samples))
      prediction_w_samples[[term_name]] <- term_w_samples

    if(predict_timing)
      message("predict timing: ", term_name, " process assembly total = ",
              round(proc.time()[["elapsed"]] - t0_term, 3), " sec")
  }

  if(!is.null(offset0)){
    if(length(offset0) != n0)
      stop("error: prediction offset length does not match prediction rows")
    mu <- sweep(mu, 2L, as.numeric(offset0), `+`)
  }

  trials <- prediction_trials(object, newdata, n0)
  gaussian_y_sampler <- function(eta){
    stlmm_progress(verbose, "predict: simulating observation-level predictive samples")
    if(predict_timing)
      t0 <- proc.time()[["elapsed"]]
    residual_sd <- prediction_residual_sd_samples(
      object = object,
      newdata = newdata,
      n0 = n0,
      draw_index = draw_index,
      where = "prediction rows"
    )
    y <- eta
    if(is.null(residual_sd)){
      tau <- sqrt(object$tau_sq_samples[draw_index])
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rnorm(n0, mean = eta[i, ], sd = tau[i])
    } else {
      for(i in seq_len(n_draw))
        y[i, ] <- stats::rnorm(n0, mean = eta[i, ], sd = residual_sd[i, ])
    }
    if(predict_timing)
      message("predict timing: y sample simulation = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")
    y
  }

  out <- finish_prediction_samples(
    object = object,
    eta = mu,
    y_samples = y_samples,
    scale = scale,
    trials = trials,
    draw_index = draw_index,
    newdata = newdata,
    joint = isTRUE(joint),
    joint_method = if(isTRUE(joint)) joint_method else NULL,
    w_samples = prediction_w_samples,
    gaussian_y_sampler = gaussian_y_sampler
  )
  stlmm_progress(verbose, "predict: done")
  out
}

predict.stLMM_recovery_chains <- function(object,
                                         newdata = NULL,
                                         y_samples = FALSE,
                                         joint = FALSE,
                                         joint_method = c("vecchia", "full"),
                                         pred_m = NULL,
                                         pred_ordering = "maxmin",
                                         st_scale = NULL,
                                         return_w_samples = TRUE,
                                         n_omp_threads = NULL,
                                         verbose = FALSE,
                                         sub_sample = list(start = 1L, thin = 1L),
                                         scale = c("response", "link"),
                                         allow_new_levels = FALSE,
                                         ...){

  scale <- match.arg(scale)
  joint_method <- match.arg(joint_method)
  pred <- vector("list", length(object$chains))
  for(i in seq_along(object$chains)){
    stlmm_progress(verbose, "predict: chain ", i, " of ", length(object$chains))
    pred[[i]] <- predict(
      object$chains[[i]],
      newdata = newdata,
      y_samples = y_samples,
      joint = joint,
      joint_method = joint_method,
      pred_m = pred_m,
      pred_ordering = pred_ordering,
      st_scale = st_scale,
      return_w_samples = return_w_samples,
      n_omp_threads = n_omp_threads,
      verbose = verbose,
      sub_sample = sub_sample,
      scale = scale,
      allow_new_levels = allow_new_levels,
      ...
    )
  }
  out <- list(
    chains = pred,
    n_chains = object$n_chains,
    call = match.call(),
    recover_call = object$call,
    fit_call = object$fit_call
  )
  class(out) <- "stLMM_prediction_chains"
  out
}

build_existing_support_prediction_backend <- function(object,
                                                      newdata,
                                                      st_scale = NULL,
                                                      joint_method = c("none", "full", "vecchia"),
                                                      pred_m = NULL,
                                                      pred_ordering = "maxmin",
                                                      n_omp_threads = NULL,
                                                      verbose = FALSE,
                                                      allow_new_levels = FALSE){

  predict_timing <- identical(Sys.getenv("STLMM_PREDICT_TIMING"), "1")
  joint_method <- match.arg(joint_method)
  n_omp_threads <- resolve_n_omp_threads(object, n_omp_threads)
  if(predict_timing)
    t0 <- proc.time()[["elapsed"]]

  if(!is.data.frame(newdata))
    newdata <- as.data.frame(newdata)

  dat <- newdata

  re_terms <- object$term_description$random_effects$terms
  if(length(re_terms)){
    for(term in re_terms){
      g <- term$grouping_factor
      lev <- term$levels
      if(!g %in% names(dat))
        stop("error: grouping factor ", g, " missing from newdata")
      group_values <- as.character(dat[[g]])
      if(anyNA(group_values))
        stop("error: grouping factor ", g, " in newdata contains missing values; supply explicit group labels")
      rows <- iid_prediction_rows(term, dat, allow_new_levels)
      keys <- iid_prediction_levels(term, dat)
      new_levels <- setdiff(unique(keys[rows]), lev)
      if(length(new_levels) && !allow_new_levels)
        stop("error: new grouping levels for grouping factor ", g,
             "; set allow_new_levels = TRUE to sample their effects")
      if(is.null(term$by)) dat[[g]] <- factor(group_values, levels = c(lev, new_levels))
    }
  }
  if(predict_timing)
    message("predict timing: backend data prep = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")

  # Fitted terms retain makepredictcall() metadata for poly(), splines, etc.
  # Older saved fits do not contain this metadata and use their stored formula.
  fixed_formula <- object$backend$fixed_terms
  if(is.null(fixed_formula))
    fixed_formula <- stats::delete.response(stats::terms(object$backend$reduced_formula))
  if(predict_timing)
    t0 <- proc.time()[["elapsed"]]
  mf <- stats::model.frame(fixed_formula, dat, na.action = stats::na.fail,
                          xlev = object$backend$fixed_xlevels)
  X0 <- stats::model.matrix(fixed_formula, mf, contrasts.arg = object$backend$fixed_contrasts)
  offset0 <- stats::model.offset(mf)
  if(is.null(offset0))
    offset0 <- rep(0, nrow(X0))
  offset0 <- as.numeric(offset0)
  if(length(offset0) != nrow(X0) || anyNA(offset0) || any(!is.finite(offset0)))
    stop("error: prediction offset values must be finite numeric values with length matching newdata")
  if(predict_timing)
    message("predict timing: fixed-effect prediction design = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")

  if(predict_timing)
    t0 <- proc.time()[["elapsed"]]
  Z0 <- build_prediction_Z(dat, re_terms, object$backend$Z, allow_new_levels)
  if(predict_timing)
    message("predict timing: random-effect prediction design = ", round(proc.time()[["elapsed"]] - t0, 3), " sec")

  if(!identical(colnames(X0), colnames(object$backend$X)))
    stop("error: newdata fixed-effect columns do not match fitted model")
  if(ncol(Z0) != ncol(object$backend$Z))
    stop("error: newdata random-effect columns do not match fitted model")

  process_maps <- vector("list", length(object$backend$process_terms))

  for(i in seq_along(object$backend$process_terms)){
    term <- object$backend$process_terms[[i]]
    graph <- object$backend$graphs[[term$graph_index]]
    if(predict_timing)
      t0 <- proc.time()[["elapsed"]]

    if(term$term_type == "ar1"){
      spec <- parse_process_call(term$label)
      time_name <- spec$args[1]
      if(!time_name %in% names(dat))
        stop("error: AR1 time variable ", time_name, " missing from newdata")
      if(is.null(graph$time_delta))
        stop("error: refit this ordered-support AR1 model before predicting on an integer time axis")
      tt <- ar1_time_index(dat[[time_name]])
      if(is.null(graph$by)){
        map <- match(tt, graph$support)
        new_values <- sort(unique(tt[is.na(map)]))
        new_id <- match(tt, new_values)
      } else {
        parent <- as.character(process_group_column(dat, graph$by, "AR1"))
        unseen <- setdiff(unique(parent), graph$by_levels)
        if(length(unseen) && !allow_new_levels)
          stop("error: new AR1 group ", unseen[1L], " for ", graph$by, "; set allow_new_levels = TRUE")
        group <- match(parent, c(graph$by_levels, unseen))
        rows <- split(seq_along(tt), group)
        nodes <- split(seq_along(graph$support), graph$group_index)
        map <- new_id <- rep(NA_integer_, length(tt))
        new_values <- vector("list", length(rows))
        offset <- 0L
        group_ids <- as.integer(names(rows))
        for(j in seq_along(rows)){
          r <- rows[[j]]
          g <- group_ids[j]
          fit <- if(g <= length(nodes)) nodes[[g]] else integer()
          map[r] <- fit[match(tt[r], graph$support[fit])]
          r <- r[is.na(map[r])]
          if(!length(r)) next
          times <- sort(unique(tt[r]))
          new_values[[j]] <- list(group = parent[r[1L]], nodes = fit, times = times)
          new_id[r] <- offset + match(tt[r], times)
          offset <- offset + length(times)
        }
        new_values <- Filter(Negate(is.null), new_values)
      }
    } else if(term$term_type %in% c("car", "dagar")){
      spec <- parse_process_call(term$label)
      area_name <- spec$args[1]
      if(!area_name %in% names(dat))
        stop("error: ", toupper(term$term_type), " area variable ", area_name, " missing from newdata")
      ids <- if(term$term_type == "dagar") graph$ids_support %||% graph$ids else graph$ids
      support_map <- match(as.character(dat[[area_name]]), as.character(ids))
      map <- if(term$term_type == "dagar") graph$ord_inv[support_map] else support_map
      if(anyNA(map)){
        bad <- unique(as.character(dat[[area_name]])[is.na(map)])
        stop("error: new ", toupper(term$term_type), " area value(s) not found in fitted graph: ", paste(bad, collapse = ", "))
      }
      new_values <- character(0)
      new_id <- rep(NA_integer_, nrow(dat))
    } else if(term$term_type %in% c("car_time", "dagar_time")){
      spec <- parse_process_call(term$label)
      area_name <- spec$args[1]
      time_name <- spec$args[2]
      if(!area_name %in% names(dat))
        stop("error: ", if(term$term_type == "dagar_time") "DAGAR-time" else "CAR-time", " area variable ", area_name, " missing from newdata")
      if(!time_name %in% names(dat))
        stop("error: ", if(term$term_type == "dagar_time") "DAGAR-time" else "CAR-time", " time variable ", time_name, " missing from newdata")
      ids <- if(term$term_type == "dagar_time") graph$ids_support %||% graph$ids else graph$ids
      area_map_support <- match(as.character(dat[[area_name]]), as.character(ids))
      area_map <- if(term$term_type == "dagar_time") graph$ord_inv[area_map_support] else area_map_support
      if(anyNA(area_map)){
        bad <- unique(as.character(dat[[area_name]])[is.na(area_map)])
        stop("error: new ", if(term$term_type == "dagar_time") "DAGAR-time" else "CAR-time", " area value(s) not found in fitted graph: ", paste(bad, collapse = ", "))
      }
      time_map <- match(dat[[time_name]], graph$time_support)
      if(anyNA(time_map)){
        bad <- unique(as.character(dat[[time_name]])[is.na(time_map)])
        stop("error: new ", if(term$term_type == "dagar_time") "DAGAR-time" else "CAR-time", " value(s) not found in fitted time support: ", paste(bad, collapse = ", "))
      }
      map <- as.integer((area_map - 1L) * graph$n_time + time_map)
      new_values <- character(0)
      new_id <- rep(NA_integer_, nrow(dat))
    } else if(term$term_type %in% c("nngp", "gp")){
      coord_names <- graph$coord_names
      miss <- setdiff(coord_names, names(dat))
      if(length(miss))
        stop("error: missing process coordinate column(s): ", paste(miss, collapse = ", "))
      coords0 <- as.matrix(dat[, coord_names, drop = FALSE])
      storage.mode(coords0) <- "double"
      support <- graph$coords_ord
      new_group <- NULL
      if(!is.null(graph$by)){
        parent <- as.character(process_group_column(dat, graph$by, "GP"))
        unseen <- setdiff(unique(parent), graph$by_levels)
        if(length(unseen) && !allow_new_levels)
          stop("error: new GP group ", unseen[1L], " for ", graph$by, "; set allow_new_levels = TRUE")
        group_levels <- c(graph$by_levels, unseen)
        coords0 <- cbind(match(parent, group_levels), coords0)
        support <- cbind(graph$group_index, support)
      }
      map <- match_unique_rows(coords0, support)
      if(anyNA(map)){
        new_coords <- sort_unique_matrix_rows(coords0[is.na(map), , drop = FALSE])
        new_id <- match_unique_rows(coords0, new_coords)
      } else {
        new_coords <- coords0[FALSE, , drop = FALSE]
        new_id <- rep(NA_integer_, nrow(coords0))
      }

      if(!is.null(graph$by)){
        new_group <- factor(new_coords[, 1L], levels = seq_along(group_levels), labels = group_levels)
        new_coords <- new_coords[, -1L, drop = FALSE]
      }

      neighbor_index <- NULL
      st_scale_i <- NULL
      if(term$term_type == "nngp" && nrow(new_coords) > 0L){
        st_scale_i <- resolve_prediction_st_scale(
          st_scale = st_scale,
          term_name = term$name,
          graph = graph,
          cov_model = term$cov_model
        )
        stlmm_progress(verbose, "predict: finding ", term$name, " fitted-support neighbors")
        if(predict_timing)
          t0_neighbor <- proc.time()[["elapsed"]]
        neighbor_index <- nngp_prediction_neighbors(
          new_coords = new_coords,
          support = graph$coords_ord,
          m = graph$m,
          cov_model = term$cov_model,
          st_scale = st_scale_i,
          term_name = term$name,
          n_omp_threads = n_omp_threads
        )
        if(predict_timing)
          message("predict timing: ", term$name, " NNGP neighbor search = ",
                  round(proc.time()[["elapsed"]] - t0_neighbor, 3), " sec")
      }
      vecchia_graph <- NULL
      if(term$term_type == "nngp" && nrow(new_coords) > 0L && identical(joint_method, "vecchia")){
        stlmm_progress(verbose, "predict: building ", term$name, " Vecchia prediction graph")
        if(predict_timing)
          t0_vecchia <- proc.time()[["elapsed"]]
        vecchia_graph <- nngp_prediction_vecchia_graph(
          new_coords = new_coords,
          support = graph$coords_ord,
          m = pred_m %||% graph$m,
          ordering = pred_ordering,
          cov_model = term$cov_model,
          st_scale = st_scale_i,
          term_name = term$name,
          n_omp_threads = n_omp_threads
        )
        if(predict_timing)
          message("predict timing: ", term$name, " Vecchia NNGP prediction graph = ",
                  round(proc.time()[["elapsed"]] - t0_vecchia, 3), " sec")
      }
    } else {
      stop("error: unsupported process term type ", term$term_type)
    }

    scale <- NULL
    if(!is.null(term$coef_name)){
      if(!term$coef_name %in% names(dat))
        stop("error: SVC covariate ", term$coef_name, " missing from newdata")
      scale <- as.numeric(dat[[term$coef_name]])
      if(length(scale) != nrow(dat) || anyNA(scale))
        stop("error: SVC covariate ", term$coef_name, " in newdata must be numeric with no missing values")
    }

    if(term$term_type == "ar1" || term$term_type == "car" || term$term_type == "dagar" || term$term_type == "car_time" || term$term_type == "dagar_time"){
      process_maps[[i]] <- list(
        map = as.integer(map),
        scale = scale,
        new_values = new_values,
        new_id = as.integer(new_id)
      )
    } else {
      process_maps[[i]] <- list(
        map = as.integer(map),
        scale = scale,
        new_coords = new_coords,
        new_group = new_group,
        new_id = as.integer(new_id),
        neighbor_index = neighbor_index,
        vecchia_coords_all = if(is.null(vecchia_graph)) NULL else vecchia_graph$coords_all,
        vecchia_neighbor_index = if(is.null(vecchia_graph)) NULL else vecchia_graph$neighbor_index,
        vecchia_neighbor_count = if(is.null(vecchia_graph)) NULL else vecchia_graph$neighbor_count,
        vecchia_ord = if(is.null(vecchia_graph)) NULL else vecchia_graph$ord
      )
    }

    if(predict_timing)
      message("predict timing: ", term$name, " process prediction map = ",
              round(proc.time()[["elapsed"]] - t0, 3), " sec")
  }

  list(X = X0, Z = Z0, offset = offset0, process_maps = process_maps)
}

nngp_prediction_neighbors <- function(new_coords,
                                      support,
                                      m,
                                      cov_model,
                                      st_scale,
                                      term_name,
                                      n_omp_threads = 1L){

  st_scale_i <- resolve_st_scale(st_scale, term_name)
  if(!is_space_time_cov_model(cov_model) && !isTRUE(all.equal(st_scale_i, 1)))
    stop("error: st_scale is only valid for space-time NNGP covariance models")

  k <- min(as.integer(m), nrow(support))

  .Call(
    "stLMM_nngp_prediction_neighbors",
    support,
    new_coords,
    as.integer(k),
    cov_model,
    st_scale_i,
    as.integer(n_omp_threads),
    PACKAGE = "stLMM"
  )
}

nngp_prediction_vecchia_graph <- function(new_coords,
                                          support,
                                          m,
                                          ordering,
                                          cov_model,
                                          st_scale,
                                          term_name,
                                          n_omp_threads = 1L){

  new_coords <- as.matrix(new_coords)
  support <- as.matrix(support)
  storage.mode(new_coords) <- "double"
  storage.mode(support) <- "double"

  if(nrow(new_coords) < 1L)
    stop("error: Vecchia NNGP prediction graph requires at least one new node")
  if(nrow(support) < 1L)
    stop("error: Vecchia NNGP prediction graph requires fitted support nodes")
  if(ncol(new_coords) != ncol(support))
    stop("error: prediction and fitted support coordinates have different dimensions")

  space_time <- is_space_time_cov_model(cov_model)
  st_scale_i <- resolve_st_scale(st_scale, term_name)
  if(!space_time && !isTRUE(all.equal(st_scale_i, 1)))
    stop("error: st_scale is only valid for space-time NNGP covariance models")
  if(space_time && identical(ordering, "hilbert"))
    stop("error: hilbert prediction ordering is not supported for space-time NNGP covariance models")

  new_search <- scale_nngp_search_coords(
    new_coords,
    st_scale = st_scale_i,
    space_time = space_time
  )
  support_search <- scale_nngp_search_coords(
    support,
    st_scale = st_scale_i,
    space_time = space_time
  )

  ord_info <- compute_nngp_order(new_search, ordering)
  new_ord <- new_coords[ord_info$ord, , drop = FALSE]
  if(space_time){
    new_search_ord <- new_search[ord_info$ord, , drop = FALSE]
    search_coords <- rbind(support_search, new_search_ord)
  } else {
    search_coords <- rbind(support, new_ord)
  }
  coords_all <- rbind(support, new_ord)

  n_all <- nrow(search_coords)
  m <- min(as.integer(m), n_all - 1L)
  if(m < 1L)
    stop("error: pred_m must leave at least one available neighbor")

  nn <- mkNNIndx(search_coords, m = m, n_omp_threads = n_omp_threads)
  nn_indx <- nn$nnIndx
  nn_lu <- nn$nnIndxLU
  n_fit <- nrow(support)
  n_pred <- nrow(new_ord)
  neighbor_index <- matrix(0L, nrow = n_pred, ncol = m)
  neighbor_count <- integer(n_pred)

  for(j in seq_len(n_pred)){
    row <- n_fit + j
    start <- nn_lu[row] + 1L
    count <- nn_lu[n_all + row]
    neighbor_count[j] <- count
    if(count > 0L)
      neighbor_index[j, seq_len(count)] <- nn_indx[start + seq_len(count) - 1L] + 1L
  }

  list(
    coords_all = coords_all,
    neighbor_index = neighbor_index,
    neighbor_count = as.integer(neighbor_count),
    ord = as.integer(ord_info$ord),
    ordering = ord_info$ordering_type,
    m = m
  )
}

sort_unique_matrix_rows <- function(x){

  x <- as.matrix(x)
  if(nrow(x) == 0L)
    return(x)

  x <- unique(x)
  ord <- do.call(order, as.data.frame(x))
  x[ord, , drop = FALSE]
}

is_space_time_cov_model <- function(cov_model){
  registry <- build_cor_model_registry()
  model_info <- registry[[cov_model]]
  !is.null(model_info) && identical(as.integer(model_info$distance_mode), 2L)
}

resolve_prediction_st_scale <- function(st_scale, term_name, graph, cov_model){

  space_time <- is_space_time_cov_model(cov_model)
  fitted_scale <- graph$st_scale %||% 1

  if(is.null(st_scale)){
    out <- fitted_scale
  } else if(is.list(st_scale)){
    if(!term_name %in% names(st_scale)){
      if(!space_time)
        return(1)
      stop("error: st_scale list is missing an entry for ", term_name)
    }
    out <- st_scale[[term_name]]
  } else if(length(st_scale) > 1L){
    if(is.null(names(st_scale)) || !term_name %in% names(st_scale)){
      if(!space_time)
        return(1)
      stop("error: named st_scale vector must include ", term_name)
    }
    out <- st_scale[[term_name]]
  } else {
    out <- st_scale
  }

  out <- resolve_st_scale(out, term_name)
  if(!space_time && !isTRUE(all.equal(out, 1)))
    stop("error: st_scale is only valid for space-time NNGP covariance models")

  out
}

resolve_st_scale <- function(st_scale, term_name){

  if(is.list(st_scale)){
    if(!term_name %in% names(st_scale))
      stop("error: st_scale list is missing an entry for ", term_name)
    st_scale <- st_scale[[term_name]]
  } else if(length(st_scale) > 1L){
    if(is.null(names(st_scale)) || !term_name %in% names(st_scale))
      stop("error: named st_scale vector must include ", term_name)
    st_scale <- st_scale[[term_name]]
  }

  if(!is.numeric(st_scale) || length(st_scale) != 1L || is.na(st_scale) || st_scale <= 0)
    stop("error: st_scale must be a positive scalar")

  as.numeric(st_scale)
}

build_prediction_Z <- function(dat, re_terms, Z_fit, allow_new_levels = FALSE){

  if(!length(re_terms))
    return(Matrix::Matrix(0, nrow(dat), 0, sparse = TRUE))

  n <- nrow(dat)
  q <- ncol(Z_fit)
  slope_names <- setdiff(unique(unlist(lapply(re_terms, `[[`, "coefficients"),
                                       use.names = FALSE)), "(Intercept)")
  slope_values <- stats::setNames(lapply(slope_names, function(nm){
    if(!nm %in% names(dat))
      stop("error: iid slope covariate ", nm, " missing from newdata")
    iid_numeric_covariate(dat[[nm]], n, paste0("iid slope covariate ", nm, " in newdata"))
  }), slope_names)
  active_rows <- lapply(re_terms, iid_prediction_rows, dat = dat, allow_new_levels = allow_new_levels)
  n_value <- sum(vapply(seq_along(re_terms), function(i)
    length(active_rows[[i]]) * length(re_terms[[i]]$coefficients), integer(1)))
  ii <- integer(n_value)
  jj <- integer(n_value)
  xx <- numeric(n_value)
  pos <- 0L
  col_offset <- 0L

  for(b in seq_along(re_terms)){
    term <- re_terms[[b]]
    lev <- term$levels
    level_indices <- match(iid_prediction_levels(term, dat), lev)
    coef_names <- term$coefficients
    n_coef <- length(coef_names)

    for(i in active_rows[[b]]){
      level_index <- level_indices[i]
      if(is.na(level_index)){
        if(allow_new_levels) next
        stop("error: new grouping levels require allow_new_levels = TRUE")
      }

      for(j in seq_len(n_coef)){
        pos <- pos + 1L
        ii[pos] <- i
        jj[pos] <- col_offset + (level_index - 1L) * n_coef + j
        if(coef_names[j] == "(Intercept)"){
          xx[pos] <- 1.0
        } else {
          xx[pos] <- slope_values[[coef_names[j]]][i]
        }
      }
    }

    col_offset <- col_offset + length(lev) * n_coef
  }

  if(col_offset != q)
    stop("error: newdata random-effect design does not match fitted model")

  keep <- seq_len(pos)
  Matrix::sparseMatrix(i = ii[keep], j = jj[keep], x = xx[keep], dims = c(n, q))
}

simulate_ar1_prediction_nodes <- function(object,
                                          term,
                                          graph,
                                          recover_row,
                                          draw_index,
                                          new_values,
                                          w_samples_ordered = NULL){

  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples_ordered %||% object$w_samples
  w_fit <- w_samples_ordered[[term$name]][recover_row, , drop = FALSE]
  shared <- if(is.null(term$group_covariance)) process_covariance_draws(object, term, draw_index, "phi")
  if(is.null(graph$by))
    return(simulate_ar1_path(shared$sigma_sq, shared$theta[, 1L], graph$support, w_fit, new_values))

  if(!length(new_values)) return(matrix(0, length(draw_index), 0L))
  paths <- lapply(new_values, function(series){
    fit <- series$nodes
    pars <- shared
    if(is.null(pars)){
      pars <- if(length(fit))
        process_covariance_draws(object, term$group_covariance[[graph$group_index[fit[1L]]]], draw_index)
      else new_group_covariance_draws(term, series$group, length(draw_index), object$chain %||% 1L)
    }
    simulate_ar1_path(pars$sigma_sq, pars$theta[, 1L], graph$support[fit], w_fit[, fit, drop = FALSE], series$times)
  })
  do.call(cbind, paths)
}

process_covariance_draws <- function(object, set, index, parameters = set$theta_names){
  cols <- process_covariance_columns(set, parameters)
  theta <- object$theta_samples[index, cols, drop = FALSE]
  colnames(theta) <- parameters
  list(sigma_sq = process_sigma_sq_draws(object, set, index), theta = theta)
}

new_group_covariance_draws <- function(term, group, n, chain){
  parameters <- term$group_covariance[[1L]]$theta_names
  draws <- list()
  for(nm in c("sigma_sq", parameters)){
    value <- term$new_group_fixed[[nm]]
    if(!is.null(value)){
      draws[[nm]] <- rep(if(length(value) == 1L) value else value[chain], n)
    } else {
      pr <- term$new_group_prior[[nm]]
      if(is.null(pr))
        stop("error: new ", toupper(term$term_type), " group ", group, " needs a term-wide prior for ", term$name, "$", nm)
      draws[[nm]] <- if(nm == "sigma_sq") prior_variance_draws(pr, n) else prior_theta_draws(pr, n)
    }
  }
  list(sigma_sq = draws$sigma_sq, theta = do.call(cbind, draws[parameters]))
}

prior_theta_draws <- function(pr, n){
  p <- pr$parameters
  bounds <- pr$support
  if(pr$family == "uniform") return(stats::runif(n, bounds[1], bounds[2]))
  if(pr$family == "beta_dist") return(stats::rbeta(n, p[1], p[2]))

  # Invert the truncated CDF in log space, using the upper tail when both
  # endpoints are above the median. This also handles remote prior supports.
  cdf <- switch(pr$family, gamma_dist = stats::pgamma, log_normal = stats::plnorm)
  quantile <- switch(pr$family, gamma_dist = stats::qgamma, log_normal = stats::qlnorm)
  lower <- cdf(bounds[1], p[1], p[2]) <= 0.5
  lp <- sort(cdf(bounds, p[1], p[2], lower.tail = lower, log.p = TRUE))
  log_prob <- lp[2] + log1p(stats::runif(n) * expm1(lp[1] - lp[2]))
  quantile(log_prob, p[1], p[2], lower.tail = lower, log.p = TRUE)
}

simulate_ar1_path <- function(sigma_sq, phi, support, w_fit, new_values){
  n_new <- length(new_values)
  n_draw <- length(phi)
  out <- matrix(0, n_draw, n_new)
  # The prediction map supplies sorted, distinct new times. Condition on the
  # preceding drawn state and, inside a gap, the next recovered fitted state.
  left <- findInterval(new_values, support)
  for(j in seq_len(n_new)){
    k <- left[j]
    time <- new_values[j]
    if(j > 1L && k == left[j - 1L]){
      a <- phi^(time - new_values[j - 1L])
      mean_j <- a * out[, j - 1L]
      variance <- (1 - a) * (1 + a)
    } else if(k > 0L){
      a <- phi^(time - support[k])
      mean_j <- a * w_fit[, k]
      variance <- (1 - a) * (1 + a)
    } else {
      mean_j <- 0
      variance <- 1
    }

    if(k < length(support)){
      b <- phi^(support[k + 1L] - time)
      right_variance <- (1 - b) * (1 + b)
      denom <- right_variance + b^2 * variance
      mean_j <- (right_variance * mean_j + b * variance * w_fit[, k + 1L]) / denom
      variance <- variance * right_variance / denom
    }
    out[, j] <- stats::rnorm(n_draw, mean_j, sqrt(sigma_sq * variance))
  }

  out
}

simulate_gp_prediction_nodes <- function(object,
                                         term,
                                         graph,
                                         recover_row,
                                         draw_index,
                                         new_coords,
                                         w_samples_ordered = NULL,
                                         joint = FALSE,
                                         new_group = NULL){

  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples_ordered %||% object$w_samples
  w <- w_samples_ordered[[term$name]]
  shared <- if(is.null(term$group_covariance)) process_covariance_draws(object, term, draw_index)

  if(is.null(new_group))
    return(draw_gp_prediction_block(graph$coords_ord, new_coords, w[recover_row, , drop = FALSE],
                                    shared$sigma_sq, shared$theta, term$cov_model, joint))

  out <- matrix(0, length(draw_index), nrow(new_coords))
  fitted_nodes <- split(seq_along(graph$group_index), graph$group_index)
  new_nodes <- split(seq_along(new_group), as.integer(new_group))
  for(id in names(new_nodes)){
    rows <- new_nodes[[id]]
    nodes <- fitted_nodes[[id]] %||% integer()
    pars <- shared
    if(is.null(pars)){
      group <- as.integer(id)
      pars <- if(length(nodes))
        process_covariance_draws(object, term$group_covariance[[group]], draw_index)
      else new_group_covariance_draws(term, levels(new_group)[group], length(draw_index), object$chain %||% 1L)
    }
    out[, rows] <- draw_gp_prediction_block(
      graph$coords_ord[nodes, , drop = FALSE], new_coords[rows, , drop = FALSE],
      w[recover_row, nodes, drop = FALSE], pars$sigma_sq, pars$theta, term$cov_model, joint)
  }
  out
}

draw_gp_prediction_block <- function(support, new_coords, w_fit, sigma_sq, theta_draws, cov_model, joint){
  n_new <- nrow(new_coords)
  n_draw <- nrow(theta_draws)
  out <- matrix(0, n_draw, n_new)
  for(i in seq_len(n_draw)){
    theta <- stats::setNames(as.numeric(theta_draws[i, ]), colnames(theta_draws))
    if(nrow(support) == 0L){
      if(joint){
        R <- gp_correlation_matrix(new_coords, new_coords, cov_model, theta)
        L <- tryCatch(chol(R), error = function(e) chol(R + diag(1e-10, n_new)))
        out[i, ] <- stats::rnorm(n_new, sd = sqrt(sigma_sq[i])) %*% L
      } else {
        out[i, ] <- stats::rnorm(n_new, sd = sqrt(sigma_sq[i]))
      }
      next
    }
    C <- gp_covariance_matrix(support, support, cov_model, sigma_sq[i], theta)
    C <- C + diag(1e-10, nrow(C))
    C_chol <- chol(C)

    C_no <- gp_covariance_matrix(new_coords, support, cov_model, sigma_sq[i], theta)

    if(isTRUE(joint)){
      C_nn <- gp_covariance_matrix(new_coords, new_coords, cov_model, sigma_sq[i], theta)
      Coo_inv_Con <- backsolve(C_chol, forwardsolve(t(C_chol), t(C_no)))
      mean_i <- as.numeric(C_no %*% backsolve(C_chol, forwardsolve(t(C_chol), w_fit[i, ])))
      var_i <- C_nn - C_no %*% Coo_inv_Con
      var_i <- 0.5 * (var_i + t(var_i))
      diag(var_i) <- pmax(diag(var_i), 0)
      chol_i <- tryCatch(chol(var_i + diag(1e-10, n_new)), error = identity)
      if(inherits(chol_i, "error"))
        stop("error: joint dense GP prediction covariance is not positive definite")
      out[i, ] <- mean_i + as.numeric(stats::rnorm(n_new) %*% chol_i)
    } else {
      for(j in seq_len(n_new)){
        c0 <- C_no[j, , drop = FALSE]
        v <- backsolve(C_chol, forwardsolve(t(C_chol), as.numeric(c0)))
        mean_j <- sum(v * w_fit[i, ])
        var_j <- sigma_sq[i] - sum(as.numeric(c0) * v)
        out[i, j] <- stats::rnorm(1L, mean = mean_j, sd = sqrt(max(var_j, 0)))
      }
    }
  }

  out
}

simulate_nngp_prediction_nodes <- function(object,
                                           term,
                                           graph,
                                           recover_row,
                                           draw_index,
                                           new_coords,
                                           neighbor_index,
                                           w_samples_ordered = NULL,
                                           n_omp_threads = NULL){

  n_new <- nrow(new_coords)
  n_draw <- length(draw_index)

  if(n_new == 0L)
    return(matrix(0.0, nrow = n_draw, ncol = n_new))
  n_omp_threads <- resolve_n_omp_threads(object, n_omp_threads)

  support <- graph$coords_ord
  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples_ordered %||% object$w_samples
  w_fit <- w_samples_ordered[[term$name]][recover_row, , drop = FALSE]
  sigma_sq <- process_sigma_sq_draws(object, term, draw_index)
  theta_cols <- process_covariance_columns(term, term$theta_names)
  theta <- object$theta_samples[draw_index, theta_cols, drop = FALSE]

  storage.mode(support) <- "double"
  storage.mode(new_coords) <- "double"
  storage.mode(w_fit) <- "double"
  storage.mode(sigma_sq) <- "double"
  storage.mode(theta) <- "double"
  storage.mode(neighbor_index) <- "integer"

  .Call(
    "stLMM_predict_nngp_joint_false",
    support,
    new_coords,
    neighbor_index,
    w_fit,
    as.numeric(sigma_sq),
    theta,
    term$cov_model,
    as.integer(n_omp_threads),
    PACKAGE = "stLMM"
  )
}

simulate_nngp_prediction_nodes_joint <- function(object,
                                                 term,
                                                 graph,
                                                 recover_row,
                                                 draw_index,
                                                 new_coords,
                                                 neighbor_index,
                                                 w_samples_ordered = NULL,
                                                 n_omp_threads = NULL){

  n_new <- nrow(new_coords)
  n_draw <- length(draw_index)

  if(n_new == 0L)
    return(matrix(0.0, nrow = n_draw, ncol = n_new))
  invisible(resolve_n_omp_threads(object, n_omp_threads))

  support <- graph$coords_ord
  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples_ordered %||% object$w_samples
  w_fit <- w_samples_ordered[[term$name]][recover_row, , drop = FALSE]
  sigma_sq <- process_sigma_sq_draws(object, term, draw_index)
  theta_cols <- process_covariance_columns(term, term$theta_names)
  theta_draws <- object$theta_samples[draw_index, theta_cols, drop = FALSE]

  support <- as.matrix(support)
  new_coords <- as.matrix(new_coords)
  storage.mode(support) <- "double"
  storage.mode(new_coords) <- "double"
  storage.mode(neighbor_index) <- "integer"

  m <- ncol(neighbor_index)
  out <- matrix(0.0, nrow = n_draw, ncol = n_new)

  for(draw in seq_len(n_draw)){
    theta <- as.numeric(theta_draws[draw, , drop = TRUE])
    names(theta) <- term$theta_names

    B <- matrix(0.0, nrow = n_new, ncol = m)
    mean_draw <- numeric(n_new)

    for(node in seq_len(n_new)){
      nbr <- neighbor_index[node, ]
      C_nn <- gp_correlation_matrix(support[nbr, , drop = FALSE],
                                    support[nbr, , drop = FALSE],
                                    term$cov_model,
                                    theta)
      C_nx <- gp_correlation_matrix(support[nbr, , drop = FALSE],
                                    new_coords[node, , drop = FALSE],
                                    term$cov_model,
                                    theta)
      C_nn <- C_nn + diag(1e-10, nrow(C_nn))
      B[node, ] <- as.numeric(solve(C_nn, C_nx))
      mean_draw[node] <- sum(B[node, ] * w_fit[draw, nbr])
    }

    S <- matrix(0.0, nrow = n_new, ncol = n_new)
    for(a in seq_len(n_new)){
      nbr_a <- neighbor_index[a, ]
      for(b in seq_len(a)){
        nbr_b <- neighbor_index[b, ]
        c_ab <- gp_correlation_matrix(new_coords[a, , drop = FALSE],
                                      new_coords[b, , drop = FALSE],
                                      term$cov_model,
                                      theta)[1, 1]
        c_Na_b <- gp_correlation_matrix(support[nbr_a, , drop = FALSE],
                                        new_coords[b, , drop = FALSE],
                                        term$cov_model,
                                        theta)
        c_a_Nb <- gp_correlation_matrix(new_coords[a, , drop = FALSE],
                                        support[nbr_b, , drop = FALSE],
                                        term$cov_model,
                                        theta)
        c_Na_Nb <- gp_correlation_matrix(support[nbr_a, , drop = FALSE],
                                         support[nbr_b, , drop = FALSE],
                                         term$cov_model,
                                         theta)

        s_ab <- c_ab -
          sum(B[a, ] * as.numeric(c_Na_b)) -
          sum(B[b, ] * as.numeric(c_a_Nb)) +
          as.numeric(B[a, , drop = FALSE] %*% c_Na_Nb %*% B[b, ])

        S[a, b] <- sigma_sq[draw] * s_ab
        S[b, a] <- S[a, b]
      }
    }

    S <- (S + t(S)) / 2
    diag(S) <- pmax(diag(S), 0)
    chol_S <- try(chol(S + diag(1e-10, n_new)), silent = TRUE)
    if(inherits(chol_S, "try-error"))
      stop("error: joint NNGP prediction covariance is not positive definite")

    out[draw, ] <- mean_draw + as.numeric(t(chol_S) %*% stats::rnorm(n_new))
  }

  out
}

simulate_nngp_prediction_nodes_vecchia <- function(object,
                                                   term,
                                                   graph,
                                                   recover_row,
                                                   draw_index,
                                                   coords_all,
                                                   neighbor_index,
                                                   neighbor_count,
                                                   w_samples_ordered = NULL,
                                                   n_omp_threads = NULL){

  n_pred <- length(neighbor_count)
  n_draw <- length(draw_index)

  if(n_pred == 0L)
    return(matrix(0.0, nrow = n_draw, ncol = n_pred))
  n_omp_threads <- resolve_n_omp_threads(object, n_omp_threads)

  if(is.null(w_samples_ordered))
    w_samples_ordered <- object$w_samples_ordered %||% object$w_samples
  w_fit <- w_samples_ordered[[term$name]][recover_row, , drop = FALSE]
  sigma_sq <- process_sigma_sq_draws(object, term, draw_index)
  theta_cols <- process_covariance_columns(term, term$theta_names)
  theta <- object$theta_samples[draw_index, theta_cols, drop = FALSE]

  storage.mode(coords_all) <- "double"
  storage.mode(w_fit) <- "double"
  storage.mode(sigma_sq) <- "double"
  storage.mode(theta) <- "double"
  storage.mode(neighbor_index) <- "integer"
  storage.mode(neighbor_count) <- "integer"

  .Call(
    "stLMM_predict_nngp_vecchia_joint",
    coords_all,
    as.integer(nrow(graph$coords_ord)),
    neighbor_index,
    neighbor_count,
    w_fit,
    as.numeric(sigma_sq),
    theta,
    term$cov_model,
    as.integer(n_omp_threads),
    PACKAGE = "stLMM"
  )
}

gp_correlation_matrix <- function(coords_a, coords_b, cov_model, theta){

  coords_a <- as.matrix(coords_a)
  coords_b <- as.matrix(coords_b)
  n_a <- nrow(coords_a)
  n_b <- nrow(coords_b)
  out <- matrix(0.0, nrow = n_a, ncol = n_b)
  has_time <- cov_model %in% c("sep_exp", "multi_res_sep_exp", "gneiting")

  for(i in seq_len(n_a)){
    for(j in seq_len(n_b)){
      if(has_time){
        d <- ncol(coords_a)
        h <- sqrt(sum((coords_a[i, seq_len(d - 1L)] - coords_b[j, seq_len(d - 1L)])^2))
        u <- abs(coords_a[i, d] - coords_b[j, d])
      } else {
        h <- sqrt(sum((coords_a[i, ] - coords_b[j, ])^2))
        u <- 0
      }

      spatial_dim <- if(has_time) d - 1L else ncol(coords_a)
      out[i, j] <- gp_correlation(cov_model, theta, h, u, spatial_dim)
    }
  }

  out
}

gp_covariance_matrix <- function(coords_a, coords_b, cov_model, sigma_sq, theta){

  coords_a <- as.matrix(coords_a)
  coords_b <- as.matrix(coords_b)
  n_a <- nrow(coords_a)
  n_b <- nrow(coords_b)
  out <- matrix(0.0, nrow = n_a, ncol = n_b)
  has_time <- cov_model %in% c("sep_exp", "multi_res_sep_exp", "gneiting")

  for(i in seq_len(n_a)){
    for(j in seq_len(n_b)){
      if(has_time){
        d <- ncol(coords_a)
        h <- sqrt(sum((coords_a[i, seq_len(d - 1L)] - coords_b[j, seq_len(d - 1L)])^2))
        u <- abs(coords_a[i, d] - coords_b[j, d])
      } else {
        h <- sqrt(sum((coords_a[i, ] - coords_b[j, ])^2))
        u <- 0
      }

      spatial_dim <- if(has_time) d - 1L else ncol(coords_a)
      out[i, j] <- sigma_sq * gp_correlation(cov_model, theta, h, u, spatial_dim)
    }
  }

  out
}

gp_correlation <- function(cov_model, theta, h, u, spatial_dim = 1L){
  if(cov_model == "matern"){
    x <- unname(theta["phi"]) * h
    if(x <= 0) return(1)
    nu <- unname(theta["nu"])
    k <- besselK(x, nu)
    if(!is.finite(k) || k <= 0) return(0)
    log_cor <- nu * log(x) - (nu - 1) * log(2) - lgamma(nu) + log(k)
    if(!is.finite(log_cor) || log_cor < -745) return(0)
    return(exp(log_cor))
  }
  if(cov_model == "exp")
    return(exp(-theta["phi"] * h))
  if(cov_model == "sep_exp")
    return(exp(-theta["phi"] * h) * exp(-theta["lambda"] * u))
  if(cov_model == "multi_res_sep_exp"){
    return(
      theta["alpha"] * exp(-theta["phi_1"] * h) * exp(-theta["lambda_1"] * u) +
        (1 - theta["alpha"]) * exp(-theta["phi_2"] * h) * exp(-theta["lambda_2"] * u)
    )
  }
  if(cov_model == "gneiting"){
    t <- 1 + theta["a"] * abs(u)^(2 * theta["alpha"])
    return(t^(-(theta["delta"] + spatial_dim / 2)) *
             exp(-theta["c"] * h^(2 * theta["gamma"]) /
                   t^(theta["beta"] * theta["gamma"])))
  }
  stop("error: unknown covariance model ", cov_model)
}


# Parent-specific blocks contribute only to rows belonging to that fitted parent.
iid_prediction_levels <- function(term, dat){
  child <- as.character(dat[[term$grouping_factor]])
  if(identical(term$cov_params, "shared"))
    return(iid_pair_labels(dat[[term$by]], child))
  child
}

iid_prediction_rows <- function(term, dat, allow_new_levels = FALSE){
  if(is.null(term$by)) return(seq_len(nrow(dat)))
  if(!term$by %in% names(dat))
    stop("error: iid parent variable ", term$by, " missing from newdata")
  parent <- dat[[term$by]]
  if(!is.atomic(parent) || !is.null(dim(parent)) || length(parent) != nrow(dat))
    stop("error: iid parent variable ", term$by, " in newdata must be a vector")
  if(anyNA(parent))
    stop("error: iid parent variable ", term$by, " in newdata contains missing values")
  parent <- as.character(parent)
  if(any(!parent %in% term$by_levels) && (!allow_new_levels || is.null(term$cov_params)))
    stop("error: new parent levels for iid by variable ", term$by,
         if(is.null(term$cov_params)) "; refit to predict new parents" else "; set allow_new_levels = TRUE")
  if(identical(term$cov_params, "shared")) return(seq_len(nrow(dat)))
  which(parent == term$by_level)
}

prior_variance_draws <- function(pr, n){
  p <- pr$parameters
  switch(pr$family,
         ig = 1 / stats::rgamma(n, p[1], rate = p[2]),
         gamma_dist = stats::rgamma(n, p[1], rate = p[2]),
         log_normal = stats::rlnorm(n, p[1], p[2]),
         half_normal = stats::rnorm(n, sd = p[1])^2,
         half_t = (p[2] * stats::rt(n, df = p[1]))^2)
}

# Bartlett decomposition for an IW covariance, including noninteger df > k-1.
iid_prior_covariance_factor <- function(pr){
  k <- nrow(pr$parameters$scale)
  A <- matrix(0, k, k)
  diag(A) <- sqrt(stats::rchisq(k, pr$parameters$df - seq_len(k) + 1))
  A[lower.tri(A)] <- stats::rnorm(k * (k - 1L) / 2)
  forwardsolve(A, chol(pr$parameters$scale))
}

add_new_iid_prediction <- function(mu, object, newdata, draw_index){
  if(!is.data.frame(newdata)) newdata <- as.data.frame(newdata)
  terms <- object$term_description$random_effects$terms
  # Each separate coefficient block needs one new parameter draw per unseen
  # parent and posterior iteration. Only its first fitted parent supplies the template.
  for(term in terms){
    if(!identical(term$cov_params, "separate") || term$by_level != term$by_levels[1L]) next
    unseen <- setdiff(as.character(newdata[[term$by]]), term$by_levels)
    for(parent in unseen){
      term$by_level <- parent
      term$levels <- character()
      term$unseen_parent <- TRUE
      if(is.null(term$new_parent_prior) && is.null(term$new_parent_fixed))
        stop("error: new parent ", parent, " needs a term-wide prior for ", term$name,
             if(is.null(term$covariance)) " sigma_sq" else " covariance")
      terms[[length(terms) + 1L]] <- term
    }
  }
  for(term in terms){
    group <- iid_prediction_levels(term, newdata)
    active_rows <- iid_prediction_rows(term, newdata, TRUE)
    new_levels <- setdiff(unique(group[active_rows]), term$levels)
    if(!length(new_levels)) next
    rows <- active_rows[group[active_rows] %in% new_levels]
    index <- match(group[rows], new_levels)
    k <- length(term$coefficients)
    design <- vapply(term$coefficients, function(nm){
      if(nm == "(Intercept)") return(rep(1, length(rows)))
      x <- iid_numeric_covariate(newdata[[nm]], nrow(newdata),
                                 paste0("iid slope covariate ", nm, " in newdata"))
      x[rows]
    }, numeric(length(rows)))
    design <- matrix(design, nrow = length(rows), ncol = k)
    binding <- object$backend$iid_power[[term$formula_term %||% term$name]]
    power <- if(!is.null(binding)) term_scale_draws(binding, object, draw_index, newdata, nrow(newdata), rows)
    if(!is.null(power) && !is.matrix(power)) design <- design * power
    if(!is.null(term$covariance)){
      if(!isTRUE(term$unseen_parent))
        draws <- object$iid_covariance_samples[draw_index, iid_covariance_sample_names(term), drop = FALSE]
      covariance <- matrix(0, k, k)
      lower <- lower.tri(covariance, diag = TRUE)
      for(s in seq_along(draw_index)){
        if(!isTRUE(term$unseen_parent)){
          covariance[lower] <- draws[s, ]
          covariance[upper.tri(covariance)] <- t(covariance)[upper.tri(covariance)]
          factor <- chol(covariance)
        } else if(!is.null(term$new_parent_fixed)){
          factor <- chol(term$new_parent_fixed)
        } else {
          factor <- iid_prior_covariance_factor(term$new_parent_prior)
        }
        b <- matrix(stats::rnorm(length(new_levels) * k), ncol = k) %*% factor
        effect <- rowSums(b[index, , drop = FALSE] * design)
        if(is.matrix(power)) effect <- effect * power[s, ]
        mu[s, rows] <- mu[s, rows] + effect
      }
    } else {
      variance <- if(!isTRUE(term$unseen_parent)){
        object$iid_sigma_sq_samples[draw_index, paste0(term$name, "_sigma_sq")]
      } else if(!is.null(term$new_parent_fixed)){
        value <- term$new_parent_fixed
        if(length(value) > 1L) value <- value[object$chain]
        rep(value, length(draw_index))
      } else {
        prior_variance_draws(term$new_parent_prior, length(draw_index))
      }
      for(s in seq_along(draw_index)){
        b <- stats::rnorm(length(new_levels), sd = sqrt(variance[s]))
        effect <- b[index] * design[, 1L]
        if(is.matrix(power)) effect <- effect * power[s, ]
        mu[s, rows] <- mu[s, rows] + effect
      }
    }
  }
  mu
}
