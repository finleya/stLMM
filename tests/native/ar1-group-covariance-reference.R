# Check the state immediately after a rejected group covariance proposal.
args <- commandArgs(TRUE)
.libPaths(c(args[1L], .libPaths()))
suppressPackageStartupMessages(library(stLMM))
d <- data.frame(t = c(1, 2, 3, 5, 2, 5, 3), g = c("a","b","a","b","c","a","a"),
                y = c(.9, -.5, .2, .4, .1, NA, .7))
results <- list()
for(gapped in c(FALSE, TRUE)){
  if(!gapped) d$t <- c(1,1,2,2,2,3,2) else d$t <- c(1,2,3,5,2,5,3)
  fit <- suppressWarnings(stLMM(y ~ 0 + ar1(t) + ar1(t, by = g, cov_params = "separate") + iid(g), d,
    starting = list(tau_sq = fixed(.3), iid_1 = list(sigma_sq = 1), ar1_1 = list(sigma_sq = fixed(.4), phi = fixed(.6))),
    priors = list(iid_1 = list(sigma_sq = ig(3,1)), ar1_2 = list(sigma_sq = ig(3,1), phi = uniform(-.9,.9))),
    tuning = list(ar1_2 = c(sigma_sq = 1.2, phi = 1)), collapse_iid = TRUE, metropolis = "by_term", n_samples = 1, warmup = FALSE, verbose = FALSE))
  be <- fit$backend
  obs <- which(!is.na(d$y))
  time <- sort(unique(d$t))
  nodes <- unique(d[c("g","t")])
  nodes <- nodes[order(nodes$g, nodes$t), ]
  variance <- c(a = .6, b = 1.2, c = .9)
  phi <- c(a = -.7, b = .3, c = -.4)
  lag <- abs(outer(nodes$t, nodes$t, "-"))
  K <- variance[nodes$g] * phi[nodes$g]^lag * outer(nodes$g, nodes$g, "==")
  K <- as.matrix(Matrix::bdiag(.4 * .6^abs(outer(time, time, "-")), K, diag(3)))
  H <- cbind(outer(d$t[obs], time, "=="),
             outer(d$t[obs], nodes$t, "==") & outer(d$g[obs], nodes$g, "=="), outer(d$g[obs], names(variance), "==")) * 1
  for(j in seq_along(variance)){
    be$process_terms_obs[[2L]]$group_covariance[[j]]$sigma_sq_starting <- unname(variance[j])
    be$process_terms_obs[[2L]]$group_covariance[[j]]$theta_starting <- unname(phi[j])
  }
  V <- .3 * diag(length(obs)) + H %*% K %*% t(H)
  M <- solve(K) + crossprod(H) / .3
  mean <- solve(M, crossprod(H, d$y[obs]) / .3)
  logdet <- as.numeric(determinant(V, logarithm = TRUE)$modulus)
  quad <- drop(crossprod(d$y[obs], solve(V, d$y[obs])))
  logtarget <- -(logdet + quad) / 2 - 1 +  # IG(3,1) IID variance at one
    sum(-3 * log(variance) - 1 / variance + log(phi + .9) + log(.9 - phi))
  be$probe_rejection <- TRUE
  set.seed(61237)
  for(attempt in 1:30){
    out <- .Call("stLMM_latent_probe", be, 6000L, PACKAGE = "stLMM")
    if(!is.null(out)) break
  }
  stopifnot(!is.null(out))
  err <- max(abs(out$M - M), abs(out$H - H), abs(out$Vinv - solve(V)), abs(out$mean - mean),
             abs(out$logs[c(1,2,6,7)] - c(logdet, quad, logtarget, logtarget)))
  z <- sweep(out$draws, 2, mean) %*% t(chol(M))
  stopifnot(err < 1e-10, max(abs(colMeans(z))) < .07, max(abs(cov(z) - diag(ncol(z)))) < .07)
  results[[if(gapped) "gapped" else "unit_lag"]] <- err
}
saveRDS(results, args[2L])
cat("Post-rejection dense checks passed for both grids. Maximum error", max(unlist(results)), "\n")
