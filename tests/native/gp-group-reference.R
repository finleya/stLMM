# Check conditional precision, integrated likelihood and latent recovery against
# independent dense matrices built from observation coordinates and stand labels.
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
library(stLMM)
d <- data.frame(z = c(.2, .8, NA, -.5, 1.1, .4, -.6, NA),
                x = c(0, 0, 1, 0, 1, 0, 2, 0), y = c(0, 0, 2, 0, 1, 0, 0, 2),
                t = c(1, 1, 3, 1, 1, 4, 3, 4), stand = c("b","a","b","b","a","a","b","c"))
nodes <- unique(d[c("stand", "x", "y", "t")])
nodes <- nodes[order(nodes$stand), ]
times <- sort(unique(d$t))
stands <- sort(unique(d$stand))
obs <- d[!is.na(d$z), ]
h <- as.matrix(dist(nodes[c("x", "y")]))
Hgp <- Reduce(`&`, lapply(names(nodes), function(key) outer(obs[[key]], nodes[[key]], "==")))
H <- cbind(Hgp, outer(obs$t, times, "=="), outer(obs$stand, stands, "==")) * 1
check <- function(process, mode){
  set.seed(71308)
  separate <- mode == "separate"
  prior <- list(sigma_sq = ig(3,1), phi = uniform(.2,1), lambda = uniform(.1,.3))
  if(separate)
    prior$by <- list(b = list(phi = uniform(1,3), lambda = uniform(.6,1.2)))
  # A full predecessor history within each stand gives the exact GP. Use
  # first occurrence within stand to align the latent columns with H.
  form <- z ~ 0 + gp(x, y, t, by = stand, cov_model = "sep_exp", cov_params = mode) + ar1(t) + iid(stand)
  term <- "gp_1"
  if(process == "nngp"){
    term <- "nngp_1"
    priority <- seq_len(nrow(nodes))
    form <- z ~ 0 + nngp(x, y, t, by = stand, cov_model = "sep_exp", cov_params = mode, ordering = priority, m = 15) +
      ar1(t) + iid(stand)
  }
  st <- list(tau_sq = fixed(.3), ar1_1 = list(sigma_sq = fixed(.4), phi = fixed(-.5)),
             iid_1 = list(sigma_sq = 1))
  st[[term]] <- list(sigma_sq = .8)
  priors <- list(iid_1 = list(sigma_sq = ig(3,1)))
  priors[[term]] <- prior
  tuning <- setNames(list(c(sigma_sq = 2, phi = .5, lambda = .4)), term)
  fit <- suppressWarnings(stLMM(form, d, starting = st, priors = priors, tuning = tuning,
                                collapse_iid = TRUE, n_samples = 1, verbose = FALSE))
  be <- fit$backend
  sigma <- c(a = .8, b = .8, c = .8)
  phi <- c(a = .6, b = .6, c = .6)
  lambda <- c(a = .2, b = .2, c = .2)
  if(separate){
    sigma["b"] <- 1.6
    phi["b"] <- 2
    lambda["b"] <- .9
    be$process_terms_obs[[1]]$group_covariance$b$sigma_sq_starting <- 1.6
  }
  group <- nodes$stand
  lag <- abs(outer(nodes$t, nodes$t, "-"))
  Kgp <- sigma[group] * exp(-phi[group] * h - lambda[group] * lag) * outer(group, group, "==")
  K <- as.matrix(Matrix::bdiag(Kgp, .4 * (-.5)^abs(outer(times, times, "-")), diag(length(stands))))
  M <- solve(K) + crossprod(H) / .3
  V <- H %*% K %*% t(H) + diag(.3, nrow(obs))
  Vi <- solve(V)
  mu <- drop(solve(M, crossprod(H, obs$z) / .3))
  logs <- c(as.numeric(determinant(V)$modulus), drop(crossprod(obs$z, Vi %*% obs$z)))
  be$probe_rejection <- TRUE
  for(i in 1:50){
    result <- .Call("stLMM_latent_probe", be, 6000L, PACKAGE = "stLMM")
    if(!is.null(result)) break
  }
  stopifnot(!is.null(result))
  err <- max(abs(result$H - H), abs(result$M - M), abs(result$Vinv - Vi),
             abs(result$mean - mu), abs(result$logs[1:2] - logs))
  w <- sweep(result$draws, 2, mu) %*% t(chol(M))
  stopifnot(err < 1e-10, max(abs(colMeans(w))) < .06, max(abs(cov(w) - diag(ncol(w)))) < .075)
  err
}
errors <- outer(c("gp", "nngp"), c("shared", "separate"), Vectorize(check))
dimnames(errors) <- list(c("gp", "nngp"), c("shared", "separate"))
saveRDS(errors, args[2])
print(errors)
cat("Grouped space-time GP and full-predecessor NNGP dense references passed. Maximum error", max(errors), "\n")
