# Check conditional precision, integrated likelihood and latent recovery against
# independent dense matrices built from observation coordinates and stand labels.
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
library(stLMM)
d <- data.frame(z = c(.2, .8, NA, -.5, 1.1, .4, -.6, NA),
                x = c(0, 0, 1, 0, 1, 0, 2, 0), y = c(0, 0, 2, 0, 1, 0, 0, 2),
                t = c(1, 1, 3, 1, 1, 4, 3, 4), stand = c("b","a","b","b","a","a","b","c"))
set.seed(71308)
fit <- suppressWarnings(stLMM(z ~ 0 + gp(x, y, t, by = stand, cov_model = "sep_exp") +
  ar1(t) + iid(stand), d, starting = list(tau_sq = fixed(.3),
    gp_1 = list(sigma_sq = .8, phi = fixed(.6), lambda = fixed(.2)),
    ar1_1 = list(sigma_sq = fixed(.4), phi = fixed(-.5)), iid_1 = list(sigma_sq = 1)),
  priors = list(iid_1 = list(sigma_sq = ig(3,1)), gp_1 = list(sigma_sq = ig(3,1))),
  tuning = list(gp_1 = list(sigma_sq = 2, phi = 0, lambda = 0)), collapse_iid = TRUE, n_samples = 1, verbose = FALSE))
be <- fit$backend
nodes <- unique(d[c("stand", "x", "y", "t")])
nodes <- nodes[order(nodes$stand), ]
times <- sort(unique(d$t))
stands <- sort(unique(d$stand))
obs <- d[!is.na(d$z), ]
h <- as.matrix(dist(nodes[c("x", "y")]))
Kgp <- .8 * exp(-.6 * h - .2 * abs(outer(nodes$t, nodes$t, "-"))) *
  outer(nodes$stand, nodes$stand, "==")
K <- as.matrix(Matrix::bdiag(Kgp, .4 * (-.5)^abs(outer(times, times, "-")), diag(length(stands))))
Hgp <- Reduce(`&`, lapply(names(nodes), function(key) outer(obs[[key]], nodes[[key]], "==")))
H <- cbind(Hgp, outer(obs$t, times, "=="), outer(obs$stand, stands, "==")) * 1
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
saveRDS(err, args[2])
cat("Grouped space-time GP dense reference passed. Maximum error", err, "\n")
