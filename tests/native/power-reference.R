# Rscript tests/native/power-reference.R OUTPUT.csv [replicates per family] [workers]
# Uses the installed stLMM. Set R_LIBS to select a development installation.
library(stLMM)
stopifnot(requireNamespace("posterior", quietly = TRUE))
args <- commandArgs(TRUE)
if(!length(args)) stop("Supply a path for the results CSV")
reps <- if(length(args) > 1L) as.integer(args[2]) else 6L
workers <- if(length(args) > 2L) as.integer(args[3]) else 1L
stopifnot(reps >= 2L, workers >= 1L)

d <- expand.grid(area = letters[1:4], day = 1:3, stringsAsFactors = FALSE)
d <- d[c(6,1,9,8,12,3,4,10,2,11,7,5), ]
i <- seq_len(nrow(d))
d$x <- exp(seq(-1.4, 1.7, length.out = length(i)))
d$z <- rep(c(-1, .4, 0, 1.2, -.7, .8), 2)
d$s <- i/5
d$t <- sin(i*1.4)
adj <- 1 * (abs(outer(1:4, 1:4, "-")) == 1)
dimnames(adj) <- list(letters[1:4], letters[1:4])
graph <- car_graph(adj)
forms <- c(gp = "gp(s, t", nngp = "nngp(s, t, m = 2, ordering = i",
           ar1 = "ar1(day", car = "car(area, graph = graph",
           dagar = "dagar(area, graph = graph, ordering = 'default'",
           car_time = "car_time(area, day, graph = graph",
           dagar_time = "dagar_time(area, day, graph = graph, ordering = 'default'")

# The reference uses the specified graph, covariance and site coordinates directly.
# For NNGP reconstruct the two-parent Gaussian conditionals in the supplied order.
Kexp <- exp(-.8*as.matrix(dist(d[c("s","t")])))
nngp_cov <- function(){
  B <- diag(length(i))
  F <- rep(1, length(i))
  for(j in i[-1]){
    parents <- head(order(Kexp[j, seq_len(j-1)], decreasing = TRUE), 2L)
    b <- solve(Kexp[parents, parents, drop = FALSE], Kexp[parents, j])
    B[j,parents] <- -b
    F[j] <- 1 - sum(b*Kexp[parents,j])
  }
  solve(crossprod(B, B/F))
}
area <- match(d$area, letters[1:4])
Ccar <- solve(diag(rowSums(adj)) - .55*adj)[area,area]
# With one predecessor per node, a naturally ordered DAGAR path is an AR(1) chain.
Cdag <- .55^abs(outer(area, area, "-"))
Ctime <- (-.35)^abs(outer(d$day, d$day, "-"))
kernels <- list(gp = Kexp, nngp = nngp_cov(), ar1 = Ctime, car = Ccar,
                dagar = Cdag, car_time = Ccar*Ctime, dagar_time = Cdag*Ctime)
held <- c(2, 4)
obs <- setdiff(i, held)
exponents <- seq(-.15-7*.55, -.15+7*.55, length.out = 501)

covariance <- function(K, p, q){
  a <- d$z * (d$x/1.4)^p
  .75*K*tcrossprod(a) + diag(.40*(d$x/1.4)^(2*q))
}
reference <- function(y, K, share){
  at <- vapply(exponents, function(p){
    V <- covariance(K, p, if(share) p else .32)
    L <- t(chol(V[obs,obs]))
    z <- forwardsolve(L, y[obs])
    cross <- forwardsolve(L, V[obs,held])
    mu <- drop(crossprod(cross,z))
    S <- V[held,held] - crossprod(cross)
    c(dnorm(p,-.15,.55,log=TRUE) - sum(log(diag(L))) - sum(z^2)/2,
      mu, as.vector(S + tcrossprod(mu)))
  }, numeric(7))
  w <- exp(at[1,]-max(at[1,]))
  w <- w/sum(w)
  mu <- drop(at[2:3,] %*% w)
  p <- sum(exponents*w)
  interval <- approx(cumsum(w)-w/2, exponents, c(.05,.95), ties = "ordered")$y
  list(power = p, power_var = sum((exponents-p)^2*w), interval = interval, mean = mu,
       cov = matrix(at[4:7,] %*% w, 2) - tcrossprod(mu))
}

run_case <- function(k){
  type <- cases$type[k]
  replicate <- cases$rep[k]
  share <- replicate %% 2L == 1L
  set.seed(7342L + 1000L*match(type, names(forms)) + replicate)
  true_p <- rnorm(1, -.15, .55)
  V <- covariance(kernels[[type]], true_p, if(share) true_p else .32)
  dat <- d
  dat$y <- drop(t(chol(V)) %*% rnorm(nrow(V)))
  ref <- reference(dat$y, kernels[[type]], share)
  dat$y[held] <- NA_real_
  sc <- power_scale(x, 1.4, share = if(share) "amplitude")
  model <- as.formula(paste("y ~ 0 + z:", forms[[type]], ", scale_by = sc) +",
    if(share) "resid(scale_by = sc)" else "resid(scale_by = power_scale(x, 1.4))"))
  start <- list(resid = list(tau_sq = fixed(.4)))
  ctrl <- list(sigma_sq = fixed(.75))
  if(type %in% c("gp","nngp")) ctrl$phi <- fixed(.8)
  if(type %in% c("ar1","car_time","dagar_time")) ctrl$phi <- fixed(-.35)
  if(type %in% c("car","dagar","car_time","dagar_time")) ctrl$rho <- fixed(.55)
  owner <- paste0(type,"_1")
  start[[owner]] <- ctrl
  prior <- list()
  if(share) prior$scale <- list(amplitude = list(delta = normal(-.15,.55))) else {
    prior[[owner]] <- list(scale_delta = normal(-.15,.55))
    start$resid$delta <- fixed(.32)
  }
  iterations <- 6500L
  sub <- list(start = 1001L, thin = 12L)
  chains <- lapply(c(-.85, -.05, .65), function(init){
    if(share) start$scale <- list(amplitude = list(delta = init)) else start[[owner]]$scale_delta <- init
    fit <- stLMM(model, dat, starting = start, priors = prior, n_samples = iterations,
                 verbose = FALSE)
    p <- fit$samples$scale[1001:iterations, 1]
    pred <- predict(recover(fit, sub_sample = sub), dat[held, ], sub_sample = sub,
                    joint = TRUE, y_samples = TRUE)$y_samples
    z <- sweep(pred, 2, ref$mean) %*% solve(chol(ref$cov))
    list(power = cbind(p, (p-ref$power)^2),
         prediction = cbind(z, z^2, z[,1]*z[,2]))
  })
  assess <- function(field, target){
    vapply(seq_along(target), function(j){
      x <- do.call(cbind, lapply(chains, function(a) a[[field]][,j]))
      (mean(x)-target[j])/posterior::mcse_mean(x)
    }, numeric(1))
  }
  p <- do.call(cbind, lapply(chains, function(a) a$power[,1]))
  z_pow <- assess("power", c(ref$power, ref$power_var))
  z_pred <- assess("prediction", c(0,0,1,1,0))
  data.frame(type, replicate, shared = share, true_power = true_p, exact_mean = ref$power,
             lower90 = ref$interval[1], upper90 = ref$interval[2], sampler_mean = mean(p), rhat = posterior::rhat(p), bulk_ess = posterior::ess_bulk(p),
             tail_ess = posterior::ess_tail(p), power_mean_z = z_pow[1], power_variance_z = z_pow[2],
             pred_mean1_z = z_pred[1], pred_mean2_z = z_pred[2], pred_variance1_z = z_pred[3],
             pred_variance2_z = z_pred[4], pred_covariance_z = z_pred[5])
}
cases <- expand.grid(type = names(forms), rep = seq_len(reps), stringsAsFactors = FALSE)
if(workers == 1L) runs <- lapply(seq_len(nrow(cases)), run_case) else
  runs <- parallel::mclapply(seq_len(nrow(cases)), run_case, mc.cores = workers, mc.set.seed = FALSE)
for(run in runs) if(!is.data.frame(run)) stop("Reference case failed: ", run)
out <- do.call(rbind, runs)
write.csv(out, args[1], row.names = FALSE)
z <- as.matrix(out[endsWith(names(out), "_z")])
stopifnot(all(is.finite(z)), max(abs(z)) < 6, max(out$rhat) < 1.03,
          min(out$bulk_ess) > 150, min(out$tail_ess) > 150)
cat(nrow(out), "simulated datasets passed; maximum absolute discrepancy in MCSEs:",
    round(max(abs(z)),2), "\n")
