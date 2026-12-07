test_that("a GP, IID effect and nugget can share one power alongside a private AR1 power", {
  d <- data.frame(s = (1:9)/4, t = rep(1:3, 3), g = rep(letters[1:3], each = 3),
                  x = c(.3,2,4,.8,1.3,3,.6,2.5,1), h = c(3,1,5,1.2,3.4,1.5,2,.8,4),
                  z = c(1,-1,0,.7,1.2,-.4,1,.5,-1), off = (1:9)/15,
                  y = c(.4,-.2,.7,1.4,NA,-.8,-.3,.5,1.3))
  sc <- power_scale(x, 1.5, share = "amplitude")
  f <- y ~ offset(off) + iid(g, scale_by = sc) + z:gp(s, scale_by = sc) +
    ar1(t, scale_by = power_scale(h, 2)) + resid(scale_by = sc)
  starts <- list(resid = list(tau_sq = fixed(.4)), iid_1 = list(sigma_sq = .6),
                 gp_1 = list(sigma_sq = fixed(.7), phi = fixed(.8)),
                 ar1_1 = list(phi = fixed(-.35), sigma_sq = fixed(.5), scale_delta = c(.6,-.6)),
                 scale = list(amplitude = list(delta = c(-.5,.5))))
  pr <- list(beta = normal(.3,.8), iid_1 = list(sigma_sq = log_normal(0,.6)),
             ar1_1 = list(scale_delta = normal(.2,.5)),
             scale = list(amplitude = list(delta = normal(-.15,.5))))

  # Integrate out the intercept and all three Gaussian effects before quadrature.
  obs <- which(!is.na(d$y))
  dg <- d[obs, ]
  G <- .7*exp(-.8*as.matrix(dist(dg$s)))*tcrossprod(dg$z) +
    .6*outer(dg$g, dg$g, "==") + diag(.4,nrow(dg))
  A <- .5*(-.35)^abs(outer(dg$t, dg$t, "-"))
  points <- expand.grid(p = seq(-3.15,2.85,.07), q = seq(-2.8,3.2,.07))
  lp <- mapply(function(p,q){
    V <- .8^2 + G*tcrossprod((dg$x/1.5)^p) + A*tcrossprod((dg$h/2)^q)
    L <- t(chol(V))
    z <- forwardsolve(L, dg$y-.3-dg$off)
    dnorm(p,-.15,.5,log=TRUE) + dnorm(q,.2,.5,log=TRUE) -
      sum(log(diag(L))) - sum(z^2)/2
  }, points$p, points$q)
  w <- exp(lp-max(lp))
  moments <- function(p,q) cbind(p, q, p^2, q^2, p*q)
  ref <- colSums(moments(points$p,points$q)*w)/sum(w)
  keys <- c("shared_amplitude_delta","ar1_1_scale_delta")
  for(collapse in c(FALSE,TRUE)){
    for(block in c("joint", "by_term", "scalar", "residual_process", "variance_theta", "process_variance")){
      expect_warning(fit <- stLMM(f, d, starting = starts, priors = pr, tuning = list(iid_1 = list(sigma_sq = 0)),
                   n_samples = 7500, chains = 2, chain_control = list(seed = 7853),
                   collapse_iid = collapse, metropolis = block, verbose = FALSE), "duplicated time")
      draws <- as_samples(fit, burn = 1000)
      expect_setequal(grep("delta$", names(draws), value = TRUE), keys)
      m <- moments(draws[[keys[1]]], draws[[keys[2]]])
      expect_lt(max(abs(colMeans(m)-ref)), .035)
      for(k in seq_along(fit$chains)){
        one <- fit$chains[[k]]
        chain <- draws[draws$.chain == k, ]
        expect_equal(unname(as.matrix(chain[keys])),
                     unname(one$samples$scale[chain$.iteration,keys]))
      }

      # Reconstruct the linear predictor and log likelihood from the saved iteration IDs.
      keep <- list(start = 1041L, thin = 37L)
      rec <- recover(fit$chains[[1]], sub_sample = keep)
      idx <- rec$recover_iter
      p <- rec$samples$scale[idx,keys[1]]
      q <- rec$samples$scale[idx,keys[2]]
      alpha <- if(collapse) rec$alpha_samples else rec$alpha_samples[idx,,drop = FALSE]
      shared <- alpha[,match(d$g,letters[1:3])] + sweep(rec$w_samples$gp_1,2,d$z,"*")
      base <- outer(rec$beta_samples[idx,1], d$off, "+")
      mu <- base + shared*exp(outer(p, log(d$x/1.5))) +
        rec$w_samples$ar1_1[,d$t]*exp(outer(q, log(d$h/2)))
      expect_equal(as.vector(fitted(rec, summary = FALSE)), as.vector(mu))
      rows <- c(9,3,3,5)
      pred <- predict(rec,d[rows,])
      expect_equal(as.vector(pred$mu_samples), as.vector(mu[,rows]))
      ll <- dnorm(rep(d$y[obs],each=length(idx)),mu[,obs],
                  sqrt(.4)*exp(outer(p,log(d$x[obs]/1.5))),log=TRUE)
      expect_equal(as.vector(log_lik(rec)),as.vector(ll))
    }
  }
})

test_that("changing covariate units preserves scaled fits and predictions", {
  d <- data.frame(s = 1:6, g = rep(letters[1:3],2), h = c(.25,1,2,.5,4,8),
                  y = c(-.2,.3,1.6,-.5,NA,.4))
  refit <- function(units){
    d$h <- d$h * units
    sc <- power_scale(h, 2*units, share = "size")
    st <- list(resid = list(tau_sq = fixed(.5)), gp_1 = list(sigma_sq = fixed(.75), phi = fixed(.4)))
    pr <- list(scale = list(size = list(delta = normal(0,.45))), iid_1 = list(sigma_sq = ig(4,1)))
    set.seed(7453)
    rec <- recover(stLMM(y ~ gp(s, scale_by=sc) + iid(g,scale_by=sc) + resid(scale_by=sc), d,
                         starting=st, priors=pr, collapse_iid=TRUE, n_samples=90, verbose=FALSE))
    nd <- data.frame(s=c(2,7,7),g=c("a","new","new"),h=c(.5,4,2)*units)
    set.seed(7454)
    pred <- predict(rec, nd, joint=TRUE, allow_new_levels=TRUE, y_samples=TRUE)
    list(scale=rec$samples$scale, fitted=fitted(rec,summary=FALSE), likelihood=log_lik(rec),
         mean=pred$mu_samples, response=pred$y_samples)
  }
  expect_equal(refit(1),refit(1000),tolerance=1e-10)
})

test_that("a rejected shared power leaves a second shared power and its IID design intact", {
  d <- data.frame(g = rep(letters[1:3], each = 3), h = rep(1:3, 3), s = (1:9)/4,
                  x = c(1,1,.5,2,1.5,3,.7,2,4), u = c(.2,2,1,.4,3,1.5,2,.5,1.1),
                  y = c(-.5,1.4,.7,-.6,.8,.1,-.3,1.2,.8))
  a <- power_scale(x,1,share="size")
  b <- power_scale(u,1,share="size2")
  f <- y ~ 0 + iid(g,scale_by=a) + iid(h,scale_by=b) + gp(s,scale_by=b) + resid(scale_by=a)
  st <- list(iid_1 = list(sigma_sq=.6), iid_2 = list(sigma_sq=.3),
             gp_1 = list(phi=fixed(.8),sigma_sq=fixed(.7)), resid=list(tau_sq=fixed(.4)),
             scale=list(size=list(delta=-.45),size2=list(delta=.2)))
  pr <- list(iid_1=list(sigma_sq=log_normal(0,.5)),iid_2=list(sigma_sq=log_normal(0,.5)),
             scale=list(size=list(delta=normal()),size2=list(delta=normal(.1,.45))))
  tune <- list(iid_1=list(sigma_sq=0), iid_2=list(sigma_sq=0),
               scale=list(size=list(delta=1e10),size2=list(delta=.45)))
  # The first two rows have unit multiplier at every proposed power.
  # An overflowing proposal can therefore fail after writing some proposed entries.
  V0 <- tcrossprod(d$x^(-.45)) * (.6*outer(d$g,d$g,"==") + diag(.4,nrow(d)))
  K <- .3*outer(d$h,d$h,"==") + .7*exp(-.8*as.matrix(dist(d$s)))
  grid <- seq(-2.6,2.8,.01)
  lp <- vapply(grid, function(q){
    L <- t(chol(V0 + K*tcrossprod(d$u^q)))
    dnorm(q,.1,.45,log=TRUE) - sum(log(diag(L))) - sum(forwardsolve(L,d$y)^2)/2
  }, numeric(1))
  ref <- weighted.mean(grid,exp(lp-max(lp)))
  for(collapse in c(FALSE,TRUE)){
    set.seed(7481)
    fit <- stLMM(f,d,starting=st,priors=pr,tuning=tune,collapse_iid=collapse,
                 metropolis="by_term",warmup=FALSE,n_samples=12000,verbose=FALSE)
    p <- fit$samples$scale
    expect_equal(unname(p[,"shared_size_delta"]),rep(-.45,nrow(p)))
    expect_lt(abs(mean(p[1001:12000,"shared_size2_delta"])-ref),.035)
  }
})

test_that("shared powers use informative observed rows and require valid prediction covariates", {
  d <- data.frame(y=c(.2,-.5,.6,NA), s=1:4, x=c(1,2,3,4), z=c(0,0,0,1))
  sc <- power_scale(x,1,share="size")
  gp_only <- y ~ 0 + z:gp(s,scale_by=sc)
  both <- update(gp_only,. ~ . + resid(scale_by=sc))
  pr <- list(scale=list(size=list(delta=normal(0,.4))))
  st <- list(gp_1=list(sigma_sq=fixed(1),phi=fixed(.6)),resid=list(tau_sq=fixed(.25)))
  run <- function(model,dat) stLMM(model,dat,priors=pr,starting=st,n_samples=15,verbose=FALSE)
  expect_error(run(gp_only,d),"identify")
  set.seed(7392)
  rec <- recover(run(both,d))
  # The process is inactive on observed rows. The residual identifies the shared power.
  expect_equal(colnames(rec$samples$scale),"shared_size_delta")
  for(value in c(0,-1,Inf,NaN,NA_real_)){
    nd <- d[1:2,]
    nd$x[1] <- value
    expect_error(predict(rec,nd),"invalid loadings")
    expect_error(run(both,nd),"positive finite")
  }
  missing_cov <- d
  missing_cov$x[4] <- NA_real_
  expect_error(run(both,missing_cov),"for fitted rows")
  for(family in c("binomial","probit","negative_binomial")){
    counts <- d
    counts$y <- c(0,1,0,NA)
    expect_error(stLMM(gp_only,counts,family=family,priors=pr,
                       size=if(family=="negative_binomial") 2 else NULL,
                       n_samples=3,verbose=FALSE),"requires a Gaussian likelihood")
  }
})
