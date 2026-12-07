test_that("grouped AR1 fits and joint predictions match dense Gaussian conditioning", {
  d <- data.frame(year = c(6, 2, 3, 2, 8, 2, 5, 4), tree = c("b","a","b","b","a","a","c","d"),
                  y = c(.2, .8, NA, -.5, 1.1, .4, -.6, NA))
  phi <- -.65
  ar_cov <- function(a, b, grouped){
    C <- phi^abs(outer(a$year, b$year, "-"))
    if(grouped) C <- C * outer(a$tree, b$tree, "==")
    C
  }
  covariance <- function(a,b) .4 * ar_cov(a,b,FALSE) + 1.2 * ar_cov(a,b,TRUE)
  set.seed(10809)
  suppressWarnings(f <- stLMM(y ~ 0 + ar1(year) + ar1(year, by = tree), d,
    starting = list(tau_sq = fixed(.3), ar1_1 = list(sigma_sq = fixed(.4), phi = fixed(phi)),
                    ar1_2 = list(sigma_sq = fixed(1.2), phi = fixed(phi))),
    n_samples = 20000, verbose = FALSE))
  term <- f$term_description$process_terms$ar1_2
  expect_identical(term$cov_params, "shared")
  expect_equal(term$diagnostics$prior_precision_nnz, 2L * term$n_node - 4L)
  expect_length(f$backend$graphs, 2L)
  r <- recover(f)
  nd <- data.frame(tree = c("a","e","b","e","c","a","b","d","e","a"),
                   year = c(2,0,1,3,9,5,9,4,2,5))
  expect_error(predict(r, nd), "new AR1 group.*allow_new_levels")
  p <- predict(r, nd, allow_new_levels = TRUE, return_w_samples = TRUE)
  expect_identical(p$mu_samples[, 6], p$mu_samples[, 10])
  obs <- d[!is.na(d$y), ]
  C <- covariance(nd, obs)
  W <- C %*% solve(covariance(obs, obs) + diag(.3, nrow(obs)))
  expect_lt(max(abs(colMeans(p$mu_samples) - as.vector(W %*% obs$y))), .045)
  expect_lt(max(abs(cov(p$mu_samples) - (covariance(nd,nd) - W %*% t(C)))), .075)
  unseen <- p$w_samples$ar1_2[, c(2,4,9)]
  expect_lt(max(abs(cov(unseen) - 1.2 * ar_cov(nd[c(2,4,9),],nd[c(2,4,9),],TRUE))), .065)
})

test_that("one grouped series preserves the standalone sampler and prediction", {
  for(time in list(1:5, c(1L,3L,4L,8L,10L))){
    d <- data.frame(y=sin(time), t=time, tree="A", z=seq_along(time)/3)
    run <- function(form){
      set.seed(80101)
      f <- stLMM(form, d, n_samples=50, verbose=FALSE,
                 priors=list(ar1_1=list(sigma_sq=ig(3,1), phi=uniform(-.9,.9))))
      r <- recover(f)
      p <- predict(r, data.frame(t=c(0,3,6,11),tree="A",z=2))
      list(f$beta_samples, f$sigma_sq_samples, f$theta_samples, r$w_samples$ar1_1, p$mu_samples)
    }
    expect_identical(run(y ~ z:ar1(t)), run(y ~ z:ar1(t, by=tree, cov_params="shared")))
  }
})

test_that("grouped AR1 validates grouping and reuses graphs only on matching support", {
  d <- data.frame(t=rep(1:3,2), g=rep(c("b","a"), each=3), z=1:6, y=sin(1:6))
  expect_warning(proc <- stLMM:::build_process_components(y ~ ar1(t,by=g) + z:ar1(t,by=g) + ar1(t), d),
                 "duplicated time values")
  expect_length(proc$graphs, 2L)
  expect_equal(proc$process_terms[[1]]$graph_id, proc$process_terms[[2]]$graph_id)
  expect_error(stLMM:::build_process_components(y ~ ar1(t,by=factor(g)), d), "grouping column name")
  expect_error(stLMM:::build_process_components(y ~ ar1(t,by=other), d), "grouping column.*missing")
  d$g[1] <- NA
  expect_error(stLMM:::build_process_components(y ~ ar1(t,by=g), d), "missing values")
})

test_that("grouped AR1 unit-gap likelihood agrees with an integrated phi posterior", {
  d <- data.frame(t=c(1:4,2:4,2), g=rep(c("a","b","c"), c(4,3,1)),
                  y=c(-1,.8,-.6,.7,.25,-1,.9,.4))
  grid <- seq(-.9,.9,length.out=1001)
  lag <- abs(outer(d$t,d$t,"-"))
  same <- outer(d$g,d$g,"==")
  ll <- vapply(grid, function(phi){
    L <- chol(phi^lag * same + diag(.2,nrow(d)))
    e <- forwardsolve(t(L),d$y)
    -sum(log(diag(L))) - sum(e^2)/2
  }, numeric(1))
  weight <- exp(ll-max(ll))
  ends <- c(1L,length(weight))
  weight[ends] <- weight[ends]/2
  set.seed(10813)
  fit <- stLMM(y ~ 0 + ar1(t,by=g),d,starting=list(tau_sq=fixed(.2),
    ar1_1=list(sigma_sq=fixed(1),phi=-.3)),priors=list(ar1_1=list(phi=uniform(-.9,.9))),
    n_samples=18000,verbose=FALSE)
  draws <- fit$theta_samples[2001:18000,"ar1_1_phi"]
  expect_lt(abs(mean(draws)-weighted.mean(grid,weight)), .025)
  expect_lt(abs(mean(draws^2)-weighted.mean(grid^2,weight)), .03)
  expect_equal(fit$term_description$process_terms$ar1_1$diagnostics$prior_precision_nnz,13L)
})

test_that("grouped paths retain draw alignment for scaled and augmented models", {
  d <- data.frame(t=rep(c(1,3,4),2), g=rep(c("a","b"),each=3), x=rep(c(.5,1,2),2), y=c(1,0,1,0,1,0))
  nd <- data.frame(t=c(2,2,2),g=c("new","new","b"),x=c(1,2,1))
  for(family in c("gaussian","binomial")){
    gaussian <- family=="gaussian"
    f <- if(gaussian) y ~ 0 + ar1(t,by=g,scale_by=power_scale(x,1)) else y ~ 0 + x:ar1(t,by=g)
    st <- list(ar1_1=list(sigma_sq=fixed(.6),phi=fixed(-.5)))
    if(gaussian) st$ar1_1$scale_delta <- fixed(1)
    fit <- stLMM(f,d,family=family,starting=st,n_samples=80,verbose=FALSE)
    rec <- recover(fit,sub_sample=list(start=5,thin=4))
    p <- predict(rec, nd, allow_new_levels=TRUE,return_w_samples=TRUE,scale="link")
    expect_equal(p$draw_index,rec$recover_iter)
    expect_equal(p$mu_samples, sweep(p$w_samples$ar1_1,2,nd$x,"*"))
    expect_equal(p$w_samples$ar1_1[,1],p$w_samples$ar1_1[,2])
  }
})
