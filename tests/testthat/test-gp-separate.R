test_that("separate space-time GP predictions use the recovered draw from each stand", {
  d <- data.frame(z = c(.4, -.8, 1, .6, NA), x = c(0,0,1,0,2), y = 0,
                  t = c(1,1,3,1,4), g = c("b","a","b","a","b"))
  prior <- list(sigma_sq = ig(3,1), phi = uniform(.2,.6), lambda = uniform(.1,.4),
                by = list(b = list(phi = uniform(1.5,3), lambda = uniform(.8,1.2))))
  f <- suppressWarnings(stLMM(z ~ 0 + gp(x,y,t, by = g, cov_model = "sep_exp", cov_params = "separate"),
    d, priors = list(gp_1 = prior), starting = list(tau_sq = fixed(.4)), n_samples = 60,
    chains = 2, chain_control = list(seed = 3028), metropolis = "by_term", verbose = FALSE))
  for(chain in f$chains){
    labels <- c('gp_1[g="a"]', 'gp_1[g="b"]')
    expect_identical(colnames(chain$sigma_sq_samples), paste0(labels, "_sigma_sq"))
    expect_identical(colnames(chain$theta_samples), paste0(rep(labels, each = 2), "_", c("phi", "lambda")))
    expect_equal(chain$adaptive_metropolis$blocks[[1]]$dimension, 6L)
    desc <- chain$term_description$process_terms$gp_1$group_covariance
    expect_equal(names(desc$b), c("sigma_sq","phi","lambda"))
    expect_equal(unname(desc$b), unname(c(chain$sigma_sq_samples[60,2],chain$theta_samples[60,3:4])))
    r <- recover(chain, sub_sample = list(start = 3, thin = 5))
    nd <- data.frame(x = .6, y = 0, t = 2, g = c("b","a","b"))
    g <- chain$backend$graphs[[1]]
    expected <- matrix(0, length(r$recover_iter), 2)
    set.seed(1997)
    for(group in 1:2){
      nodes <- which(g$group_index == group)
      x <- g$coords[nodes,1]
      time <- g$coords[nodes,3]
      for(i in seq_along(r$recover_iter)){
        k <- r$recover_iter[i]
        v <- chain$sigma_sq_samples[k,group]
        phi <- chain$theta_samples[k,2*group-1]
        lambda <- chain$theta_samples[k,2*group]
        C <- v * exp(-phi*abs(outer(x,x,"-")) - lambda*abs(outer(time,time,"-")))
        cross <- v * exp(-phi*abs(x-.6) - lambda*abs(time-2))
        weight <- solve(C + diag(1e-10,length(x)),cross)
        expected[i,group] <- rnorm(1, sum(weight*r$w_samples_ordered$gp_1[i,nodes]),
                                    sqrt(v - sum(weight*cross)))
      }
    }
    set.seed(1997)
    p <- predict(r, nd)
    expect_equal(unname(p$mu_samples), expected[,c(2,1,2)], tolerance = 1e-10)
  }
})

test_that("new GP stands draw one parameter set per stand and posterior draw", {
  d <- data.frame(y = sin(1:6), x = rep(1:3,2), t = rep(c(2,3,1),2), g = rep(c("a","b"),each=3))
  form <- y ~ 0 + gp(x,t, by = g, cov_model = "sep_exp", cov_params = "separate")
  pr <- list(sigma_sq = ig(3,1), phi = uniform(.1,.5), by = list(
    a = list(phi = uniform(1,2)), b = list(phi = uniform(2,3))))
  fit <- function(pr) stLMM(form, d, priors = list(gp_1 = pr),
                            starting = list(gp_1 = list(lambda = fixed(.2))), n_samples = 60, verbose = FALSE)
  set.seed(18235)
  r <- recover(fit(pr), sub_sample = list(start=2,thin=3))
  nd <- data.frame(x = c(1,2,2,1,2), t = c(1,3,3,1,3), g = c("new","new","new","next","next"))
  expect_error(predict(r, nd), "allow_new_levels")
  path <- function(){
    n <- length(r$recover_iter)
    v <- 1/rgamma(n,3,rate=1)
    cor <- exp(-runif(n,.1,.5) - 2*.2)
    out <- matrix(0,n,2)
    for(i in seq_len(n)){
      noise <- rnorm(2,sd=sqrt(v[i]))
      out[i,] <- c(noise[1],cor[i]*noise[1]+sqrt(1-cor[i]^2)*noise[2])
    }
    out
  }
  set.seed(55)
  expected <- cbind(path()[,c(1,2,2)],path())
  set.seed(55)
  expect_equal(unname(predict(r,nd,joint=TRUE,allow_new_levels=TRUE)$mu_samples),expected,tolerance=1e-10)
  pr$phi <- NULL
  r <- recover(fit(pr))
  expect_error(predict(r,nd,allow_new_levels=TRUE),"new GP group new.*term-wide prior.*phi")
})

test_that("new GP correlations follow their supported prior families", {
  set.seed(1461)
  for(pr in list(gamma_dist(3,2,support=c(.2,1.1)), log_normal(.2,.7,support=c(2,3)),
                 beta_dist(2,4), gamma_dist(2,1,support=c(800,801)))){
    x <- prior_theta_draws(pr, 4000)
    b <- pr$support
    expect_true(all(is.finite(x) & x >= b[1] & x <= b[2]))
    p <- pr$parameters
    cdf <- switch(pr$family, gamma_dist=pgamma, log_normal=plnorm, beta_dist=pbeta)
    lower <- cdf(b[1],p[1],p[2]) < .5
    at <- function(q) cdf(q,p[1],p[2],lower.tail=lower,log.p=TRUE)
    a <- min(at(b))
    z <- max(at(b))
    u <- (exp(at(x)-z) - exp(a-z)) / (-expm1(a-z))
    expect_lt(abs(mean(u)-.5), .021)
    expect_lt(abs(var(u)-1/12), .006)
  }
})
