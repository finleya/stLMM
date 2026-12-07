test_that("overlapping coordinates are distinct sites in grouped NNGP", {
  d <- data.frame(z=1:5, x=c(0,0,1,2,3), y=0, stand=c("a","b","a","b","b"))
  b <- build_process_components(z ~ nngp(x,y,m=1,by=stand), d)
  g <- b$graphs[[1]]
  expect_identical(g$q, 5L)
  expect_equal(g$by_levels[g$group_index[b$process_terms[[1]]$map]], d$stand)
  counts <- tail(g$nnIndxLU,g$q)
  expect_equal(sum(counts == 0L), 2)
  expect_equal(rep(g$group_index,counts), g$group_index[g$nnIndx+1L])
})

test_that("NNGP graph orders and nearest predecessors agree with standalone stand graphs", {
  d <- data.frame(z=0, x=c(3,0,3,1,0,2,6,1,4,3), y=c(0,2,0,1,2,0,1,2,3,1),
                  g=c("a","b","b","b","b","a","a","c","b","a"))
  sites <- unique(d[c("g","x","y")])
  group <- factor(sites$g)
  for(search in c("fast", "brute")) for(ord in list("coord","default","maxmin","hilbert","random",rev(seq_len(nrow(sites))))){
    set.seed(3761)
    p <- suppressWarnings(build_process_components(z ~ nngp(x,y,by=g,m=2,ordering=ord), d, nngp_search=search))
    g <- p$graphs[[1]]
    expect_equal(unname(g$coords), unname(as.matrix(sites[c("x","y")])), ignore_attr=TRUE)
    expect_equal(g$by_levels[g$group_index[p$process_terms[[1]]$map]], d$g)
    expect_equal(g$coords_ord[p$process_terms[[1]]$map,], as.matrix(d[c("x","y")]), ignore_attr=TRUE)
    count <- tail(g$nnIndxLU,g$q)
    expect_identical(rep(g$group_index,count),g$group_index[g$nnIndx+1L])
    expect_identical(g$ord[g$ord_inv],seq_len(g$q))
    set.seed(3761)
    for(k in seq_along(levels(group))){
      rows <- which(group==levels(group)[k])
      nodes <- which(g$group_index==k)
      expect_equal(count[nodes],pmin(seq_along(rows)-1L,2L))
      if(length(rows)==1L) next
      local_order <- if(is.numeric(ord)) order(match(rows,ord)) else ord
      ref <- make_nngp_graph(as.matrix(sites[rows,c("x","y")]), min(2L,length(rows)-1L),
                             local_order, nngp_search=search)
      expect_equal(g$ord[nodes],rows[ref$ord])
      edges <- which(rep(g$group_index,count)==k)
      expect_equal(g$nnIndx[edges] - (nodes[1L]-1L),ref$nnIndx)
    }
  }
})

test_that("grouped NNGP graph reuse respects support and search settings", {
  d <- data.frame(z=sin(1:6), x=1:6, y=0, t=c(1,1,2,1,0,3), g=rep(1:2,3), h=rep(1:3,2))
  p <- build_process_components(z ~ nngp(x,y,t,by=g,m=1) +
    z:nngp(x,y,t,by=g,m=1,cov_params="shared",cov_model="matern") +
    nngp(x,y,t,by=h,m=1) + nngp(x,y,t,by=g,m=2) +
    nngp(x,y,t,by=g,m=1,cov_model="sep_exp") + nngp(x,y,t,by=g,m=1,cov_model="sep_exp",st_scale=2),d)
  expect_length(p$graphs,5)
  expect_identical(p$process_terms[[1]]$graph_id,p$process_terms[[2]]$graph_id)
  expect_error(build_process_components(z ~ nngp(x,by=g,cov_params="separate"),d),"shared")
  expect_error(build_process_components(z ~ nngp(x,cov_params="shared"),d),"requires by")
  expect_error(build_process_components(z ~ nngp(x,by=factor(g)),d),"column name")
  d$g[1] <- NA
  expect_error(build_process_components(z ~ nngp(x,by=g),d),"missing values")
})

test_that("grouped space-time NNGP predicts known, missing and unseen sites under all methods", {
  d <- data.frame(y=c(.5,-.9,.7,NA,.8,-.2), x=c(0,0,2,0,0,1),
                  t=c(1,1,3,5,1,2), stand=c("b","a","b","b","a","c"))
  set.seed(1368)
  expect_warning(f <- stLMM(y ~ 0 + nngp(x,t,by=stand,cov_model="sep_exp",m=10),d,
    starting=list(tau_sq=fixed(.3),nngp_1=list(sigma_sq=fixed(1.2),phi=fixed(.7),lambda=fixed(.2))),
    n_samples=1200,verbose=FALSE), "within stand")
  desc <- f$term_description$process_terms$nngp_1
  expect_equal(desc$cov_params,"shared")
  expect_equal(desc$diagnostics$zero_parent_nodes,3)
  r <- recover(f)
  nd <- data.frame(x=c(0,0,.4,.4,.8,.8,0,.4,0,1,0),t=c(1,1,1,1,2,2,1,2,1,2,5),
                   stand=c("b","a","b","a","b","b","newA","newA","newB","c","b"))
  expect_error(predict(r,nd), "new NNGP group.*allow_new_levels")
  expect_error(predict(r,subset(nd,select=-stand)),"NNGP grouping column")
  obs <- d[!is.na(d$y),]
  K <- function(a,b)
    1.2*exp(-.7*abs(outer(a$x,b$x,"-"))-.2*abs(outer(a$t,b$t,"-")))*outer(a$stand,b$stand,"==")
  cross <- K(nd,obs)
  W <- cross %*% solve(K(obs,obs)+diag(.3,nrow(obs)))
  mean <- drop(W %*% obs$y)
  target <- K(nd,nd)-W %*% t(cross)
  for(method in c("vecchia","full","none")){
    args <- list(object=r,newdata=nd,allow_new_levels=TRUE,joint=method!="none")
    if(method!="none") args$joint_method <- method
    set.seed(9638)
    draws <- suppressMessages(do.call(predict,args))$mu_samples
    expect_equal(unname(draws[,c(1,2,10,11)]),unname(r$w_samples$nngp_1[,c(1,2,5,4)]))
    expect_identical(draws[,5],draws[,6])
    expect_lt(max(abs(colMeans(draws)-mean)), .12)
    if(method=="none"){
      expect_lt(max(abs(apply(draws,2,var)-diag(target))), .16)
      expect_lt(abs(cov(draws[,7],draws[,8])), .12)
    } else expect_lt(max(abs(cov(draws)-target)), .16)
  }
})

test_that("sparse prediction selects stand-local neighbors in scaled space and time", {
  d <- data.frame(z = 1:6, x = c(0, 1, 3, 0, 2, 4), t = c(1, 4, 2, 1, 2, 5),
                  g = rep(c("b", "a"), each = 3))
  fit <- stLMM(z ~ 0 + nngp(x, t, by = g, m = 1, cov_model = "sep_exp"), d,
               starting = list(nngp_1 = list(sigma_sq = fixed(1), phi = fixed(.4), lambda = fixed(.3))),
               n_samples = 4, verbose = FALSE)
  r <- recover(fit)
  nd <- data.frame(x = c(.1, 1.5, 3.1, .1, 1.2, .1, 1.2), t = c(2, 1, 3, 2, 1, 2, 1),
                   g = c("a", "a", "b", "newB", "newB", "newA", "newA"))
  priority <- c(5, 7, 2, 3, 6, 1, 4)
  map_for <- function(data, method)
    build_existing_support_prediction_backend(r, data, st_scale = 3, joint_method = method,
      pred_m = 1L, pred_ordering = priority, allow_new_levels = TRUE)$process_maps[[1]]
  graph <- r$backend$graphs[[1]]
  for(method in c("none", "vecchia")){
    map <- map_for(nd, method)
    shuffled <- map_for(nd[rev(seq_len(nrow(nd))), ], method)
    expect_equal(map$nngp_blocks, shuffled$nngp_blocks, ignore_attr = TRUE)
    for(block in map$nngp_blocks){
      rows <- block$rows
      label <- as.character(map$new_group[rows[1]])
      fit_coords <- graph$coords_ord[block$nodes, , drop = FALSE]
      expect_equal(nrow(fit_coords), sum(d$g == label))
      expect_true(all(graph$by_levels[graph$group_index[block$nodes]] == label))
      if(method == "vecchia"){
        v <- block$vecchia
        expect_equal(v$ord, order(match(rows, priority)))
        coords <- v$coords_all
        for(i in seq_along(rows)){
          k <- nrow(fit_coords) + i
          expect_equal(v$neighbor_count[i], as.integer(k > 1))
          if(k == 1L) next
          prev <- seq_len(k - 1L)
          dist2 <- (coords[prev, 1] - coords[k, 1])^2 + 9 * (coords[prev, 2] - coords[k, 2])^2
          expect_equal(unname(dist2[v$neighbor_index[i, 1]]), min(dist2))
        }
      } else if(nrow(fit_coords)){
        for(i in seq_along(rows)){
          xy <- map$new_coords[rows[i], ]
          dist2 <- (fit_coords[, 1] - xy[1])^2 + 9 * (fit_coords[, 2] - xy[2])^2
          expect_equal(unname(dist2[block$neighbors[i, 1]]), unname(min(dist2)))
        }
      }
    }
  }
})

test_that("all-singleton fields support recovery, coefficient scaling and new-stand prediction", {
  d <- data.frame(y = c(.2, .7, 1), x = 0, g = letters[1:3], z = 1:3)
  form <- y ~ 0 + z:nngp(x, by = g, scale_by = power_scale(z, reference = 1))
  set.seed(613)
  fit <- stLMM(form, d, starting = list(nngp_1 = list(sigma_sq = fixed(1),
                phi = fixed(.5), scale_delta = fixed(1))), n_samples = 30L, verbose = FALSE)
  expect_length(fit$backend$graphs[[1]]$nnIndx, 0)
  nd <- d[c(3, 1, 2, 1, 1), ]
  nd$g[4:5] <- "new"
  nd$z[4:5] <- c(1, 2)
  r <- recover(fit, sub_sample = list(start = 2L, thin = 3L))
  for(method in c("none", "full", "vecchia")){
    p <- predict(r, nd, joint = method != "none", joint_method = if(method == "none") "full" else method,
                 allow_new_levels = TRUE)
    expected <- sweep(r$w_samples$nngp_1[, c(3, 1, 2)], 2, nd$z[1:3]^2, "*")
    expect_equal(unname(p$mu_samples[, 1:3]), unname(expected))
    expect_equal(p$mu_samples[, 5], 4 * p$mu_samples[, 4], ignore_attr = TRUE)
    expect_gt(var(p$mu_samples[, 4]), 0)
  }
})
