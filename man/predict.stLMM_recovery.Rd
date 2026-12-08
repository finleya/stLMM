\name{predict.stLMM_recovery}
\alias{predict.stLMM}
\alias{predict.stLMM_chains}
\alias{predict.stLMM_recovery}
\alias{predict.stLMM_recovery_chains}
\title{Posterior prediction from recovered stLMM fits}
\usage{
\method{predict}{stLMM}(object, newdata = NULL, y_samples = FALSE,
  n_omp_threads = NULL, verbose = FALSE, sub_sample = list(start = 1L,
  thin = 1L), scale = c("response", "link"), allow_new_levels = FALSE, ...)

\method{predict}{stLMM_chains}(object, newdata = NULL, y_samples = FALSE,
  n_omp_threads = NULL, verbose = FALSE, sub_sample = list(start = 1L,
  thin = 1L), scale = c("response", "link"), allow_new_levels = FALSE, ...)

\method{predict}{stLMM_recovery}(object, newdata = NULL, y_samples = FALSE,
  joint = FALSE, joint_method = c("vecchia", "full"), pred_m = NULL,
  pred_ordering = "maxmin", st_scale = NULL,
  return_w_samples = TRUE, n_omp_threads = NULL, verbose = FALSE,
  sub_sample = list(start = 1L, thin = 1L), scale = c("response", "link"),
  allow_new_levels = FALSE, ...)

\method{predict}{stLMM_recovery_chains}(object, newdata = NULL,
  y_samples = FALSE, joint = FALSE, joint_method = c("vecchia", "full"),
  pred_m = NULL, pred_ordering = "maxmin", st_scale = NULL,
  return_w_samples = TRUE, n_omp_threads = NULL, verbose = FALSE,
  sub_sample = list(start = 1L, thin = 1L), scale = c("response", "link"),
  allow_new_levels = FALSE, ...)
}
\arguments{
\item{object}{An \code{stLMM} fit without structured process terms, an
augmented non-Gaussian process fit with saved in-chain process draws, a recovered object
returned by \code{recover()}, or the corresponding multi-chain object.}
\item{newdata}{Optional data frame. Variables used only in the response expression
are not required and are ignored if supplied, including missing response values.
Variables also used as prediction inputs, such as predictors or offsets, must
still be supplied with valid values. Grouped random-effect levels must already
exist in the fitted model support unless \code{allow_new_levels = TRUE}. For recovered process models, process
coordinates may be existing support locations or new AR1, GP, or NNGP nodes.
CAR and CAR-time prediction rows must use existing graph areas; CAR-time rows
must also use fitted time values.}
\item{y_samples}{Logical; if \code{TRUE}, also simulate observation-level
posterior predictive samples. Gaussian fits use the fitted residual variance.
For \code{\link{power_scale}} or \code{\link{exp_scale}} residuals, include the scale covariate in
\code{newdata} when requesting response draws. Mean predictions require that
covariate only if it also enters the mean model. Each scaled IID or structured term requires
its covariate for both mean and response predictions.
Binomial fits draw counts from the fitted probabilities and prediction trial
counts. Probit fits draw binary responses from the fitted probabilities.}
\item{allow_new_levels}{Logical, default \code{FALSE}. Unseen iid grouping
levels cause an error unless explicitly set to \code{TRUE}. When enabled,
new group coefficients are sampled jointly from the zero-mean normal
population distribution using each retained posterior variance or covariance
draw. One vector is sampled per distinct new group per draw and reused across
its rows; known groups keep their fitted draws. This uncertainty is included
in \code{mu_samples}, even when \code{y_samples = FALSE}. Missing group
labels still error. For iid terms with \code{by}, a new parent uses
the shared covariance or a parent-specific draw from its term-wide prior under
\code{cov_params = "separate"}. For grouped \code{ar1()}, this option permits a stationary trajectory for an
unseen group using the shared posterior parameters or, in separate mode,
the applicable term-wide priors and fixed values.
For grouped \code{gp()} and \code{nngp()}, a new group draws an independent field. Shared mode
uses the retained posterior covariance draw. Separate mode draws a variance
and kernel parameters independently from the term-wide priors for each new
group and posterior iteration, respecting globally fixed values. All sites in
that group use the same parameter draw. When only fitted-group overrides
supply a free parameter's prior, predicting a new group requires a term-wide
prior for that parameter.
The new field has zero conditional mean and retains its process uncertainty.
The option does not permit new fixed-effect factor levels,
new residual-variance groups, or unsupported structured process locations.}
\item{joint}{Logical; for new GP or NNGP nodes, whether to draw unique new
nodes with cross-location dependence. The default \code{FALSE} simulates
unique new nodes independently conditional on the fitted support or
fitted-support neighbors and is recommended when only marginal prediction
summaries are needed. For dense \code{gp()} terms, \code{joint = TRUE} uses
the exact dense GP conditional covariance among unique new nodes.}
\item{joint_method}{Method used for NNGP terms when \code{joint = TRUE}.
\code{"vecchia"} is the default and orders the unique new prediction nodes,
then simulates them sequentially from a Vecchia/NNGP-style history containing
all fitted support nodes plus previously simulated prediction nodes. This is
usually more efficient for moderate and large prediction sets. \code{"full"}
keeps the historical dense behavior: fitted-support neighbors are used for
each new node and the new-node residual covariance is drawn from a dense
matrix. This can be useful for small prediction sets. Dense \code{gp()} terms
ignore \code{joint_method} and use exact joint Gaussian conditioning when
\code{joint = TRUE}.}
\item{pred_m}{Optional positive integer neighbor count for
\code{joint_method = "vecchia"}. The default \code{NULL} uses the fitted
NNGP term's \code{m}. Each node uses up to \code{pred_m} available history
nodes from its own group. The first node in an unseen group has an empty history.}
\item{pred_ordering}{Ordering for unique new prediction nodes under
\code{joint_method = "vecchia"}. May be one of the NNGP ordering options
\code{"coord"}, \code{"default"}, \code{"maxmin"}, \code{"hilbert"},
\code{"random"}, or a numeric permutation of the unique new prediction nodes.
For grouped NNGP, indices enumerate new sites by fitted group order followed
by unseen groups sorted by label, then by coordinates within group. A
permutation sets the relative order within each group.
For space-time NNGP terms, \code{"hilbert"} is currently rejected because the
implemented Hilbert ordering is two-dimensional.}
\item{st_scale}{\code{NULL}, a positive scalar, or a named positive vector/list
by process term. For space-time NNGP new-node prediction, \code{NULL} inherits
the \code{st_scale} stored on the fitted NNGP graph, falling back to \code{1}
for older objects. A supplied value overrides the fitted scale. The final
coordinate is multiplied by \code{st_scale} before prediction ordering and
nearest-neighbor ranking. This is not automatic standardization: spatial
coordinates are left on their original scale and the time coordinate is left on
its original scale except for this single multiplier during graph construction.
The covariance calculation still uses the original coordinates. Non-default
\code{st_scale} values are valid only for space-time NNGP terms.}
\item{return_w_samples}{Logical; for recovered process prediction, whether to
return raw latent process samples for each process term in \code{w_samples}.
The default \code{TRUE} is useful for diagnostics and process maps. Set to
\code{FALSE} for large prediction problems when memory use matters. For
covariate-scaled process terms, returned values are the raw latent process
draws, not the covariate-multiplied row-level contribution.}
\item{n_omp_threads}{Optional positive integer number of OpenMP threads for
threaded prediction kernels. The default \code{NULL} uses the thread count
stored in the fitted or recovered object. This affects threaded NNGP
prediction neighbor searches and compiled NNGP prediction simulation kernels;
R-level dense joint GP and dense joint NNGP prediction are not OpenMP-threaded.}
\item{verbose}{Logical; if \code{TRUE}, print phase-level prediction progress
messages. Progress is reported from R before and after major prediction phases
rather than from individual OpenMP worker threads.}
\item{sub_sample}{A list with optional integer entries \code{start} and
\code{thin}. For \code{predict.stLMM()} without process terms, these select
posterior draw indices. For augmented non-Gaussian process fits with saved process draws,
and for \code{predict.stLMM_recovery()}, these select saved or recovered draw
indices through \code{object$recover_iter}.}
\item{scale}{For \code{family = "binomial"}, return fitted probabilities on
the \code{"response"} scale or the linear predictor on the \code{"link"} scale.
For \code{family = "probit"}, return fitted probabilities on the
\code{"response"} scale or the probit linear predictor on the \code{"link"}
scale.
For \code{family = "negative_binomial"}, return fitted mean counts on the
\code{"response"} scale or the log mean on the \code{"link"} scale. For
Gaussian models these scales are identical.}
\item{...}{Currently unused.}
}
\description{
Returns posterior samples for the mean response at fitted rows or at
\code{newdata} rows. For binomial and probit models, the default mean response is the
posterior fitted probability. For negative-binomial models, the default mean
response is the posterior fitted mean count.
}
\details{
Prediction always represents the model as fit. Prediction-time dropping of
model components is not supported. New grouped random-effect levels require
\code{allow_new_levels = TRUE}, subject to the parent-group rules below.
Gaussian fits with \code{collapse_iid = TRUE} require \code{recover()} before
prediction, including IID-only models. Recovered IID and structured effects are
paired with parameter draws through \code{recover_iter}.

By default, prediction uses the OpenMP thread count stored in the fitted or
recovered object. Use \code{n_omp_threads} to override that value for a
prediction call without refitting or re-running \code{recover()}. Because the
long-running prediction kernels can be OpenMP threaded, \code{verbose = TRUE}
reports progress at the R phase level rather than printing from worker threads.

With \code{newdata = NULL}, prediction returns fitted-row posterior mean
samples for the original data rows. With \code{newdata}, fixed-effect and iid
random-effect design matrices are rebuilt from the fitted formula metadata.
Fixed-effect prediction retains fitted factor levels, contrasts, and the basis
information supplied by prediction-aware functions such as \code{poly()} and
\code{splines::ns()}. These bases are not refitted to the prediction rows.
For other data-dependent transformations, compute the transformed covariates
explicitly and apply the same transformation to fitting and prediction data.
If the fitted formula contains \code{offset()}, the same offset expression is
evaluated in \code{newdata} and added to the prediction linear predictor.
For \code{gp(x, y, by = group)}, \code{nngp(x, y, by = group)} and their
space-time forms, include the column named in \code{by} along with the
coordinates in \code{newdata}. A new site in a fitted group conditions on
that group's recovered field. Only an unseen group requires
\code{allow_new_levels = TRUE} for these terms. With \code{joint = TRUE},
new sites in the same group are simulated together. With \code{joint = FALSE},
distinct new sites are drawn from their individual conditional marginals.
Repeated rows for the same group and site reuse one draw.

New AR1, GP, and NNGP process nodes are supported. Repeated prediction rows
sharing a new process node reuse the same simulated latent draw within a
posterior sample. At new integer times, AR1 states are drawn jointly conditional
on the recovered states and covariance parameters at that iteration. Times
between fitted states use both endpoints. Times outside the fitted support
use the elapsed lag from the nearest endpoint. Adding another prediction time
preserves the marginal distribution at each original time. The joint option
controls the spatial GP and NNGP simulation methods. With \code{ar1(time, by = group)},
each path conditions on the recovered states of its own group. In a new
group the first requested state is drawn from the stationary distribution
and subsequent states follow the elapsed-time transitions. Request all
times for a given path together in one prediction call.
With \code{cov_params = "separate"}, an existing group uses its own posterior
variance and correlation. For a new group, each free parameter needs a
term-wide prior. One parameter pair is drawn per new group and posterior
iteration and used at all its requested times. Globally fixed parameters
retain their specified values.

For new iid groups, sampling is performed on the linear predictor scale
before any inverse-link transformation. This is posterior prediction for new
groups, rather than setting their effects to zero. New groups are independent
conditional on each posterior covariance draw. Calls made separately simulate
new effects independently; put all rows requiring shared new-group effects
in the same prediction call.

For \code{iid(child, by = parent)} and coefficient-formula variants,
\code{newdata} must contain both grouping variables. Children are matched
by their parent-child pair. Repeated rows for a new pair share one draw;
identical child labels in different parents receive distinct effects. With
separate covariances, each unseen parent receives one covariance draw per
posterior iteration from the term-wide prior, shared by its new children.
Globally fixed parameters retain their specified values. Prediction reports
the parent and parameter if a required term-wide prior is missing.

When \code{return_w_samples = TRUE}, recovered-process prediction objects also
contain \code{w_samples}, a named list with one matrix per process term. Each
matrix has posterior draws in rows and prediction rows in columns, aligned with
\code{mu_samples}. These are raw latent process values on the prediction rows.
For spatially varying coefficient terms, \code{w_samples} does not include the
covariate scaling used when adding the process contribution to
\code{mu_samples}.

For \code{family = "binomial"}, prediction first constructs posterior samples
of the linear predictor and then applies the inverse-logit transform when
\code{scale = "response"}. If \code{y_samples = TRUE}, prediction simulates
binomial counts. With \code{newdata = NULL}, the fitted trial counts are used.
With \code{newdata}, a column named \code{trials} is used when present;
otherwise prediction defaults to one trial per row.

For \code{family = "probit"}, prediction first constructs posterior samples
of the linear predictor and then applies the standard-normal cdf when
\code{scale = "response"}. If \code{y_samples = TRUE}, prediction simulates
binary responses with those fitted probabilities.

For \code{family = "negative_binomial"}, prediction first constructs posterior
samples of the log mean and then exponentiates them when
\code{scale = "response"}. If \code{y_samples = TRUE}, prediction simulates
negative-binomial counts using the fitted size. For estimated size, each
response draw uses the corresponding posterior \code{size_samples} value,
aligned by original iteration after thinning and process recovery. Fixed-size
fits use their supplied scalar. Mean counts remain \eqn{\exp(\eta)}.

For dense \code{gp()} terms, \code{joint = FALSE} draws each unique new node
from its marginal conditional distribution given the fitted support. With
\code{joint = TRUE}, unique new GP nodes are drawn jointly from the exact
conditional Gaussian distribution using the dense covariance among prediction
nodes and fitted nodes. This is appropriate for small prediction sets and is
dense in the number of unique new GP nodes.

For grouped NNGP, all three prediction methods operate within each group.
Coincident coordinates in distinct groups are distinct nodes. In an unseen
group, marginal prediction draws each unique site independently conditional
on the parameters, dense joint prediction draws from the kernel covariance
on the requested sites, and Vecchia joint prediction conditions each site on
up to \code{pred_m} earlier requested sites in the same group.

For NNGP terms, \code{joint = FALSE} uses the independent new-node prediction
approach based on nearest fitted-support neighbors, following the conditional
NNGP prediction machinery described by Finley et al. (2019). Each unique new
node is simulated independently conditional on its fitted-support neighbors.

With the default \code{joint = TRUE, joint_method = "vecchia"}, unique new
NNGP nodes are ordered by \code{pred_ordering}. Neighbors for each ordered
prediction node are chosen from the combined history made of all fitted
support nodes and earlier prediction nodes in that ordering. The prediction
draw is then generated sequentially, so simulated earlier prediction nodes can
enter the conditional mean of later prediction nodes. This avoids a dense
new-node covariance matrix and is usually the more scalable joint prediction
method. This option follows the observed-prediction ordering idea and
latent-first full-conditioning construction described by Katzfuss et al.
(2020, Sects. 3.1, 4.2, and 4.3.4), adapted to the package workflow in which
fitted latent process draws are saved or recovered first and prediction nodes
are then simulated sequentially conditional on those draws. The method is
ordering dependent, as in other Vecchia/NNGP approximations.

With \code{joint = TRUE, joint_method = "full"}, nearest neighbors are still
chosen only from the fitted support, but unique new NNGP nodes are drawn
jointly from a dense residual covariance. This can be useful for small
prediction sets but can require substantial memory for larger prediction sets.

The independent, dense-joint, and Vecchia-joint approaches should have similar
posterior means and medians for each prediction location when the neighbor
sets are adequate. They differ mainly in the cross-location dependence of the
simulated prediction draws.

For space-time NNGP prediction, \code{st_scale} controls the search geometry
used to order new nodes and choose nearest neighbors. The search distance is
equivalent to Euclidean distance after replacing the final coordinate by
\code{st_scale * time}. Thus \code{st_scale = 1} uses the coordinates as
supplied, while \code{st_scale = s} treats one unit of the final coordinate as
\code{s} spatial-coordinate units for graph construction. Larger values make
temporal separation matter more and tend to choose neighbors closer in time;
smaller values make temporal separation matter less. This choice does not
change the covariance parameters or covariance evaluations once the neighbors
have been selected.
}
\references{
Finley, A. O., Datta, A., Cook, B. D., Morton, D. C., Andersen, H. E.,
and Banerjee, S. (2019). Efficient Algorithms for Bayesian Nearest Neighbor
Gaussian Processes. \emph{Journal of Computational and Graphical Statistics},
28(2), 401--414. \doi{10.1080/10618600.2018.1537924}.

Katzfuss, M., Guinness, J., Gong, W., and Zilber, D. (2020). Vecchia
Approximations of Gaussian-Process Predictions. \emph{Journal of Agricultural,
Biological and Environmental Statistics}, 25(3), 383--414.
\doi{10.1007/s13253-020-00401-7}.
}
\value{
An object of class \code{stLMM_prediction}, a list with \code{mu_samples},
optional \code{y_samples}, optional \code{w_samples}, \code{draw_index}, and
metadata. Binomial prediction objects also include \code{scale}. For
multi-chain input, the returned object has class
\code{stLMM_prediction_chains} and contains \code{chains}, a list of ordinary
\code{stLMM_prediction} objects. The \code{sub_sample} rule is applied within
each chain.
}
\examples{
set.seed(1)
dat <- data.frame(
  y = rnorm(8),
  x = rnorm(8),
  time = seq_len(8)
)

fit <- stLMM(
  y ~ x + ar1(time),
  data = dat,
  n_samples = 8,
  priors = list(
    resid = list(tau_sq = ig(2, 1)),
    ar1_1 = list(sigma_sq = ig(2, 1), phi = uniform(-0.8, 0.8))
  ),
  warmup = FALSE,
  verbose = FALSE
)
rec <- recover(fit)
pred_fit <- predict(rec)
newdat <- data.frame(x = c(-0.5, 0.5), time = c(9, 10))
pred_new <- predict(rec, newdata = newdat, y_samples = TRUE)
summary(pred_new)
}
\seealso{\code{\link{recover}}, \code{\link[stats]{fitted}},
\code{\link{summary.stLMM_prediction}}}
