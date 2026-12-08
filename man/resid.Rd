\name{resid}
\alias{resid}
\alias{power_scale}
\alias{exp_scale}
\title{Residual variance formula term}
\usage{
resid(model = c("tau_sq", "constant", "fixed", "group", "scaled"), group,
  variance, vhat, n = NULL, prior = c("default", "ig", "shannon"),
  method, shape = 4, center = c("mean", "mode"), shrinkage = 10,
  kappa_log_prior = c(mean = 0, sd = 1), tau0_sq_log_prior = NULL,
  starting = NULL, tuning = 0.1, scale_by = NULL)

power_scale(x, reference, share = NULL)
exp_scale(x, reference, share = NULL)
}
\arguments{
\item{model}{Residual variance model. \code{"tau_sq"} and \code{"constant"}
estimate one global Gaussian residual variance. \code{"fixed"} uses fixed
row-specific variances. \code{"group"} estimates one residual variance per
group. \code{"scaled"} estimates a low-dimensional scaling model for supplied
row-specific variances.}
\item{group}{Grouping variable for sampled group-specific residual variances.}
\item{scale_by}{Optional \code{power_scale()} or \code{exp_scale()} specification
for the Gaussian \code{"tau_sq"} model. Supplying \code{group}, \code{variance}
or \code{vhat} together with \code{scale_by} is an error.}
\item{x}{Bare name of a numeric data column containing finite values for rows
that require a residual SD. Power scaling requires positive values.}
\item{reference}{Required finite covariate value in the units of
\code{x}, positive for power scaling. The residual variance at this value is \code{tau_sq}.}
\item{share}{Optional name for one coefficient used by multiple components. Components
with the same name must specify the same scale function, covariate and reference. Supply its
prior once. For example, with \code{share = "river"}, use \code{priors = list(scale = list(river = list(delta = normal(0, 0.5))))}.
Use the same location in \code{starting} or \code{tuning}. Omitting \code{share}
gives each component its own coefficient. See \link{stLMM-terms}.}
\item{variance}{Numeric vector or expression evaluated in the model data giving
one residual variance per row. This is used by \code{model = "fixed"},
\code{model = "group"} with direct-estimate-informed priors, and
\code{model = "scaled"}. Variances for observed response rows must be finite
and positive. Missing response rows may have missing variances because they do
not enter the likelihood.}
\item{vhat}{Alias for \code{variance}, useful when the supplied variances are
direct-estimate variances. For grouped direct-estimate-informed residual
variances, this is supplied per row and must be constant within group for
observed rows.}
\item{n}{Optional effective sample size. For \code{prior = "shannon"}, this is
group-level. For \code{model = "scaled"}, this is row-level and controls
shrinkage toward a common residual scale.}
\item{prior}{Prior construction for \code{model = "group"} when
\code{variance} is supplied. \code{"ig"} uses a constant-shape inverse-gamma
prior centered on the supplied variance. \code{"shannon"} uses the
effective-sample-size construction described below.}
\item{method}{Alias for \code{prior}; retained only to make the argument name
read naturally when comparing constant-shape and Shannon-style constructions.}
\item{shape}{Inverse-gamma shape for \code{prior = "ig"}.}
\item{center}{Whether the constant-shape inverse-gamma prior mean or mode is
centered on \code{variance}.}
\item{shrinkage}{Positive constant controlling how quickly the sample-size
aware scaled model trusts \code{variance}. The weight is
\code{n / (n + shrinkage)}.}
\item{kappa_log_prior}{Mean and standard deviation of the normal prior on
\code{log(kappa)}.}
\item{tau0_sq_log_prior}{Optional mean and standard deviation of the normal
prior on \code{log(tau0_sq)} for the sample-size aware scaled model. If
omitted, the prior is centered on the median observed \code{variance}.}
\item{starting}{Optional starting values for residual variance parameters used
by the grouped direct-estimate-informed and scaled models. For
\code{model = "group"} without \code{variance}, supply starting values through
\code{starting = list(resid = list(tau_sq = value))} in \code{\link{stLMM}}.}
\item{tuning}{Initial log-scale Metropolis proposal scale for sampled residual
variance parameters.}
}
\description{
Defines the Gaussian residual variance model as part of an \code{\link{stLMM}}
formula. Omitting the term is equivalent to writing \code{resid()} or
\code{resid(model = "tau_sq")}: one global residual variance \code{tau_sq} is
estimated.
}
\details{
\code{resid()} is an \code{stLMM} formula term, not the usual fitted-model
\code{resid()} or \code{residuals()} extractor. Only one \code{resid()} term
is allowed, and it cannot be used in interactions. The formula term selects
the residual variance model; corresponding priors, starting values, and tuning
values are supplied through the \code{resid} block in \code{priors},
\code{starting}, and \code{tuning}. Gaussian residual variance models are not
used with augmented non-Gaussian likelihoods such as
\code{family = "binomial"}, \code{family = "probit"}, or
\code{family = "negative_binomial"}.

\code{resid(model = "tau_sq")} estimates one scalar residual variance. Use
\code{priors = list(resid = list(tau_sq = ig(shape, scale)))} or
\code{priors = list(resid = list(tau_sq = half_t(df, scale)))} to place a
prior on this variance model.

With \code{resid(scale_by = power_scale(x, reference))}, the residual SD
is \eqn{\tau (x / x_{\rm ref})^\delta}. To estimate the exponent, supply
\code{priors = list(resid = list(delta = normal(mean, sd)))}. A numeric
\code{starting$resid$delta} initializes the chain. The default start is the
prior mean. \code{tuning$resid$delta} sets the initial proposal SD on the
exponent scale. To specify a known exponent use
\code{starting = list(resid = list(delta = fixed(value)))}. The exponent can
be positive, negative, or zero. Doubling \code{x} multiplies the SD by
\eqn{2^\delta}. Choose a reference at which the baseline scale prior is
meaningful. Response prediction uses the fitted reference and requires the
covariate for the prediction rows. When estimating both the exponent and the
baseline variance, the covariate must vary among observed responses. With a
fixed baseline, at least one observed covariate must differ from the reference.
For a private residual power the fitted object stores exponent draws in
\code{fit$samples$scale[, "resid_delta"]}. A shared power appears once, under
\code{shared_river_delta} when \code{share = "river"}.
\code{fit$term_description$global$residual$scale_by} records the column name,
reference, and either the parameter name or the fixed exponent.

With \code{resid(scale_by = exp_scale(x, reference))}, the residual SD
is \eqn{\tau \exp[b(x - x_{\rm ref})]}. A one-unit increase in \code{x}
multiplies SD by \eqn{\exp(b)}. Set \code{priors$resid$slope = normal(mean, sd)}
to estimate \eqn{b}, or \code{starting$resid$slope = fixed(value)} to fix it.
A numeric starting value initializes an estimated slope. Tuning uses the same
parameter name. A private slope is stored in \code{fit$samples$scale[, "resid_slope"]}.
A shared slope uses a control such as \code{priors$scale$sensor$slope} and a
single posterior column \code{shared_sensor_slope}. Both curves are normalized
to one at the reference. Their residual variance functions correspond to
\code{nlme::varPower} (positive covariates) and \code{nlme::varExp}.

\code{resid(model = "fixed", variance = vhat)} uses observed-row precision
\code{obs_precision_i = 1 / vhat_i}. When this model is used, \code{tau_sq} is
not sampled. Prediction of new response draws with \code{y_samples = TRUE}
requires residual variance information for the prediction rows.

\code{resid(model = "group", group = g)} estimates one residual variance per
group. Priors are supplied through \code{priors$resid}; use
\code{priors = list(resid = list(tau_sq = ig(shape, scale)))} to apply one
prior to all groups, or supply a named list with one prior per group. Starting
values and tuning values are supplied through
\code{starting$resid$tau_sq} and \code{tuning$resid$tau_sq}; scalars are
recycled over groups and named vectors or lists may be used when
group-specific values are needed. Values marked with \code{\link{fixed}} are
held fixed, assigned zero tuning, and do not require residual group priors.

\code{resid(model = "group", group = g, variance = vhat, prior = "ig")}
also estimates one residual variance per group, but constructs inverse-gamma
priors from externally supplied group-level variance information. For
\code{prior = "ig"}, \code{shape} is the inverse-gamma shape and the scale is
chosen so either the prior mean or prior mode equals \code{vhat}. With
\code{prior = "shannon"}, the prior is
\code{IG(n / 2, (n - 1) * vhat / 2)} and requires \code{n > 1}; larger
\code{n} gives a more concentrated prior around the supplied direct-estimate
variance. Starting values for this direct-estimate-informed grouped model are
supplied with the \code{starting} argument inside \code{resid(...)}.

\code{resid(model = "scaled", variance = vhat)} estimates a low-dimensional
multiplier for direct-estimate variances. Without \code{n}, the model is
\code{tau_i^2 = kappa * vhat_i}. With \code{n}, the model uses
\code{log(tau_i^2) = log(kappa) + w_i log(vhat_i) + (1 - w_i) log(tau0_sq)}
where \code{w_i = n_i / (n_i + shrinkage)}. The positive parameters
\code{kappa} and \code{tau0_sq} are sampled on the log scale, so zero or
negative residual variances are not possible. Starting values for these
parameters are supplied with the \code{starting} argument inside
\code{resid(...)}.
}
\value{
\code{power_scale()} and \code{exp_scale()} return a specification containing
the covariate column, reference and optional shared name for \code{resid()},
an IID term or a structured process.

An object of class \code{stLMM_residual} that encodes the residual variance
model selected by the formula term. The object is intended for use inside
\code{\link{stLMM}} formulas and stores the residual model type plus the
user-supplied grouping, variance, starting-value, and tuning information needed
when the model frame is built.
}
\examples{
area <- rep(letters[1:3], each = 2)
vhat <- rep(c(0.2, 0.4, 0.6), each = 2)
n_eff <- rep(c(10, 20, 30), each = 2)

resid()
resid(scale_by = power_scale(duration, reference = 10))
resid(scale_by = exp_scale(temperature, reference = 0))
resid(model = "fixed", variance = vhat)
resid(model = "group", group = area)
resid(model = "group", group = area, variance = vhat, prior = "ig", shape = 6)
resid(model = "scaled", variance = vhat, n = n_eff)
}
\seealso{\code{\link{stLMM}}, \code{\link{predict.stLMM_recovery}}}
