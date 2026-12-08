\name{stLMM-priors}
\alias{stLMM-priors}
\alias{stLMM_priors}
\alias{flat}
\alias{normal}
\alias{ig}
\alias{iw}
\alias{uniform}
\alias{log_normal}
\alias{gamma_dist}
\alias{half_normal}
\alias{half_t}
\alias{beta_dist}
\alias{fixed}
\title{Prior constructors for stLMM}
\usage{
flat()

normal(mean = 0, sd = 1)

ig(shape, scale)

iw(df, scale)

uniform(lower, upper)

log_normal(meanlog, sdlog, support = NULL)

gamma_dist(shape, rate, support = NULL)

half_normal(scale)

half_t(df, scale)

beta_dist(shape1, shape2)

fixed(value)
}
\arguments{
\item{mean, sd}{Mean and standard deviation for normal priors. Scalars are
recycled across fixed effects. Fixed-effect prior vectors must match the number
of fixed effects. A residual power exponent takes a scalar mean and SD.}
\item{shape, scale}{For \code{ig()}, positive inverse-gamma shape and scale
parameters. For \code{iw()}, a symmetric positive definite scale matrix. For \code{half_normal()}, positive standard-deviation scale.}
\item{lower, upper}{Finite support limits for \code{uniform()}.}
\item{meanlog, sdlog}{Mean and standard deviation on the log scale for
\code{log_normal()}; \code{sdlog} must be positive.}
\item{support}{Optional finite support \code{c(lower, upper)}. This is required
when \code{log_normal()} or \code{gamma_dist()} is used for a covariance theta
parameter.}
\item{rate}{Positive gamma rate parameter.}
\item{df}{Positive degrees of freedom for \code{half_t()}. For \code{iw()},
finite degrees of freedom strictly greater than \eqn{k-1}, where \eqn{k} is
the dimension of the scale matrix.}
\item{shape1, shape2}{Positive beta shape parameters.}
\item{value}{Finite numeric scalar value at which a covariance or variance
parameter should be fixed.}
}
\description{
Constructors for prior and fixed-parameter objects used by \code{\link{stLMM}}.
}
\details{
For negative-binomial size estimation, use
\code{priors = list(size = gamma_dist(shape, rate))} and leave \code{size = NULL}
in \code{stLMM()}. Shape and rate must be positive and finite. The prior is
on size, without a truncated \code{support}, and is not conjugate under the
log-mean parameterization. An adaptive Metropolis step updates log(size).
Supplying \code{size = value} or \code{size = fixed(value)} fixes size and
requires no size prior; \code{starting$size} is reserved for estimation.

Raw numeric vectors such as \code{c(2, 1)} are not accepted as priors. Use an
explicit constructor so the prior family and parameter support are clear.

\code{fixed(value)} marks a covariance or variance parameter as fixed at
\code{value}. It is used in \code{starting}, not \code{priors}. Internally this
sets the starting value and sets the corresponding Metropolis tuning value to
zero. Fixed parameters are omitted from Metropolis proposal blocks and do not
require priors. Their values still define the likelihood and latent-process
precision. If a fixed parameter also has an explicitly positive tuning value,
\code{stLMM()} errors.

A residual \code{\link{power_scale}} exponent takes an explicit
\code{priors$resid$delta = normal(mean, sd)} prior on its signed value.
For example, \code{normal(0, 0.5)} gives about 95 percent prior probability
that doubling the covariate multiplies the residual SD by a factor between
0.51 and 1.97. Use \code{starting$resid$delta = fixed(value)} to fix an
exponent. The baseline scale prior applies at the supplied reference.
An IID or structured process term uses \code{scale_delta} in its own control block, for
example \code{priors$gp_1$scale_delta}. A named exponent shared by components
uses one prior under \code{priors$scale}. For example, \code{share = "river"} uses
\code{priors$scale$river$delta}. Use the same path in \code{starting} or \code{tuning}.

For \code{\link{exp_scale}}, the signed slope is the change in log SD or
log amplitude per unit of the covariate. Set its normal prior or fixed
value using \code{slope} for a residual or shared coefficient and
\code{scale_slope} for an IID or structured term. For example,
\code{priors$gp_1$scale_slope = normal(0, 0.1)} gives about 95 percent prior
probability to a one-unit amplitude multiplier between 0.82 and 1.22.

For fixed effects, use \code{priors = list(beta = flat())} or
\code{priors = list(beta = normal(mean, sd))}. A flat beta prior
is the improper prior used by earlier versions of the sampler. A normal beta
prior is an independent Gaussian prior on the fixed-effect coefficients. The
Gaussian likelihood defaults to \code{flat()}; augmented non-Gaussian
likelihoods default to \code{normal(mean = 0, sd = 10)}.

The \code{_dist} suffix is used only where the natural constructor name would
conflict with an existing R function or a common model parameter name, as in
\code{gamma_dist()} and \code{beta_dist()}.

The inverse-gamma constructor uses the shape/scale parameterization
\deqn{
p(x \mid a, b) =
\frac{b^a}{\Gamma(a)} x^{-(a+1)} \exp\{-b/x\}, \quad x > 0,
}
where \code{shape = a} and \code{scale = b}. Thus the second argument to
\code{ig()} is a scale parameter for the inverse-gamma distribution, not a rate.

The inverse-Wishart constructor \code{iw(df, scale)} is used for iid
coefficient covariance matrices with \code{cov_model = "unstructured"} through
\code{priors = list(iid_1 = list(covariance = iw(df, scale)))}. For
\eqn{\nu = df} and \eqn{\Psi = scale}, its density is proportional to
\deqn{|\Sigma|^{-(\nu+k+1)/2}\exp\{-\mathrm{tr}(\Psi\Sigma^{-1})/2\}.}
Its mean is \eqn{\Psi/(\nu-k-1)} when \eqn{\nu>k+1}. Thus \code{scale}
is not generally the prior mean. Its mode is \eqn{\Psi/(\nu+k+1)}, used
as the default starting covariance. In dimension one, this prior equals
\code{ig(shape = df/2, scale = scale[1,1]/2)}. There is no default iid
covariance prior. An inverse-Wishart prior couples the prior distributions
of variances and correlations, so hyperparameters should be chosen with
regard to the supplied covariate scales.

For \code{iid(group, ~ 1 + x, cov_model = "independent")}, each coefficient
variance has an independent scalar variance prior. Specify
\code{priors = list(iid_1 = list(sigma_sq = ig(3, 1)))} to reuse the same
hyperparameters independently, or
\code{priors = list(iid_1 = list(sigma_sq = list("(Intercept)" = ig(3, 1), x = ig(4, 0.5))))}
for coefficient-specific hyperparameters. Different coefficients may use
different prior families, for example \code{x = half_t(3, 1)} in this list.
A named list must contain exactly
the coefficient names, including case. These independent variances remain
separate parameters even when their prior hyperparameters are identical.
An explicit variance prior is required; no IW covariance is sampled for this form.

For \code{iid(child, by = parent)}, the term prior applies to one shared
variance by default. With \code{cov_params = "separate"}, the term prior
applies independently to each parent. Override a parent's prior under its
observed label, for example
\code{list(iid_1 = list(sigma_sq = ig(3, 1), by = list(A = list(sigma_sq = ig(4, 2)))))}.
For correlated coefficients use \code{covariance = iw(df, scale)} at either
level. For independent coefficients a parent may override selected named
variances. If only parent-specific priors are supplied, they must cover every
fitted parameter. Prediction to an unseen parent with free parameters requires
applicable term-wide priors.

Grouped \code{ar1()}, \code{gp()} and \code{nngp()} terms use the same
term-wide and named group prior convention. For example, with separate
NNGP parameters, \code{priors$nngp_1$by$A$phi} overrides the decay
prior for the observed group named \code{"A"}. Prediction for an unseen
group uses the term-wide priors for its free parameters and retains globally
fixed values.

Other positive variance priors use the following parameterizations. The
\code{log_normal(meanlog, sdlog)} prior is the usual log-normal density with
\code{meanlog} and \code{sdlog} on \eqn{\log(x)}. The
\code{gamma_dist(shape, rate)} prior uses the gamma shape/rate density
\eqn{p(x) \propto x^{a-1}\exp\{-r x\}}. The \code{half_normal(scale)} and
\code{half_t(df, scale)} priors are specified on the standard deviation
\eqn{s = \sqrt{x}} and transformed internally to the variance scale by the
Jacobian \eqn{1/(2\sqrt{x})}. Up to normalizing constants, this gives
\eqn{p(x) \propto x^{-1/2}\exp\{-x/(2A^2)\}} for the half-normal and
\eqn{p(x) \propto x^{-1/2}\{1 + x/(\nu A^2)\}^{-(\nu+1)/2}} for the half-t.

\code{beta_dist(shape1, shape2)} uses the standard beta density
\eqn{p(x) \propto x^{a-1}(1-x)^{b-1}} on \eqn{0 < x < 1}.

Variance parameters, including \code{tau_sq} and process \code{sigma_sq}, are
strictly positive. Sampled residual, process, and scalar IID variances may use
\code{ig()}, \code{log_normal()}, \code{gamma_dist()}, \code{half_normal()}, or
\code{half_t()}. The half-normal and half-t priors are defined on the standard
deviation scale and transformed internally to the variance scale. These choices
also apply to independent coefficient-formula and parent-specific IID variances.
With separate IID effects, IG variances use conjugate Gibbs updates; other
scalar variance priors use Metropolis updates conditional on the IID coefficients.
Jointly collapsed IID effects use Metropolis updates for every variance prior.
Unstructured IID coefficient covariances use \code{iw()}, with Gibbs updates
when separate and Metropolis updates when collapsed. An explicit prior is
required for each IID variance or covariance under either strategy.

When \code{resid(model = "group", group = group)} is used, the grouped residual
variance priors are supplied through \code{priors$resid}. A single prior can
be recycled over groups, for example
\code{priors = list(resid = list(tau_sq = half_t(df = 3, scale = 1)))}.
Alternatively, \code{priors$resid} may be a named list with one prior for
each observed residual group.

Covariance theta parameters use a bounded-logit proposal transform. Therefore,
all theta priors must have finite support. Positive theta parameters such as
\code{phi}, \code{lambda}, \code{nu}, \code{a}, \code{c}, and Gneiting
\code{delta} when free may
use \code{uniform()}, \code{log_normal(..., support = c(lower, upper))}, or
\code{gamma_dist(..., support = c(lower, upper))}. Unit-interval theta
parameters such as mixture \code{alpha} and Gneiting \code{alpha},
\code{beta}, and \code{gamma} may use \code{uniform()} or \code{beta_dist()}.
Bounded AR1 parameters currently use \code{uniform()}.

For exponential covariance \eqn{\exp(-\phi h)}, the distance where correlation
equals 0.05 is approximately \eqn{-\log(0.05) / \phi}. This is often a useful
way to choose finite support for \code{phi} after coordinates have been scaled
or projected into meaningful units. For binomial and other weak-information
settings, spatial decay parameters can be weakly identified and may be
sensitive to the chosen support, neighbor size, and coordinate scale; inspect
trace plots and posterior mass near prior boundaries.
}
\value{
Prior constructors return objects of class \code{stLMM_prior} describing the
prior family, parameters, support, and scale used by \code{\link{stLMM}}.
\code{fixed()} returns an object of class \code{stLMM_fixed_parameter} marking
a covariance or variance parameter as fixed at the supplied numeric value.
}
\examples{
priors <- list(
  beta = normal(mean = 0, sd = 10),
  resid = list(tau_sq = ig(2, 0.1)),
  nngp_1 = list(
    sigma_sq = half_t(df = 4, scale = 1),
    phi = log_normal(log(5), 0.75, support = c(0.5, 20)),
    nu = uniform(0.1, 2)
  )
)

starting <- list(
  resid = list(tau_sq = fixed(0.5)),
  nngp_1 = list(sigma_sq = fixed(1), phi = fixed(3))
)
}
\seealso{\code{\link{stLMM}}, \code{\link{stLMM_terms}},
\code{\link{get_cor_models}}}
