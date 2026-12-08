\name{stLMM-terms}
\alias{stLMM-terms}
\alias{stLMM_terms}
\alias{iid}
\alias{nngp}
\alias{gp}
\alias{ar1}
\alias{car}
\alias{car_time}
\alias{dagar}
\alias{dagar_time}
\title{stLMM formula terms}
\description{
Formula-term constructors recognized by \code{\link{stLMM}}.
}
\details{
The symbols documented here are package-native model terms used inside an
\code{stLMM()} formula. They are not exported as ordinary R functions to call
outside a model formula.

In formulas such as \code{ar1(time, by = group)}, replace \code{time}
and \code{group} with column names from your data. For example, repeated
measurements on individual trees might use \code{ar1(year, by = tree_id)}.
}

\section{IID grouped random effects}{
\code{iid(group)} adds an iid Gaussian random intercept for each retained
level of \code{group}. It contributes one column per retained group level to
the explicit random-effect design matrix \code{Z}. Without \code{by}, unused
factor levels are retained and have coefficient draws even without data rows;
character or numeric groups use the levels represented in the data.

\code{x:iid(group)} adds an iid Gaussian group-varying slope for the numeric
covariate \code{x}. It contributes one column per retained group level, with
row entries scaled by \code{x}.

\code{iid(group) + x:iid(group)} creates two separate scalar iid random-effect
terms with separate variance parameters, typically named \code{iid_1} and
\code{iid_2}. This is not a correlated intercept/slope block.

\code{iid(group, coefficients = ~ 1 + x1 + x2, cov_model = "unstructured")}
adds a jointly Gaussian coefficient vector per group, with a shared
unstructured covariance matrix. The coefficient formula can be the second
positional argument, as in \code{iid(group, ~ 1 + x)}. Use \code{~ 0 + x}
to omit the intercept. Coefficient formulas accept additive numeric
covariates with simple names; factor covariates, transformations, interactions,
and nesting shorthand inside the coefficient formula are not supported.
Covariates are used as supplied, without automatic centering or scaling.
For every iid slope form, a covariate may be a finite numeric vector or a
one-column numeric matrix, such as the result of \code{scale(x)}. Its values
are used as one covariate. Multi-column matrices are not accepted, including
during prediction.

Each unstructured coefficient-formula term requires an explicit prior such as
\code{priors = list(iid_1 = list(covariance = iw(df = 4, scale = diag(2))))}.
Separate iid terms are independent in the prior and have separate variance or
covariance parameters. Multiple grouping factors can be crossed. For nested
groups, create a globally unique child identifier, for example
\code{interaction(parent, child, drop = TRUE)}, and use separate parent and
child iid terms. Child effects share one covariance across parents.

\code{iid(group, ~ 1 + x, cov_model = "independent")} specifies independent
intercept and slope coefficients with separate variances. With matching priors,
it represents the same model as \code{iid(group) + x:iid(group)} and uses the
same scalar iid sampling and prediction routines. The default for coefficient
formulas remains \code{cov_model = "unstructured"}.

For independent coefficients, supply
\code{priors = list(iid_1 = list(sigma_sq = ig(shape, scale)))} to use the same
IG hyperparameters independently for every coefficient variance, or provide a
named list such as
\code{priors = list(iid_1 = list(sigma_sq = list("(Intercept)" = ig(3, 1), x = ig(4, 0.5))))}.
Names must match all coefficient names exactly, including case; their order
does not matter. A shared prior does not impose a shared variance. Starting
variances under \code{starting$iid_1$sigma_sq} may be one positive number or a
coefficient-named numeric vector or list. Variance priors may be \code{ig()},
\code{log_normal()}, \code{gamma_dist()}, \code{half_normal()}, or \code{half_t()},
with different families allowed for different coefficients. Under the default
separate IID strategy, IG variances use Gibbs updates and other scalar variances
use conditional Metropolis updates. With \code{collapse_iid = TRUE}, all use
Metropolis updates. Matching \code{tuning$iid_1$sigma_sq} controls apply to the
variances updated by Metropolis.
Output names identify each coefficient, for example
\code{iid_1[coefficient="x"]_sigma_sq}, while controls and combined-summary
selection use the original formula term name \code{iid_1}.

Use \code{iid(child, by = parent)} for a distinct intercept for each observed
parent--child pair. Child labels may repeat across parents. By default the
child intercepts share one variance across parents. With
\code{iid(child, ~ 1 + x, by = parent)}, each pair has its own intercept
and slope drawn from a common covariance matrix. Use \code{cov_params = "separate"}
for a distinct variance or covariance matrix per parent. Both modes also
apply to varying slopes such as \code{x:iid(child, by = parent)}.
Add \code{iid(parent)} to include parent-level intercepts.

\code{cov_model = "independent"} gives each coefficient its own variance.
\code{cov_params} determines whether that variance is shared across parents.
Controls use the formula term name (e.g. \code{iid_1}). In separate mode,
\code{priors$iid_1$by$A$sigma_sq} overrides the variance prior for parent
\code{"A"}. Its draws are named \code{iid_1[parent="A"]_sigma_sq} when
the grouping column is named \code{parent}. Represented pairs include rows
with missing responses.

IID coefficients enter the predictor through \code{Z alpha}.
The \code{collapse_iid} argument to \code{\link{stLMM}} selects separate or
jointly collapsed updates for all IID terms without changing their formula or
prior interpretation. Gaussian fits with \code{collapse_iid = TRUE} require
\code{\link{recover}} to draw IID and any structured coefficients jointly,
including IID-only fits. Separate IID sampling and augmented non-Gaussian fits
retain IID coefficients during fitting. Prediction uses fitted coefficient
draws for existing grouping levels. New levels error unless
\code{allow_new_levels = TRUE}, which samples their coefficients from each
posterior variance or covariance draw. Repeated rows in the same new group
share one coefficient vector within each posterior draw.
For \code{by} terms, new children in an existing parent use that parent's
covariance. A new parent uses the shared posterior covariance or, in separate
mode, a covariance drawn from the term-wide prior at each iteration.
A globally fixed covariance applies to new parents as well.
}

\section{Covariate-scaled IID terms}{
In a Gaussian model, \code{iid(group, ~ 1 + z, scale_by = power_scale(x, reference = 10))}
gives the contribution \eqn{(x_i/10)^\delta (b_{0j} + z_i b_{1j})} for a row
in group \eqn{j}. At \code{x = 10}, the intercept and slope have the covariance
specified by the IID term. The same multiplier applies to every coefficient in
that formula. Scalar intercepts, external slopes, independent coefficients,
and \code{by} terms support this argument. For example,
\code{iid(child, by = parent, scale_by = power_scale(x, 10))}
uses one baseline child variance and one exponent across parents. Adding
\code{cov_params = "separate"} gives each parent its own baseline variance.
When estimating all baseline variances, variation in \code{x} within at least
one informative block is needed to identify a private exponent.

Use \code{priors$iid_1$scale_delta} for a normal prior or
\code{starting$iid_1$scale_delta = fixed(value)} for a known exponent.
A private draw appears in \code{fit$samples$scale[, "iid_1_scale_delta"]}.
Use the same \code{share} name, column and reference to tie powers across
IID terms, structured processes or the Gaussian residual. Include the
scale covariate for fitted rows and in \code{newdata}. Prediction for a new
group samples one coefficient vector per draw and applies the multiplier at
each prediction row.

With \code{exp_scale(x, reference = x0)}, the IID row multiplier is
\eqn{\exp[b(x_i-x_0)]}. Use \code{scale_slope} in the IID control block.
Both separate and collapsed IID sampling support the two scale functions.
}

\section{Structured latent process terms}{
\code{ar1(index)} adds a stationary discrete-time AR1 process. Supply finite
whole-number times in the units of one step, such as calendar years, days,
or visit numbers. Repeated rows at the same time share a latent state.
Missing intermediate times contribute their elapsed lag to the correlation.
Use \code{ar1(time, by = group)} for one trajectory per group. By default
the trajectories are independent conditional on a shared stationary variance
and lag-one correlation. Each group has its own integer time grid. Repeated
observations in the same group at the same time share one latent state.
Use \code{cov_params = "separate"} to estimate a stationary variance and
lag-one correlation for each group. Set term-wide priors under
\code{priors$ar1_1}. For example,
\code{list(sigma_sq = ig(3, 1), phi = uniform(-.9, .9),
by = list(A = list(phi = uniform(.1, .8))))} gives group \code{"A"}
its own correlation prior. Each free parameter requires a prior applicable
to its group. Term-wide \code{fixed()} values apply to every group.
Separate draws use names such as \code{ar1_1[group="A"]_phi}.
With \code{metropolis = "by_term"}, all free covariance parameters of this
term are proposed together. Include both \code{ar1(time)} and
\code{ar1(time, by = group)} to model a common time effect and
group-specific temporal deviations.

\code{gp(coord1, coord2, ..., cov_model = "exp")} adds a dense Gaussian
process over unique coordinate rows. Spatial covariance models include
\code{cov_model = "exp"} with parameter \code{phi} and
\code{cov_model = "matern"} with parameters \code{phi} and \code{nu}.

Use \code{gp(x, y, by = group)} for independent Gaussian fields conditional
on one shared process variance and one shared set of correlation parameters
(\code{cov_params = "shared"}). Coincident coordinates share a latent value
within a group. The same coordinates in different groups index distinct
latent values. For example,
\code{gp(x, y, time, by = group, cov_model = "sep_exp")} uses spatial
distance in \code{x, y} and elapsed time in the final column. The spatial
and temporal decay parameters are shared across groups by default.
With \code{cov_model = "exp"}, all supplied coordinates enter one Euclidean distance.

With \code{cov_params = "separate"}, each group has its own process variance
and full set of kernel parameters. For a separable space-time GP these are
\code{sigma_sq}, \code{phi} and \code{lambda}. Supply priors under the formula
term name. For example, \code{priors = list(gp_1 = list(sigma_sq = ig(3, 1),
phi = uniform(0.1, 2), lambda = uniform(0.1, 1),
by = list(A = list(lambda = uniform(0.2, 0.5)))))} overrides the temporal
decay prior for group \code{"A"}. Other groups use the term-wide priors
independently. Term-wide \code{fixed()} values apply to every group.
Separate draws use names such as \code{gp_1[group="A"]_lambda}.
With \code{metropolis = "by_term"}, the term's free covariance parameters
are proposed together.

\code{nngp(coord1, coord2, ..., m = 15, ordering = "coord",
st_scale = 1, cov_model = "exp")} adds a nearest-neighbor Gaussian process over
unique coordinate rows. Supported \code{ordering} values are \code{"coord"},
\code{"default"}, \code{"maxmin"}, \code{"hilbert"}, \code{"random"}, or a
numeric permutation. The \code{"maxmin"} ordering can be very slow for large
numbers of unique coordinate rows because it uses an exact iterative
max-min construction. The \code{"hilbert"} ordering uses only the first two
coordinate columns to rank nodes; covariance distances still use all coordinate
columns according to the selected \code{cov_model}. For space-time covariance
models, \code{"hilbert"} is currently rejected because the implemented Hilbert
ordering is two-dimensional.
Space-time covariance models include \code{cov_model = "sep_exp"},
\code{"multi_res_sep_exp"}, and \code{"gneiting"}.

\code{nngp(x, y, by = group)} fits one nearest-neighbor field per group.
By default the fields are independent conditional on a shared variance and
shared kernel parameters (\code{cov_params = "shared"}). This also applies
to space-time terms such as \code{nngp(x, y, time, by = group, cov_model = "sep_exp")}.
Each combination of group and coordinates indexes one latent value.
Ordering and neighbor selection take place within each group. Each site uses
up to \code{m} earlier sites in its group. The first site in each group has
no predecessors. For a numeric ordering, number the
distinct combinations of group and coordinates in order of first appearance
and supply their permutation. Each group retains its relative order in that
permutation. Recovered \code{w_samples} use the original order of first appearance.

Use \code{nngp(x, y, by = group, cov_params = "separate")} to estimate a
variance and full set of kernel parameters for each group. As for grouped
\code{gp()}, priors under the term name apply independently to each group.
A named entry such as \code{by = list(A = list(...))} overrides individual
priors for group \code{"A"}. Its spatial decay draws are named
\code{nngp_1[group="A"]_phi} when the grouping column is named \code{group}.
With \code{metropolis = "by_term"}, all free covariance parameters of this
NNGP term belong to one proposal block.

\code{car(area_id, graph = g, car_model = "proper")} adds a CAR latent
process over areal nodes defined by \code{g}, where \code{g} is produced by
\code{\link{car_graph}}.
Rows with the same \code{area_id} share a latent process node. Areas in the
graph that do not have observed responses remain in the latent support and can
be recovered when they are represented by rows with missing response values.
Prediction is implemented for existing graph areas. New CAR areas currently
error. For polygon inputs, \code{car_graph()} can optionally add auditable
nearest-neighbor bridge edges for disconnected island components.
\code{car_model = "proper"} uses the package's original degree-scaled proper
CAR precision. \code{car_model = "leroux"} uses the Leroux CAR precision, which
bridges iid area effects and intrinsic-CAR smoothing.

\code{dagar(area_id, graph = g, ordering = "coord")} adds an ordered directed
acyclic graph autoregressive (DAGAR) latent process over the areal nodes in
\code{g}. The same \code{\link{car_graph}} object used by \code{car()} supplies
the undirected adjacency graph; \code{ordering} orients each adjacency edge
from the earlier area to the later area. Supported orderings are
\code{"coord"}, \code{"default"}, \code{"maxmin"}, \code{"hilbert"},
\code{"random"}, or a numeric permutation. Coordinate-based orderings require
an \code{sf}-based graph; for adjacency-matrix graphs, \code{"coord"} and
\code{"default"} use the supplied row order. Prediction is implemented for
existing graph areas. New DAGAR areas currently error.

\code{car_time(area_id, time, graph = g, time_model = "ar1",
car_model = "proper")} adds a separable CAR-by-time latent process over the
full Cartesian product of graph areas and sorted unique fitted time values.
The latent support is stacked
location-major, so all time points for the first area come first. The current
precision is \code{sigma_sq^-1 * (Q_space \%x\% Q_time)}, with one variance
term for the whole space-time process. The default temporal model is
\code{time_model = "ar1"}, which uses adjacency in the sorted fitted time
support. \code{time_model = "exp"} uses
\code{Corr(t_i, t_j) = exp(-lambda * abs(t_i - t_j))}; fitted time values must
be numeric and finite. New prediction rows must use existing areas and existing
fitted time values.

\code{dagar_time(area_id, time, graph = g, ordering = "coord",
time_model = "ar1")} adds a separable DAGAR-by-time latent process over the
full product of ordered DAGAR graph areas and sorted unique fitted time values.
The undirected graph supplied by \code{g} is first oriented by \code{ordering}
as in \code{dagar()}, and the resulting ordered DAGAR spatial precision is
crossed with the temporal precision. The latent support is stacked
ordered-area-major, so all time points for the first ordered area come first.
The user-facing recovered samples are returned in the original graph-area order
crossed with fitted time order. The default temporal model is
\code{time_model = "ar1"}. \code{time_model = "exp"} uses
\code{Corr(t_i, t_j) = exp(-lambda * abs(t_i - t_j))}; fitted time values must
be numeric and finite. New prediction rows must use existing graph areas and
existing fitted time values.

For space-time covariance models, coordinate order matters and the final
coordinate is treated as time. For example,
\code{nngp(lon, lat, time, cov_model = "sep_exp")} is not equivalent to
\code{nngp(time, lon, lat, cov_model = "sep_exp")}.

For space-time NNGP terms, \code{st_scale} controls only the search geometry
used to order nodes and choose nearest neighbors. The search distance is
equivalent to Euclidean distance after replacing the final coordinate by
\code{st_scale * time}. Thus \code{st_scale = 1} uses the coordinates as
supplied, while \code{st_scale = s} treats one unit of the final coordinate as
\code{s} spatial-coordinate units for graph construction. The original
coordinates are still stored on the fitted graph and used for covariance
evaluation, so \code{st_scale} does not change covariance parameter
interpretation or prior calibration. Prediction from recovered NNGP fits
inherits the fitted graph's \code{st_scale} by default and can override it via
\code{\link{predict.stLMM_recovery}}.

Process terms can be covariate-scaled with the same colon convention used for
spatially varying coefficients, for example \code{x:nngp(lon, lat)} or
\code{x:ar1(day)}.
\code{x:car(area_id, graph = g)} is the CAR spatially varying coefficient
form.
\code{x:car_time(area_id, time, graph = g)} is the CAR-time spatial-temporal
varying coefficient form.
\code{x:dagar_time(area_id, time, graph = g)} is the DAGAR-time
spatial-temporal varying coefficient form.

Structured process terms are collapsed during parameter updates. Gaussian
process fits use \code{\link{recover}} after fitting to draw latent process
samples before using process contributions in \code{\link[stats]{fitted}} or
\code{\link{predict.stLMM_recovery}}. Augmented non-Gaussian process fits
save in-chain process draws by default as
\code{save_process = list(start = 1, thin = 1)}. Polya-Gamma models use these
draws for logit/count augmentation, probit models use them for Albert-Chib
latent-normal augmentation, and \code{\link{recover}} selects from those draws.
}

\section{Covariate-dependent process amplitude}{
In Gaussian models, \code{gp()}, \code{nngp()}, \code{ar1()}, \code{car()},
\code{dagar()}, \code{car_time()} and \code{dagar_time()} accept
\code{scale_by = power_scale(x, reference = x0)} or
\code{scale_by = exp_scale(x, reference = x0)}. At row \eqn{i} the
process contribution is multiplied by \eqn{(x_i/x_0)^\delta} or
\eqn{\exp[b(x_i-x_0)]}, respectively.
The multiplier is one at the reference, including for a varying coefficient
whose signed loading also multiplies the process. Repeated observations can
have different amplitudes at the same latent node. The latent correlation
and graph are those of the chosen process.

Supply a scalar normal prior, for example
\code{priors = list(gp_1 = list(scale_delta = normal(0, 0.5)))} along with
the other process priors. Use \code{starting$gp_1$scale_delta = fixed(value)}
for a known exponent. A private GP exponent appears in \code{fit$samples$scale}
as \code{gp_1_scale_delta}. In Gneiting covariance models, \code{delta}
controls the covariance function and \code{scale_delta} controls amplitude.

To tie a GP and residual exponent, construct
\code{sc <- power_scale(distance, reference = 10, share = "river")} and use
\code{gp(s, scale_by = sc) + resid(scale_by = sc)} in the formula. Give
\code{priors$scale$river$delta} one normal prior. Both terms use the same
\code{shared_river_delta} draw and retain their own baseline variances.
An exponential slope uses \code{scale_slope} in a term's controls and draws
such as \code{gp_1_scale_slope}. Use \code{slope} in the shared control block
to share an exponential slope across terms with the same covariate and
reference. New rows require finite covariates, positive for power scaling. Recovered latent draws and \code{predict(..., return_w_samples = TRUE)}
report the underlying process. Fitted and predicted means include the multiplier.
}

\section{Covariance functions}{
Dense GP and NNGP terms use the process variance \code{sigma_sq} and the
theta parameters named by \code{\link{get_cor_models}}.

For \code{cov_model = "exp"}, with spatial distance \eqn{h},
\deqn{
C(h) = \sigma^2 \exp(-\phi h).
}

For \code{cov_model = "matern"},
\deqn{
C(h) =
\sigma^2
\frac{(\phi h)^\nu}{2^{\nu - 1}\Gamma(\nu)}
K_\nu(\phi h),
}
where \eqn{K_\nu(\cdot)} is the modified Bessel function of the second kind.

For \code{cov_model = "sep_exp"}, with spatial distance \eqn{h} and temporal
distance \eqn{u},
\deqn{
C(h, u) = \sigma^2 \exp(-\phi h)\exp(-\lambda u).
}

For \code{cov_model = "multi_res_sep_exp"},
\deqn{
C(h, u) =
\sigma^2\left[
\alpha \exp(-\phi_1 h)\exp(-\lambda_1 u) +
(1 - \alpha)\exp(-\phi_2 h)\exp(-\lambda_2 u)
\right].
}
This two-scale separable covariance follows the spatial-temporal forest
inventory model used by May and Finley (2025).

For \code{cov_model = "gneiting"},
\deqn{
C(h, u) =
\sigma^2
(1 + a |u|^{2\alpha})^{-(\delta + d/2)}
\exp\left\{
-\frac{c h^{2\gamma}}{(1 + a |u|^{2\alpha})^{\beta\gamma}}
\right\}.
}
Here \eqn{h} is Euclidean spatial distance, \eqn{u} is temporal distance, and
\eqn{d} is the number of spatial coordinate columns before the final time
coordinate. This is Gneiting (2002, equation 12). Parameter supports are
\eqn{a > 0}, \eqn{c > 0}, \eqn{0 < \alpha \le 1},
\eqn{0 \le \beta \le 1}, \eqn{0 < \gamma \le 1}, and
\eqn{\delta \ge 0}. Free parameters use the strict interior of these supports
where needed by the Metropolis transformation; boundary values such as
\code{beta = fixed(0)}, \code{alpha = fixed(1)}, \code{gamma = fixed(1)}, or
\code{delta = fixed(0)} can be fixed explicitly.

The covariance used by Datta et al. (2016, equation 6.1) is recovered in two
spatial dimensions by setting \code{alpha = fixed(1)},
\code{gamma = fixed(0.5)}, \code{delta = fixed(0)}, and using \code{beta} as
Datta's interaction parameter. A conservative starting point is to estimate
\code{a}, \code{c}, and optionally \code{beta}, while fixing \code{alpha},
\code{gamma}, and \code{delta}.

For \code{ar1(index)}, the covariance between states at integer times
\eqn{t} and \eqn{u} is \eqn{\sigma^2\phi^{|t-u|}}, where \eqn{\sigma^2}
is the stationary process variance and \eqn{-1 < \phi < 1}. For example,
observations in 2020 and 2022 have correlation \eqn{\phi^2}. Fitting
integrates over skipped states without requiring extra data rows.

For \code{car(area, graph = g)}, the proper CAR precision is
\deqn{
Q = \sigma^{-2}(D - \rho G),
}
where \eqn{G} is the binary adjacency matrix stored by \code{car_graph()} and
\eqn{D} is the diagonal degree matrix. The graph is not stored as a
row-standardized matrix; rather, this degree-scaled precision is equivalent to
a CAR conditional specification whose mean uses the neighbor average,
\deqn{
E(w_i \mid w_{-i}) = \frac{\rho}{d_i}\sum_{j \sim i} w_j,
}
with conditional variance \eqn{\sigma^2/d_i}. The current implementation
restricts \eqn{\rho} to \eqn{(0,1)}.

For \code{car(area, graph = g, car_model = "leroux")}, the Leroux CAR
precision is
\deqn{
Q = \sigma^{-2}\{(1-\rho)I + \rho(D - G)\}.
}
This model has the same graph input and parameter names as the proper CAR
model. As \eqn{\rho} approaches zero, the prior approaches iid area effects
with variance \eqn{\sigma^2}; as \eqn{\rho} approaches one, it approaches an
intrinsic-CAR smoothing structure. The implementation keeps \eqn{\rho} strictly
inside \eqn{(0,1)}.

For \code{dagar(area, graph = g)}, let \eqn{\pi} be the ordering of the graph
areas and let
\deqn{
N_\pi(i) = \{j : i \sim j,\ \pi^{-1}(j) < \pi^{-1}(i)\}
}
be the directed parent set for area \eqn{i}. Let \eqn{n_\pi(i)=|N_\pi(i)|}.
The ordered DAGAR conditional specification is
\deqn{
w_i \mid w_{<i,\pi}
\sim
N\left(
\frac{\rho}{1 + \{n_\pi(i)-1\}\rho^2}
\sum_{j \in N_\pi(i)} w_j,\,
\frac{1 + \{n_\pi(i)-1\}\rho^2}{1-\rho^2}
\right),
}
where the second normal argument is precision. Nodes with no directed parents
have conditional mean zero. In stLMM scale convention,
\deqn{
Q = \sigma^{-2} L_\pi' F_\pi L_\pi,
}
where \eqn{L_\pi} is unit lower triangular and \eqn{F_\pi} contains the
conditional precisions. The ordering is part of the model specification, not a
CHOLMOD or display-only ordering. This is the ordered spatial DAGAR model of
Datta, Banerjee, Hodges, and Gao (2019).

For \code{car_time(area, time, graph = g)}, the separable precision is
\deqn{
Q = \sigma^{-2}\{Q_{\mathrm{space}}(\rho) \otimes Q_{\mathrm{time}}\}.
}
\code{car_model} selects whether \code{Q_space} is the proper CAR precision
\eqn{D - \rho G} or the Leroux precision \eqn{(1-\rho)I + \rho(D-G)}.
With \code{time_model = "ar1"}, \code{Q_time} is the ordered-support AR1
precision with parameter \code{phi}. With \code{time_model = "exp"}, the
temporal correlation is
\deqn{
\mathrm{Cor}(w_t, w_{t'}) = \exp(-\lambda |t - t'|),
}
represented internally through its Markov precision on sorted numeric fitted
time values.

For \code{dagar_time(area, time, graph = g)}, the separable precision is
\deqn{
Q = \sigma^{-2}\{Q_{\mathrm{dagar}}(\rho) \otimes Q_{\mathrm{time}}\}.
}
\code{Q_dagar} is the scale-free ordered DAGAR precision defined above, after
orienting graph edges by \code{ordering}. \code{Q_time} is the same AR1 or
exponential-time Markov precision used by \code{car_time()}. The log
determinant is evaluated by the Kronecker identity,
\deqn{
\log|Q| = -ST\log(\sigma^2) +
T\log|Q_{\mathrm{dagar}}(\rho)| +
S\log|Q_{\mathrm{time}}|,
}
where \eqn{S} is the number of graph areas and \eqn{T} is the number of fitted
time values.
}

\section{Controls and priors}{
Term-specific covariance controls use generated names such as \code{iid_1},
\code{ar1_1}, \code{gp_1}, \code{nngp_1}, \code{car_1}, \code{dagar_1},
\code{car_time_1}, and \code{dagar_time_1}. The names are assigned by term
type in formula order.

Scalar IID variances accept \code{ig()}, \code{log_normal()}, \code{gamma_dist()},
\code{half_normal()}, or \code{half_t()}; an explicit prior is required.
The half-normal and half-t priors are on the standard deviation scale.
For example:
\preformatted{
priors = list(iid_1 = list(sigma_sq = ig(shape, scale)))
}

Process terms require a process variance prior plus finite-support priors for
their theta parameters, for example:
\preformatted{
priors = list(
  nngp_1 = list(
    sigma_sq = ig(shape, scale),
    phi = uniform(lower, upper)
  )
)
}

CAR terms use a process variance prior and CAR \code{rho} bounds:
\preformatted{
priors = list(
  car_1 = list(
    sigma_sq = ig(shape, scale),
    rho = uniform(lower, upper)
  )
)
}

DAGAR terms use the same process variance and \code{rho} prior structure:
\preformatted{
priors = list(
  dagar_1 = list(
    sigma_sq = ig(shape, scale),
    rho = uniform(lower, upper)
  )
)
}

CAR-time terms use one process variance, spatial CAR \code{rho}, and a temporal
parameter. For \code{time_model = "ar1"}, the temporal parameter is AR1
\code{phi}:
\preformatted{
priors = list(
  car_time_1 = list(
    sigma_sq = ig(shape, scale),
    rho = uniform(lower, upper),
    phi = uniform(lower, upper)
  )
)
}
For \code{time_model = "exp"}, replace \code{phi} with positive temporal decay
\code{lambda}.

DAGAR-time terms use the same process variance, ordered-DAGAR \code{rho}, and
temporal parameter structure:
\preformatted{
priors = list(
  dagar_time_1 = list(
    sigma_sq = ig(shape, scale),
    rho = uniform(lower, upper),
    phi = uniform(lower, upper)
  )
)
}
For \code{time_model = "exp"}, replace \code{phi} with positive temporal decay
\code{lambda}.

Use \code{\link{get_cor_models}} to inspect supported \code{cov_model} values
and their correlation parameter names.
}
\references{
Gneiting, T. (2002). Nonseparable, stationary covariance functions for
space-time data. \emph{Journal of the American Statistical Association},
97(458), 590--600. doi:10.1198/016214502760047113.

May, P. B. and Finley, A. O. (2025). Spatial-temporal prediction of forest
attributes using latent Gaussian models and inventory data.
\emph{Spatial Statistics}, 69, 100917. doi:10.1016/j.spasta.2025.100917.
}
\examples{
adj <- matrix(
  c(
    0, 1, 0,
    1, 0, 1,
    0, 1, 0
  ),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(c("a", "b", "c"), c("a", "b", "c"))
)
g <- car_graph(adj)

set.seed(1)
dat <- data.frame(
  y = rnorm(3),
  x = rnorm(3),
  area = c("a", "b", "c")
)

fit <- stLMM(
  y ~ x + car(area, graph = g),
  data = dat,
  priors = list(
    resid = list(tau_sq = ig(2, 1)),
    car_1 = list(sigma_sq = ig(2, 1), rho = uniform(0.05, 0.95))
  ),
  n_samples = 8,
  warmup = FALSE,
  verbose = FALSE
)
rec <- recover(fit)
stats::fitted(rec)
}
\seealso{
\code{\link{stLMM}}, \code{\link{recover}}, \code{\link[stats]{fitted}},
\code{\link{predict.stLMM_recovery}}, \code{\link{get_cor_models}},
\code{\link{stLMM_priors}}
}
