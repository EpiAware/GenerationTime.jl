# # [Fitting a generation time from transmission pairs](@id fitting-pairs)
#
# Transmission pairs give the time from infection of an infector to
# infection of their infectee.
# Two features of these data bias a naive fit.
# Event times are only known to the day, so each delay is interval censored.
# Follow-up ends before every infectee is found, so long delays are missing
# and the data are right truncated.
# `pairs_loglik` scores each pair with both effects through
# CensoredDistributions.
#
# ## Simulating pairs
#
# We draw a primary time uniformly within the first day, add a generation
# time and keep only pairs observed before the end of follow-up.

using GenerationTime, CensoredDistributions, Distributions
using DistributionsInference, Optim, Bijectors
using StableRNGs: StableRNG

truth = Gamma(2.5, 2.0)
rng = StableRNG(1)
pairs = NamedTuple{(:delay, :upper), Tuple{Int, Int}}[]
while length(pairs) < 500
    upper = rand(rng, 5:15)
    delay = floor(Int, rand(rng) + rand(rng, truth))
    delay < upper && push!(pairs, (delay = delay, upper = upper))
end
first(pairs, 3)

# ## Fitting with censoring and truncation
#
# `pairs_loglik` is passed to DistributionsInference as `loglik`.
# `distribution_to_logdensity` builds the log density over the template's
# parameters, and `logdensity_to_objective` turns it into an objective on the
# unconstrained scale for Optim.

using ForwardDiff: ForwardDiff
using ADTypes: AutoForwardDiff

function fit_pairs(template, pairs, loglik)
    prob = distribution_to_logdensity(template, pairs; loglik)
    z0 = zeros(DistributionsInference.flat_dimension(template))
    res = Optim.optimize(
        logdensity_to_objective(prob), z0, LBFGS();
        autodiff = AutoForwardDiff()
    )
    return objective_to_distribution(prob, Optim.minimizer(res))
end

template = Gamma(2.0, 2.0)
fit = fit_pairs(template, pairs, pairs_loglik(; interval = 1))

# ## Ignoring truncation
#
# Scoring the same pairs without the follow-up bound treats the missing long
# delays as if they never happen.

no_truncation = (d, ps) -> sum(
    p -> logpdf(double_interval_censored(d; interval = 1), p.delay), ps
)
naive = fit_pairs(template, pairs, no_truncation)

# The truncation-aware fit recovers the mean generation time; the naive fit
# underestimates it.

(truth = mean(truth), fit = mean(fit), naive = mean(naive))

# ## Sampling instead
#
# The same template and `loglik` go to a probabilistic programming language.
# `distribution_to_wren` builds a Wren model, sampled with Wren's own NUTS,
# and `inference_to_distribution` reads the chain back onto the template.
# `distribution_to_turing` builds the equivalent Turing model in the same way.

using Wren
using Random: Xoshiro

model = distribution_to_wren(
    template, pairs; loglik = pairs_loglik(; interval = 1)
)
chain = Wren.nuts(Xoshiro(1), model, 200; adtype = AutoForwardDiff())
inference_to_distribution(template, chain, mean)
