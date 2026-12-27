# # [Fitting a generation time from transmission pairs](@id fitting-pairs)
#
# Transmission pairs give the time from infection of an infector to infection of their infectee.
# Two features of these data bias a naive fit.
# Event times are only known to the day, so each delay is interval censored.
# Follow-up ends before every infectee is found, so long delays are missing and the data are right truncated.
# CensoredDistributions scores each pair with both effects, and DistributionsInference fits the generation time.
#
# ## Simulating pairs
#
# We draw a primary time uniformly within the first day, add a generation time and keep only pairs observed before the end of follow-up.
# `upper` is the time from the start of the primary interval to the end of follow-up.

using CensoredDistributions, Distributions
using DistributionsInference: from_inference, to_turing, to_wren
using StableRNGs: StableRNG
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

truth = Gamma(2.5, 2.0)
rng = StableRNG(1)
pairs = NamedTuple{(:delay, :upper), Tuple{Int, Int}}[]
while length(pairs) < 500
    upper = rand(rng, 5:15)
    delay = floor(Int, rand(rng) + rand(rng, truth))
    delay < upper && push!(pairs, (delay = delay, upper = upper))
end

draw(
    data(DataFrame(pairs)) * mapping(:delay) * frequency();
    axis = (xlabel = "Delay (days)", ylabel = "Pairs")
)

# ## The pair likelihood
#
# A vector of `upper` bounds gives one censored and truncated law per pair.
# Its `logpdf` at the observed delays is the log-likelihood of all the pairs.

function pair_loglik(d, pairs)
    uppers = [p.upper for p in pairs]
    delays = [p.delay for p in pairs]
    dic = double_interval_censored(
        d, Uniform(0, 1); upper = uppers, interval = 1
    )
    return logpdf(dic, delays)
end

# ## Fitting
#
# `to_wren` builds a Wren model from a template distribution, the pairs and the likelihood.
# The template says which family to fit, and Wren's NUTS samples its parameters.

using Wren
using ForwardDiff: ForwardDiff
using ADTypes: AutoForwardDiff
using Random: Xoshiro

template = Gamma(2.0, 2.0)
model = to_wren(template, pairs; loglik = pair_loglik)
chain = Wren.nuts(Xoshiro(1), model, 200; adtype = AutoForwardDiff())

# `from_inference` reads the chain back as a generation time, here at the posterior mean.

from_inference(template, chain, mean)

# With `each = true` it gives one generation time per posterior draw.
# The band is their 90% interval, the solid line the posterior median and the dashed line the generation time used in the simulation.

ts = 0:0.1:20
posterior = from_inference(template, chain; each = true)
dens = [pdf(d, t) for t in ts, d in posterior]
band_df = DataFrame(
    t = ts,
    lower = [quantile(row, 0.05) for row in eachrow(dens)],
    median = [quantile(row, 0.5) for row in eachrow(dens)],
    upper = [quantile(row, 0.95) for row in eachrow(dens)],
    truth = pdf.(truth, ts)
)
draw(
    data(band_df) * (
        mapping(:t, :lower, :upper) * visual(Band, alpha = 0.3) +
            mapping(:t, :median) * visual(Lines, linewidth = 2) +
            mapping(:t, :truth) *
            visual(Lines, linestyle = :dash, color = :black)
    );
    axis = (xlabel = "Generation time (days)", ylabel = "Density")
)

# `to_turing` builds the same model for Turing.

# ## The serial interval the fit implies
# Onset data are more common than infection times, so the fitted generation time is often needed as a serial interval.
# `serial_interval` turns each posterior draw into one, for an incubation period taken as known.
# The band is their 90% interval, the solid line the posterior median and the dashed line the serial interval of the generation time used in the simulation.

using GenerationTime

incubation = LogNormal(1.6, 0.5)
si_ts = -10:0.1:25
si_dens = [
    pdf(serial_interval(d, incubation), t) for t in si_ts, d in posterior
]
si_df = DataFrame(
    t = si_ts,
    lower = [quantile(row, 0.05) for row in eachrow(si_dens)],
    median = [quantile(row, 0.5) for row in eachrow(si_dens)],
    upper = [quantile(row, 0.95) for row in eachrow(si_dens)],
    truth = pdf.(serial_interval(truth, incubation), si_ts)
)
draw(
    data(si_df) * (
        mapping(:t, :lower, :upper) * visual(Band, alpha = 0.3) +
            mapping(:t, :median) * visual(Lines, linewidth = 2) +
            mapping(:t, :truth) *
            visual(Lines, linestyle = :dash, color = :black)
    );
    axis = (xlabel = "Serial interval (days)", ylabel = "Density")
)

# The serial interval is wider than the generation time, and some of its mass is below zero, where the infectee shows symptoms first.
