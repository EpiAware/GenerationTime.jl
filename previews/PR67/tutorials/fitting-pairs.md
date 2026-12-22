# Fitting a generation time from transmission pairs

Transmission pairs give the time from infection of an infector to infection of their infectee. Two features of these data bias a naive fit. Event times are only known to the day, so each delay is interval censored. Follow-up ends before every infectee is found, so long delays are missing and the data are right truncated. CensoredDistributions scores each pair with both effects, and DistributionsInference fits the generation time.

## Simulating pairs

We draw a primary time uniformly within the first day, add a generation time and keep only pairs observed before the end of follow-up. `upper` is the time from the start of the primary interval to the end of follow-up.

```julia
using CensoredDistributions, Distributions
using DistributionsInference, Optim, Bijectors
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
first(pairs, 3)
```

```
3-element Vector{@NamedTuple{delay::Int64, upper::Int64}}:
 (delay = 7, upper = 8)
 (delay = 8, upper = 10)
 (delay = 1, upper = 13)
```

## The pair likelihood

A vector of `upper` bounds gives one censored and truncated law per pair. Its `logpdf` at the observed delays is the log-likelihood of all the pairs.

```julia
function pair_loglik(d, pairs)
    uppers = [p.upper for p in pairs]
    delays = [p.delay for p in pairs]
    dic = double_interval_censored(
        d, Uniform(0, 1); upper = uppers, interval = 1
    )
    return logpdf(dic, delays)
end

pair_loglik(truth, pairs)
```

```
-1067.2995802660337
```

## Fitting with censoring and truncation

`pair_loglik` is passed to DistributionsInference as `loglik`. `distribution_to_logdensity` builds the log density over the template's parameters, and `logdensity_to_objective` turns it into an objective on the unconstrained scale for Optim.

```julia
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
fit = fit_pairs(template, pairs, pair_loglik)
```

```
Gamma distribution
Parameters:
  α = 2.388473755922726
  θ = 2.1583209969190493
```

## Ignoring truncation

Scoring the same pairs without the follow-up bound treats the missing long delays as if they never happen.

```julia
function no_truncation(d, pairs)
    dic = double_interval_censored(d, Uniform(0, 1); interval = 1)
    return sum(p -> logpdf(dic, p.delay), pairs)
end

naive = fit_pairs(template, pairs, no_truncation)
```

```
Gamma distribution
Parameters:
  α = 2.869163757496122
  θ = 1.4827823030752543
```

The truncation-aware fit recovers the mean generation time. The naive fit underestimates it.

```julia
(truth = mean(truth), fit = mean(fit), naive = mean(naive))
```

```
(truth = 5.0, fit = 5.1550930579981245, naive = 4.254345244240151)
```

The naive fit puts too much weight on short delays, because the long delays it never sees are missing from the data.

```julia
ts = 0:0.1:20
fit_df = vcat(
    DataFrame(t = ts, density = pdf.(truth, ts), fit = "Truth"),
    DataFrame(t = ts, density = pdf.(fit, ts), fit = "With truncation"),
    DataFrame(t = ts, density = pdf.(naive, ts), fit = "Ignoring truncation")
)
draw(
    data(fit_df) *
        mapping(:t, :density, color = :fit, linestyle = :fit) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

## Sampling instead

The same template and `loglik` go to a probabilistic programming language. `distribution_to_wren` builds a Wren model, sampled with Wren's own NUTS, and `inference_to_distribution` reads the chain back onto the template. `distribution_to_turing` builds the equivalent Turing model in the same way.

```julia
using Wren
using Random: Xoshiro

model = distribution_to_wren(template, pairs; loglik = pair_loglik)
chain = Wren.nuts(Xoshiro(1), model, 200; adtype = AutoForwardDiff())
inference_to_distribution(template, chain, mean)
```

```
Gamma distribution
Parameters:
  α = 2.4101295094261626
  θ = 2.165215660121957
```

`each = true` gives one generation time per posterior draw. Their densities give a 90% credible band, which covers the truth. The band is the 90% interval, the solid line the posterior median and the dashed line the true GT.

```julia
posterior = inference_to_distribution(template, chain; each = true)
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
```
