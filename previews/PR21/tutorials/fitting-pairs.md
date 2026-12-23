# Fitting a generation time from transmission pairs

Transmission pairs give the time from infection of an infector to infection of their infectee. Two features of these data bias a naive fit. Event times are only known to the day, so each delay is interval censored. Follow-up ends before every infectee is found, so long delays are missing and the data are right truncated. CensoredDistributions scores each pair with both effects, and DistributionsInference fits the generation time.

## Simulating pairs

We draw a primary time uniformly within the first day, add a generation time and keep only pairs observed before the end of follow-up. `upper` is the time from the start of the primary interval to the end of follow-up.

```julia
using CensoredDistributions, Distributions
using DistributionsInference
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
```

```
pair_loglik (generic function with 1 method)
```

## Fitting

`distribution_to_wren` builds a Wren model from a template distribution, the pairs and the likelihood. The template says which family to fit, and Wren's NUTS samples its parameters.

```julia
using Wren
using ForwardDiff: ForwardDiff
using ADTypes: AutoForwardDiff
using Random: Xoshiro

template = Gamma(2.0, 2.0)
model = distribution_to_wren(template, pairs; loglik = pair_loglik)
chain = Wren.nuts(Xoshiro(1), model, 200; adtype = AutoForwardDiff())
```

```
╭─FlexiChain (200 iterations, 1 chain) ────────────────────────────────────────╮
│ ↓ iter  = 1:200                                                              │
│ → chain = 1:1                                                                │
│                                                                              │
│ Parameters (1) ── VarNames.VarName                                           │
│  @NamedTuple{alpha::Float64, theta::Floa…  θ                                 │
│                                                                              │
│ Extras (10)                                                                  │
│  Float64                       step_size, acceptance_rate, log_density       │
│                                logprior, loglikelihood, logjoint             │
│  Int64                         tree_depth                                    │
│  Bool                          is_divergent, is_max_depth                    │
│  Distributions.Gamma{Float64}  return_value                                  │
╰──────────────────────────────────────────────────────────────────────────────╯
```

`inference_to_distribution` reads the chain back as a generation time, here at the posterior mean.

```julia
inference_to_distribution(template, chain, mean)
```

```
Gamma distribution
Parameters:
  α = 2.4101295094261626
  θ = 2.165215660121957
```

With `each = true` it gives one generation time per posterior draw. The band is their 90% interval, the solid line the posterior median and the dashed line the generation time used in the simulation.

```julia
ts = 0:0.1:20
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

`distribution_to_turing` builds the same model for Turing.
