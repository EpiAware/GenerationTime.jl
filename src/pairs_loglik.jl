@doc raw"""
Build the log-likelihood of censored, right-truncated transmission pairs.

Each record is a `NamedTuple` `(delay, upper)`.
`delay` is the observed generation time on the `interval` grid, measured
from the start of the infector's exposure interval.
`upper` is the time from that start to the end of follow-up, so only delays
below `upper` can be observed.
The returned function scores each record with
`double_interval_censored(d; upper = p.upper, interval)` and sums, so it is

```julia
(d, pairs) -> sum(pairs) do p
    dic = double_interval_censored(d; upper = p.upper, interval)
    logpdf(dic, p.delay)
end
```

Pass it to the DistributionsInference verbs as `loglik`.
Scoring needs CensoredDistributions to be loaded.

# Arguments

- `interval`: the width of the observation grid for both the primary and the
  secondary event.

# Examples

```jldoctest
julia> using CensoredDistributions, Distributions

julia> pairs = [(delay = 4, upper = 12), (delay = 6, upper = 9)];

julia> ll = pairs_loglik(; interval = 1);

julia> ll(Gamma(2.5, 2.0), pairs) < 0
true
```
"""
function pairs_loglik(; interval::Real = 1)
    return (d, pairs) -> sum(p -> _pair_logpdf(d, p, interval), pairs)
end

# Log density of one pair record; defined by the CensoredDistributions
# extension.
function _pair_logpdf end
