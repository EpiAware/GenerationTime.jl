@doc raw"""
Build the serial interval from a generation time and an incubation period.

The serial interval is the time from symptom onset in an infector to symptom
onset in their infectee.
With generation time ``G`` and independent incubation periods ``I_1`` for
the infector and ``I_2`` for the infectee, it is ``S = G + I_2 - I_1``.
This is

```julia
convolved(gt, difference(incubation, incubation))
```

so the result is a `UnivariateDistribution` on the real line and can be
negative.
Both incubation periods are also taken as independent of the generation
time.
When infectiousness is tied to symptom onset, people who transmit early also
tend to show symptoms early, so ``G`` and ``I_1`` are positively correlated
and the true serial interval has the same mean but a smaller variance than
this one.

# Arguments

- `gt`: the generation time, any `UnivariateDistribution`, including
  censored, convolved or composed laws, or a duck-typed distribution that
  implements the Distributions.jl univariate interface.
- `incubation`: the incubation period, used for both the infector and the
  infectee, with the same options as `gt`.

A duck-typed `gt` must be continuous and, under AD, define
`EpiAwareADTools.primal_distribution`.

# Examples

```jldoctest
julia> using Distributions

julia> si = serial_interval(Gamma(2.5, 2.0), LogNormal(1.6, 0.5));

julia> mean(si) == mean(Gamma(2.5, 2.0))
true

julia> round(cdf(si, 0.0); digits = 3)
0.147
```
"""
function serial_interval(gt, incubation)
    _check_delay(gt, "the generation time")
    _check_delay(incubation, "the incubation period")
    return convolved(gt, difference(incubation, incubation))
end
