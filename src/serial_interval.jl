@doc raw"""
Build the serial interval from a generation time and an incubation period.

The serial interval is the time from symptom onset in an infector to symptom
onset in their infectee.
With generation time ``G`` and independent incubation periods ``I_1`` for
the infector and ``I_2`` for the infectee, it is ``S = G + I_2 - I_1``.
This function is exactly

```julia
convolved(gt, difference(incubation, incubation))
```

so the result is a `UnivariateDistribution` on the real line and can be
negative.

# Arguments

- `gt`: the generation time, any `UnivariateDistribution`, including
  censored, convolved or composed laws, or a duck-typed distribution that
  implements the Distributions.jl univariate interface.
- `incubation`: the incubation period, used for both the infector and the
  infectee, with the same options as `gt`.

A number, an array, `nothing` or `missing` is an `ArgumentError`.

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
    _check_delay(gt, "gt")
    _check_delay(incubation, "incubation")
    return convolved(gt, difference(incubation, incubation))
end

# Reject inputs that are not distributions but could pass through the
# convolution unnoticed.
function _check_delay(d, name)
    d isa Union{Number, AbstractArray, Nothing, Missing} && throw(
        ArgumentError("`$name` must be a distribution; got $(typeof(d))")
    )
    return nothing
end
