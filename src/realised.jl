@doc raw"""
Build the realised generation time when interventions can block transmission.

Each blocker is a delay from the infector's infection, such as the time to
isolation, and the earliest blocker stops onward transmission.
The realised generation time is the law of the transmission time given that it
happens before every blocker, with density proportional to
``g(t) \prod_k S_k(t)``, where ``g`` is the density of `gt` and ``S_k`` the
survival function of blocker ``k``.
This is

```julia
outcome_time(compete(:transmit => gt, :block1 => b1, ...), :transmit)
```

from ComposedDistributions.
The share of transmission that is retained is
`probs(compete(:transmit => gt, :block1 => b1, ...)).transmit`, which a
reproduction number model can use to thin the offspring distribution, as in
the `controlled` unit of ReproductionNumber.

# Arguments

- `gt`: the generation time, a non-negative continuous distribution.
- `blockers`: one or more delays from infection to a blocking event, on the
  same time origin as `gt`.

# Examples

```jldoctest
julia> using Distributions

julia> gt = Gamma(2.5, 2.0); isolation = Gamma(3.0, 1.0);

julia> mean(GenerationTime.realised(gt, isolation)) < mean(gt)
true
```
"""
function realised(gt, blockers...)
    isempty(blockers) &&
        throw(ArgumentError("realised needs at least one blocker"))
    _check_delay(gt, "the generation time")
    foreach(b -> _check_delay(b, "each blocker"), blockers)
    names = _race_names(Val(length(blockers)))
    race = compete(NamedTuple{names}((gt, blockers...)))
    return outcome_time(race, :transmit)
end

# The outcome names `(:transmit, :block1, ..., :blockN)` as a compile-time
# constant, so the race type, which carries the names, is inferred.
@generated function _race_names(::Val{N}) where {N}
    return QuoteNode((:transmit, ntuple(i -> Symbol(:block, i), N)...))
end
