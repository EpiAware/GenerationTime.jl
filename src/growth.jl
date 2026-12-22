@doc raw"""
Build the backward generation time during exponential growth at rate `r`.

Looking back from an infectee, recent infectors are over-represented when
incidence grows, because there were more infections recently.
With incidence ``i(t) \propto e^{r t}`` in the renewal equation, the share of
infections at ``t`` whose infector was infected ``\tau`` earlier is
proportional to ``i(t - \tau) g(\tau)``, so the backward generation time has
density proportional to ``g(\tau) e^{-r \tau}``, where ``g`` is the density
of `gt`.
This is

```julia
tilt(gt, -r)
```

from ModifiedDistributions, which stays in the family of a `Gamma`,
`Exponential` or `Normal` generation time.
A negative `r`, for a declining epidemic, needs the moment generating function
of `gt` to be finite at `-r`, and otherwise throws a `DomainError`.
A generation time with a tail heavier than exponential, such as a `LogNormal`,
has no backward generation time when `r < 0`, because very long intervals
would dominate.
Truncate it first, for example `truncated(gt; upper = 60)`.

The tilt inverts: for a backward generation time `b` observed during growth at
rate `r`, `backward(b, -r)` recovers the generation time.
Looking forward from a cohort of infectors during steady exponential growth,
the forward generation time is `gt` itself; it changes only as susceptibles
are depleted (Champredon and Dushoff, 2015,
[doi:10.1098/rspb.2015.2026](https://doi.org/10.1098/rspb.2015.2026)).

# Arguments

- `gt`: the generation time, a non-negative continuous distribution.
- `r`: the epidemic growth rate.

# Examples

```jldoctest
julia> using Distributions

julia> gt = Gamma(2.5, 2.0);

julia> b = GenerationTime.backward(gt, 0.15);

julia> (shape(b), round(scale(b); digits = 4))
(2.5, 1.5385)

julia> scale(GenerationTime.backward(b, -0.15)) ≈ scale(gt)
true
```
"""
backward(gt, r::Real) = tilt(gt, -r)
