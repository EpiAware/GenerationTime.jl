@doc raw"""
Build the backward generation time during exponential growth at rate `r`.

Looking back from an infectee, recent infectors are over-represented when
incidence grows, because there were more infections recently.
The backward generation time has density proportional to
``g(t) e^{-r t}``, where ``g`` is the density of `gt`.
This function is exactly

```julia
tilt(gt, -r)
```

from ModifiedDistributions, which stays in the family of a `Gamma`,
`Exponential` or `Normal` generation time.
A negative `r`, for a declining epidemic, needs the moment generating function
of `gt` to be finite at `-r`, and otherwise throws a `DomainError`.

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

julia> mean(GenerationTime.backward(gt, -0.1)) > mean(gt)
true
```
"""
backward(gt, r::Real) = tilt(gt, -r)

@doc raw"""
Build the forward generation time during exponential growth at rate `r`.

Looking forward from an infector, the infectees in a growing epidemic are
counted against a growing population, so later infections carry more weight.
The forward generation time has density proportional to ``g(t) e^{r t}``,
where ``g`` is the density of `gt`.
This function is exactly

```julia
tilt(gt, r)
```

from ModifiedDistributions.
A positive `r` needs the moment generating function of `gt` to be finite at
`r`, and otherwise throws a `DomainError`.

# Arguments

- `gt`: the generation time, a non-negative continuous distribution.
- `r`: the epidemic growth rate.

# Examples

```jldoctest
julia> using Distributions

julia> gt = Gamma(2.5, 2.0);

julia> round(mean(GenerationTime.forward(gt, -0.1)); digits = 4)
4.1667

julia> mean(GenerationTime.forward(gt, 0.1)) > mean(gt)
true
```
"""
forward(gt, r::Real) = tilt(gt, r)
