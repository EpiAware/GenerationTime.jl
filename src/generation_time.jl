@doc raw"""
Build the generation time implied by a compartmental model.

An infected individual moves through stages, and stage ``k`` transmits at rate ``v_k``.
The generation time is the time from infection to an onward infection, so its density is proportional to the expected infectiousness at time ``t``,

```math
g(t) = \frac{\alpha^\top e^{S t} v}{\alpha^\top (-S)^{-1} v},
```

where ``S`` is the sub-generator of the stages and ``\alpha`` their initial distribution.
The normalising constant ``\alpha^\top (-S)^{-1} v`` is ``R_0`` for the same model.
This is

```julia
MatrixExponential(initial_distribution(stages), subgenerator(stages), infectiousness)
```

so any stage topology that LoweredDistributions represents works, including branching and early exits.
For a `PiecewiseCTMC`, whose rates change at given times since infection, the chain itself takes the place of `subgenerator(stages)`.
`lower(gt)` goes the other way, from a generation time to compartments.
The methods are defined in an extension, so load LoweredDistributions to use them.

    generation_time(F, V; r = 0)

The same law from the matrices of a next-generation calculation, as for `reproduction_number(NextGeneration(V), F)` in ReproductionNumber.
`F[i, j]` is the rate at which an individual in stage `j` creates new infections in stage `i`, and `V` holds the transitions between and out of the stages, so ``S = -V^\top``.

When new infections all enter one stage `e`, the single non-zero row of `F`, ``\alpha`` is the indicator of stage `e` and ``v`` is `F[e, :]`.
This covers every model where infection starts in one compartment, whatever the stage topology, and the result does not depend on `r`.
Without ReproductionNumber this is computed directly, with the zero rows of `F` held fixed, so a gradient does not flow into an entry of `F` that is zero.
With ReproductionNumber loaded every `F` goes through the eigenvectors below, which carry that gradient and ask the same of `r` as for several entry stages.

When new infections enter several stages, the entry mix and the stage weights come from the dominant eigenvectors of ``K = F (rI + V)^{-1}``,

```math
g(t) \propto u^\top F e^{-V t} w,
```

with ``w`` the right eigenvector, the mix of new infections across stages, and ``u`` the left eigenvector, their reproductive values.
At `r = 0` this is the generation time of a cohort weighted by ``R_0``.
At the epidemic's growth rate `r` it is the intrinsic generation interval, and Euler-Lotka is ``R_r \int_0^\infty e^{-r t} g(t) \, dt = 1``, with ``R_r = u^\top F V^{-1} w`` the normalising constant at that `r`.
``R_r`` is not ``R_0`` when new infections enter several stages, because ``u`` and ``w`` depend on `r`.
`r` may be negative but must exceed minus the slowest exit rate of the stages, the smallest real part of an eigenvalue of `V`, so that ``(rI + V)^{-1}`` exists; ReproductionNumber checks this.
This case needs ReproductionNumber loaded, which supplies the eigenvectors and their derivatives.

# Arguments

- `stages`: the infected stages, any LoweredDistributions lowering with a sub-generator, such as a `Coxian`, `ErlangChain` or `PhaseType`.
- `infectiousness`: the transmission rate of each stage, zero for a latent stage.
- `F`: the new-infection rates into the infected stages.
- `V`: the transition rates between and out of the infected stages.

# Keyword Arguments

- `r`: the growth rate that weights the entry stages, zero by default; it must be finite, and it changes the result only when new infections enter several stages.

# Throws

- `DimensionMismatch` when `F` and `V` are not square and the same size.
- `ArgumentError` when `r` is not finite, an entry of `F` is negative or `NaN`, or `F` has no non-zero row.

# Examples

An SEIR model with a mean latent period of 5 days and a mean infectious period of 4 days has a mean generation time of 9 days.

```jldoctest
julia> using LoweredDistributions, Distributions

julia> gt = generation_time(Coxian([0.2, 0.25], [1.0, 1.0]), [0.0, 0.5]);

julia> mean(gt)
9.0

julia> F = [0.0 0.5; 0.0 0.0]; V = [0.2 0.0; -0.2 0.25];

julia> mean(generation_time(F, V))
9.0
```

With two groups that both receive new infections, ReproductionNumber supplies the weights.

```jldoctest
julia> using LoweredDistributions, ReproductionNumber, Distributions

julia> F = [0.6 0.2; 0.3 0.3]; V = [0.4 0.0; 0.0 0.2];

julia> round(mean(generation_time(F, V)); digits = 2)
3.75
```
"""
function generation_time end

# The hint shown when `generation_time` has no method because the extension
# that defines it is not loaded.
function _generation_time_hint(io, exc, argtypes, kwargs)
    exc.f === generation_time || return nothing
    name = :GenerationTimeLoweredDistributionsExt
    if isnothing(Base.get_extension(@__MODULE__, name))
        print(
            io, "\n`generation_time` is defined by an extension; ",
            "run `using LoweredDistributions` to load it."
        )
    elseif length(argtypes) == 2 && argtypes[1] <: UnivariateDistribution
        print(
            io, "\n`generation_time` takes the stages of a compartmental ",
            "model, not a distribution; `lower(d)` from LoweredDistributions ",
            "turns a distribution into stages."
        )
    elseif length(argtypes) == 2 && argtypes[2] <: Real
        print(
            io, "\nThe infectiousness is a vector with one rate per stage, ",
            "such as `[0.0, β]` for an SEIR model."
        )
    end
    return nothing
end

# The entry mix and stage infectiousness from the dominant eigenvectors of
# the next-generation matrix. The ReproductionNumber extension defines them;
# without it there are none.
_entry_weights(F, V, r) = nothing
