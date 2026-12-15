@doc raw"""
Build the generation time implied by a compartmental model.

An infected individual moves through stages, and stage ``k`` transmits at rate ``v_k``.
The generation time is the time from infection to an onward infection, so its density is proportional to the expected infectiousness at time ``t``,

```math
g(t) = \frac{\alpha^\top e^{S t} v}{\alpha^\top (-S)^{-1} v},
```

where ``S`` is the sub-generator of the stages and ``\alpha`` their initial distribution.
The normalising constant ``\alpha^\top (-S)^{-1} v`` is ``R_0`` for the same model.
This function is exactly

```julia
MatrixExponential(initial_distribution(stages), subgenerator(stages), infectiousness)
```

so any stage topology that LoweredDistributions represents works, including branching and early exits.
`lower(gt)` goes the other way, from a generation time to compartments.
The method is defined in an extension, so load LoweredDistributions to use it.

# Arguments

- `stages`: the infected stages, any LoweredDistributions lowering with a sub-generator, such as a `Coxian`, `ErlangChain` or `PhaseType`.
- `infectiousness`: the transmission rate of each stage, zero for a latent stage.

# Examples

An SEIR model with a mean latent period of 5 days and a mean infectious period of 4 days has a mean generation time of 9 days.

```jldoctest
julia> using LoweredDistributions, Distributions

julia> gt = generation_time(Coxian([0.2, 0.25], [1.0, 1.0]), [0.0, 0.5]);

julia> mean(gt)
9.0
```
"""
function generation_time end

# The hint shown when `generation_time` has no method because the extension
# that defines it is not loaded.
function _generation_time_hint(io, exc, argtypes, kwargs)
    exc.f === generation_time || return nothing
    name = :GenerationTimeLoweredDistributionsExt
    isnothing(Base.get_extension(@__MODULE__, name)) || return nothing
    print(
        io, "\n`generation_time` is defined by an extension; ",
        "run `using LoweredDistributions` to load it."
    )
    return nothing
end
