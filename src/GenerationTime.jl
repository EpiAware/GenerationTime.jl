@doc raw"""
Build generation times from compartmental stages, growth and interventions,
and turn them into serial intervals, as distributions that work anywhere
Distributions.jl does.

# Examples

```julia
using GenerationTime, Distributions
si = serial_interval(Gamma(2.5, 2.0), LogNormal(1.6, 0.5))
```
"""
module GenerationTime

# Module-scope `using` and `import` statements live here, not in the
# included files.
using ComposedDistributions: compete, outcome_time
using ConvolvedDistributions: convolved, difference
using ModifiedDistributions: tilt
using Distributions: Gamma, LogNormal, UnivariateDistribution, cdf,
    loglikelihood, mean, std
using PrecompileTools: @compile_workload, @setup_workload
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export serial_interval, generation_time
public backward, realised

include("checks.jl")
include("serial_interval.jl")
include("generation_time.jl")
include("growth.jl")
include("realised.jl")
include("precompile.jl")

# Point a `generation_time` MethodError at the extension that defines it.
function __init__()
    Base.Experimental.register_error_hint(_generation_time_hint, MethodError)
    return nothing
end

end # module GenerationTime
