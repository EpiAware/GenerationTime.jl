@doc raw"""
Generation time and serial interval distributions for infectious disease
modelling, built from Distributions.jl objects.

# Examples

```julia
using GenerationTime
```
"""
module GenerationTime

# All genuine module-scope `using`/`import` statements live here, in
# the main module file, rather than scattered across included files.
using ConvolvedDistributions: convolved, difference
using Distributions: UnivariateDistribution
using EpiAwareADTools: nondifferentiable
using LinearAlgebra: eigvals
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export serial_interval, generation_time

include("serial_interval.jl")
include("generation_time.jl")

# Point a `generation_time` MethodError at the extension that defines it.
function __init__()
    Base.Experimental.register_error_hint(_generation_time_hint, MethodError)
    return nothing
end

end # module GenerationTime
