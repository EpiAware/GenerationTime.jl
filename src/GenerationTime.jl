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
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export pairs_loglik, serial_interval

include("pairs_loglik.jl")
include("serial_interval.jl")

end # module GenerationTime
