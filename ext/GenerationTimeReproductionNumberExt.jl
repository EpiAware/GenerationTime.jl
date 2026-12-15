# The entry mix and stage infectiousness of `generation_time(F, V; r)` for
# several entry stages, from ReproductionNumber's next-generation
# eigen-decomposition.
module GenerationTimeReproductionNumberExt

using GenerationTime: GenerationTime
using ReproductionNumber: next_generation_eigen

function GenerationTime._entry_weights(
        F::AbstractMatrix{<:Real}, V::AbstractMatrix{<:Real}, r::Real
    )
    _, w, u = next_generation_eigen(F, V; r)
    return w, permutedims(F) * u
end

end
