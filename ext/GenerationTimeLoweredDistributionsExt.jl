# `generation_time` for LoweredDistributions lowerings and next-generation
# matrices: the matrix-exponential law of the infected stages, weighted by
# their infectiousness.
module GenerationTimeLoweredDistributionsExt

using GenerationTime: GenerationTime
using LoweredDistributions: AbstractLowering, MatrixExponential,
    initial_distribution, subgenerator

function GenerationTime.generation_time(
        stages::AbstractLowering, infectiousness::AbstractVector{<:Real}
    )
    return MatrixExponential(
        initial_distribution(stages), subgenerator(stages), infectiousness
    )
end

function GenerationTime.generation_time(
        F::AbstractMatrix{<:Real}, V::AbstractMatrix{<:Real}
    )
    size(F) == size(V) && size(F, 1) == size(F, 2) || throw(
        DimensionMismatch(
            "F and V must be square and the same size; got $(size(F)) " *
                "and $(size(V))"
        )
    )
    r = _entry_stage(F)
    α = [i == r ? 1.0 : 0.0 for i in axes(F, 1)]
    return MatrixExponential(α, -permutedims(V), F[r, :])
end

# The one stage that new infections enter: the single non-zero row of F.
function _entry_stage(F)
    rows = [i for i in axes(F, 1) if any(!iszero, view(F, i, :))]
    length(rows) == 1 || throw(
        ArgumentError(
            "F must have one non-zero row (new infections enter one " *
                "stage); got rows $(rows). Several entry stages: see " *
                "https://github.com/EpiAware/GenerationTime.jl/issues/25"
        )
    )
    return only(rows)
end

end
