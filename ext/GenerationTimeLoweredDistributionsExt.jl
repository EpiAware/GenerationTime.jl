# `generation_time` for LoweredDistributions lowerings and next-generation
# matrices: the matrix-exponential law of the infected stages, weighted by
# their infectiousness.
module GenerationTimeLoweredDistributionsExt

using GenerationTime: GenerationTime
using LoweredDistributions: AbstractLowering, MatrixExponential,
    PiecewiseCTMC, initial_distribution, subgenerator

function GenerationTime.generation_time(
        stages::AbstractLowering, infectiousness::AbstractVector{<:Real}
    )
    return MatrixExponential(
        initial_distribution(stages), subgenerator(stages), infectiousness
    )
end
# Rates that change with time since infection: the chain itself, not its
# sub-generator, which holds the rates before the multipliers.
function GenerationTime.generation_time(
        stages::PiecewiseCTMC, infectiousness::AbstractVector{<:Real}
    )
    return MatrixExponential(
        initial_distribution(stages), stages, infectiousness
    )
end

function GenerationTime.generation_time(
        F::AbstractMatrix{<:Real}, V::AbstractMatrix{<:Real}; r::Real = 0
    )
    size(F) == size(V) && size(F, 1) == size(F, 2) || throw(
        DimensionMismatch(
            "F and V must be square and the same size; got $(size(F)) " *
                "and $(size(V))"
        )
    )
    isfinite(r) || throw(ArgumentError("r must be finite; got r = $r"))
    k = findfirst(<(0), F)
    isnothing(k) || throw(
        ArgumentError(
            "F holds rates of new infections, so no entry can be " *
                "negative; got F[$(k[1]), $(k[2])] = $(F[k])"
        )
    )
    rows = [i for i in axes(F, 1) if any(!iszero, view(F, i, :))]
    isempty(rows) && throw(ArgumentError("F has no non-zero row"))
    S = -permutedims(V)
    weights = GenerationTime._entry_weights(F, V, r)
    if !isnothing(weights)
        w, v = weights
        return MatrixExponential(w, S, v)
    end
    length(rows) == 1 || throw(
        ArgumentError(
            "generation_time(F, V) with several entry stages needs " *
                "ReproductionNumber; run `using ReproductionNumber`"
        )
    )
    # One entry stage, without ReproductionNumber: the zero rows of F are
    # taken as fixed, so a gradient does not flow into them.
    e = only(rows)
    α = [i == e ? 1.0 : 0.0 for i in axes(F, 1)]
    return MatrixExponential(α, S, F[e, :])
end

end
