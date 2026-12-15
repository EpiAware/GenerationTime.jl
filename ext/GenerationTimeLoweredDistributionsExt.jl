# `generation_time` for LoweredDistributions lowerings: the matrix-exponential
# law of the infected stages, weighted by their infectiousness.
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

end
