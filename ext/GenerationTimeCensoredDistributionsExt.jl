module GenerationTimeCensoredDistributionsExt

using CensoredDistributions: double_interval_censored
using Distributions: UnivariateDistribution, logpdf
using GenerationTime: GenerationTime

function GenerationTime._pair_logpdf(
        d::UnivariateDistribution, p::NamedTuple, interval::Real
    )
    dic = double_interval_censored(d; upper = p.upper, interval = interval)
    return logpdf(dic, p.delay)
end

end
