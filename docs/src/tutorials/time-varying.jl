# # [Time-varying generation times](@id time-varying)
#
# The rates of a compartmental model can change over time, for example when
# detection gets faster or conditions change.
# The generation time (GT) then depends on when someone was infected.
# This page builds such GTs from LoweredDistributions, with no new code in
# GenerationTime.
#
# ## A change in time since infection
#
# An SEIR course of infection is a chain of two stages, latent then infectious.
# Only the infectious stage transmits, at rate β.

using GenerationTime, LoweredDistributions, Distributions
using LoweredDistributions: ctmc, initial_distribution
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

σ, γ, β = 0.2, 0.25, 0.5
chain = ctmc(:E => (:I => σ), :I => (:done => γ))
infectiousness = [0.0, β]
gt = generation_time(chain, infectiousness)
(mean = mean(gt), median = round(median(gt); digits = 2))

# Suppose that from 4 days after infection every stage runs three times faster.
# `PiecewiseCTMC` scales the whole chain by a multiplier that changes at given
# times since infection, and `MatrixExponential` turns it into a GT.
# The multiplier speeds every stage at once; a change to one transition alone
# needs a different chain.

faster = PiecewiseCTMC(chain, [4.0], [1.0, 3.0])
gt_faster = MatrixExponential(
    initial_distribution(faster), faster, infectiousness
)
round(median(gt_faster); digits = 2)

# ## A change in calendar time
#
# A change that starts on a calendar day reaches each infected person at a
# different time since their infection.
# Someone infected on day `s` meets a change on day 6 at time `6 - s` since
# infection, and someone infected on or after day 6 runs faster from the start.

function cohort_gt(s; start = 6.0, speedup = 3.0)
    if s < start
        stages = PiecewiseCTMC(chain, [start - s], [1.0, speedup])
        return MatrixExponential(
            initial_distribution(stages), stages, infectiousness
        )
    end
    fast = ctmc(
        :E => (:I => speedup * σ), :I => (:done => speedup * γ)
    )
    return generation_time(fast, infectiousness)
end

days = [0, 2, 4, 6]
[(day = s, median = round(median(cohort_gt(s)); digits = 2)) for s in days]

# The later someone is infected, the sooner they meet the change, so their GT
# is shorter.
# Each density bends at the time since infection when the change reaches that
# cohort.

ts = 0:0.1:20
cohort_df = reduce(
    vcat, [
        DataFrame(t = ts, density = pdf.(cohort_gt(s), ts), infected_on = "Day $s")
            for s in days
    ]
)
draw(
    data(cohort_df) *
        mapping(:t, :density, color = :infected_on => "Infected on") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
