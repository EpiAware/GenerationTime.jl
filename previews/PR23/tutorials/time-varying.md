# Time-varying generation times

The rates of a compartmental model can change over time, for example when detection gets faster or conditions change. The generation time (GT) then depends on when someone was infected. This page builds such GTs from LoweredDistributions, with no new code in GenerationTime.

## A change in time since infection

An SEIR course of infection is a chain of two stages, latent then infectious. Only the infectious stage transmits, at rate β.

```julia
using GenerationTime, LoweredDistributions, Distributions
using LoweredDistributions: ctmc, initial_distribution
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

σ, γ, β = 0.2, 0.25, 0.5
chain = ctmc(:E => (:I => σ), :I => (:done => γ))
infectiousness = [0.0, β]
gt = generation_time(chain, infectiousness)
(mean = mean(gt), median = round(median(gt); digits = 2))
```

```ansi
(mean = 9.0, median = 7.53)
```

Suppose that from 4 days after infection every stage runs three times faster. `PiecewiseCTMC` scales the whole chain by a multiplier that changes at given times since infection, and `MatrixExponential` turns it into a GT. The multiplier speeds every stage at once; a change to one transition alone needs a different chain.

```julia
faster = PiecewiseCTMC(chain, [4.0], [1.0, 3.0])
gt_faster = MatrixExponential(
    initial_distribution(faster), faster, infectiousness
)
round(median(gt_faster); digits = 2)
```

```ansi
4.2
```

## A change in calendar time

A change that starts on a calendar day reaches each infected person at a different time since their infection. ModifiedDistributions writes such a change as a piecewise effect on calendar time. Here every stage runs three times faster from day 6.

```julia
using ModifiedDistributions: piecewise_effect, shift_effect
speedup = piecewise_effect(; breaks = [6.0], multipliers = [1.0, 3.0])
```

```ansi
ModifiedDistributions.PiecewiseEffect{Vector{Float64}, Vector{Float64}}([6.0], [1.0, 3.0])
```

Someone infected on day `s` meets the change at time `6 - s` since infection. `shift_effect` moves the breaks back by `s`. A break at or before infection has already passed, so we drop it and its multiplier.

```julia
function cohort_gt(s)
    e = shift_effect(speedup, s)
    past = count(<=(0), e.breaks)
    stages = PiecewiseCTMC(
        chain, e.breaks[(past + 1):end], e.multipliers[(past + 1):end]
    )
    return MatrixExponential(
        initial_distribution(stages), stages, infectiousness
    )
end
```

```ansi
cohort_gt (generic function with 1 method)
```

ComposedDistributions holds the GT for every infection day as one `varying` law. `instantiate` picks out the GT for a given day.

```julia
using ComposedDistributions: varying, instantiate, Context
gt_by_day = varying(cohort_gt)
days = [0, 2, 4, 6]
cohorts = Dict(s => instantiate(gt_by_day, Context(time = s)) for s in days)
[(day = s, median = round(median(cohorts[s]); digits = 2)) for s in days]
```

```ansi
4-element Vector{@NamedTuple{day::Int64, median::Float64}}:
 (day = 0, median = 4.86)
 (day = 2, median = 4.2)
 (day = 4, median = 3.5)
 (day = 6, median = 2.51)
```

The later someone is infected, the sooner they meet the change, so their GT is shorter. Each density bends at the time since infection when the change reaches that cohort.

```julia
ts = 0:0.1:20
cohort_df = reduce(
    vcat, [
        DataFrame(
            t = ts, density = pdf.(cohorts[s], ts), infected_on = "Day $s"
        )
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
```

![](tezvwes.png){width=600px height=450px}
