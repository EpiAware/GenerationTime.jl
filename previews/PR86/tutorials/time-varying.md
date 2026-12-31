# Time-varying generation times

The rates of a compartmental model can change over time, for example when detection gets faster or conditions change. The generation time (GT) then depends on when someone was infected. LoweredDistributions builds such GTs.

Besides GenerationTime, this page loads LoweredDistributions, Distributions, ModifiedDistributions and ComposedDistributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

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
mean(gt)
```

```ansi
9.0
```

Suppose that from 4 days after infection every stage runs three times faster. `PiecewiseCTMC` scales the whole chain by a multiplier that changes at given times since infection, and `generation_time` turns it into a GT. The multiplier speeds every stage at once; a change to one transition alone needs a different chain.

```julia
faster = PiecewiseCTMC(chain, [4.0], [1.0, 3.0])
gt_faster = generation_time(faster, infectiousness)

ts = 0:0.1:20
faster_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), rates = "Constant"),
    DataFrame(
        t = ts, density = pdf.(gt_faster, ts),
        rates = "Three times faster from day 4"
    )
)
draw(
    data(faster_df) *
        mapping(:t, :density, color = :rates => "Rates") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](karkdwm.png){width=600px height=450px}

The faster stages move density from long generation times to short ones.

## A change in calendar time

A change that starts on a calendar day reaches each infected person at a different time since their infection. Here every stage runs three times faster from day 6, so the chain is the same `PiecewiseCTMC` as above, with its break on calendar time.

```julia
calendar = PiecewiseCTMC(chain, [6.0], [1.0, 3.0])
```

```ansi
PiecewiseCTMC(3 states, 2 intervals)
```

Someone infected on day `s` meets the change at time `6 - s` since infection. `shift_effect` moves the chain to time since infection for that cohort. It moves the breaks back by `s` and drops any that have already passed.

```julia
using ModifiedDistributions: shift_effect

function cohort_gt(s)
    stages = shift_effect(calendar, s)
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

![](pqxwqed.png){width=600px height=450px}

The later someone is infected, the sooner they meet the change, so their GT is shorter. Each density bends at the time since infection when the change reaches that cohort.
