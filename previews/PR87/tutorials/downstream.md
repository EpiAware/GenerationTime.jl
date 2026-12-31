# Using a generation time downstream

A generation time (GT) from this package is a Distributions.jl distribution. ComposableRecurrences takes it as a renewal kernel and LoweredDistributions turns it into compartments, with no conversion step.

Besides GenerationTime, this page loads ComposableRecurrences, CensoredDistributions, LoweredDistributions and Distributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## Daily masses for a renewal kernel

`delay_masses` discretises a continuous GT by double interval censoring. CensoredDistributions must be loaded for this. The masses cover lags 0 to `lags - 1`.

```julia
using GenerationTime, ComposableRecurrences, CensoredDistributions
using LoweredDistributions, Distributions
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

gt = Gamma(2.5, 2.0)
masses = ComposableRecurrences.delay_masses(gt, 15)

mass_df = DataFrame(lag = 0:14, mass = masses)
density_df = DataFrame(lag = 0:0.1:14, mass = pdf.(gt, 0:0.1:14))
draw(
    data(mass_df) * mapping(:lag, :mass) * visual(BarPlot, alpha = 0.6) +
        data(density_df) * mapping(:lag, :mass) *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Lag (days)", ylabel = "Probability mass or density")
)
```

![](xekyxqr.png){width=600px height=450px}

The daily masses follow the shape of the continuous density.

## A renewal recurrence

`Recurrence` takes the GT directly. Its mass on lag 0 is same-day transmission, so an infection can cause others on the day it occurs. The masses on lags 1 to 14 weigh the infections of the days before.

```julia
renewal = Recurrence(gt; lags = 15)
```

```ansi
Recurrence(14 lags, same_day 0.011576909335281039)
```

Run it on a reproduction number that falls from 1.5 to 0.9 over 30 days, seeded with 10 infections a day for the previous 14 days.

```julia
R = [1.5 - 0.02t for t in 1:30]
infections = renewal(R; history = fill(10.0, 14))

renewal_df = DataFrame(day = 1:30, infections = infections)
draw(
    data(renewal_df) * mapping(:day, :infections) *
        visual(Lines, linewidth = 2) +
        data((day = [25],)) * mapping(:day) *
        visual(VLines, linestyle = :dash, color = :grey);
    axis = (xlabel = "Day", ylabel = "Infections")
)
```

![](dwxsqvs.png){width=600px height=450px}

The dashed line marks the day $R$ reaches one.

## A compartmental chain

`lower` turns the GT into a chain of compartments with the same mean, for use in a differential equation model.

```julia
chain = lower(gt)
```

```ansi
ErlangChain(2 compartments)
```

See [Generation times of compartmental models](/tutorials/compartmental#compartmental) for more on stages and GTs. `lower` does not take a truncated GT, so pass it the GT without truncation.
