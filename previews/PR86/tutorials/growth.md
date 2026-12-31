# Growth and the backward generation time

A generation time (GT) seen during an epidemic depends on which way you look. Looking back from people infected today, recent infectors are over-represented when incidence grows, because there were more infections recently. `GenerationTime.backward` gives that backward GT from the GT and the growth rate.

Besides GenerationTime, this page loads Distributions and ReproductionNumber, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## Looking back shortens the GT

During steady growth at rate $r$, the backward GT has density proportional to $g(\tau) e^{-r \tau}$, where $g$ is the density of the GT.

```julia
using GenerationTime, Distributions, ReproductionNumber
using ReproductionNumber: GrowthRate
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

gt = Gamma(2.5, 2.0)
r = 0.1
b = GenerationTime.backward(gt, r)

ts = 0:0.1:20
growth_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), gt = "Generation time"),
    DataFrame(t = ts, density = pdf.(b, ts), gt = "Backward, r = 0.1")
)
draw(
    data(growth_df) * mapping(:t, :density, color = :gt => "Distribution") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](xfhgfmc.png){width=600px height=450px}

The backward GT has more density at short times, and its mean is about 4.2 days against 5.

## Recovering the GT

Transmission pairs traced back from recent cases give backward GTs. `backward(b, -r)` turns one seen during growth at rate $r$ back into the GT.

```julia
recovered = GenerationTime.backward(b, -r)
reproduction_number(GrowthRate(recovered), r)
```

```ansi
1.5774409656148791
```

This is the $R$ that the GT itself gives at this growth rate.

## Why it matters for R

The reproduction number comes from a growth rate and the GT, through $R = 1 / E[e^{-r T}]$. Using a backward GT without turning it back gives too small an $R$, and more so the faster the epidemic grows.

```julia
rates = 0.0:0.01:0.2
R(gt, r) = reproduction_number(GrowthRate(gt), r)
R_df = vcat(
    DataFrame(r = rates, R = R.(Ref(gt), rates), gt = "Generation time"),
    DataFrame(
        r = rates, R = [R(GenerationTime.backward(gt, r), r) for r in rates],
        gt = "Backward"
    )
)
draw(
    data(R_df) * mapping(:r, :R, color = :gt => "Computed from") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Growth rate r (per day)", ylabel = "R"),
    legend = (position = :bottom,)
)
```

![](tmzngbb.png){width=600px height=450px}

The gap between the two curves widens as the growth rate rises.

## The forward GT

Looking forward from a cohort of infectors during steady growth, the GT is the GT itself. It changes only as susceptibles are depleted (Champredon and Dushoff, 2015, [doi:10.1098/rspb.2015.2026](https://doi.org/10.1098/rspb.2015.2026)), so there is no forward version of `backward`.

This rests on three assumptions:
- the epidemic grows at a steady rate $r$ over the GT;

- the growth rate is known;

- the backward GTs are sampled by looking back from infectees at one time.
