# Generation times of compartmental models

A compartmental model moves each infected individual through stages, such as latent then infectious. Its generation time (GT) is the time from infection to an onward infection. `generation_time` reads it off the stages, and `lower` from LoweredDistributions goes the other way.

Besides GenerationTime, this page loads LoweredDistributions, Distributions, Catalyst, ReproductionNumber and LinearAlgebra, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## From an SEIR model to its GT

An SEIR model has an exponential latent stage at rate σ and an exponential infectious stage at rate γ. Only the infectious stage transmits, at rate β. The stages are a `Coxian` that always moves on from the latent stage.

```julia
using GenerationTime, LoweredDistributions, Distributions
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

σ, γ, β = 0.2, 0.25, 0.5
seir = Coxian([σ, γ], [1.0, 1.0])
gt = generation_time(seir, [0.0, β])
mean(gt)
```

```ansi
9.0
```

The mean GT is the mean latent period plus the mean infectious period, 5 + 4 = 9 days. The model's basic reproduction number is the expected infectiousness, β / γ = 2.

## Stages change the GT

Splitting the infectious period into three Erlang stages with the same mean makes its duration less variable. Fewer infections happen late, so the mean GT falls from 9 to about 7.7 days.

```julia
seir3 = Coxian([σ, 3γ, 3γ, 3γ], ones(4))
gt3 = generation_time(seir3, [0.0, β, β, β])

ts = 0:0.1:30
one, three = "One infectious stage", "Three infectious stages"
stage_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), model = one),
    DataFrame(t = ts, density = pdf.(gt3, ts), model = three)
)
draw(
    data(stage_df) *
        mapping(:t, :density, color = :model => "Model") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](stujyzk.png){width=600px height=450px}

The three-stage model has less density at long generation times.

## Growth rate and R

A GT links the growth rate $r$ of an epidemic to $R$ through the Euler-Lotka equation, $R = 1 / \int e^{-r t} g(t) \, dt$. The integral is the moment generating function of the GT at $-r$, which `mgf` gives in closed form. At the same growth rate, the model with the narrower GT needs a smaller $R$.

```julia
euler_lotka_R(gt, r) = 1 / mgf(gt, -r)

rs = 0.0:0.01:0.2
R_df = vcat(
    DataFrame(r = rs, R = euler_lotka_R.(Ref(gt), rs), model = one),
    DataFrame(r = rs, R = euler_lotka_R.(Ref(gt3), rs), model = three)
)
draw(
    data(R_df) *
        mapping(:r, :R, color = :model => "Model") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Growth rate r (per day)", ylabel = "R"),
    legend = (position = :bottom,)
)
```

![](wxosacj.png){width=600px height=450px}

Both curves start at $R = 1$ when $r = 0$, and the three-stage model's rises more slowly.

## From a GT to compartments

`lower` turns a GT into a chain of compartments with the same mean. A gamma GT with shape 3 becomes three compartments.

```julia
period = Gamma(3.0, 1.5)
stages = lower(period)
```

```ansi
ErlangChain(3 compartments)
```

Reading the chain back with constant infectiousness gives the GT of an SIR model whose infectious period is that gamma. It is shorter than the infectious period, because infection can happen at any point in that period.

```julia
back = generation_time(stages, ones(3))

back_df = vcat(
    DataFrame(t = ts, density = pdf.(back, ts), curve = "Generation time"),
    DataFrame(t = ts, density = pdf.(period, ts), curve = "Infectious period")
)
draw(
    data(back_df) *
        mapping(:t, :density, color = :curve => "Delay") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](hvzwnhy.png){width=600px height=450px}

The GT density is highest at zero, because infection can happen as soon as the infectious period starts, and its mean is 3 days against 4.5 for the infectious period.

## From next-generation matrices

Models are often written as the matrices of a next-generation calculation, as for `reproduction_number(NextGeneration(V), F)` in ReproductionNumber. The matrix `F` holds the rates of new infections into the infected stages, and `V` holds the transitions between and out of them. From those matrices, `generation_time(F, V)` gives the same GT when new infections all enter one stage. Here the latent stage also has an exit at rate μ that never becomes infectious.

```julia
μ = 0.1
F = [0.0 β; 0.0 0.0]
V = [σ + μ 0.0; -σ γ]
gt_exit = generation_time(F, V)
mean(gt_exit)
```

```ansi
7.333333333333333
```

The mean GT falls from 9 to about 7.3 days. The early exit removes people before they become infectious and shortens the latent period of those who do, so the GT moves towards zero.

```julia
exit_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), model = "No early exit"),
    DataFrame(
        t = ts, density = pdf.(gt_exit, ts), model = "Early exit at rate μ"
    )
)
draw(
    data(exit_df) *
        mapping(:t, :density, color = :model => "Model") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](xnljisw.png){width=600px height=450px}

The GT with the early exit has more density at short times and less in its tail.

## From a Catalyst model

A model written as a Catalyst reaction system gives its `F` and `V` through `next_generation_matrices` in LoweredDistributions. It linearises the infected species at the disease-free state, given a value for every parameter and every non-infected species, keyed by the network's own symbols.

```julia
using Catalyst
using LoweredDistributions: next_generation_matrices

seir_rs = @reaction_network begin
    β, S + I --> E + I
    σ, E --> I
    γ, I --> R
end
dfe = Dict(
    seir_rs.β => β, seir_rs.σ => σ, seir_rs.γ => γ,
    seir_rs.S => 1.0, seir_rs.R => 0.0
)
F_rs, V_rs = next_generation_matrices(seir_rs, [seir_rs.E, seir_rs.I], dfe);
```

These go straight to `generation_time`.

```julia
mean(generation_time(F_rs, V_rs))
```

```ansi
9.0
```

This is the 9 days of the SEIR model built from stages at the start.

## Several entry stages

In a model with two groups, new infections enter both groups, so `F` has two non-zero rows. Here group 1 has a shorter infectious period and both groups infect each other. The GT then depends on which group new infections enter and how much each group goes on to transmit. `generation_time` weights the groups by the dominant eigenvectors of $F (rI + V)^{-1}$, which ReproductionNumber supplies when it is loaded.

```julia
using ReproductionNumber
using LinearAlgebra: eigvals

F2 = [1.0 0.1; 0.1 0.15]
V2 = [0.5 0.0; 0.0 0.1]
R0 = reproduction_number(ReproductionNumber.NextGeneration(V2), F2)
```

```ansi
2.2623475382979796
```

At `r = 0` the groups are weighted as in a cohort at $R_0$. At the epidemic's growth rate they are weighted as new infections are distributed during growth, which gives the intrinsic generation interval.

```julia
r_growth = maximum(real, eigvals(F2 - V2))
gt_R0 = generation_time(F2, V2)
gt_r = generation_time(F2, V2; r = r_growth)
(mean(gt_R0), mean(gt_r))
```

```ansi
(4.0481998541029345, 2.615324691213639)
```

Growth shifts new infections towards the group that transmits sooner, so the intrinsic GT is shorter, with a mean of about 2.6 days against 4.0.

```julia
entry_df = vcat(
    DataFrame(t = ts, density = pdf.(gt_R0, ts), weighting = "At r = 0"),
    DataFrame(
        t = ts, density = pdf.(gt_r, ts), weighting = "At the growth rate"
    )
)
draw(
    data(entry_df) *
        mapping(:t, :density, color = :weighting => "Groups weighted") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](tfbbcyr.png){width=600px height=450px}

The intrinsic GT has more density at short times than the GT weighted at $R_0$.
