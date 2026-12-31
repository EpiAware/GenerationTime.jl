# Tutorials

## Set up

Each page names the packages it loads. The docs environment of the repository has them all, at versions that work together:

```sh
git clone https://github.com/EpiAware/GenerationTime.jl
cd GenerationTime.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

## A first example

A serial interval is the generation time plus the difference of two independent incubation periods. `serial_interval` builds it from any two distributions.

```julia
using GenerationTime, Distributions

gt = Gamma(2.5, 2.0)
incubation = LogNormal(1.6, 0.5)
si = serial_interval(gt, incubation)
(mean(gt), mean(si), std(gt), std(si))
```

```ansi
(5.0, 5.0, 3.1622776601683795, 5.281460413809699)
```

The serial interval has the same mean as the generation time and a larger standard deviation, because it is spread out in both directions.

```julia
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

ts = -10:0.1:25
si_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), delay = "Generation time"),
    DataFrame(t = ts, density = pdf.(si, ts), delay = "Serial interval")
)
draw(
    data(si_df) *
        mapping(:t, :density, color = :delay => "Delay") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Days", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](olvnymt.png){width=600px height=450px}

It is negative when the infectee shows symptoms before the infector, which happens with probability

```julia
cdf(si, 0.0)
```

```ansi
0.14650977487560726
```

About one infectee in seven shows symptoms before their infector.

## Where to go next
- Full interface: [Public API](/lib/public#public-api).

- Problems and questions: open an issue on the [GitHub repository](https://github.com/EpiAware/GenerationTime.jl).
