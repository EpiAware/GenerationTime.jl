# GenerationTime <picture><source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg"><img src="docs/src/assets/logo.svg" width="150" alt="GenerationTime logo" align="right"></picture>

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://generationtime.epiaware.org/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://generationtime.epiaware.org/dev/) | [![Test](https://github.com/EpiAware/GenerationTime.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/EpiAware/GenerationTime.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg)](https://codecov.io/gh/EpiAware/GenerationTime.jl) [![AD](https://github.com/EpiAware/GenerationTime.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/EpiAware/GenerationTime.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FGenerationTime&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/GenerationTime) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FGenerationTime&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/GenerationTime) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/EpiAware/GenerationTime.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/EpiAware/GenerationTime.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

Build generation times from compartmental stages, growth and interventions, and turn them into serial intervals, as distributions that work anywhere Distributions.jl does.

## Why GenerationTime?

- Turn a generation time into the serial interval it implies for any incubation period, so it can be compared with symptom onset data.
- Build a generation time from the stages of a compartmental model, such as latent and infectious periods, with `generation_time`, or turn a generation time into compartments with `lower`.
- Use the result anywhere a Distributions.jl distribution works, with `mean`, `cdf`, `rand` and `logpdf`.
- Use a generation time as a renewal kernel or in a compartmental model.

## Installation

The examples below also use Distributions and LoweredDistributions, and AlgebraOfGraphics and CairoMakie for the plot.
With Julia 1.13 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/EpiAware/GenerationTime.jl")
Pkg.add(url = "https://github.com/EpiAware/LoweredDistributions.jl", rev = "dev")
Pkg.add(["Distributions", "AlgebraOfGraphics", "CairoMakie"])
```

With Julia 1.12, or to run the tutorials, clone the repository and use its docs environment, which has every package that the README and tutorials load:

```sh
git clone https://github.com/EpiAware/GenerationTime.jl
cd GenerationTime.jl
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs
```

## Getting started

The [tutorials](https://generationtime.epiaware.org/dev/tutorials/) walk through each feature.

Contact tracing records when linked cases show symptoms, not when they were infected.
The gap between their onsets is the serial interval, which is wider than the generation time and can be negative.
`serial_interval` turns a generation time and an incubation period into that serial interval, which can be fitted to onset data.

```julia
using GenerationTime, Distributions

gt = Gamma(2.5, 2.0)              # infection to onward infection, mean 5 days
incubation = LogNormal(1.6, 0.5)  # infection to symptoms, mean 5.6 days
si = serial_interval(gt, incubation)

round.((mean(si), std(gt), std(si)); digits = 2)  # (5.0, 3.16, 5.28)
cdf(si, 0.0)                         # 0.147: the infectee shows symptoms first
mean(rand(si, 10_000) .< 0)          # about 0.15, the same share by sampling
loglikelihood(si, [3.0, -1.0, 6.0])  # -8.33, for three observed onset gaps
```

The serial interval keeps the mean of the generation time but is two thirds wider.
[AlgebraOfGraphics](https://aog.makie.org/stable/) plots the two densities side by side:

```julia
using AlgebraOfGraphics, CairoMakie

ts = -10:0.1:25
curves = (
    t = vcat(ts, ts),
    density = vcat(pdf.(gt, ts), pdf.(si, ts)),
    delay = repeat(["Generation time", "Serial interval"]; inner = length(ts)),
)
draw(
    data(curves) * mapping(:t, :density; color = :delay) * visual(Lines);
    axis = (xlabel = "Days", ylabel = "Density"),
    legend = (position = :bottom,),
)
```

A compartmental model gives a generation time through its stages.
`generation_time` takes the stages and the infectiousness of each, and `lower` from LoweredDistributions goes the other way:

```julia
using LoweredDistributions

seir = Coxian([0.2, 0.25], [1.0, 1.0])  # exposed then infectious
mean(generation_time(seir, [0.0, 0.5]))  # 9.0: 5 days exposed, 4 infectious
lower(gt)                                # ErlangChain(2 compartments)
```

The generation time seen during growth, or under isolation, differs from the one above.
`GenerationTime.backward` gives the one seen looking back from new infections, and `GenerationTime.realised` the one left when a blocker such as isolation can stop transmission:

```julia
mean(GenerationTime.backward(gt, 0.1))              # 4.17 at growth rate 0.1
mean(GenerationTime.realised(gt, Gamma(3.0, 1.0)))  # 2.47 with isolation
mean(GenerationTime.realised(gt, Dirac(3.0)))       # 1.92 isolated on day 3
```

Transmission pairs, whose infection times are censored and truncated, are scored and fitted with [CensoredDistributions](https://censoreddistributions.epiaware.org/stable/), whose documentation shows how.

## Related packages

- [ConvolvedDistributions.jl](https://convolveddistributions.epiaware.org/stable/) builds the serial interval as a sum and difference of delays.
- [ComposedDistributions.jl](https://composeddistributions.epiaware.org/dev/) races a generation time against blockers such as isolation, for the realised generation time.
- [ModifiedDistributions.jl](https://modifieddistributions.epiaware.org/dev/) tilts a generation time by the growth rate, for the backward generation time.
- [CensoredDistributions.jl](https://censoreddistributions.epiaware.org/stable/) supplies the censoring and truncation of event pairs.
- [DistributionsInference.jl](https://distributionsinference.epiaware.org/stable/) fits a generation time to data.
- [ComposableRecurrences.jl](https://composablerecurrences.epiaware.org/dev/) takes a generation time as a renewal kernel, with its day 0 mass as same-day transmission.
- [LoweredDistributions.jl](https://lowereddistributions.epiaware.org/stable/) turns a generation time into a chain of compartments.

## Where to learn more

- [GitHub Repository](https://github.com/EpiAware/GenerationTime.jl)

## Contributors

Thanks to everyone who has contributed.

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<table>
  <tbody>
    <tr>
      <td align="center" valign="top" width="14.28%"><a href="https://github.com/seabbs"><img src="https://avatars.githubusercontent.com/u/20317649?v=4" width="100px;" alt="Sam Abbott"/><br /><sub><b>Sam Abbott</b></sub></a><br /><a href="https://github.com/EpiAware/GenerationTime.jl/commits?author=seabbs" title="code">💻</a> <a href="https://github.com/EpiAware/GenerationTime.jl/pulls?q=is%3Apr+reviewed-by%3Aseabbs" title="review">👀</a></td>
    </tr>
  </tbody>
</table>
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors!
Please open an issue or pull request on [GitHub](https://github.com/EpiAware/GenerationTime.jl).
This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use GenerationTime in your work, please cite it.
Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/GenerationTime.jl).

## Code of conduct

Please note that the GenerationTime project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
