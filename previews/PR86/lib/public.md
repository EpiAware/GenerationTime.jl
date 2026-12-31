# Public API — GenerationTime.jl

Build generation times from compartmental stages, growth and interventions,
and turn them into serial intervals, as distributions that work anywhere
Distributions.jl does.

# Examples

```julia
using GenerationTime, Distributions
si = serial_interval(Gamma(2.5, 2.0), LogNormal(1.6, 0.5))
```

## `backward`

Build the backward generation time during exponential growth at rate `r`.

Looking back from an infectee, recent infectors are over-represented when
incidence grows, because there were more infections recently.
With incidence ``i(t) \propto e^{r t}`` in the renewal equation, the share of
infections at ``t`` whose infector was infected ``\tau`` earlier is
proportional to ``i(t - \tau) g(\tau)``, so the backward generation time has
density proportional to ``g(\tau) e^{-r \tau}``, where ``g`` is the density
of `gt`.
This is

```julia
tilt(gt, -r)
```

from ModifiedDistributions, which stays in the family of a `Gamma`,
`Exponential` or `Normal` generation time.
A negative `r`, for a declining epidemic, needs the moment generating function
of `gt` to be finite at `-r`, and otherwise throws a `DomainError`.
For a tail heavier than exponential, such as a `LogNormal`, truncate it first,
for example `truncated(gt; upper = 60)`.

The tilt inverts: for a backward generation time `b` observed during growth at
rate `r`, `backward(b, -r)` recovers the generation time.
Looking forward from a cohort of infectors during steady exponential growth,
the forward generation time is `gt` itself; it changes only as susceptibles
are depleted (Champredon and Dushoff, 2015,
[doi:10.1098/rspb.2015.2026](https://doi.org/10.1098/rspb.2015.2026)).

# Arguments

- `gt`: the generation time, a non-negative continuous distribution.
- `r`: the epidemic growth rate.

# Examples

```jldoctest
julia> using Distributions

julia> gt = Gamma(2.5, 2.0);

julia> b = GenerationTime.backward(gt, 0.15);

julia> (shape(b), round(scale(b); digits = 4))
(2.5, 1.5385)

julia> scale(GenerationTime.backward(b, -0.15)) ≈ scale(gt)
true
```

## `generation_time`

Build the generation time implied by a compartmental model.

An infected individual moves through stages, and stage ``k`` transmits at rate ``v_k``.
The generation time is the time from infection to an onward infection, so its density is proportional to the expected infectiousness at time ``t``,

```math
g(t) = \frac{\alpha^\top e^{S t} v}{\alpha^\top (-S)^{-1} v},
```

where ``S`` is the sub-generator of the stages and ``\alpha`` their initial distribution.
The normalising constant ``\alpha^\top (-S)^{-1} v`` is ``R_0`` for the same model.
This is

```julia
MatrixExponential(initial_distribution(stages), subgenerator(stages), infectiousness)
```

so any stage topology that LoweredDistributions represents works, including branching and early exits.
For a `PiecewiseCTMC`, whose rates change at given times since infection, the chain itself takes the place of `subgenerator(stages)`.
`lower(gt)` goes the other way, from a generation time to compartments.
The methods are defined in an extension, so load LoweredDistributions to use them.

    generation_time(F, V; r = 0)

The same law from the matrices of a next-generation calculation, as for `reproduction_number(NextGeneration(V), F)` in ReproductionNumber.
`F[i, j]` is the rate at which an individual in stage `j` creates new infections in stage `i`, and `V` holds the transitions between and out of the stages, so ``S = -V^\top``.

When new infections all enter one stage `e`, the single non-zero row of `F`, ``\alpha`` is the indicator of stage `e` and ``v`` is `F[e, :]`.
This covers every model where infection starts in one compartment, whatever the stage topology, and the result does not depend on `r`.
Without ReproductionNumber this is computed directly, with the zero rows of `F` held fixed, so a gradient does not flow into an entry of `F` that is zero.
With ReproductionNumber loaded every `F` goes through the eigenvectors below, which carry that gradient and ask the same of `r` as for several entry stages.

When new infections enter several stages, the entry mix and the stage weights come from the dominant eigenvectors of ``K = F (rI + V)^{-1}``,

```math
g(t) \propto u^\top F e^{-V t} w,
```

with ``w`` the right eigenvector, the mix of new infections across stages, and ``u`` the left eigenvector, their reproductive values.
At `r = 0` this is the generation time of a cohort weighted by ``R_0``.
At the epidemic's growth rate `r` it is the intrinsic generation interval, and Euler-Lotka is ``R_r \int_0^\infty e^{-r t} g(t) \, dt = 1``, with ``R_r = u^\top F V^{-1} w`` the normalising constant at that `r`.
``R_r`` is not ``R_0`` when new infections enter several stages, because ``u`` and ``w`` depend on `r`.
`r` may be negative but must exceed minus the slowest exit rate of the stages, the smallest real part of an eigenvalue of `V`, so that ``(rI + V)^{-1}`` exists; ReproductionNumber checks this.
This case needs ReproductionNumber loaded, which supplies the eigenvectors and their derivatives.

# Arguments

- `stages`: the infected stages, any LoweredDistributions lowering with a sub-generator, such as a `Coxian`, `ErlangChain` or `PhaseType`.
- `infectiousness`: the transmission rate of each stage, zero for a latent stage.
- `F`: the new-infection rates into the infected stages.
- `V`: the transition rates between and out of the infected stages.

# Keyword Arguments

- `r`: the growth rate that weights the entry stages, zero by default; it must be finite, and it changes the result only when new infections enter several stages.

# Throws

- `DimensionMismatch` when `F` and `V` are not square and the same size.
- `ArgumentError` when `r` is not finite, an entry of `F` is negative or `NaN`, or `F` has no non-zero row.

# Examples

An SEIR model with a mean latent period of 5 days and a mean infectious period of 4 days has a mean generation time of 9 days.

```jldoctest
julia> using LoweredDistributions, Distributions

julia> gt = generation_time(Coxian([0.2, 0.25], [1.0, 1.0]), [0.0, 0.5]);

julia> mean(gt)
9.0

julia> F = [0.0 0.5; 0.0 0.0]; V = [0.2 0.0; -0.2 0.25];

julia> mean(generation_time(F, V))
9.0
```

With two groups that both receive new infections, ReproductionNumber supplies the weights.

```jldoctest
julia> using LoweredDistributions, ReproductionNumber, Distributions

julia> F = [0.6 0.2; 0.3 0.3]; V = [0.4 0.0; 0.0 0.2];

julia> round(mean(generation_time(F, V)); digits = 2)
3.75
```

## `realised`

Build the realised generation time when interventions can block transmission.

Each blocker is a delay from the infector's infection, such as the time to
isolation, and the earliest blocker stops onward transmission.
The realised generation time is the law of the transmission time given that it
happens before every blocker, with density proportional to
``g(t) \prod_k S_k(t)``, where ``g`` is the density of `gt` and ``S_k`` the
survival function of blocker ``k``.
This is

```julia
outcome_time(compete(:transmit => gt, :block1 => b1, ...), :transmit)
```

from ComposedDistributions.
The share of transmission that is retained is
`probs(compete(:transmit => gt, :block1 => b1, ...)).transmit`, which a
reproduction number model can use to thin the offspring distribution, as in
the `controlled` unit of ReproductionNumber.

# Arguments

- `gt`: the generation time, a non-negative continuous distribution.
- `blockers`: one or more delays from infection to a blocking event, on the
  same time origin as `gt`.

# Examples

```jldoctest
julia> using Distributions

julia> gt = Gamma(2.5, 2.0); isolation = Gamma(3.0, 1.0);

julia> mean(GenerationTime.realised(gt, isolation)) < mean(gt)
true
```

## `serial_interval`

Build the serial interval from a generation time and an incubation period.

The serial interval is the time from symptom onset in an infector to symptom
onset in their infectee.
With generation time ``G`` and independent incubation periods ``I_1`` for
the infector and ``I_2`` for the infectee, it is ``S = G + I_2 - I_1``.
This is

```julia
convolved(gt, difference(incubation, incubation))
```

so the result is a `UnivariateDistribution` on the real line and can be
negative.
Both incubation periods are also taken as independent of the generation
time.
When infectiousness is tied to symptom onset, people who transmit early also
tend to show symptoms early, so ``G`` and ``I_1`` are positively correlated
and the true serial interval has the same mean but a smaller variance than
this one.

# Arguments

- `gt`: the generation time, any `UnivariateDistribution`, including
  censored, convolved or composed laws, or a duck-typed distribution that
  implements the Distributions.jl univariate interface.
- `incubation`: the incubation period, used for both the infector and the
  infectee, with the same options as `gt`.

A duck-typed `gt` must be continuous and, under AD, define
`EpiAwareADTools.primal_distribution`.

# Examples

```jldoctest
julia> using Distributions

julia> si = serial_interval(Gamma(2.5, 2.0), LogNormal(1.6, 0.5));

julia> mean(si) == mean(Gamma(2.5, 2.0))
true

julia> round(cdf(si, 0.0); digits = 3)
0.147
```
