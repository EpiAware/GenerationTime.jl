# Interventions and the realised generation time

Isolation, quarantine and treatment can stop someone transmitting before their infectiousness runs out. The generation time (GT) of the transmissions that still happen is then shorter than the GT without the intervention. `GenerationTime.realised` builds it as a race between transmission and the events that block it.

Besides GenerationTime, this page loads Distributions, ComposedDistributions and ConvolvedDistributions, and AlgebraOfGraphics, CairoMakie and DataFramesMeta for the plots. [Set up](/tutorials/index#setup) shows how to get them.

## Isolation shortens the GT

An infector transmits after a GT, and is isolated after a delay from their own infection. A transmission happens only if it comes before isolation, so the later ones are lost.

```julia
using GenerationTime, Distributions
using ComposedDistributions: compete, probs
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

gt = Gamma(2.5, 2.0)
isolation = Gamma(3.0, 1.0)
realised = GenerationTime.realised(gt, isolation)

ts = 0:0.1:20
gt_df = vcat(
    DataFrame(t = ts, density = pdf.(gt, ts), gt = "Without isolation"),
    DataFrame(t = ts, density = pdf.(realised, ts), gt = "With isolation")
)
draw(
    data(gt_df) * mapping(:t, :density, color = :gt => "Distribution") *
        visual(Lines, linewidth = 2);
    axis = (xlabel = "Generation time (days)", ylabel = "Density"),
    legend = (position = :bottom,)
)
```

![](ckoeiqv.png){width=600px height=450px}

The share of transmissions that isolation leaves in place comes from the same race. A reproduction number model can thin the offspring distribution by it.

```julia
probs(compete(:transmit => gt, :isolate => isolation)).transmit
```

```ansi
0.29580291569591516
```

Isolation leaves about 30% of transmissions in place.

## Several blockers

Each extra blocker, such as treatment, takes part in the same race, and the earliest one stops transmission.

```julia
treatment = Exponential(6.0)
mean(GenerationTime.realised(gt, isolation, treatment))
```

```ansi
2.1846625766871166
```

Adding treatment to isolation takes the mean realised GT from about 2.5 to 2.2 days.

## A GT from contact data

Contact tracing can record when an infector meets the people they infect, counted from when the infector becomes infectious. Contacts transmit only while the infector is infectious, so a contact interval is cut short by the end of the infectious period. The GT is the latent period plus that cut-short contact interval. `realised` gives the contact interval that comes before the end of the infectious period, and ConvolvedDistributions adds the latent period.

```julia
using ConvolvedDistributions: convolved

latent = Gamma(3.0, 1.0)
contact = Exponential(2.0)
infectious = Gamma(4.0, 1.0)
contact_gt = convolved(latent, GenerationTime.realised(contact, infectious))
mean(contact_gt)
```

```ansi
4.343589743589744
```

This rests on three assumptions:
- the latent period, contact interval and infectious period are independent;

- the contact interval is counted from when the infector becomes infectious;

- every contact during the infectious period transmits with the same probability.

If infectiousness changes over the infectious period, the contact interval has to be weighted by it instead.
