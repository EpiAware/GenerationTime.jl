# LoweredDistributions extension

`GenerationTimeLoweredDistributionsExt` is loaded automatically when LoweredDistributions is available alongside GenerationTime.

It adds the methods of [`generation_time`](/lib/public#GenerationTime.generation_time): from the infected stages of a lowering and their infectiousness, and from the matrices `F` and `V` of a next-generation calculation. Both return LoweredDistributions' `MatrixExponential`.

```julia
using GenerationTime, LoweredDistributions, Distributions

gt = generation_time(Coxian([0.2, 0.25], [1.0, 1.0]), [0.0, 0.5])
mean(gt)
```

```ansi
9.0
```
