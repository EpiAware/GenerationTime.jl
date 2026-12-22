# [ReproductionNumber extension](@id extension-reproduction-number)

`GenerationTimeReproductionNumberExt` is loaded automatically when ReproductionNumber is available alongside GenerationTime.

It lets [`generation_time`](@ref)`(F, V; r)` handle new infections that enter several stages.
ReproductionNumber supplies the dominant eigenvectors of the next-generation matrix, which weight the entry stages.

```@example reproduction
using GenerationTime, LoweredDistributions, ReproductionNumber, Distributions

F = [0.6 0.2; 0.3 0.3]
V = [0.4 0.0; 0.0 0.2]
mean(generation_time(F, V))
```
