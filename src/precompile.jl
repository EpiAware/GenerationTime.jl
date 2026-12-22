# Compile the README's first calls when the package is precompiled, so they
# run quickly the first time.
@setup_workload begin
    gt = Gamma(2.5, 2.0)
    incubation = LogNormal(1.6, 0.5)
    @compile_workload begin
        si = serial_interval(gt, incubation)
        mean(si)
        std(si)
        cdf(si, 0.0)
        rand(si, 10)
        loglikelihood(si, [3.0, -1.0, 6.0])
    end
end
