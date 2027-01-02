#!/usr/bin/env python

import openturns as ot


size = 8
for method in ["MonteCarlo", "LHS", "QMC"]:
    ot.ResourceMap.SetAsString("SobolIndicesExperiment-SamplingMethod", method)
    for dimension in [2, 3]:
        distribution = ot.Normal(dimension)
        for computeSecondOrder in [False, True]:
            experiment = ot.SobolIndicesExperiment(
                distribution, size, computeSecondOrder
            )
            print("experiment=", experiment)
            ot.RandomGenerator.SetSeed(0)
            sample = experiment.generate()
            print("sample=", sample)
            print("size=", sample.getSize())

# Wrapped designs that ignore the doubled distribution are rejected before
# indexing the generated sample.
fixed = ot.FixedExperiment(ot.Sample([[0.0], [1.0]]))
try:
    ot.SobolIndicesExperiment(fixed, False).generate()
except TypeError as exc:
    assert "twice the input dimension" in str(exc)
else:
    raise AssertionError("A fixed design must not be reorganized as a doubled sample")
