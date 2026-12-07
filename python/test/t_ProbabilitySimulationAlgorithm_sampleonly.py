#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


class SampleMaximum(ot.PythonRandomVector):
    """Sampler for an order statistic, without an explicit distribution."""

    def __init__(self):
        super().__init__(1)
        self.distribution = ot.Uniform(-1.0, 1.0)

    def getRealization(self):
        return self.distribution.getSample(59).getMax()

    def getSample(self, size):
        return [self.getRealization() for _ in range(size)]


def fixed_budget(algorithm):
    algorithm.setMaximumOuterSampling(200)
    algorithm.setBlockSize(10)
    algorithm.setMaximumCoefficientOfVariation(-1.0)
    algorithm.setMaximumStandardDeviation(-1.0)


rv = ot.RandomVector(SampleMaximum())
threshold = 0.9
event = ot.ThresholdEvent(rv, ot.GreaterOrEqual(), threshold)
ot.RandomGenerator.SetSeed(7)
sample = rv.getSample(2000)
expected = [[float(row[0] >= threshold)] for row in sample]
ot.RandomGenerator.SetSeed(7)
ott.assert_almost_equal(event.getSample(2000), ot.Sample(expected), 0.0, 0.0)
ot.RandomGenerator.SetSeed(7)
ott.assert_almost_equal(event.getRealization(), expected[0], 0.0, 0.0)
ott.assert_almost_equal(event.getFrozenRealization([threshold]), [1.0], 0.0, 0.0)

algorithm = ot.ProbabilitySimulationAlgorithm(event)
fixed_budget(algorithm)
p = ot.Sample(expected).computeMean()[0]
exact = 1.0 - 0.95**59
for keep in (False, True):
    algorithm.setKeepSample(keep)
    ot.RandomGenerator.SetSeed(7)
    algorithm.run()
    result = algorithm.getResult()
    assert result.getOuterSampling() == 200
    ott.assert_almost_equal(result.getProbabilityEstimate(), p, 0.0, 1.0e-14)
    confidence = result.getProbabilityDistribution().computeBilateralConfidenceInterval(
        0.999
    )
    assert confidence.contains([exact])
    if keep:
        ott.assert_almost_equal(algorithm.getInputSample(), sample, 0.0, 0.0)
        ott.assert_almost_equal(
            algorithm.getOutputSample(), ot.Sample(expected), 0.0, 0.0
        )

# A configured design cannot be silently applied to an unspecified distribution.
with ott.assert_raises(TypeError):
    ot.ProbabilitySimulationAlgorithm(event, ot.LHSExperiment())
with ott.assert_raises(TypeError):
    algorithm.setExperiment(ot.LHSExperiment())

# Scalar distributed vectors are equivalent to the old explicit identity form.
normal = ot.RandomVector(ot.Normal())
direct = ot.ThresholdEvent(normal, ot.Less(), 0.2)
wrapped = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), normal), ot.Less(), 0.2
)
for experiment in (None, ot.LHSExperiment()):
    if experiment is None:
        check = ot.ProbabilitySimulationAlgorithm(wrapped)
        algorithm.setEvent(direct)
    else:
        check = ot.ProbabilitySimulationAlgorithm(wrapped, experiment)
        algorithm.setExperiment(experiment)
    fixed_budget(check)
    fixed_budget(algorithm)
    ot.RandomGenerator.SetSeed(99)
    check.run()
    ot.RandomGenerator.SetSeed(99)
    algorithm.run()
    ott.assert_almost_equal(
        algorithm.getResult().getProbabilityEstimate(),
        check.getResult().getProbabilityEstimate(),
        0.0,
        0.0,
    )
    ott.assert_almost_equal(
        algorithm.getResult().getVarianceEstimate(),
        check.getResult().getVarianceEstimate(),
        0.0,
        0.0,
    )

# Change back from a weighted experiment to native sampling.
algorithm.setEvent(event)
ot.RandomGenerator.SetSeed(7)
algorithm.run()
ott.assert_almost_equal(
    algorithm.getResult().getProbabilityEstimate(), p, 0.0, 1.0e-14
)
ott.assert_almost_equal(algorithm.getInputSample(), sample, 0.0, 0.0)

with ott.assert_raises(TypeError):
    ot.ThresholdEvent(ot.RandomVector(ot.Normal(2)), ot.Greater(), 0.0)
