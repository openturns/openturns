#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()
ot.RandomGenerator.SetSeed(0)

sample = ot.Normal(0.5, 2.0).getSample(50)
factory = ot.MaximumLikelihoodFactory(ot.Normal())

# The weighted maximum likelihood of a Normal distribution has a closed form:
# the weighted mean, and the variance whose divisor is the total weight.
weights = ot.Point([1.0, 2.0, 1.0, 0.0, 3.0] + [1.0] * 45)
totalWeight = 0.0
for i in range(sample.getSize()):
    totalWeight += weights[i]
mean = 0.0
for i in range(sample.getSize()):
    mean += weights[i] * sample[i][0]
mean /= totalWeight
variance = 0.0
for i in range(sample.getSize()):
    variance += weights[i] * (sample[i][0] - mean) ** 2
variance /= totalWeight
expected = ot.Point([mean, variance**0.5])

observed = factory.build(sample, weights).getParameter()
ott.assert_almost_equal(
    observed, expected, 1.0e-4, 1.0e-6, "the weighted estimate must match the closed form"
)

# Unit weights give the unweighted estimate
unitWeights = ot.Point([1.0] * sample.getSize())
ott.assert_almost_equal(
    factory.build(sample, unitWeights).getParameter(),
    factory.build(sample).getParameter(),
    1.0e-4,
    1.0e-6,
    "unit weights must give the unweighted estimate",
)

# Integer weights are the same as repeating the observations
expanded = ot.Sample(0, 1)
for i in range(sample.getSize()):
    for j in range(int(weights[i])):
        expanded.add(sample[i])
ott.assert_almost_equal(
    factory.build(expanded).getParameter(),
    expected,
    1.0e-4,
    1.0e-6,
    "the expanded sample must give the same estimate as the integer weights",
)

# A zero weight removes the observation from the objective
positiveWeights = ot.Point([1.0, 2.0, 0.0, 0.0, 3.0] + [1.0] * 45)
subsample = ot.Sample(0, 1)
for i in range(sample.getSize()):
    for j in range(int(positiveWeights[i])):
        subsample.add(sample[i])
ott.assert_almost_equal(
    factory.build(sample, positiveWeights).getParameter(),
    factory.build(subsample).getParameter(),
    1.0e-4,
    1.0e-6,
    "a zero weight must remove the observation from the objective",
)

# A finite weight vector proportional to the uniform one gives the uniform fit,
# even when a naive sum of its entries would overflow: [1e308, 1e308] is
# proportional to [1, 1], so the normalization divides by the largest weight
# before summing instead of rejecting the input.
ott.assert_almost_equal(
    factory.build(sample, ot.Point([1.0e308] * sample.getSize())).getParameter(),
    factory.build(sample).getParameter(),
    1.0e-4,
    1.0e-6,
    "finite weights which overflow a naive sum must be normalized by the largest weight",
)

# The weights are not uniform, so the estimate is different from the unweighted one
assert abs(observed[0] - factory.build(sample).getParameter()[0]) > 1.0e-3

# The weight validation rejects any input which would give nan weights after the
# normalization: a negative value or a nan fails the nonnegativity check written
# in its negated form, an infinity passes it but is caught by the finiteness
# check, and an infinite weight would turn the total weight into inf, giving nan
# normalized weights.
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([1.0, -1.0] + [1.0] * 48))
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([float("nan")] + [1.0] * 49))
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([float("inf")] + [1.0] * 49))
# A total weight of zero makes the normalization undefined
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([0.0] * sample.getSize()))
# The weights must have one value per observation
with ott.assert_raises(Exception):
    factory.build(sample, ot.Point([1.0] * (sample.getSize() - 1)))
with ott.assert_raises(Exception):
    factory.build(ot.Sample(0, 1), ot.Point())

# A zero-weight point outside the support of the family must not poison the
# objective: the weighted maximum likelihood of a Uniform distribution on
# {0.1, 0.9, 10.0} with weights {1, 1, 0} is the pair (0.1, 0.9). With the old
# accumulation, the log PDF of 10.0 is -inf, the product 0 * (-inf) is nan and
# the objective is the constant penalty for every upper bound below 10.0, so the
# optimizer cannot move. The zero weight now removes the point from the
# objective exactly as it removes it from the gradient. Both endpoints are
# identified: the likelihood 1 / (b - a) is largest on the smallest interval
# which contains the two positive-weight observations.
uniformFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.0, 0.9))
# The likelihood has a kink where each observation enters the support; Cobyla
# handles it better than a gradient based solver, which can stop short of the
# lower endpoint.
uniformFactory.setOptimizationAlgorithm(ot.Cobyla())
outOfSupport = ot.Sample([[0.1], [0.9], [10.0]])
uniformWeights = ot.Point([1.0, 1.0, 0.0])
uniformParameter = uniformFactory.build(outOfSupport, uniformWeights).getParameter()
ott.assert_almost_equal(
    uniformParameter,
    ot.Point([0.1, 0.9]),
    1.0e-2,
    1.0e-6,
    "the zero-weight point must not prevent the Uniform endpoints from reaching the MLE",
)

# The all-known early return restores the parameter order: the known indices
# need not be sorted, so each value is placed at its indexed position even when
# nothing is estimated.
permutedFactory = ot.MaximumLikelihoodFactory(ot.Normal())
permutedFactory.setKnownParameter([1, 0], [2.0, 10.0])
permutedParameter = permutedFactory.build(
    ot.Sample([[10.0]]), ot.Point([1.0])
).getParameter()
ott.assert_almost_equal(
    permutedParameter,
    ot.Point([10.0, 2.0]),
    0.0,
    0.0,
    "the all-known parameter must be in the parameter order",
)

# The all-known shortcut must not return a fixed vector which assigns a zero
# density to a positive weight observation: the weighted fit promises a usable
# parameter, so the shortcut applies the same usability check as the
# optimization and rejects the fixed vector. A zero weight row outside the
# support does not prevent the shortcut, the weighted call below with a usable
# interval and a zero-weight point outside it succeeds.
fixedFactory = ot.MaximumLikelihoodFactory(ot.Uniform())
fixedFactory.setKnownParameter([0, 1], [0.2, 0.8])
with ott.assert_raises(RuntimeError):
    fixedFactory.build(ot.Sample([[0.1]]), ot.Point([1.0]))
fixedFactory.setKnownParameter([0, 1], [0.0, 1.0])
fixedParameter = fixedFactory.build(
    ot.Sample([[0.1], [10.0]]), ot.Point([1.0, 0.0])
).getParameter()
ott.assert_almost_equal(
    fixedParameter,
    ot.Point([0.0, 1.0]),
    0.0,
    0.0,
    "the shortcut must accept usable fixed parameters, even with a zero weight row outside the support",
)

assert "MaximumLikelihoodFactory" in str(factory)
