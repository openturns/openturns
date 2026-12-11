#! /usr/bin/env python

import math
import os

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

# A strictly positive weight which underflows to zero in the normalization is
# still a positive weight, so its row is checked: the fixed Uniform(0, 1) gives no
# density to 2.0, and the fit must refuse it instead of dropping the row as if
# the caller had given it a zero weight
underflowFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.0, 1.0))
underflowFactory.setKnownParameter([0, 1], [0.0, 1.0])
with ott.assert_raises(RuntimeError):
    underflowFactory.build(ot.Sample([[0.5], [2.0]]), ot.Point([1.0e308, 1.0e-100]))

# The bounded objective of the class scales the gradient by the width of the box,
# so a finite derivative in the parameter space can still overflow: the solver
# receives the zero matrix fallback of the objective instead of an infinite
# gradient. The box of the mean is wide enough to overflow the derivative of the
# log density at a point away from the estimate; the bounded path is shared with
# the unweighted fit, and the weighted call below is the one exercised here.
overflowFactory = ot.MaximumLikelihoodFactory(ot.Normal())
overflowFactory.setKnownParameter([1], [1.0])
overflowFactory.setOptimizationBounds(ot.Interval([0.0], [1.0e308]))
overflowParameter = overflowFactory.build(
    ot.Sample([[4.0]]), ot.Point([1.0])
).getParameter()
assert math.isfinite(overflowParameter[0]), overflowParameter

# The default configuration of the fallback comes from the ResourceMap
assert not factory.getUseMultiStart()
assert factory.getMultiStartNbPoints() == 10

# A single starting point is the warm starting point alone, which is the first
# attempt, so it is not a fallback
factory.setUseMultiStart(True)
assert factory.getUseMultiStart()
factory.setMultiStartNbPoints(4)
assert factory.getMultiStartNbPoints() == 4
with ott.assert_raises(Exception):
    factory.setMultiStartNbPoints(1)
with ott.assert_raises(Exception):
    factory.setMultiStartNbPoints(0)

# Closed bounds whose dimension matches the one of the parameters do not change
# a successful estimate, with the flag on or off
factory.setOptimizationBounds(ot.Interval([-5.0, 0.1], [5.0, 5.0]))
withFlagOn = factory.build(sample, weights).getParameter()
factory.setUseMultiStart(False)
withoutFlagOn = factory.build(sample, weights).getParameter()
ott.assert_almost_equal(
    withFlagOn,
    withoutFlagOn,
    1.0e-4,
    1.0e-6,
    "the fallback flag must not change a successful estimate",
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

# The MultiStart fallback is exercised, not merely configured: the primary
# solver is given a single evaluation, so it returns its starting point, a
# Uniform distribution (0.2, 0.8) which excludes the smallest and the largest
# observations and is therefore unusable. The closed box contains intervals
# which cover the sample, and the MultiStart fallback starts from low
# discrepancy points of that box, so at least one of them is usable. Without the
# fallback the same settings raise, which proves that the successful fit comes
# from the MultiStart and not from the primary solver. The starting points come
# a scrambled Sobol sequence whose scrambling is a congruential map driven by a
# ResourceMap key, so two identical calls give the same estimate.
fallbackFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.2, 0.8))
fallbackFactory.setOptimizationBounds(ot.Interval([0.0, 0.8], [0.2, 1.0]))
primarySolver = ot.Cobyla()
primarySolver.setMaximumCallsNumber(1)
primarySolver.setCheckStatus(False)
fallbackFactory.setOptimizationAlgorithm(primarySolver)
fallbackFactory.setMultiStartNbPoints(64)
boundedSample = ot.Sample([[0.1], [0.9]])
boundedWeights = ot.Point([1.0, 1.0])
fallbackFactory.setUseMultiStart(False)
with ott.assert_raises(Exception):
    fallbackFactory.build(boundedSample, boundedWeights)
fallbackFactory.setUseMultiStart(True)
firstFallback = fallbackFactory.build(boundedSample, boundedWeights)
secondFallback = fallbackFactory.build(boundedSample, boundedWeights)
assert (
    firstFallback.getParameter() == secondFallback.getParameter()
), "the MultiStart fallback must be deterministic"
fallbackRange = firstFallback.getRange()
assert fallbackRange.getLowerBound()[0] <= 0.1 + 1.0e-12, fallbackRange
assert fallbackRange.getUpperBound()[0] >= 0.9 - 1.0e-12, fallbackRange

# A stop request is not retried: the stop callback flags the primary result as
# INTERRUPTION on its first evaluation, and the factory must not start another
# solver after the caller asked to stop. The MultiStart fallback configured
# here succeeds when the primary is not interrupted, so a retry would return a
# fit: the interrupted fit must raise instead.
interruptedFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.2, 0.8))
interruptedFactory.setOptimizationBounds(ot.Interval([0.0, 0.8], [0.2, 1.0]))
interruptedSolver = ot.Cobyla()
interruptedSolver.setStopCallback(lambda: True)
interruptedFactory.setOptimizationAlgorithm(interruptedSolver)
interruptedFactory.setMultiStartNbPoints(64)
interruptedFactory.setUseMultiStart(True)
with ott.assert_raises(Exception):
    interruptedFactory.build(boundedSample, boundedWeights)

# The Cobyla rescue is a second attempt of the same fit, so it polls the same
# stop callback as the primary. The callback lets the single evaluation of the
# primary through and stops on the first evaluation of the rescue, which must
# then report the failure instead of returning a fit the caller did not wait
# for. Without the forwarded callback the rescue would find the covering
# interval, as the MultiStart case above does.
rescueStopCalls = []


def stopDuringRescue():
    rescueStopCalls.append(1)
    return len(rescueStopCalls) >= 2


rescueStopFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.2, 0.8))
rescueStopFactory.setOptimizationBounds(ot.Interval([0.0, 0.8], [0.2, 1.0]))
rescueStopSolver = ot.Cobyla()
rescueStopSolver.setMaximumCallsNumber(1)
rescueStopSolver.setCheckStatus(False)
rescueStopSolver.setStopCallback(stopDuringRescue)
rescueStopFactory.setOptimizationAlgorithm(rescueStopSolver)
rescueStopFactory.setUseMultiStart(False)
with ott.assert_raises(Exception):
    rescueStopFactory.build(boundedSample, boundedWeights)
assert len(rescueStopCalls) >= 2, "the rescue did not poll the stop callback"

# The configured duration bounds each attempt separately: the timeout of the
# primary attempt is copied to the Cobyla fallback, so the fallback cannot run
# unbounded after the primary has timed out. With a duration which expires
# before the first evaluation, both attempts time out and the fit raises; a
# fallback without the copied duration would find the covering interval.
durationFactory = ot.MaximumLikelihoodFactory(ot.Uniform(0.2, 0.8))
durationFactory.setOptimizationBounds(ot.Interval([0.0, 0.8], [0.2, 1.0]))
timedSolver = ot.Cobyla()
timedSolver.setMaximumTimeDuration(1.0e-9)
timedSolver.setCheckStatus(False)
durationFactory.setOptimizationAlgorithm(timedSolver)
durationFactory.setUseMultiStart(False)
with ott.assert_raises(Exception):
    durationFactory.build(boundedSample, boundedWeights)

# An optimization over a closed box where no parameter vector is admissible:
# every evaluation of the objective returns the penalty floor, so the optimum
# is rejected and the fallback cannot help. With the flag off, the fallback is
# the derivative free Cobyla retry from the warm starting point; with the flag
# on, it is a MultiStart over low discrepancy starting points in the box. Both
# report the failure.
factory.setUseMultiStart(False)
factory.setOptimizationBounds(ot.Interval([-10.0, -2.0], [10.0, -1.0]))
assert not factory.getUseMultiStart()
with ott.assert_raises(Exception):
    factory.build(sample, weights)
factory.setUseMultiStart(True)
assert factory.getUseMultiStart()
with ott.assert_raises(Exception):
    factory.build(sample, weights)

# With the flag on, a fully penalized optimum is rejected in the unweighted path
# too, and the failure is reported as before. Here the known value of the second
# parameter is inadmissible, so no optimization can succeed, whatever the
# starting points of the fallback.
factory2 = ot.MaximumLikelihoodFactory(ot.Normal())
factory2.setKnownParameter([1], [-1.5])
factory2.setUseMultiStart(True)
factory2.setOptimizationBounds(ot.Interval([-10.0], [10.0]))
with ott.assert_raises(TypeError):
    factory2.build(sample)

# Without the flag, an unweighted optimization which lands on a fully penalized
# optimum is not rejected, and the failure comes from setting the parameters of
# the distribution at the end of the build, exactly as before the fallback
factory2.setUseMultiStart(False)
with ott.assert_raises(TypeError):
    factory2.build(sample)

factory.setOptimizationBounds(ot.Interval())
factory.setUseMultiStart(False)

assert "MaximumLikelihoodFactory" in str(factory)

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    factory.setOptimizationBounds(ot.Interval([-5.0, 0.1], [5.0, 5.0]))
    factory.setUseMultiStart(True)
    factory.setMultiStartNbPoints(7)
    fileName = "t_MaximumLikelihoodFactory_weighted.xml"
    study = ot.Study(fileName)
    study.add("factory", factory)
    study.save()
    study2 = ot.Study(fileName)
    study2.load()
    loaded = ot.MaximumLikelihoodFactory(ot.Normal())
    study2.fillObject("factory", loaded)
    assert loaded.getUseMultiStart()
    assert loaded.getMultiStartNbPoints() == 7
    assert loaded.getOptimizationBounds().getDimension() == 2
    os.remove(fileName)
