#!/usr/bin/env python

import bisect
import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()


def sample_values(sample):
    return [sample[i, 0] for i in range(sample.getSize())]


def weighted_quantile(values, weights, alpha):
    """Independent lower weighted empirical inverse."""
    total = sum(weights)
    pairs = sorted(zip(values, weights))
    cumulative = 0.0
    for value, weight in pairs:
        cumulative += weight / total
        if cumulative >= alpha:
            return value
    return pairs[-1][0]


def weighted_woodruff(values, weights, alpha, beta):
    """Independent weighted Woodruff interval and standard error."""
    total = sum(weights)
    normalized = [weight / total for weight in weights]
    pairs = sorted(zip(values, normalized))
    ys = [pair[0] for pair in pairs]
    ws = [pair[1] for pair in pairs]
    estimate = weighted_quantile(values, weights, alpha)
    cdf = sum(wi for yi, wi in zip(ys, ws) if yi <= estimate)
    low_square = sum(wi * wi for yi, wi in zip(ys, ws) if yi <= estimate)
    high_square = sum(wi * wi for yi, wi in zip(ys, ws) if yi > estimate)
    variance = (1.0 - cdf) ** 2 * low_square + cdf ** 2 * high_square
    z = ot.Normal().computeQuantile(0.5 * (1.0 + beta))[0]
    half_width = z * math.sqrt(variance)
    lower = weighted_quantile(values, weights, alpha - half_width)
    upper = weighted_quantile(values, weights, alpha + half_width)
    lower = min(lower, estimate)
    upper = max(upper, estimate)
    return lower, upper, (upper - lower) / (2.0 * z)


def binomial_coverage(size, alpha, rank1, rank2):
    """P(rank1 + 1 <= B <= rank2) for B ~ Binomial(size, alpha).

    The ranks are zero-based order-statistic indices, so the event that
    the interval [Y_(rank1), Y_(rank2)] covers the quantile is
    rank1 + 1 <= B <= rank2.
    """
    return sum(
        math.comb(size, k) * alpha ** k * (1.0 - alpha) ** (size - k)
        for k in range(rank1 + 1, rank2 + 1)
    )


COVERAGE_EXACT = otexp.QuantileSimulationResultImplementation.COVERAGE_EXACT
COVERAGE_ASYMPTOTIC = otexp.QuantileSimulationResultImplementation.COVERAGE_ASYMPTOTIC
COVERAGE_ANYTIME_VALID = otexp.QuantileSimulationResultImplementation.COVERAGE_ANYTIME_VALID
COVERAGE_NONE = otexp.QuantileSimulationResultImplementation.COVERAGE_NONE
EMPIRICAL_INVERSE = otexp.QuantileSimulationResultImplementation.EMPIRICAL_INVERSE
INTERPOLATED = otexp.QuantileSimulationResultImplementation.INTERPOLATED

# ---------------------------------------------------------------------
# 1. Known-answer benchmark: deterministic weighted sample
# ---------------------------------------------------------------------
values = [0.0, 1.0, 2.0, 3.0, 4.0]
weights = [1.0, 2.0, 3.0, 2.0, 2.0]
sample = ot.Sample([[value] for value in values])
fixed = ot.FixedExperiment(sample, weights)
output = ot.RandomVector(ot.Normal())
algo = otexp.MonteCarloQuantileSimulation(output, fixed, 0.5, 0.95)
algo.setKeepSample(True)
algo.run()
result = algo.getResult()

assert result.getQuantileEstimate() == 2.0, "weighted median"
assert result.getQuantileLevel() == 0.5
assert result.getConfidenceLevel() == 0.95
assert result.getEstimatorType() == EMPIRICAL_INVERSE
assert result.getCoverageType() == COVERAGE_NONE
assert result.getSampleSize() == len(values)
ott.assert_almost_equal(
    result.getEffectiveSampleSize(),
    1.0 / sum((w / sum(weights)) ** 2 for w in weights),
    1.0e-12, 1.0e-12)
assert result.getConvergenceHistory().getSize() == 1
assert result.isFixedSample()

# The retained sample is the fixed design, and the weights are the raw ones.
assert sample_values(algo.getOutputSample()) == values
assert [algo.getWeights()[i] for i in range(len(values))] == weights

# Weighted Woodruff interval, independently recomputed.
expected_lower, expected_upper, expected_error = weighted_woodruff(values, weights, 0.5, 0.95)
interval = result.getConfidenceInterval()
ott.assert_almost_equal(interval.getLowerBound()[0], expected_lower, 1.0e-12, 1.0e-12)
ott.assert_almost_equal(interval.getUpperBound()[0], expected_upper, 1.0e-12, 1.0e-12)
ott.assert_almost_equal(result.getStandardError(), expected_error, 1.0e-12, 1.0e-12)
assert interval.getLowerBound()[0] <= result.getQuantileEstimate() <= interval.getUpperBound()[0]

# A larger alpha selects a larger order statistic.
algo.setAlpha(0.95)
algo.run()
assert algo.getResult().getQuantileEstimate() == 4.0, "weighted upper quantile"

# The interpolated estimator is dispatched and reported.
algo.setAlpha(0.5)
algo.setEstimatorType(INTERPOLATED)
algo.run()
result = algo.getResult()
assert result.getEstimatorType() == INTERPOLATED
assert result.getCoverageType() == COVERAGE_NONE
ott.assert_almost_equal(result.getQuantileEstimate(), 5.0 / 3.0, 1.0e-12, 1.0e-12)

# ---------------------------------------------------------------------
# 2. Exact i.i.d. Monte Carlo path and binomial oracle
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(12345)
alpha = 0.95
beta = 0.95
size = 1000
algo = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo.setSampleSize(size)
algo.setKeepSample(True)
algo.run()
result = algo.getResult()

assert result.getCoverageType() == COVERAGE_EXACT
assert result.getEstimatorType() == EMPIRICAL_INVERSE
assert result.getSampleSize() == size
assert result.getEffectiveSampleSize() == float(size)
assert result.getOuterSampling() == 1

retained = sorted(sample_values(algo.getOutputSample()))
expected_estimate = retained[math.ceil(size * alpha) - 1]
assert result.getQuantileEstimate() == expected_estimate, "exact empirical inverse"

# The interval bounds are order statistics of the retained sample.
lower = result.getConfidenceInterval().getLowerBound()[0]
upper = result.getConfidenceInterval().getUpperBound()[0]
assert lower in retained
assert upper in retained
rank1 = bisect.bisect_left(retained, lower)
rank2 = bisect.bisect_right(retained, upper) - 1
assert rank1 <= rank2
assert retained[rank1] == lower
assert retained[rank2] == upper
coverage = binomial_coverage(size, alpha, rank1, rank2)
assert coverage >= beta - 1.0e-12, "exact interval coverage"
assert coverage <= beta + 0.01, "exact interval is not needlessly conservative"
assert lower <= result.getQuantileEstimate() <= upper

# ---------------------------------------------------------------------
# 3. Interpolated estimator on an i.i.d. sample
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(12345)
algo = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo.setSampleSize(size)
algo.setEstimatorType(INTERPOLATED)
algo.setKeepSample(True)
algo.run()
result = algo.getResult()
assert result.getEstimatorType() == INTERPOLATED
assert result.getCoverageType() == COVERAGE_EXACT
retained = sorted(sample_values(algo.getOutputSample()))
scalar_index = alpha * size - 0.5
index = int(math.floor(scalar_index))
fraction = scalar_index - index
expected = (1.0 - fraction) * retained[index] + fraction * retained[index + 1]
ott.assert_almost_equal(result.getQuantileEstimate(), expected, 1.0e-12, 1.0e-12)
# The exact interval is the order-statistic interval of the same ranks,
# independent of the interpolated point value.
lower = result.getConfidenceInterval().getLowerBound()[0]
upper = result.getConfidenceInterval().getUpperBound()[0]
rank1 = bisect.bisect_left(retained, lower)
rank2 = bisect.bisect_right(retained, upper) - 1
assert retained[rank1] == lower and retained[rank2] == upper
assert binomial_coverage(size, alpha, rank1, rank2) >= beta - 1.0e-12

# At a discrete quantile boundary the interpolated estimate can select the
# upper mass while the target quantile is the lower mass.  The exact
# order-statistic interval must still cover the target.  Draw independent
# Bernoulli samples until the lower-median boundary case (49 zeros out of
# 100) occurs.
bernoulli = ot.Bernoulli(0.5)
bernoulli_output = ot.RandomVector(bernoulli)
boundary_algo = otexp.MonteCarloQuantileSimulation(
    bernoulli_output, ot.MonteCarloExperiment(bernoulli, 100), 0.5, 0.95)
boundary_algo.setEstimatorType(INTERPOLATED)
boundary_algo.setKeepSample(True)
boundary_found = False
for seed in range(1000):
    ot.RandomGenerator.SetSeed(seed)
    boundary_algo.run()
    boundary_result = boundary_algo.getResult()
    values = sample_values(boundary_algo.getOutputSample())
    if values.count(0.0) == 49:
        boundary_found = True
        break
assert boundary_found, "no 49-zero Bernoulli draw found"
assert boundary_result.getCoverageType() == COVERAGE_EXACT
assert boundary_result.getQuantileEstimate() == 1.0
boundary_interval = boundary_result.getConfidenceInterval()
assert boundary_interval.getLowerBound()[0] <= 0.0
assert boundary_interval.getUpperBound()[0] >= 0.0
assert not (
    boundary_interval.getLowerBound()[0] == 1.0
    and boundary_interval.getUpperBound()[0] == 1.0
)

# ---------------------------------------------------------------------
# 4. Experiment dispatch: LHS, randomized QMC, deterministic QMC, IS
# ---------------------------------------------------------------------
distribution = ot.Normal()

# Latin hypercube: independent randomized replicates.  The Student
# interval on the replicate estimates is diagnostic only: the
# finite-design bias is not controlled as the replicate count grows.
lhs = ot.LHSExperiment(distribution, 100, True, True)
algo = otexp.MonteCarloQuantileSimulation(output, lhs, alpha, beta)
algo.setReplicateCount(20)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_NONE
assert result.getSampleSize() == 20 * 100
assert result.getEffectiveSampleSize() == 20 * 100.0
assert result.getOuterSampling() == 20
assert result.getConvergenceHistory().getSize() == 20
assert result.getConfidenceInterval().getLowerBound()[0] <= result.getQuantileEstimate()
assert result.getQuantileEstimate() <= result.getConfidenceInterval().getUpperBound()[0]
assert result.getReplicateCount() == 20
replicate_estimates = result.getReplicateEstimates()
assert replicate_estimates.getSize() == 20
assert all(math.isfinite(replicate_estimates[i]) for i in range(20))

# A Latin hypercube that reuses its shuffle gives correlated replicates:
# the replicate interval is rejected instead of reporting a false coverage.
algo = otexp.MonteCarloQuantileSimulation(output, ot.LHSExperiment(distribution, 100), alpha, beta)
with ott.assert_raises(TypeError):
    algo.run()

# Fixed strata without a random shift keep the same midpoint set whatever
# the shuffle: the empirical quantile is invariant to the order, so the
# replicate estimates are identical.
algo = otexp.MonteCarloQuantileSimulation(
    output, ot.LHSExperiment(distribution, 100, True, False), alpha, beta)
with ott.assert_raises(TypeError):
    algo.run()

# A centered multivariate Latin hypercube redraws independent coordinate
# permutations on every draw, so its point sets change even though the
# random shift is fixed.
multivariate_output = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x1", "x2"], ["x1 + x2"]),
    ot.RandomVector(ot.Normal(2)))
algo = otexp.MonteCarloQuantileSimulation(
    multivariate_output,
    ot.LHSExperiment(ot.Normal(2), 100, True, False),
    alpha, beta)
algo.setReplicateCount(5)
algo.run()
assert algo.getResult().getReplicateEstimates().getSize() == 5

# A Sobol wrapper hides the underlying Latin hypercube from the direct
# check.  A shuffle computed once still correlates the designs even with a
# random shift, so the replicate interval must be rejected as well.
sobol_lhs = ot.SobolIndicesExperiment(
    ot.LHSExperiment(distribution, 100, False, True), False
)
algo = otexp.MonteCarloQuantileSimulation(output, sobol_lhs, alpha, beta)
with ott.assert_raises(TypeError):
    algo.run()

# The Sobol wrapper doubles the distribution dimension, so a scalar inner
# Latin hypercube with a fixed random shift still redraws its coordinate
# permutations on every draw.
sobol_centered = ot.SobolIndicesExperiment(
    ot.LHSExperiment(distribution, 100, True, False), False
)
algo = otexp.MonteCarloQuantileSimulation(output, sobol_centered, alpha, beta)
algo.setReplicateCount(5)
algo.run()
assert algo.getResult().getReplicateEstimates().getSize() == 5

# A tensor product or fixed wrapper keeps its member distribution, so it
# cannot apply the doubled dimension requested by a Sobol wrapper: reject the
# nested configuration before indexing the generated design.
sobol_tensor = ot.SobolIndicesExperiment(
    ot.TensorProductExperiment([ot.LHSExperiment(distribution, 10, True, False)]),
    False,
)
tensor_output = ot.RandomVector(sobol_tensor.getDistribution())
algo = otexp.MonteCarloQuantileSimulation(tensor_output, sobol_tensor, alpha, beta)
algo.setReplicateCount(2)
with ott.assert_raises(TypeError):
    algo.run()

sobol_fixed = ot.SobolIndicesExperiment(
    ot.FixedExperiment(ot.Sample([[0.0], [1.0]])), False)
fixed_output = ot.RandomVector(sobol_fixed.getDistribution())
algo = otexp.MonteCarloQuantileSimulation(fixed_output, sobol_fixed, alpha, beta)
algo.setReplicateCount(2)
with ott.assert_raises(TypeError):
    algo.run()

nested_sobol = ot.SobolIndicesExperiment(sobol_tensor, False)
nested_output = ot.RandomVector(nested_sobol.getDistribution())
algo = otexp.MonteCarloQuantileSimulation(nested_output, nested_sobol, alpha, beta)
algo.setReplicateCount(2)
with ott.assert_raises(TypeError):
    algo.run()

# Deterministic quasi-Monte Carlo: no coverage guarantee.
qmc = ot.LowDiscrepancyExperiment(ot.SobolSequence(), distribution, 1024, False)
algo = otexp.MonteCarloQuantileSimulation(output, qmc, alpha, beta)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_NONE
assert result.getSampleSize() == 1024

# Deterministic quadrature rule: non-uniform positive weights, no coverage.
uniform_output = ot.RandomVector(ot.Uniform(0.0, 1.0))
quadrature = ot.GaussProductExperiment(ot.Uniform(0.0, 1.0), [7])
algo = otexp.MonteCarloQuantileSimulation(uniform_output, quadrature, 0.5, 0.95)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_NONE
assert result.getSampleSize() == 7
ott.assert_almost_equal(result.getQuantileEstimate(), 0.5, 1.0e-12, 1.0e-12)

# Randomized quasi-Monte Carlo: independent randomizations, diagnostic
# interval without a quantile coverage label.
qmc = ot.LowDiscrepancyExperiment(ot.SobolSequence(), distribution, 1024, False)
qmc.setRandomize(True)
algo = otexp.MonteCarloQuantileSimulation(output, qmc, alpha, beta)
algo.setReplicateCount(10)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_NONE
assert result.getSampleSize() == 10 * 1024

# Importance sampling: weighted Woodruff interval and effective sample size.
importance = ot.ImportanceSamplingExperiment(distribution, ot.Normal(1.0, 1.0), 2000)
algo = otexp.MonteCarloQuantileSimulation(output, importance, alpha, beta)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_ASYMPTOTIC
assert result.getSampleSize() == 2000
assert result.getEffectiveSampleSize() < 2000.0
assert result.getEffectiveSampleSize() > 0.0

# ---------------------------------------------------------------------
# 5. Negative limit tests
# ---------------------------------------------------------------------
# A required exact coverage cannot be satisfied by a deterministic design.
algo = otexp.MonteCarloQuantileSimulation(output, fixed, 0.5, 0.95)
algo.setRequiredCoverage(COVERAGE_EXACT)
with ott.assert_raises(TypeError):
    algo.run()

# A required exact coverage is satisfied by the i.i.d. Monte Carlo path.
algo = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo.setSampleSize(1000)
algo.setRequiredCoverage(COVERAGE_EXACT)
algo.run()
assert algo.getResult().getCoverageType() == COVERAGE_EXACT

# A multivariate output is rejected at construction time.
with ott.assert_raises(TypeError):
    otexp.MonteCarloQuantileSimulation(ot.RandomVector(ot.Normal(2)), alpha, beta)

# A multivariate output is also rejected by the result type.
with ott.assert_raises(TypeError):
    otexp.QuantileSimulationResultImplementation(ot.RandomVector(ot.Normal(2)), alpha, beta)

# Invalid levels are rejected.
with ott.assert_raises(TypeError):
    otexp.MonteCarloQuantileSimulation(output, 0.0, beta)
with ott.assert_raises(TypeError):
    otexp.MonteCarloQuantileSimulation(output, alpha, 1.0)

# The sample size must be positive and set before run.
algo = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
with ott.assert_raises(TypeError):
    algo.run()
with ott.assert_raises(TypeError):
    algo.setSampleSize(0)

# An experiment that rejects a resize must leave the previous sample size
# in place so that the algorithm stays runnable.
sobol_design = ot.SobolIndicesExperiment(distribution, 20)
algo = otexp.MonteCarloQuantileSimulation(output, sobol_design, alpha, beta)
assert algo.getSampleSize() == sobol_design.getSize()
with ott.assert_raises(RuntimeError):
    algo.setSampleSize(sobol_design.getSize() + 1)
assert algo.getSampleSize() == sobol_design.getSize()
algo.run()
assert algo.getSampleSize() == sobol_design.getSize()

# A setter that mutates its experiment before throwing must not change the
# algorithm state either: LowDiscrepancyExperiment::setSize restarts its
# sequence after changing the size, and HaltonSequence::initialize reads
# HaltonSequence-InitialSeed.
low_discrepancy = ot.LowDiscrepancyExperiment(ot.HaltonSequence(), distribution, 40)
algo = otexp.MonteCarloQuantileSimulation(output, low_discrepancy, alpha, beta)
seed = ot.ResourceMap.GetAsUnsignedInteger("HaltonSequence-InitialSeed")
ot.ResourceMap.RemoveKey("HaltonSequence-InitialSeed")
try:
    with ott.assert_raises(RuntimeError):
        algo.setSampleSize(41)
finally:
    if not ot.ResourceMap.HasKey("HaltonSequence-InitialSeed"):
        ot.ResourceMap.AddAsUnsignedInteger("HaltonSequence-InitialSeed", seed)
assert algo.getSampleSize() == 40
assert algo.getExperiment().getSize() == 40
algo.run()
assert algo.getSampleSize() == 40

# The replicate count must be at least two.
algo = otexp.MonteCarloQuantileSimulation(output, lhs, alpha, beta)
with ott.assert_raises(TypeError):
    algo.setReplicateCount(1)

# The default replicate count comes from the ResourceMap.
default_count = ot.ResourceMap.GetAsUnsignedInteger(
    "MonteCarloQuantileSimulation-DefaultReplicateCount")
assert default_count == 30
ot.ResourceMap.SetAsUnsignedInteger("MonteCarloQuantileSimulation-DefaultReplicateCount", 7)
try:
    assert otexp.MonteCarloQuantileSimulation(output, lhs, alpha, beta).getReplicateCount() == 7
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "MonteCarloQuantileSimulation-DefaultReplicateCount", default_count)

# An experiment whose distribution has the wrong dimension is rejected.
wrong = ot.LHSExperiment(ot.Normal(2), 100)
algo = otexp.MonteCarloQuantileSimulation(output, wrong, alpha, beta)
with ott.assert_raises(TypeError):
    algo.run()

# ---------------------------------------------------------------------
# 6. Reproducibility
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(54321)
algo1 = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo1.setSampleSize(500)
algo1.run()
first = algo1.getResult()
ot.RandomGenerator.SetSeed(54321)
algo2 = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo2.setSampleSize(500)
algo2.run()
second = algo2.getResult()
assert first.getQuantileEstimate() == second.getQuantileEstimate()
assert first.getConfidenceInterval() == second.getConfidenceInterval()

# A different seed gives a different sample and, with probability one,
# a different estimate.
ot.RandomGenerator.SetSeed(54322)
algo3 = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo3.setSampleSize(500)
algo3.run()
assert algo3.getResult().getQuantileEstimate() != first.getQuantileEstimate()

# ---------------------------------------------------------------------
# 7. SWIG handle, downcast and persistence
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(7)
algo = otexp.MonteCarloQuantileSimulation(output, alpha, beta)
algo.setSampleSize(300)
algo.run()
result = algo.getResult()
assert isinstance(result, otexp.QuantileSimulationResult), "result handle type"

# The generic handle wraps the concrete algorithm and returns the same result.
handle = otexp.QuantileSimulation(algo)
assert isinstance(handle, otexp.QuantileSimulation)
assert handle.getSampleSize() == 300
assert handle.getResult().getQuantileEstimate() == result.getQuantileEstimate()

# The result can be copied into another handle through the implementation.
implementation = otexp.QuantileSimulationResultImplementation()
implementation.setOutput(output)
implementation.setQuantileLevel(alpha)
implementation.setConfidenceLevel(beta)
implementation.setQuantileEstimate(1.25)
implementation.setStandardError(0.5)
implementation.setConfidenceInterval(ot.Interval(0.25, 2.25))
implementation.setEstimatorType(EMPIRICAL_INVERSE)
implementation.setCoverageType(COVERAGE_EXACT)
implementation.setSampleSize(100)
implementation.setEffectiveSampleSize(100.0)
copied = otexp.QuantileSimulationResult(implementation)
assert copied.getQuantileEstimate() == 1.25
assert copied.getCoverageType() == COVERAGE_EXACT
assert copied.getEstimatorDescription() == "Empirical inverse"
assert copied.getCoverageDescription() == "Exact"
assert copied.drawQuantileConvergence().getDrawables().getSize() == 0
assert result.drawQuantileConvergence().getDrawables().getSize() >= 1

# The algorithm and the result survive an XML round trip.
if HAVE_LIBXML2:
    path = "quantile_simulation_result.xml"
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.add("result", result)
    study.add("algo", algo)
    study.save()

    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.load()
    loaded_result = otexp.QuantileSimulationResult()
    study.fillObject("result", loaded_result)
    loaded_algo = otexp.MonteCarloQuantileSimulation()
    study.fillObject("algo", loaded_algo)
    assert loaded_result.getQuantileEstimate() == result.getQuantileEstimate()
    assert loaded_result.getConfidenceInterval() == result.getConfidenceInterval()
    assert loaded_result.getCoverageType() == result.getCoverageType()
    assert loaded_algo.getSampleSize() == 300
    assert loaded_algo.getAlpha() == alpha
    assert loaded_algo.getResult().getQuantileEstimate() == result.getQuantileEstimate()
    os.remove(path)

# ---------------------------------------------------------------------
# 8. Result accessors, descriptions, graph and copy-on-write
# ---------------------------------------------------------------------
r_impl = otexp.QuantileSimulationResultImplementation()
assert r_impl.getOutput().getDimension() == 1
assert not r_impl.hasMasterSeed()
assert not r_impl.hasBiasEstimate()
assert r_impl.isFixedSample()
assert r_impl.getSampleSize() == 0
assert r_impl.getConfidenceInterval().getDimension() == 0

r_impl.setOutput(output)
r_impl.setQuantileLevel(0.9)
r_impl.setConfidenceLevel(0.8)
r_impl.setMasterSeed(1234)
assert r_impl.hasMasterSeed()
assert r_impl.getMasterSeed() == 1234
r_impl.setQuantileEstimate(-1.5)
r_impl.setStandardError(0.25)
r_impl.setConfidenceInterval(ot.Interval(-2.0, -1.0))
r_impl.setEstimatorType(INTERPOLATED)
r_impl.setCoverageType(COVERAGE_ANYTIME_VALID)
r_impl.setRequiredCoverage(COVERAGE_ASYMPTOTIC)
r_impl.setEffectiveSampleSize(12.5)
r_impl.setSampleSize(20)
r_impl.setBlockLength(4)
r_impl.setBiasEstimate(0.125)
r_impl.setIsFixedSample(False)
r_impl.setConvergenceHistory(ot.Sample([[20.0, -1.5, -2.0, -1.0]]))

assert r_impl.getOutput() == output
assert r_impl.getQuantileLevel() == 0.9
assert r_impl.getConfidenceLevel() == 0.8
assert r_impl.getQuantileEstimate() == -1.5
assert r_impl.getStandardError() == 0.25
assert r_impl.getConfidenceInterval() == ot.Interval(-2.0, -1.0)
assert r_impl.getEstimatorType() == INTERPOLATED
assert r_impl.getCoverageType() == COVERAGE_ANYTIME_VALID
assert r_impl.getRequiredCoverage() == COVERAGE_ASYMPTOTIC
assert r_impl.getEffectiveSampleSize() == 12.5
assert r_impl.getSampleSize() == 20
assert r_impl.getBlockLength() == 4
assert r_impl.hasBiasEstimate()
assert r_impl.getBiasEstimate() == 0.125
assert not r_impl.isFixedSample()
assert r_impl.getEstimatorDescription() == "Interpolated"
assert r_impl.getCoverageDescription() == "Anytime-valid"
assert r_impl.drawQuantileConvergence().getDrawables().getSize() == 3
assert "QuantileSimulationResultImplementation" in repr(r_impl)
assert "quantile estimate" in str(r_impl)

for estimator, label in [(EMPIRICAL_INVERSE, "Empirical inverse"),
                         (INTERPOLATED, "Interpolated")]:
    r_impl.setEstimatorType(estimator)
    assert r_impl.getEstimatorDescription() == label
for coverage, label in [(COVERAGE_EXACT, "Exact"),
                        (COVERAGE_ASYMPTOTIC, "Asymptotic"),
                        (COVERAGE_ANYTIME_VALID, "Anytime-valid"),
                        (COVERAGE_NONE, "None")]:
    r_impl.setCoverageType(coverage)
    assert r_impl.getCoverageDescription() == label

# A two-column history has no confidence bounds and yields one curve.
r_impl.setConvergenceHistory(ot.Sample([[10.0, -1.0], [20.0, -1.5]]))
assert r_impl.drawQuantileConvergence().getDrawables().getSize() == 1

r_handle = otexp.QuantileSimulationResult(r_impl)
assert r_handle.getOutput() == output
assert r_handle.getQuantileEstimate() == -1.5
assert r_handle.getCoverageType() == COVERAGE_NONE

r_handle.setOutput(output)
r_handle.setQuantileLevel(0.75)
r_handle.setConfidenceLevel(0.7)
r_handle.setMasterSeed(42)
r_handle.setQuantileEstimate(2.5)
r_handle.setStandardError(0.1)
r_handle.setConfidenceInterval(ot.Interval(2.0, 3.0))
r_handle.setEstimatorType(EMPIRICAL_INVERSE)
r_handle.setCoverageType(COVERAGE_ASYMPTOTIC)
r_handle.setRequiredCoverage(COVERAGE_EXACT)
r_handle.setEffectiveSampleSize(15.0)
r_handle.setSampleSize(30)
r_handle.setBlockLength(3)
r_handle.setBiasEstimate(-0.1)
r_handle.setIsFixedSample(True)
r_handle.setConvergenceHistory(ot.Sample([[10.0, 2.0], [20.0, 2.5]]))
r_handle.setOuterSampling(2)
r_handle.setBlockSize(5)
r_handle.setTimeDuration(0.125)

assert r_handle.getQuantileLevel() == 0.75
assert r_handle.getConfidenceLevel() == 0.7
assert r_handle.hasMasterSeed()
assert r_handle.getMasterSeed() == 42
assert r_handle.getStandardError() == 0.1
assert r_handle.getConfidenceInterval() == ot.Interval(2.0, 3.0)
assert r_handle.getEstimatorType() == EMPIRICAL_INVERSE
assert r_handle.getRequiredCoverage() == COVERAGE_EXACT
assert r_handle.getEffectiveSampleSize() == 15.0
assert r_handle.getSampleSize() == 30
assert r_handle.getBlockLength() == 3
assert r_handle.hasBiasEstimate()
assert r_handle.getBiasEstimate() == -0.1
assert r_handle.isFixedSample()
assert r_handle.getOuterSampling() == 2
assert r_handle.getBlockSize() == 5
assert r_handle.getTimeDuration() == 0.125
assert r_handle.drawQuantileConvergence().getDrawables().getSize() == 1
assert r_handle.getEstimatorDescription() == "Empirical inverse"
assert r_handle.getCoverageDescription() == "Asymptotic"
assert "quantile estimate" in str(r_handle)

# The copy shares the implementation until the first mutation.
r_copy = otexp.QuantileSimulationResult(r_handle)
r_copy.setQuantileEstimate(9.0)
assert r_handle.getQuantileEstimate() == 2.5
assert r_copy.getQuantileEstimate() == 9.0
assert r_copy.getSampleSize() == 30

with ott.assert_raises(TypeError):
    r_impl.setQuantileLevel(0.0)
with ott.assert_raises(TypeError):
    r_impl.setConfidenceLevel(1.0)
with ott.assert_raises(TypeError):
    r_impl.setOutput(ot.RandomVector(ot.Normal(2)))
with ott.assert_raises(TypeError):
    r_impl.setQuantileEstimate(float("inf"))
with ott.assert_raises(TypeError):
    r_impl.setStandardError(-1.0)
with ott.assert_raises(TypeError):
    r_impl.setConfidenceInterval(ot.Interval([0.0, 0.0], [1.0, 1.0]))
with ott.assert_raises(TypeError):
    r_impl.setEstimatorType(99)
with ott.assert_raises(TypeError):
    r_impl.setCoverageType(99)
with ott.assert_raises(TypeError):
    r_impl.setRequiredCoverage(99)
with ott.assert_raises(TypeError):
    r_impl.setEffectiveSampleSize(0.0)
with ott.assert_raises(TypeError):
    r_impl.setSampleSize(0)
with ott.assert_raises(TypeError):
    r_impl.setBiasEstimate(float("nan"))
with ott.assert_raises(TypeError):
    r_impl.setConvergenceHistory(ot.Sample([[1.0], [2.0]]))

# ---------------------------------------------------------------------
# 9. Algorithm accessors, base class and handle
# ---------------------------------------------------------------------
algo = otexp.MonteCarloQuantileSimulation(output)
assert algo.getAlpha() == 0.95
assert algo.getConfidenceLevel() == 0.95
assert not algo.hasExperiment()
assert algo.getReplicateCount() == 30
assert not algo.getKeepSample()
assert algo.getSampleSize() == 0
assert algo.getInputSample().getSize() == 0
assert algo.getOutputSample().getSize() == 0
assert algo.getWeights().getSize() == 0

algo.setOutput(output)
algo.setAlpha(0.6)
algo.setConfidenceLevel(0.7)
algo.setEstimatorType(INTERPOLATED)
algo.setRequiredCoverage(COVERAGE_NONE)
algo.setReplicateCount(7)
assert algo.getAlpha() == 0.6
assert algo.getConfidenceLevel() == 0.7
assert algo.getEstimatorType() == INTERPOLATED
assert algo.getRequiredCoverage() == COVERAGE_NONE
assert algo.getReplicateCount() == 7

algo.setBlockSize(4)
algo.setSampleSize(10)
assert algo.getSampleSize() == 10
assert algo.getMaximumOuterSampling() == 3

mce = ot.MonteCarloExperiment(output.getDistribution(), 40)
algo.setExperiment(mce)
assert algo.hasExperiment()
assert algo.getSampleSize() == 40
assert algo.getExperiment().getSize() == 40
algo.setSampleSize(50)
assert algo.getSampleSize() == 50
assert algo.getExperiment().getSize() == 50

algo.setAlpha(0.5)
algo.setConfidenceLevel(0.5)
algo.setEstimatorType(EMPIRICAL_INVERSE)
algo.setSampleSize(100)
algo.setKeepSample(True)
ot.RandomGenerator.SetSeed(11)
algo.run()
assert algo.getInputSample().getSize() == 100
assert algo.getOutputSample().getSize() == 100
assert algo.getWeights().getSize() == 100
algo.setKeepSample(False)
assert algo.getInputSample().getSize() == 0
assert algo.getOutputSample().getSize() == 0
assert algo.getWeights().getSize() == 0

# A composite output without an explicit experiment uses the antecedent
# distribution to build the default Monte Carlo experiment.
base_vector = ot.RandomVector(ot.Normal())
composite = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x"], ["x^2"]), base_vector)
algo = otexp.MonteCarloQuantileSimulation(composite, 0.5, 0.5)
algo.setSampleSize(200)
algo.run()
assert algo.getResult().getQuantileEstimate() >= 0.0
assert algo.getResult().getCoverageType() == COVERAGE_EXACT

# The base implementation validates the inputs then raises from runFixedSample.
base = otexp.QuantileSimulationImplementation(output, 0.5, 0.5)
base.setSampleSize(10)
with ott.assert_raises(RuntimeError):
    base.run()
base.setAlpha(0.6)
base.setConfidenceLevel(0.7)
base.setEstimatorType(INTERPOLATED)
base.setRequiredCoverage(COVERAGE_EXACT)
base.setOutput(output)
assert base.getAlpha() == 0.6
assert base.getConfidenceLevel() == 0.7
assert base.getEstimatorType() == INTERPOLATED
assert base.getRequiredCoverage() == COVERAGE_EXACT
base.setResult(r_handle)
assert base.getResult().getQuantileEstimate() == 2.5

# The standard handle wraps the base implementation, which has no sampler.
standard_handle = otexp.QuantileSimulation(output, 0.5, 0.5)
assert standard_handle.getOutput() == output
assert standard_handle.getAlpha() == 0.5
assert standard_handle.getConfidenceLevel() == 0.5

# The handle forwards all accessors and can be copied with copy-on-write.
handle_algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
handle_algo.setSampleSize(100)
handle = otexp.QuantileSimulation(handle_algo)
handle.setSampleSize(100)
handle.setEstimatorType(EMPIRICAL_INVERSE)
handle.setRequiredCoverage(COVERAGE_ASYMPTOTIC)
handle.setMaximumOuterSampling(9)
handle.setMaximumCoefficientOfVariation(0.3)
handle.setMaximumStandardDeviation(0.4)
handle.setBlockSize(5)
handle.setMaximumTimeDuration(12.0)
handle.setConvergenceStrategy(ot.Full())
assert handle.getOutput() == output
assert handle.getAlpha() == 0.5
assert handle.getConfidenceLevel() == 0.5
assert handle.getSampleSize() == 100
assert handle.getEstimatorType() == EMPIRICAL_INVERSE
assert handle.getRequiredCoverage() == COVERAGE_ASYMPTOTIC
assert handle.getMaximumOuterSampling() == 9
assert handle.getMaximumCoefficientOfVariation() == 0.3
assert handle.getMaximumStandardDeviation() == 0.4
assert handle.getBlockSize() == 5
assert handle.getMaximumTimeDuration() == 12.0
assert str(handle.getConvergenceStrategy()) == str(ot.Full())

progress_calls = []
handle.setProgressCallback(lambda percent: progress_calls.append(percent))
handle.setStopCallback(lambda: False)
with ott.assert_raises(TypeError):
    handle.setProgressCallback(17)
with ott.assert_raises(TypeError):
    handle.setStopCallback(17)
# Passing None clears the callback, as in the other simulation algorithms.
handle.setProgressCallback(None)
handle.setStopCallback(None)

ot.RandomGenerator.SetSeed(12)
handle.run()
hresult = handle.getResult()
assert hresult.getCoverageType() == COVERAGE_EXACT
assert progress_calls == [], "callbacks are not invoked by the fixed-sample algorithm"

handle_copy = otexp.QuantileSimulation(handle)
handle_copy.setAlpha(0.4)
assert handle.getAlpha() == 0.5
assert handle_copy.getAlpha() == 0.4

default_handle = otexp.QuantileSimulation()
default_handle.setSampleSize(5)
with ott.assert_raises(RuntimeError):
    default_handle.run()

# ---------------------------------------------------------------------
# 10. Interpolation boundaries, zero weights and constant samples
# ---------------------------------------------------------------------
values3 = [0.0, 10.0, 20.0]
weights3 = [1.0, 2.0, 1.0]
fixed3 = ot.FixedExperiment(
    ot.Sample([[value] for value in values3]), ot.Point(weights3))
algo = otexp.MonteCarloQuantileSimulation(output, fixed3, 0.5, 0.95)

for level, empirical, interpolated in [
        (0.25, 0.0, 0.0),
        (0.5, 10.0, 5.0),
        (0.75, 10.0, 10.0),
        (0.99, 20.0, 19.6)]:
    algo.setAlpha(level)
    algo.setEstimatorType(EMPIRICAL_INVERSE)
    algo.run()
    ott.assert_almost_equal(
        algo.getResult().getQuantileEstimate(), empirical, 1.0e-12, 1.0e-12)
    algo.setEstimatorType(INTERPOLATED)
    algo.run()
    ott.assert_almost_equal(
        algo.getResult().getQuantileEstimate(), interpolated, 1.0e-12, 1.0e-12)

for weights, empirical, interpolated in [
        ([1.0, 0.0], 0.0, 0.0),
        ([0.0, 1.0], 1.0, 1.0),
        ([1.0, 0.0, 1.0], 0.0, 0.0)]:
    zero_sample = ot.Sample([[float(i)] for i in range(len(weights))])
    zero_fixed = ot.FixedExperiment(zero_sample, ot.Point(weights))
    algo = otexp.MonteCarloQuantileSimulation(output, zero_fixed, 0.5, 0.95)
    algo.run()
    assert algo.getResult().getQuantileEstimate() == empirical
    algo.setEstimatorType(INTERPOLATED)
    algo.run()
    assert algo.getResult().getQuantileEstimate() == interpolated

# An endpoint interpolation coefficient must not multiply an infinite
# endpoint by zero.
infinite_endpoint_values = [0.0, 1.0, float("inf")]


def infinite_endpoint_function(x):
    return [infinite_endpoint_values[int(round(x[0]))]]


infinite_endpoint_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, infinite_endpoint_function),
    ot.RandomVector(ot.Uniform(0.0, 1.0)))
infinite_endpoint_fixed = ot.FixedExperiment(
    ot.Sample([[0.0], [1.0], [2.0]]), ot.Point(3, 1.0))
algo = otexp.MonteCarloQuantileSimulation(
    infinite_endpoint_output, infinite_endpoint_fixed, 0.5, 0.95)
algo.setEstimatorType(INTERPOLATED)
algo.run()
assert algo.getResult().getQuantileEstimate() == 1.0

# Uniform weights carry no cumulative round-off: the empirical inverse
# selects the order statistic of rank ceil(N * p) - 1, not the first
# cumulative weight that happens to exceed p.
rank_sample = ot.Sample([[float(i)] for i in range(20)])
for rank_fixed in (ot.FixedExperiment(rank_sample),
                   ot.FixedExperiment(rank_sample, ot.Point(20, 1.0))):
    algo = otexp.MonteCarloQuantileSimulation(output, rank_fixed, 0.6, 0.95)
    algo.run()
    assert algo.getResult().getQuantileEstimate() == 11.0

# Check the empirical-CDF boundaries on both sides: alpha one ulp above
# 1/3 is strictly above the first boundary and selects 10, while 1/3 and
# one ulp below 1/3 keep the lower rank.  The comparison uses the rounded
# boundary so that alpha = 0.9 stays on the lower rank below.
boundary_sample = ot.Sample([[0.0], [10.0], [20.0]])
for level, expected in [
        (1.0 / 3.0 - 2.0 ** -54, 0.0),
        (1.0 / 3.0, 0.0),
        (1.0 / 3.0 + 2.0 ** -54, 10.0)]:
    for boundary_fixed in (
            ot.FixedExperiment(boundary_sample),
            ot.FixedExperiment(boundary_sample, ot.Point(3, 1.0))):
        algo = otexp.MonteCarloQuantileSimulation(
            output, boundary_fixed, level, 0.95)
        algo.run()
        assert algo.getResult().getQuantileEstimate() == expected

# A trailing zero-weight observation carries no probability mass: the
# cumulative correction belongs to the last positive-weight row, so a
# level just below one does not jump to the zero-weight value.
plateau_sample = ot.Sample([[0.0], [1.0], [2.0], [3.0], [100.0]])
plateau_fixed = ot.FixedExperiment(
    plateau_sample, ot.Point([1.0, 4.0, 1.0, 1.0, 0.0]))
algo = otexp.MonteCarloQuantileSimulation(
    output, plateau_fixed, 1.0 - 2.0 ** -53, 0.95)
algo.run()
assert algo.getResult().getQuantileEstimate() == 3.0

# A FixedExperiment carries its own design: resizing it would leave the
# stored sample unchanged while reporting another size.
fixed_five = ot.FixedExperiment(ot.Sample([[float(i)] for i in range(5)]))
algo = otexp.MonteCarloQuantileSimulation(output, fixed_five, 0.5, 0.5)
assert algo.getSampleSize() == 5
with ott.assert_raises(TypeError):
    algo.setSampleSize(6)
assert algo.getSampleSize() == 5
assert fixed_five.getSize() == 5
algo.setSampleSize(5)
algo.run()
assert algo.getResult().getQuantileEstimate() == 2.0

# A FixedExperiment resized before being passed keeps metadata matching the
# algorithm but still draws its original rows: reject the mismatch instead
# of reporting evaluations that did not happen.
mismatched_fixed = ot.FixedExperiment(ot.Sample([[float(i)] for i in range(5)]))
mismatched_fixed.setSize(6)
algo = otexp.MonteCarloQuantileSimulation(output, mismatched_fixed, 0.5, 0.5)
assert algo.getSampleSize() == 6
with ott.assert_raises(TypeError):
    algo.run()

# Zero-weight observations carry no probability mass: they must neither
# move the estimate nor widen the confidence interval beyond the support
# of the weighted observations.
bounded_sample = ot.Sample([[-100.0], [0.0], [1.0], [100.0]])
bounded_fixed = ot.FixedExperiment(
    bounded_sample, ot.Point([0.0, 0.5, 0.5, 0.0]))
algo = otexp.MonteCarloQuantileSimulation(output, bounded_fixed, 0.5, 0.95)
algo.run()
bounded_result = algo.getResult()
assert bounded_result.getQuantileEstimate() == 0.0
assert bounded_result.getConfidenceInterval() == ot.Interval(0.0, 1.0)

# A constant large output must not overflow the replicate mean.
large_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, lambda x: [1.0e307]),
    ot.RandomVector(ot.Normal()))
algo = otexp.MonteCarloQuantileSimulation(
    large_output, ot.LHSExperiment(ot.Normal(), 10, True, True), 0.5, 0.5)
algo.setReplicateCount(30)
algo.run()
large_result = algo.getResult()
assert large_result.getQuantileEstimate() == 1.0e307
assert large_result.getStandardError() == 0.0

# A constant deterministic sample has a zero-width Woodruff interval.
constant = ot.FixedExperiment(ot.Sample([[3.0]] * 5), ot.Point(5, 1.0))
algo = otexp.MonteCarloQuantileSimulation(output, constant, 0.5, 0.95)
algo.run()
constant_result = algo.getResult()
assert constant_result.getQuantileEstimate() == 3.0
assert constant_result.getStandardError() == 0.0
assert constant_result.getConfidenceInterval() == ot.Interval(3.0, 3.0)

# A degenerate i.i.d. output exercises the constant-sample exact fallback.
dirac = ot.Dirac(0.0)
dirac_output = ot.RandomVector(dirac)
algo = otexp.MonteCarloQuantileSimulation(
    dirac_output, ot.MonteCarloExperiment(dirac, 100), 0.5, 0.5)
algo.run()
dirac_result = algo.getResult()
assert dirac_result.getCoverageType() == COVERAGE_EXACT
assert dirac_result.getQuantileEstimate() == 0.0
assert dirac_result.getStandardError() == 0.0
assert dirac_result.getConfidenceInterval() == ot.Interval(0.0, 0.0)

# A degenerate randomized design exercises the zero-variance replicate path.
# The random shift keeps the design stochastic: the zero variance comes from
# the Dirac output, not from a fixed stratum layout, which is rejected.
algo = otexp.MonteCarloQuantileSimulation(
    dirac_output, ot.LHSExperiment(dirac, 20, True, True), 0.5, 0.5)
algo.setReplicateCount(5)
algo.setKeepSample(True)
algo.run()
dirac_result = algo.getResult()
assert dirac_result.getCoverageType() == COVERAGE_NONE
assert dirac_result.getQuantileEstimate() == 0.0
assert dirac_result.getStandardError() == 0.0
assert dirac_result.getConfidenceInterval() == ot.Interval(0.0, 0.0)
assert algo.getInputSample().getSize() == 20
assert algo.getWeights().getSize() == 20

# ---------------------------------------------------------------------
# 11. Required coverage combinations
# ---------------------------------------------------------------------
algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
algo.setSampleSize(100)
algo.setRequiredCoverage(COVERAGE_EXACT)
algo.run()
assert algo.getResult().getCoverageType() == COVERAGE_EXACT

# An exact interval satisfies an asymptotic requirement.
algo.setRequiredCoverage(COVERAGE_ASYMPTOTIC)
algo.run()
assert algo.getResult().getCoverageType() == COVERAGE_EXACT

# No implemented algorithm claims anytime-valid coverage.
algo.setRequiredCoverage(COVERAGE_ANYTIME_VALID)
with ott.assert_raises(TypeError):
    algo.run()

# A deterministic design cannot satisfy an asymptotic requirement.
algo = otexp.MonteCarloQuantileSimulation(output, fixed3, 0.5, 0.5)
algo.setRequiredCoverage(COVERAGE_ASYMPTOTIC)
with ott.assert_raises(TypeError):
    algo.run()
algo.setRequiredCoverage(COVERAGE_NONE)
algo.run()
assert algo.getResult().getCoverageType() == COVERAGE_NONE

# An experiment with the wrong dimension is rejected by the setter path too.
algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
algo.setExperiment(ot.LHSExperiment(ot.Normal(2), 100))
with ott.assert_raises(TypeError):
    algo.run()

# A stochastic experiment must sample from the input distribution of the
# output, otherwise the estimate describes another distribution.
mismatch_output = ot.RandomVector(ot.Normal(10.0, 1.0))
algo = otexp.MonteCarloQuantileSimulation(
    mismatch_output, ot.MonteCarloExperiment(ot.Normal(0.0, 1.0), 100),
    0.5, 0.5)
with ott.assert_raises(TypeError):
    algo.run()

# The size of a TensorProductExperiment is the product of its marginal
# designs: it cannot be resized through the algorithm.
tensor = ot.TensorProductExperiment(
    [ot.MonteCarloExperiment(ot.Normal(), 10)])
assert tensor.getSize() == 10
algo = otexp.MonteCarloQuantileSimulation(output, tensor, 0.5, 0.5)
assert algo.getSampleSize() == 10
with ott.assert_raises(TypeError):
    algo.setSampleSize(1000)
assert algo.getSampleSize() == 10
assert tensor.getSize() == 10
algo.setSampleSize(10)
algo.run()
assert math.isfinite(algo.getResult().getQuantileEstimate())

# A tensor of independent designs samples the product of its marginals.  It
# must be rejected for a dependent target with those same marginals: for a
# correlation of 0.5 and g(x, y) = x + y, the target 0.95 quantile is
# sqrt(3) * Phi^-1(0.95) while the product law gives sqrt(2) * Phi^-1(0.95).
correlated = ot.Normal(
    [0.0, 0.0], [1.0, 1.0], ot.CorrelationMatrix(2, [1.0, 0.5, 0.5, 1.0]))
correlated_output = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x", "y"], ["x + y"]), ot.RandomVector(correlated))
dependent_tensor = ot.TensorProductExperiment(
    [ot.MonteCarloExperiment(ot.Normal(), 100),
     ot.MonteCarloExperiment(ot.Normal(), 100)])
algo = otexp.MonteCarloQuantileSimulation(
    correlated_output, dependent_tensor, 0.95, 0.95)
with ott.assert_raises(TypeError):
    algo.run()

# Positive control: the same tensor is accepted for the independent target
# built from the same marginals.
independent_output = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x", "y"], ["x + y"]), ot.RandomVector(ot.Normal(2)))
algo = otexp.MonteCarloQuantileSimulation(
    independent_output, dependent_tensor, 0.95, 0.95)
algo.run()
assert math.isfinite(algo.getResult().getQuantileEstimate())

# A Gaussian with correlated coordinates inside a block and zero covariance
# between the blocks is block independent even though it is not stored as a
# BlockIndependentDistribution.
mixed_correlation = ot.CorrelationMatrix(3)
mixed_correlation[0, 1] = 0.5
mixed_normal = ot.Normal([0.0, 0.0, 0.0], [1.0, 1.0, 1.0], mixed_correlation)
mixed_block = ot.Normal(
    [0.0, 0.0], [1.0, 1.0], ot.CorrelationMatrix(2, [1.0, 0.5, 0.5, 1.0]))
mixed_output = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x0", "x1", "x2"], ["x0 + x1 + x2"]),
    ot.RandomVector(mixed_normal))
mixed_tensor = ot.TensorProductExperiment(
    [ot.MonteCarloExperiment(mixed_block, 100),
     ot.MonteCarloExperiment(ot.Normal(), 100)])
algo = otexp.MonteCarloQuantileSimulation(mixed_output, mixed_tensor, 0.5, 0.5)
algo.run()
assert math.isfinite(algo.getResult().getQuantileEstimate())

# A tensor over multivariate blocks is accepted when the target is block
# independent over the same blocks, even if each block is internally
# dependent.
block_normal = ot.Normal(
    [0.0, 0.0], [1.0, 1.0], ot.CorrelationMatrix(2, [1.0, 0.5, 0.5, 1.0]))
block_input = ot.BlockIndependentDistribution([block_normal, block_normal])
block_output = ot.CompositeRandomVector(
    ot.SymbolicFunction(
        ["x0", "x1", "x2", "x3"], ["x0 + x1 + x2 + x3"]),
    ot.RandomVector(block_input))
block_tensor = ot.TensorProductExperiment(
    [ot.MonteCarloExperiment(block_normal, 100),
     ot.MonteCarloExperiment(block_normal, 100)])
algo = otexp.MonteCarloQuantileSimulation(block_output, block_tensor, 0.5, 0.5)
algo.run()
assert math.isfinite(algo.getResult().getQuantileEstimate())

# A NaN output cannot be ordered and is rejected by the weighted path.
nan_fixed_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, lambda x: [float("nan") if x[0] > 0.5 else x[0]]),
    ot.RandomVector(ot.Uniform(0.0, 1.0)))
nan_fixed = ot.FixedExperiment(
    ot.Sample([[0.0], [0.5], [1.0]]), ot.Point(3, 1.0))
algo = otexp.MonteCarloQuantileSimulation(nan_fixed_output, nan_fixed, 0.5, 0.5)
with ott.assert_raises(TypeError):
    algo.run()

# The exact i.i.d. path rejects NaN outputs before sorting as well.
nan_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, lambda x: [float("nan")]),
    ot.RandomVector(ot.Normal()))
algo = otexp.MonteCarloQuantileSimulation(
    nan_output, ot.MonteCarloExperiment(ot.Normal(), 100), 0.5, 0.5)
with ott.assert_raises(TypeError):
    algo.run()

# A failed coverage check must not replace the result of the previous run,
# and the retained sample must still describe the published result.
ot.RandomGenerator.SetSeed(20260422)
algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
algo.setSampleSize(100)
algo.setKeepSample(True)
algo.run()
previous_estimate = algo.getResult().getQuantileEstimate()
previous_coverage = algo.getResult().getCoverageType()
previous_input = algo.getInputSample()
previous_output = algo.getOutputSample()
previous_weights = algo.getWeights()
# Switch to a deterministic fixed design, which can only achieve
# COVERAGE_NONE, while requiring exact coverage from the interpolated
# i.i.d. estimator, which is now supported.
algo.setExperiment(
    ot.FixedExperiment(ot.Sample([[float(i)] for i in range(100)])))
algo.setEstimatorType(INTERPOLATED)
algo.setRequiredCoverage(COVERAGE_EXACT)
with ott.assert_raises(TypeError):
    algo.run()
assert algo.getResult().getQuantileEstimate() == previous_estimate
assert algo.getResult().getCoverageType() == previous_coverage
assert algo.getInputSample() == previous_input
assert algo.getOutputSample() == previous_output
assert algo.getWeights() == previous_weights

# A failure before drawing keeps the retained sample as well.
ot.RandomGenerator.SetSeed(20260423)
staging_algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
staging_algo.setSampleSize(20)
staging_algo.setKeepSample(True)
staging_algo.run()
previous_input = staging_algo.getInputSample()
previous_output = staging_algo.getOutputSample()
previous_weights = staging_algo.getWeights()
staging_algo.setExperiment(ot.LHSExperiment(ot.Normal(2), 20))
with ott.assert_raises(TypeError):
    staging_algo.run()
assert staging_algo.getInputSample() == previous_input
assert staging_algo.getOutputSample() == previous_output
assert staging_algo.getWeights() == previous_weights

# The public setters reject invalid values.
with ott.assert_raises(TypeError):
    algo.setOutput(ot.RandomVector(ot.RandomVectorImplementation()))
with ott.assert_raises(TypeError):
    algo.setAlpha(0.0)
with ott.assert_raises(TypeError):
    algo.setConfidenceLevel(1.0)
with ott.assert_raises(TypeError):
    algo.setEstimatorType(99)
with ott.assert_raises(TypeError):
    algo.setRequiredCoverage(99)
with ott.assert_raises(TypeError):
    algo.setSampleSize(0)
with ott.assert_raises(TypeError):
    algo.setReplicateCount(1)

# ---------------------------------------------------------------------
# 12. ResourceMap defaults
# ---------------------------------------------------------------------
alpha_key = "QuantileSimulation-DefaultAlpha"
beta_key = "QuantileSimulation-DefaultConfidenceLevel"
size_key = "QuantileSimulation-DefaultSampleSize"
trimming_key = "QuantileSimulation-DefaultTrimmingFraction"
replicate_key = "MonteCarloQuantileSimulation-DefaultReplicateCount"
saved_alpha = ot.ResourceMap.GetAsScalar(alpha_key)
saved_beta = ot.ResourceMap.GetAsScalar(beta_key)
saved_size = ot.ResourceMap.GetAsUnsignedInteger(size_key)
saved_trimming = ot.ResourceMap.GetAsScalar(trimming_key)
saved_replicates = ot.ResourceMap.GetAsUnsignedInteger(replicate_key)

test_alpha = 0.8
test_beta = 0.7
test_size = 123
test_trimming = 0.25
test_replicates = 7
try:
    ot.ResourceMap.SetAsScalar(alpha_key, test_alpha)
    ot.ResourceMap.SetAsScalar(beta_key, test_beta)
    ot.ResourceMap.SetAsUnsignedInteger(size_key, test_size)
    ot.ResourceMap.SetAsScalar(trimming_key, test_trimming)
    ot.ResourceMap.SetAsUnsignedInteger(replicate_key, test_replicates)

    algo = otexp.MonteCarloQuantileSimulation(output)
    assert algo.getAlpha() == test_alpha
    assert algo.getConfidenceLevel() == test_beta
    assert algo.getSampleSize() == test_size
    assert algo.getReplicateCount() == test_replicates

    # The replicate count is also read by the experiment constructor.
    algo = otexp.MonteCarloQuantileSimulation(
        output, ot.LHSExperiment(distribution, 10), test_alpha, test_beta)
    assert algo.getReplicateCount() == test_replicates

    result_impl = otexp.QuantileSimulationResultImplementation()
    assert result_impl.getQuantileLevel() == test_alpha
    assert result_impl.getConfidenceLevel() == test_beta
    assert result_impl.getSampleSize() == test_size
    assert result_impl.getTrimmingFraction() == test_trimming

    base = otexp.QuantileSimulationImplementation()
    assert base.getAlpha() == test_alpha
    assert base.getConfidenceLevel() == test_beta
    assert base.getSampleSize() == test_size

    # The trimming fraction is also read by the block estimator.
    block = otexp.BatchQuantileSimulation(output)
    assert block.getTrimmingFraction() == test_trimming
finally:
    ot.ResourceMap.SetAsScalar(alpha_key, saved_alpha)
    ot.ResourceMap.SetAsScalar(beta_key, saved_beta)
    ot.ResourceMap.SetAsUnsignedInteger(size_key, saved_size)
    ot.ResourceMap.SetAsScalar(trimming_key, saved_trimming)
    ot.ResourceMap.SetAsUnsignedInteger(replicate_key, saved_replicates)

# Invalid ResourceMap defaults are rejected.
try:
    ot.ResourceMap.SetAsScalar(alpha_key, 0.0)
    with ott.assert_raises(TypeError):
        otexp.MonteCarloQuantileSimulation(output)
finally:
    ot.ResourceMap.SetAsScalar(alpha_key, saved_alpha)
try:
    ot.ResourceMap.SetAsScalar(beta_key, 1.0)
    with ott.assert_raises(TypeError):
        otexp.MonteCarloQuantileSimulation(output)
finally:
    ot.ResourceMap.SetAsScalar(beta_key, saved_beta)
try:
    ot.ResourceMap.SetAsUnsignedInteger(replicate_key, 1)
    algo = otexp.MonteCarloQuantileSimulation(output, 0.5, 0.5)
    algo.setSampleSize(10)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(replicate_key, saved_replicates)
try:
    ot.ResourceMap.SetAsScalar(trimming_key, 0.5)
    algo = otexp.BatchQuantileSimulation(output, 0.5, 0.5)
    algo.setSampleSize(100)
    algo.setBlockLength(10)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsScalar(trimming_key, saved_trimming)

print("OK")
