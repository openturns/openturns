#!/usr/bin/env python

import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()

MEAN = otexp.QuantileSimulationResultImplementation.MEAN
MEDIAN = otexp.QuantileSimulationResultImplementation.MEDIAN
TRIMMED_MEAN = otexp.QuantileSimulationResultImplementation.TRIMMED_MEAN
COVERAGE_ASYMPTOTIC = otexp.QuantileSimulationResultImplementation.COVERAGE_ASYMPTOTIC
COVERAGE_EXACT = otexp.QuantileSimulationResultImplementation.COVERAGE_EXACT
COVERAGE_ANYTIME_VALID = otexp.QuantileSimulationResultImplementation.COVERAGE_ANYTIME_VALID
COVERAGE_NONE = otexp.QuantileSimulationResultImplementation.COVERAGE_NONE

FIXED = otexp.BatchQuantileSimulation.FIXED
SQRT_N = otexp.BatchQuantileSimulation.SQRT_N
ASYMPTOTIC = otexp.BatchQuantileSimulation.ASYMPTOTIC
BIAS_TARGET = otexp.BatchQuantileSimulation.BIAS_TARGET
MEMORY_BOUND = otexp.BatchQuantileSimulation.MEMORY_BOUND
ADAPTIVE = otexp.BatchQuantileSimulation.ADAPTIVE

distribution = ot.Normal()
output = ot.RandomVector(distribution)


def stdev(values):
    mean = sum(values) / len(values)
    return math.sqrt(sum((value - mean) ** 2 for value in values) / (len(values) - 1))


def block_values(result):
    point = result.getBlockQuantileSample()
    return [point[i] for i in range(point.getSize())]


def combination_value(values, kind, trimming):
    if kind == MEAN:
        return sum(values) / len(values)
    ordered = sorted(values)
    size = len(ordered)
    if kind == MEDIAN:
        if size % 2 == 1:
            return ordered[size // 2]
        return 0.5 * (ordered[size // 2 - 1] + ordered[size // 2])
    trimmed = int(math.floor(trimming * size))
    retained = ordered[trimmed:size - trimmed]
    return sum(retained) / len(retained)


def combination_stderr(values, kind, trimming):
    size = len(values)
    if size < 2:
        return 0.0
    error = stdev(values) / math.sqrt(size)
    if kind == MEDIAN:
        return math.sqrt(0.5 * math.pi) * error
    if kind == TRIMMED_MEAN:
        ordered = sorted(values)
        trimmed = int(math.floor(trimming * size))
        winsorized = list(ordered)
        for i in range(trimmed):
            winsorized[i] = ordered[trimmed]
            winsorized[size - 1 - i] = ordered[size - 1 - trimmed]
        retained_fraction = float(size - 2 * trimmed) / size
        return stdev(winsorized) / (retained_fraction * math.sqrt(size))
    return error


def assert_student_history(result, kind, trimming, beta=0.95):
    history = result.getConvergenceHistory()
    values = block_values(result)
    assert history.getDimension() == 4
    for i in range(len(values)):
        prefix = values[:i + 1]
        estimate = combination_value(prefix, kind, trimming)
        ott.assert_almost_equal(history[i, 0], float((i + 1) * result.getBlockLength()), 1.0e-12, 1.0e-12)
        ott.assert_almost_equal(history[i, 1], estimate, 1.0e-12, 1.0e-12)
        if i == 0:
            lower = estimate
            upper = estimate
        else:
            error = combination_stderr(prefix, kind, trimming)
            factor = ot.DistFunc.qStudent(i, 0.5 * (1.0 + beta))
            lower = estimate - factor * error
            upper = estimate + factor * error
        ott.assert_almost_equal(history[i, 2], lower, 1.0e-12, 1.0e-12)
        ott.assert_almost_equal(history[i, 3], upper, 1.0e-12, 1.0e-12)
    assert history[len(values) - 1, 1] == result.getQuantileEstimate()
    interval = result.getConfidenceInterval()
    ott.assert_almost_equal(history[len(values) - 1, 2], interval.getLowerBound()[0], 1.0e-12, 1.0e-12)
    ott.assert_almost_equal(history[len(values) - 1, 3], interval.getUpperBound()[0], 1.0e-12, 1.0e-12)


# ---------------------------------------------------------------------
# 1. Default asymptotic policy
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260101)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(10000)
assert algo.getSampleSize() == 10000
assert not algo.hasExperiment()
assert algo.getBlockLengthPolicy() == ASYMPTOTIC
assert algo.getCombinationType() == MEAN
assert algo.getTrimmingFraction() == 0.1
assert algo.getMinimumBlockCount() == 30
assert algo.getBootstrapSize() == 0
algo.run()
result = algo.getResult()

expected_length = int(math.ceil(10000 ** (2.0 / 3.0)))
assert result.getBlockLength() == expected_length
assert result.getBlockCount() == 10000 // expected_length
assert result.getSampleSize() == result.getBlockLength() * result.getBlockCount()
assert result.getEffectiveSampleSize() == float(result.getSampleSize())
assert result.getBlockQuantileSample().getSize() == result.getBlockCount()
assert result.getCombinationType() == MEAN
assert result.getCombinationDescription() == "Mean"
assert result.getPeakMemory() == 3 * result.getBlockLength() + 5 * result.getBlockCount()
assert result.getPeakMemoryInBytes() == 8 * result.getPeakMemory()
assert result.getBlockLengthPolicyDescription().startswith("Asymptotic")
assert not result.hasBiasEstimate()
assert result.getBiasToStandardErrorRatio() == 0.0
assert result.getCoverageType() == COVERAGE_ASYMPTOTIC
assert result.getConvergenceHistory().getSize() == result.getBlockCount()
assert result.drawQuantileConvergence().getDrawables().getSize() == 3
assert_student_history(result, MEAN, 0.1)
assert result.isFixedSample()

values = block_values(result)
estimate = result.getQuantileEstimate()
ott.assert_almost_equal(estimate, sum(values) / len(values), 1.0e-12, 1.0e-12)
standard_error = stdev(values) / math.sqrt(len(values))
ott.assert_almost_equal(result.getStandardError(), standard_error, 1.0e-12, 1.0e-12)
t = ot.DistFunc.qStudent(len(values) - 1, 0.975)
interval = result.getConfidenceInterval()
ott.assert_almost_equal(interval.getLowerBound()[0], estimate - t * standard_error, 1.0e-12, 1.0e-12)
ott.assert_almost_equal(interval.getUpperBound()[0], estimate + t * standard_error, 1.0e-12, 1.0e-12)
assert abs(estimate - ot.Normal().computeQuantile(0.95)[0]) < 0.15
assert "BatchQuantileSimulation" in repr(algo)
assert "blockLength" in repr(result)

# ---------------------------------------------------------------------
# 2. Minimum-memory policy has no coverage guarantee
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260102)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(10000)
algo.setBlockLengthPolicy(SQRT_N)
algo.run()
result = algo.getResult()
assert result.getBlockLength() == 100
assert result.getBlockCount() == 100
assert result.getCoverageType() == COVERAGE_NONE, "SQRT_N must not claim coverage"
assert result.getBlockLengthPolicyDescription().startswith("Square root")
assert result.getConfidenceInterval().getLowerBound()[0] <= result.getQuantileEstimate()
assert result.getQuantileEstimate() <= result.getConfidenceInterval().getUpperBound()[0]

# A non-fixed policy must not overwrite the fixed length that a later
# FIXED run has to reuse.
ot.RandomGenerator.SetSeed(20260105)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(10000)
algo.setBlockLength(200)
algo.setBlockLengthPolicy(SQRT_N)
algo.run()
assert algo.getResult().getBlockLength() == 100
assert algo.getBlockLength() == 200
algo.setBlockLengthPolicy(FIXED)
algo.run()
assert algo.getResult().getBlockLength() == 200

# A computed length is not a substitute for an explicit fixed length.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setBlockLengthPolicy(SQRT_N)
algo.run()
algo.setBlockLengthPolicy(FIXED)
with ott.assert_raises(TypeError):
    algo.run()

# ---------------------------------------------------------------------
# 3. Fixed length, combinations and their standard errors
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260103)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(6000)
algo.setBlockLength(200)
assert algo.getBlockLength() == 200
assert algo.getBlockLengthPolicy() == FIXED, "setBlockLength selects the FIXED policy"
algo.run()
result = algo.getResult()
assert result.getBlockLength() == 200
assert result.getBlockCount() == 30
assert result.getSampleSize() == 6000
# A fixed block length does not by itself guarantee the growth condition
# b >> sqrt(N), so the interval stays a diagnostic without coverage.
assert result.getCoverageType() == COVERAGE_NONE
assert result.getBlockLengthPolicyDescription().startswith("Fixed")
values = block_values(result)
sorted_values = sorted(values)

# Median combination and its efficiency-corrected standard error.
algo.setCombinationType(MEDIAN)
algo.run()
result = algo.getResult()
values = block_values(result)
sorted_values = sorted(values)
expected_median = 0.5 * (sorted_values[len(values) // 2 - 1] + sorted_values[len(values) // 2])
ott.assert_almost_equal(result.getQuantileEstimate(), expected_median, 1.0e-12, 1.0e-12)
expected_error = math.sqrt(0.5 * math.pi) * stdev(values) / math.sqrt(len(values))
ott.assert_almost_equal(result.getStandardError(), expected_error, 1.0e-12, 1.0e-12)
assert result.getCombinationType() == MEDIAN
assert result.getCombinationDescription() == "Median"
assert_student_history(result, MEDIAN, 0.1)

# Trimmed mean and its Tukey-McLaughlin winsorized standard error.
algo.setCombinationType(TRIMMED_MEAN)
algo.setTrimmingFraction(0.2)
algo.run()
result = algo.getResult()
values = block_values(result)
sorted_values = sorted(values)
block_count = len(values)
trimmed = int(math.floor(0.2 * block_count))
retained = sorted_values[trimmed:block_count - trimmed]
expected_mean = sum(retained) / len(retained)
ott.assert_almost_equal(result.getQuantileEstimate(), expected_mean, 1.0e-12, 1.0e-12)
winsorized = list(sorted_values)
for i in range(trimmed):
    winsorized[i] = sorted_values[trimmed]
    winsorized[block_count - 1 - i] = sorted_values[block_count - 1 - trimmed]
retained_fraction = float(block_count - 2 * trimmed) / block_count
expected_error = stdev(winsorized) / (retained_fraction * math.sqrt(block_count))
ott.assert_almost_equal(result.getStandardError(), expected_error, 1.0e-12, 1.0e-12)
assert result.getCombinationType() == TRIMMED_MEAN
assert result.getTrimmingFraction() == 0.2
assert result.getCombinationDescription().startswith("Trimmed mean")
assert_student_history(result, TRIMMED_MEAN, 0.2)

# The reported peak includes the prefix statistics and the trimmed-mean
# interval workspace (block quantiles, four history columns, prefix values,
# sorted and winsorized copies).
algo.setSampleSize(40)
algo.setBlockLength(2)
algo.setCombinationType(TRIMMED_MEAN)
algo.run()
result = algo.getResult()
assert result.getBlockCount() == 20
assert result.getPeakMemory() == 8 * 20 == 160

# The history records the configured estimator, not the running mean:
# block quantiles [0, 0, 3] have median 0 at every prefix while their
# running mean would be 1 at the last row.
finite_discrete = ot.RandomVector(
    ot.FiniteDiscreteDistribution(ot.Sample([[0.0], [3.0]]), ot.Point([2.0 / 3.0, 1.0 / 3.0])))
ot.RandomGenerator.SetSeed(1)
algo = otexp.BatchQuantileSimulation(finite_discrete, 0.5, 0.95)
algo.setSampleSize(3)
algo.setBlockLength(1)
algo.setCombinationType(MEDIAN)
algo.run()
result = algo.getResult()
assert block_values(result) == [0.0, 0.0, 3.0]
assert result.getQuantileEstimate() == 0.0
history = result.getConvergenceHistory()
assert history[history.getSize() - 1, 1] == result.getQuantileEstimate()

# ---------------------------------------------------------------------
# 4. Memory-bound policy
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260104)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(100000)
algo.setMemoryBudget(5000)
algo.setBlockLengthPolicy(MEMORY_BOUND)
algo.run()
result = algo.getResult()
# The input, output and weight block buffers are live together with the
# retained block quantiles and the four-column convergence history.
assert 3 * result.getBlockLength() + 5 * result.getBlockCount() <= 5000
assert result.getPeakMemory() == 3 * result.getBlockLength() + 5 * result.getBlockCount()
assert result.getPeakMemory() <= algo.getMemoryBudget()
assert result.getBlockCount() >= algo.getMinimumBlockCount(), "the block count floor is enforced"
assert result.getBlockLength() > math.sqrt(result.getSampleSize())
# The memory-bound rule is not the asymptotic N^(2/3) sizing rule.
assert result.getCoverageType() == COVERAGE_NONE
assert result.getBlockLengthPolicyDescription().startswith("Memory bound")

# A budget below the sizing lower bound cannot host a block estimator.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(100000)
algo.setMemoryBudget(100)
algo.setBlockLengthPolicy(MEMORY_BOUND)
with ott.assert_raises(TypeError):
    algo.run()

# A negative continuous discriminant does not prove the budget is too
# small: the estimator uses floor(N/b) blocks, and block length 7 fits
# two blocks of size 7 in 33 values (3*7 + 5*2 = 31).
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(20)
algo.setMinimumBlockCount(2)
algo.setMemoryBudget(33)
algo.setBlockLengthPolicy(MEMORY_BOUND)
algo.run()
result = algo.getResult()
assert result.getBlockLength() == 7
assert result.getBlockCount() == 2
assert result.getPeakMemory() == 3 * 7 + 5 * 2 == 31
assert result.getPeakMemory() <= algo.getMemoryBudget()

# The combination and interval workspaces are part of the same peak.
# With scalar input, 20 blocks and budget 103, b=1 fits the mean but not
# the median (140 values) or trimmed mean (160 values); both runs must fail
# before drawing any block.
for combination, trimming in [(MEDIAN, 0.1), (TRIMMED_MEAN, 0.2)]:
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(20)
    algo.setMinimumBlockCount(20)
    algo.setMemoryBudget(103)
    algo.setBlockLengthPolicy(MEMORY_BOUND)
    algo.setCombinationType(combination)
    algo.setTrimmingFraction(trimming)
    with ott.assert_raises(TypeError):
        algo.run()

# The median prefix statistics alone exceed a budget that would fit the mean.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(20)
algo.setMinimumBlockCount(20)
algo.setMemoryBudget(120)
algo.setBlockLengthPolicy(MEMORY_BOUND)
algo.setCombinationType(MEDIAN)
with ott.assert_raises(TypeError):
    algo.run()

algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(20)
algo.setMinimumBlockCount(20)
algo.setMemoryBudget(103)
algo.setBlockLengthPolicy(MEMORY_BOUND)
algo.setCombinationType(MEAN)
algo.run()
result = algo.getResult()
assert result.getBlockLength() == 1
assert result.getBlockCount() == 20
assert result.getPeakMemory() == 103

# The percentile bootstrap workspace must fit the memory budget before
# any block is drawn.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(6000)
algo.setMinimumBlockCount(30)
algo.setMemoryBudget(750)
algo.setBlockLengthPolicy(MEMORY_BOUND)
algo.setBootstrapSize(1000000)
with ott.assert_raises(TypeError):
    algo.run()

# The retained block quantiles and history alone can exhaust a budget that
# the old block-buffer accounting used to accept.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setMemoryBudget(100)
algo.setBlockLengthPolicy(MEMORY_BOUND)
with ott.assert_raises(TypeError):
    algo.run()

# A budget that cannot host the requested minimum number of blocks is rejected
# instead of silently exceeding the budget after the block-length clamp.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(10000)
algo.setMemoryBudget(500)
algo.setMinimumBlockCount(1000)
algo.setBlockLengthPolicy(MEMORY_BOUND)
with ott.assert_raises(TypeError):
    algo.run()

# An unattainable minimum block count is rejected before any evaluation.
evaluation_count = [0]


def counted_function(x):
    evaluation_count[0] += 1
    return [x[0]]


counted_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, counted_function),
    ot.RandomVector(ot.Normal()),
)
for policy in [MEMORY_BOUND, BIAS_TARGET, ADAPTIVE]:
    evaluation_count[0] = 0
    algo = otexp.BatchQuantileSimulation(counted_output, 0.95, 0.95)
    algo.setSampleSize(10)
    algo.setMinimumBlockCount(30)
    algo.setMemoryBudget(1000)
    algo.setBlockLengthPolicy(policy)
    with ott.assert_raises(TypeError):
        algo.run()
    assert evaluation_count[0] == 0, "the impossible request must fail before evaluation"

# ---------------------------------------------------------------------
# 5. Pilot-based policies
# ---------------------------------------------------------------------
for policy, tolerance in [(BIAS_TARGET, 0.5), (ADAPTIVE, 0.2)]:
    ot.RandomGenerator.SetSeed(1000 + policy)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(10000)
    algo.setBlockLengthPolicy(policy)
    algo.setBiasTolerance(tolerance)
    algo.run()
    result = algo.getResult()
    assert result.getBlockLength() >= math.ceil(math.sqrt(algo.getSampleSize()))
    assert result.getBlockCount() >= 2
    assert result.hasBiasEstimate(), "a pilot must provide a bias estimate"
    assert math.isfinite(result.getBiasEstimate())
    assert result.getBiasToStandardErrorRatio() >= 0.0
    assert result.getEffectiveSampleSize() == float(
        result.getBlockLength() * result.getBlockCount())
    assert result.getSampleSize() > result.getEffectiveSampleSize(), \
        "the reported sample size must include the pilot evaluations"
    assert "Bias target" in result.getBlockLengthPolicyDescription() or \
        "Adaptive" in result.getBlockLengthPolicyDescription()

# ---------------------------------------------------------------------
# 6. Bootstrap interval
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260106)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(6000)
algo.setBlockLength(200)
algo.setBootstrapSize(200)
algo.run()
result = algo.getResult()
assert algo.getBootstrapSize() == 200
# The bootstrap history keeps the configured estimator and omits
# per-prefix percentile bounds rather than showing Student bounds.
history = result.getConvergenceHistory()
assert history.getDimension() == 2
assert result.drawQuantileConvergence().getDrawables().getSize() == 1
assert history[history.getSize() - 1, 1] == result.getQuantileEstimate()
assert result.getStandardError() >= 0.0
assert math.isfinite(result.getStandardError())
interval = result.getConfidenceInterval()
assert interval.getLowerBound()[0] <= result.getQuantileEstimate()
assert result.getQuantileEstimate() <= interval.getUpperBound()[0]
block_phase_memory = 3 * result.getBlockLength() + 5 * result.getBlockCount()
bootstrap_phase_memory = 6 * result.getBlockCount() + 2 * algo.getBootstrapSize()
assert result.getPeakMemory() == max(block_phase_memory, bootstrap_phase_memory)

# The bootstrap workspace dominates the reported peak once it holds more
# resampled estimates than the block-drawing phase.
ot.RandomGenerator.SetSeed(20260107)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(6000)
algo.setBlockLength(200)
algo.setBootstrapSize(1000)
algo.run()
result = algo.getResult()
assert result.getBlockCount() == 30
assert result.getPeakMemory() == 6 * 30 + 2 * 1000 == 2180

# The percentile bootstrap resamples the block quantiles: two blocks give a
# resampled distribution that is too coarse for the coverage label, so the
# interval is reported without coverage and stays a diagnostic.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(400)
algo.setBlockLength(200)
algo.setBootstrapSize(200)
algo.run()
result = algo.getResult()
assert result.getBlockCount() == 2
assert result.getCoverageType() == COVERAGE_NONE
interval = result.getConfidenceInterval()
assert interval.getLowerBound()[0] <= result.getQuantileEstimate()
assert result.getQuantileEstimate() <= interval.getUpperBound()[0]

# The bootstrap also needs enough resamples: 50 is below the floor even with
# 20 blocks under the asymptotic sizing rule, while 100 supports the label.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(8000)
algo.setBootstrapSize(50)
algo.run()
result = algo.getResult()
assert result.getBlockCount() == 20
assert result.getCoverageType() == COVERAGE_NONE

algo.setBootstrapSize(100)
algo.run()
result = algo.getResult()
assert result.getBlockCount() == 20
assert result.getCoverageType() == COVERAGE_ASYMPTOTIC

# ---------------------------------------------------------------------
# 7. Reproducibility
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260107)
algo1 = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo1.setSampleSize(4000)
algo1.setBlockLength(100)
algo1.run()
first = algo1.getResult()
ot.RandomGenerator.SetSeed(20260107)
algo2 = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo2.setSampleSize(4000)
algo2.setBlockLength(100)
algo2.run()
second = algo2.getResult()
assert first.getBlockQuantileSample() == second.getBlockQuantileSample()
assert first.getQuantileEstimate() == second.getQuantileEstimate()
assert first.getConfidenceInterval() == second.getConfidenceInterval()

# ---------------------------------------------------------------------
# 8. Experiment accessors and default experiment resolution
# ---------------------------------------------------------------------
mce = ot.MonteCarloExperiment(distribution, 5000)
algo = otexp.BatchQuantileSimulation(output, mce, 0.95, 0.95)
assert algo.hasExperiment()
assert algo.getSampleSize() == 5000
assert algo.getExperiment().getSize() == 5000
algo.setSampleSize(4000)
assert algo.getSampleSize() == 4000
assert algo.getExperiment().getSize() == 4000

composite = ot.CompositeRandomVector(
    ot.SymbolicFunction(["x"], ["x^2"]), output)
algo = otexp.BatchQuantileSimulation(composite, 0.5, 0.5)
algo.setSampleSize(2000)
algo.setBlockLengthPolicy(SQRT_N)
algo.run()
assert algo.getResult().getQuantileEstimate() >= 0.0

# A constant output exercises the degenerate variance branch.
constant_output = ot.RandomVector(ot.Dirac(1.0))
algo = otexp.BatchQuantileSimulation(constant_output, 0.95, 0.95)
algo.setSampleSize(500)
algo.setBlockLength(10)
algo.run()
result = algo.getResult()
assert result.getQuantileEstimate() == 1.0
assert result.getStandardError() == 0.0
assert result.getConfidenceInterval() == ot.Interval(1.0, 1.0)

# ---------------------------------------------------------------------
# 9. Negative limit tests
# ---------------------------------------------------------------------
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
with ott.assert_raises(TypeError):
    algo.setBlockLength(0)
with ott.assert_raises(TypeError):
    algo.setBlockLengthPolicy(99)
with ott.assert_raises(TypeError):
    algo.setCombinationType(99)
with ott.assert_raises(TypeError):
    algo.setTrimmingFraction(-0.1)
with ott.assert_raises(TypeError):
    algo.setTrimmingFraction(0.5)
with ott.assert_raises(TypeError):
    algo.setMinimumBlockCount(1)
with ott.assert_raises(TypeError):
    algo.setMemoryBudget(0)
with ott.assert_raises(TypeError):
    algo.setBiasTolerance(0.0)
with ott.assert_raises(TypeError):
    algo.setBiasTolerance(float("inf"))
with ott.assert_raises(TypeError):
    algo.setBootstrapSize(1)
with ott.assert_raises(TypeError):
    algo.setSampleSize(0)
with ott.assert_raises(TypeError):
    algo.run()

# A block length that leaves a single block is rejected.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setBlockLength(600)
with ott.assert_raises(TypeError):
    algo.run()

# The FIXED policy requires an explicit length and MEMORY_BOUND a budget.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setBlockLengthPolicy(FIXED)
with ott.assert_raises(TypeError):
    algo.run()
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setBlockLengthPolicy(MEMORY_BOUND)
with ott.assert_raises(TypeError):
    algo.run()

# The block estimator requires an independent experiment.
lhs = ot.LHSExperiment(distribution, 1000, True, True)
algo = otexp.BatchQuantileSimulation(output, lhs, 0.95, 0.95)
with ott.assert_raises(TypeError):
    algo.run()

# The block estimator requires uniform weights.
importance = ot.ImportanceSamplingExperiment(
    distribution, ot.Normal(1.0, 1.0), 1000)
algo = otexp.BatchQuantileSimulation(output, importance, 0.95, 0.95)
with ott.assert_raises(TypeError):
    algo.run()

# A design with the wrong dimension is rejected.
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(1000)
algo.setExperiment(ot.MonteCarloExperiment(ot.Normal(2), 1000))
with ott.assert_raises(TypeError):
    algo.run()

# Exact and anytime-valid coverage cannot be claimed by the block estimator.
for required in [COVERAGE_EXACT, COVERAGE_ANYTIME_VALID]:
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(6000)
    algo.setBlockLength(200)
    algo.setRequiredCoverage(required)
    with ott.assert_raises(TypeError):
        algo.run()

# A multivariate output is rejected at construction time.
with ott.assert_raises(TypeError):
    otexp.BatchQuantileSimulation(ot.RandomVector(ot.Normal(2)), 0.95, 0.95)

# ---------------------------------------------------------------------
# 10. Persistence and handle
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260110)
algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
algo.setSampleSize(6000)
algo.setBlockLength(200)
algo.setCombinationType(TRIMMED_MEAN)
algo.setTrimmingFraction(0.1)
algo.setMinimumBlockCount(20)
algo.setMemoryBudget(4000)
algo.setBiasTolerance(0.25)
algo.setBootstrapSize(50)
algo.run()
result = algo.getResult()

if HAVE_LIBXML2:
    path = "block_quantile_simulation.xml"
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.add("result", result)
    study.add("algo", algo)
    study.save()

    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.load()
    loaded_algo = otexp.BatchQuantileSimulation()
    study.fillObject("algo", loaded_algo)
    loaded_result = otexp.QuantileSimulationResult()
    study.fillObject("result", loaded_result)
    os.remove(path)

    assert loaded_algo.getBlockLengthPolicy() == FIXED
    assert loaded_algo.getBlockLength() == 200
    assert loaded_algo.getCombinationType() == TRIMMED_MEAN
    assert loaded_algo.getTrimmingFraction() == 0.1
    assert loaded_algo.getMinimumBlockCount() == 20
    assert loaded_algo.getMemoryBudget() == 4000
    assert loaded_algo.getBiasTolerance() == 0.25
    assert loaded_algo.getBootstrapSize() == 50
    assert loaded_result.getQuantileEstimate() == result.getQuantileEstimate()
    assert loaded_result.getConfidenceInterval() == result.getConfidenceInterval()
    assert loaded_result.getBlockLength() == result.getBlockLength()
    assert loaded_result.getBlockCount() == result.getBlockCount()
    assert loaded_result.getBlockQuantileSample() == result.getBlockQuantileSample()
    assert loaded_result.getCombinationType() == TRIMMED_MEAN
    assert loaded_result.getTrimmingFraction() == 0.1
    assert loaded_result.getPeakMemory() == result.getPeakMemory()
    assert loaded_result.getBlockLengthPolicyDescription() == result.getBlockLengthPolicyDescription()

handle = otexp.QuantileSimulation(algo)
assert isinstance(handle, otexp.QuantileSimulation)
assert handle.getSampleSize() == 6000
assert handle.getResult().getBlockLength() == result.getBlockLength()
ot.RandomGenerator.SetSeed(20260110)
handle.run()
assert handle.getResult().getBlockLength() == result.getBlockLength()
assert handle.getResult().getBlockCount() == result.getBlockCount()

# ---------------------------------------------------------------------
# 11. Result diagnostics accessors
# ---------------------------------------------------------------------
diagnostic = otexp.QuantileSimulationResult()
diagnostic.setBlockCount(5)
assert diagnostic.getBlockCount() == 5
diagnostic.setBlockQuantileSample([1.0, 2.0, 3.0])
assert diagnostic.getBlockQuantileSample() == ot.Point([1.0, 2.0, 3.0])
diagnostic.setCombinationType(MEDIAN)
assert diagnostic.getCombinationType() == MEDIAN
assert diagnostic.getCombinationDescription() == "Median"
diagnostic.setTrimmingFraction(0.25)
assert diagnostic.getTrimmingFraction() == 0.25
diagnostic.setBlockLengthPolicyDescription("manual policy")
assert diagnostic.getBlockLengthPolicyDescription() == "manual policy"
diagnostic.setPeakMemory(12)
assert diagnostic.getPeakMemory() == 12
assert diagnostic.getPeakMemoryInBytes() == 8 * 12
diagnostic.setBiasEstimate(-0.5)
diagnostic.setStandardError(1.0)
assert diagnostic.getBiasToStandardErrorRatio() == 0.5
with ott.assert_raises(TypeError):
    diagnostic.setBlockQuantileSample([1.0, float("nan")])
with ott.assert_raises(TypeError):
    diagnostic.setCombinationType(99)
with ott.assert_raises(TypeError):
    diagnostic.setTrimmingFraction(0.5)

# A NaN output is rejected before it can corrupt the block sort.
nan_output = ot.CompositeRandomVector(
    ot.PythonFunction(1, 1, lambda x: [float("nan")]),
    ot.RandomVector(ot.Normal()),
)
algo = otexp.BatchQuantileSimulation(nan_output, 0.95, 0.95)
algo.setSampleSize(1000)
with ott.assert_raises(TypeError):
    algo.run()

# ---------------------------------------------------------------------
# 12. ResourceMap defaults and validation
# ---------------------------------------------------------------------
policy_key = "BatchQuantileSimulation-DefaultBlockLengthPolicy"
bias_key = "BatchQuantileSimulation-DefaultBiasTolerance"
adaptive_key = "BatchQuantileSimulation-DefaultAdaptiveTolerance"
bootstrap_key = "BatchQuantileSimulation-DefaultBootstrapSize"
minimum_pilot_key = "BatchQuantileSimulation-PilotMinimumSize"
maximum_pilot_key = "BatchQuantileSimulation-PilotMaximumSize"
pilot_fraction_key = "BatchQuantileSimulation-PilotSizeFraction"
block_count_key = "QuantileSimulation-MinimumBlockCount"

saved_policy = ot.ResourceMap.GetAsString(policy_key)
try:
    ot.ResourceMap.SetAsString(policy_key, "SQRT_N")
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    assert algo.getBlockLengthPolicy() == SQRT_N
    ot.ResourceMap.SetAsString(policy_key, "ADAPTIVE")
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    assert algo.getBlockLengthPolicy() == ADAPTIVE
finally:
    ot.ResourceMap.SetAsString(policy_key, saved_policy)
# The enumerated key only accepts the documented policy names.
with ott.assert_raises(TypeError):
    ot.ResourceMap.SetAsString(policy_key, "UNKNOWN")
assert ot.ResourceMap.GetAsString(policy_key) == saved_policy

saved_bias = ot.ResourceMap.GetAsScalar(bias_key)
try:
    ot.ResourceMap.SetAsScalar(bias_key, 0.25)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    assert algo.getBiasTolerance() == 0.25
finally:
    ot.ResourceMap.SetAsScalar(bias_key, saved_bias)
try:
    ot.ResourceMap.SetAsScalar(bias_key, 0.0)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(1000)
    algo.setBlockLength(10)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsScalar(bias_key, saved_bias)

saved_adaptive = ot.ResourceMap.GetAsScalar(adaptive_key)
try:
    ot.ResourceMap.SetAsScalar(adaptive_key, 0.05)
    ot.RandomGenerator.SetSeed(20260112)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(4000)
    algo.setBlockLengthPolicy(ADAPTIVE)
    algo.run()
    description = algo.getResult().getBlockLengthPolicyDescription()
    assert description.startswith("Adaptive")
    assert "tolerance=0.05" in description
finally:
    ot.ResourceMap.SetAsScalar(adaptive_key, saved_adaptive)
try:
    ot.ResourceMap.SetAsScalar(adaptive_key, 0.0)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(4000)
    algo.setBlockLengthPolicy(ADAPTIVE)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsScalar(adaptive_key, saved_adaptive)

saved_bootstrap = ot.ResourceMap.GetAsUnsignedInteger(bootstrap_key)
try:
    ot.ResourceMap.SetAsUnsignedInteger(bootstrap_key, 20)
    ot.RandomGenerator.SetSeed(20260113)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(4000)
    algo.setBlockLength(100)
    assert algo.getBootstrapSize() == 20
    algo.run()
    assert math.isfinite(algo.getResult().getStandardError())
finally:
    ot.ResourceMap.SetAsUnsignedInteger(bootstrap_key, saved_bootstrap)
try:
    ot.ResourceMap.SetAsUnsignedInteger(bootstrap_key, 1)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(1000)
    algo.setBlockLength(10)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(bootstrap_key, saved_bootstrap)

saved_minimum_pilot = ot.ResourceMap.GetAsUnsignedInteger(minimum_pilot_key)
saved_maximum_pilot = ot.ResourceMap.GetAsUnsignedInteger(maximum_pilot_key)
saved_pilot_fraction = ot.ResourceMap.GetAsScalar(pilot_fraction_key)


def run_bias_target():
    ot.RandomGenerator.SetSeed(20260114)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(5000)
    algo.setBlockLengthPolicy(BIAS_TARGET)
    algo.setBiasTolerance(0.25)
    algo.run()
    return algo.getResult()


try:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, 500)
    assert run_bias_target().hasBiasEstimate()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, saved_minimum_pilot)
try:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, 500)
    ot.ResourceMap.SetAsUnsignedInteger(maximum_pilot_key, 2000)
    assert run_bias_target().hasBiasEstimate()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, saved_minimum_pilot)
    ot.ResourceMap.SetAsUnsignedInteger(maximum_pilot_key, saved_maximum_pilot)
try:
    ot.ResourceMap.SetAsScalar(pilot_fraction_key, 0.2)
    assert run_bias_target().hasBiasEstimate()
finally:
    ot.ResourceMap.SetAsScalar(pilot_fraction_key, saved_pilot_fraction)

try:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, 0)
    with ott.assert_raises(TypeError):
        run_bias_target()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, saved_minimum_pilot)
try:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, 1000)
    ot.ResourceMap.SetAsUnsignedInteger(maximum_pilot_key, 10)
    with ott.assert_raises(TypeError):
        run_bias_target()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(minimum_pilot_key, saved_minimum_pilot)
    ot.ResourceMap.SetAsUnsignedInteger(maximum_pilot_key, saved_maximum_pilot)
try:
    ot.ResourceMap.SetAsScalar(pilot_fraction_key, 1.5)
    with ott.assert_raises(TypeError):
        run_bias_target()
finally:
    ot.ResourceMap.SetAsScalar(pilot_fraction_key, saved_pilot_fraction)

saved_block_count = ot.ResourceMap.GetAsUnsignedInteger(block_count_key)
try:
    ot.ResourceMap.SetAsUnsignedInteger(block_count_key, 5)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    assert algo.getMinimumBlockCount() == 5
    algo.setSampleSize(6000)
    algo.setBlockLength(200)
    algo.run()
    assert algo.getResult().getBlockCount() >= 5
finally:
    ot.ResourceMap.SetAsUnsignedInteger(block_count_key, saved_block_count)
try:
    ot.ResourceMap.SetAsUnsignedInteger(block_count_key, 1)
    algo = otexp.BatchQuantileSimulation(output, 0.95, 0.95)
    algo.setSampleSize(1000)
    algo.setBlockLength(10)
    with ott.assert_raises(TypeError):
        algo.run()
finally:
    ot.ResourceMap.SetAsUnsignedInteger(block_count_key, saved_block_count)

# ---------------------------------------------------------------------
# A known discrete output distribution cannot claim asymptotic coverage.
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260120)
discrete_output = ot.RandomVector(ot.Bernoulli(0.5))
algo = otexp.BatchQuantileSimulation(discrete_output, 0.5, 0.9)
algo.setSampleSize(3000)
algo.setBlockLengthPolicy(ASYMPTOTIC)
algo.run()
assert algo.getResult().getCoverageType() == COVERAGE_NONE

# ---------------------------------------------------------------------
# Numerical stability
# ---------------------------------------------------------------------
# Centered moments at a large offset keep the variance of values that differ
# far below the spacing of their sum.
large_offset = 2.0 ** 50
step_output = ot.CompositeRandomVector(
    ot.PythonFunction(
        1, 1,
        lambda x: [large_offset + 0.5 if x[0] < 0.5 else large_offset]),
    ot.RandomVector(ot.Uniform(0.0, 1.0)))
ot.RandomGenerator.SetSeed(20260428)
algo = otexp.BatchQuantileSimulation(step_output, 0.5, 0.95)
algo.setSampleSize(200)
algo.setBlockLength(1)
algo.setCombinationType(MEAN)
algo.run()
result = algo.getResult()
block_sample = result.getBlockQuantileSample()
step_values = [block_sample[i] for i in range(block_sample.getSize())]
step_reference = step_values[0]
step_deltas = [value - step_reference for value in step_values]
step_mean_delta = math.fsum(step_deltas) / len(step_values)
step_variance = math.fsum(
    (delta - step_mean_delta) ** 2 for delta in step_deltas
) / (len(step_values) - 1)
ott.assert_almost_equal(
    result.getStandardError(),
    math.sqrt(step_variance / len(step_values)), 1.0e-12, 1.0e-12)

# A confidence level one ulp below one must use the complementary Student
# tail instead of evaluating the quantile at a rounded p = 1.
beta_tail = 1.0 - 2.0 ** -53
ot.RandomGenerator.SetSeed(20260429)
algo = otexp.BatchQuantileSimulation(output, 0.5, beta_tail)
algo.setSampleSize(100)
algo.setBlockLength(1)
algo.setCombinationType(MEAN)
algo.run()
result = algo.getResult()
history = result.getConvergenceHistory()
stable_t = ot.DistFunc.qStudent(99.0, 0.5 * (1.0 - beta_tail), True)
assert result.getStandardError() > 0.0
ott.assert_almost_equal(
    0.5 * (history[99, 3] - history[99, 2]),
    stable_t * result.getStandardError(), 1.0e-12, 1.0e-12)
interval = result.getConfidenceInterval()
ott.assert_almost_equal(
    0.5 * (interval.getUpperBound()[0] - interval.getLowerBound()[0]),
    stable_t * result.getStandardError(), 1.0e-12, 1.0e-12)

print("OK")
