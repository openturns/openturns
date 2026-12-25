#!/usr/bin/env python

import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()

EMPIRICAL_INVERSE = otexp.QuantileSimulationResultImplementation.EMPIRICAL_INVERSE
INTERPOLATED = otexp.QuantileSimulationResultImplementation.INTERPOLATED
COVERAGE_EXACT = otexp.QuantileSimulationResultImplementation.COVERAGE_EXACT
COVERAGE_NONE = otexp.QuantileSimulationResultImplementation.COVERAGE_NONE
BISECTION = otexp.QuantileSimulationResultImplementation.BISECTION

normal = ot.Normal()
output = ot.RandomVector(normal)
true_upper = normal.computeQuantile(0.95)[0]

event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), output),
    ot.Greater(),
    0.0,
)


def point_values(point):
    return [point[i] for i in range(point.getSize())]


def bracket_width(result):
    bracket = result.getRootBracket()
    return bracket.getUpperBound()[0] - bracket.getLowerBound()[0]


# ---------------------------------------------------------------------
# 1. Defaults and accessors
# ---------------------------------------------------------------------
algo = otexp.InverseProbabilityQuantile()
assert algo.getAlpha() == 0.95
assert algo.getConfidenceLevel() == 0.95
assert algo.getEstimatorType() == EMPIRICAL_INVERSE
assert not algo.hasAlgorithm()
assert algo.getUseCommonRandomNumbers()
assert algo.getRootTolerance() == 1.0e-4
assert algo.getMaximumRootIteration() == 100
assert algo.getPilotSampleSize() == 1000
assert algo.getReplicateCount() == 1

algo = otexp.InverseProbabilityQuantile(ot.ProbabilitySimulationAlgorithm(event))
assert algo.hasAlgorithm()
assert algo.getAlgorithm().getImplementation().getClassName() == "ProbabilitySimulationAlgorithm"

algo.setUseCommonRandomNumbers(False)
algo.setRootTolerance(1.0e-5)
algo.setMaximumRootIteration(50)
algo.setPilotSampleSize(500)
algo.setReplicateCount(3)
assert not algo.getUseCommonRandomNumbers()
assert algo.getRootTolerance() == 1.0e-5
assert algo.getMaximumRootIteration() == 50
assert algo.getPilotSampleSize() == 500
assert algo.getReplicateCount() == 3

# ---------------------------------------------------------------------
# 2. Plain Monte Carlo is delegated to direct extraction
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260417)
engine = ot.ProbabilitySimulationAlgorithm(event)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setSampleSize(20000)
algo.setPilotSampleSize(1000)
algo.run()
result = algo.getResult()

assert abs(result.getQuantileEstimate() - true_upper) < 0.1
assert result.getCoverageType() == COVERAGE_EXACT
assert result.getDelegatedToDirectExtraction()
assert not result.getCommonRandomNumbers()
assert not result.getRandomStreamCapability()
assert result.getEstimatorType() == EMPIRICAL_INVERSE
assert result.getConfidenceInterval().getLowerBound()[0] <= true_upper
assert true_upper <= result.getConfidenceInterval().getUpperBound()[0]
assert result.getWrappedAlgorithmDescription() != ""
assert result.getRootSolverType() == BISECTION

# ---------------------------------------------------------------------
# 3. Deterministic fixed-sample inversion recovers the order statistic
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260418)
sample = normal.getSample(201)
sorted_values = sorted([sample[i, 0] for i in range(201)])
expected_upper = sorted_values[int(math.ceil(0.95 * 201)) - 1]
expected_lower = sorted_values[int(math.ceil(0.05 * 201)) - 1]

engine = ot.ProbabilitySimulationAlgorithm(event, ot.FixedExperiment(sample))
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setPilotSampleSize(1000)
algo.setRootTolerance(1.0e-10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - expected_upper) < 1.0e-8
assert result.getCoverageType() == COVERAGE_NONE
assert not result.getDelegatedToDirectExtraction()
assert not result.getCommonRandomNumbers()
assert not result.getRandomStreamCapability()
assert result.getRootIterationCount() == 0
assert result.getProbabilityEvaluationCount() == 0
assert bracket_width(result) == 0.0
# The direct fixed extraction evaluates only the fixed observations: no
# pilot is drawn and no threshold probe is evaluated.
assert result.getSampleSize() == 201
assert result.getEffectiveSampleSize() == 201.0

lower_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), output),
    ot.Less(),
    0.0,
)
engine = ot.ProbabilitySimulationAlgorithm(lower_event, ot.FixedExperiment(sample))
algo = otexp.InverseProbabilityQuantile(engine, 0.05, 0.95)
algo.setPilotSampleSize(1000)
algo.setRootTolerance(1.0e-10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - expected_lower) < 1.0e-8
assert result.getCoverageType() == COVERAGE_NONE

# ---------------------------------------------------------------------
# 4. Non-delegated stochastic engine and replicate interval
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260419)
engine = ot.DirectionalSampling(event)
engine.setMaximumOuterSampling(200)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setPilotSampleSize(1000)
algo.setMaximumRootIteration(10)
algo.run()
result = algo.getResult()
assert math.isfinite(result.getQuantileEstimate())
assert result.getCoverageType() == COVERAGE_NONE
assert not result.getDelegatedToDirectExtraction()
assert not result.getCommonRandomNumbers()
assert not result.getRandomStreamCapability()
assert result.getRootIterationCount() > 0
assert result.getProbabilityEvaluationCount() > result.getRootIterationCount()
assert "DirectionalSampling" in result.getWrappedAlgorithmDescription()

ot.RandomGenerator.SetSeed(20260420)
engine = ot.DirectionalSampling(event)
engine.setMaximumOuterSampling(200)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setPilotSampleSize(500)
algo.setMaximumRootIteration(5)
algo.setReplicateCount(3)
algo.run()
result = algo.getResult()
assert result.getCoverageType() == COVERAGE_NONE
assert result.getReplicateCount() == 3
assert result.getReplicateEstimates().getSize() == 3
assert all(math.isfinite(value) for value in point_values(result.getReplicateEstimates()))

# ---------------------------------------------------------------------
# 5. Boundary root and bracket failure
# ---------------------------------------------------------------------
boundary_sample = ot.Sample(50, [1.0])
engine = ot.ProbabilitySimulationAlgorithm(
    event, ot.FixedExperiment(boundary_sample)
)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setPilotSampleSize(100)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 1.0) < 1.0e-3
assert result.getCoverageType() == COVERAGE_NONE

nan_function = ot.PythonFunction(
    1, 1, lambda x: [float("nan") if x[0] > 0.5 else x[0]]
)
nan_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(nan_function, output),
    ot.Greater(),
    0.0,
)
nan_design = ot.FixedExperiment(ot.Sample([[0.0], [0.5], [1.0]]))
engine = ot.ProbabilitySimulationAlgorithm(nan_event, nan_design)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setPilotSampleSize(100)
with ott.assert_raises(RuntimeError):
    algo.run()

# ---------------------------------------------------------------------
# 5b. Engine replacement, fixed designs and estimator validation
# ---------------------------------------------------------------------
small_engine = ot.ProbabilitySimulationAlgorithm(event)
small_engine.setBlockSize(1)
small_engine.setMaximumOuterSampling(100)
large_engine = ot.ProbabilitySimulationAlgorithm(event)
large_engine.setBlockSize(1)
large_engine.setMaximumOuterSampling(10000)
algo = otexp.InverseProbabilityQuantile(small_engine, 0.95, 0.95)
assert algo.getSampleSize() == 100
algo.setAlgorithm(large_engine)
assert algo.getSampleSize() == 10000
algo.setSampleSize(5000)
algo.setAlgorithm(small_engine)
assert algo.getSampleSize() == 5000

# A rejected sample size must not mark the default as overridden.
algo = otexp.InverseProbabilityQuantile(small_engine, 0.95, 0.95)
assert algo.getSampleSize() == 100
with ott.assert_raises(TypeError):
    algo.setSampleSize(0)
assert algo.getSampleSize() == 100
algo.setAlgorithm(large_engine)
assert algo.getSampleSize() == 10000

weighted_fixed = ot.FixedExperiment(
    ot.Sample([[0.0], [10.0], [20.0], [30.0]]),
    ot.Point([0.125, 0.125, 0.25, 0.5]),
)
weighted_engine = ot.ProbabilitySimulationAlgorithm(event, weighted_fixed)
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(weighted_engine, 0.95, 0.95)

# Equal positive weights on a fixed design only rescale the weights: the
# direct extraction does not run the engine, so the common scale is accepted.
scaled_fixed = ot.FixedExperiment(
    ot.Sample([[0.0], [10.0], [20.0], [30.0]]),
    ot.Point(4, 1.0),
)
scaled_engine = ot.ProbabilitySimulationAlgorithm(event, scaled_fixed)
algo = otexp.InverseProbabilityQuantile(scaled_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 10.0) < 1.0e-8
assert result.getStandardError() == 0.0
assert result.getConfidenceInterval().getLowerBound()[0] == 10.0
assert result.getConfidenceInterval().getUpperBound()[0] == 10.0
assert result.getSampleSize() == 4

# Any other wrapped experiment whose weights are non-uniform is rejected:
# the engine multiplies the indicators by such weights.
nonuniform_gauss = ot.GaussProductExperiment(ot.Normal(), [3])
nonuniform_engine = ot.ProbabilitySimulationAlgorithm(event, nonuniform_gauss)
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(nonuniform_engine, 0.95, 0.95)

# Once an engine owns the event output, an independent output replacement
# is rejected and leaves the installed output untouched.
fixed_engine = ot.ProbabilitySimulationAlgorithm(
    event, ot.FixedExperiment(ot.Sample([[0.0], [10.0], [20.0], [30.0]]))
)
algo = otexp.InverseProbabilityQuantile(fixed_engine, 0.5, 0.95)
with ott.assert_raises(TypeError):
    algo.setOutput(ot.RandomVector(ot.Normal()))
algo.setPilotSampleSize(10)
algo.run()
assert abs(algo.getResult().getQuantileEstimate() - 10.0) < 1.0e-8

# An explicit sample size of one is preserved and rejected by the delegated
# estimator rather than silently raised to two.  The derived default still
# has the minimum of two required by the base simulation counter.
single_engine = ot.ProbabilitySimulationAlgorithm(event)
single_engine.setBlockSize(1)
single_engine.setMaximumOuterSampling(1)
algo = otexp.InverseProbabilityQuantile(single_engine, 0.95, 0.95)
assert algo.getSampleSize() == 2
algo.setSampleSize(1)
assert algo.getSampleSize() == 1
with ott.assert_raises(TypeError):
    algo.run()

# Repeating a fixed design repeats the same exact order statistic: the
# estimate is not averaged over the copies, and the standard error stays 0.
precise_values = ot.Sample([[0.1]] * 4)
precise_engine = ot.ProbabilitySimulationAlgorithm(
    event, ot.FixedExperiment(precise_values)
)
algo = otexp.InverseProbabilityQuantile(precise_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.setReplicateCount(3)
algo.setRootTolerance(1.0e-10)
algo.run()
result = algo.getResult()
assert result.getQuantileEstimate() == 0.1
assert result.getStandardError() == 0.0
assert result.getConfidenceInterval().getLowerBound()[0] == 0.1
assert result.getConfidenceInterval().getUpperBound()[0] == 0.1
assert result.getReplicateCount() == 3
assert result.getReplicateEstimates() == ot.Point(3, 0.1)
assert result.getCoverageType() == COVERAGE_NONE

# The pilot is not evaluated on the direct fixed path.  The simulated
# antecedent is Dirac(0), so a pilot output would evaluate 1/x at zero and
# fail, whereas every positive fixed row can be evaluated.
dirac_output = ot.RandomVector(ot.Dirac(0.0))
trap_function = ot.SymbolicFunction(["x"], ["1.0 / x"])
trap_output = ot.CompositeRandomVector(trap_function, dirac_output)
trap_event = ot.ThresholdEvent(trap_output, ot.Greater(), 0.0)
trap_values = ot.Sample([[10.0], [20.0], [30.0], [40.0]])
trap_engine = ot.ProbabilitySimulationAlgorithm(
    trap_event, ot.FixedExperiment(trap_values)
)
algo = otexp.InverseProbabilityQuantile(trap_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 1.0 / 30.0) < 1.0e-12
assert result.getSampleSize() == 4

form_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), output),
    ot.Greater(),
    1.0,
)
cobyla = ot.Cobyla()
cobyla.setStartingPoint([1.0])
form = ot.FORM(cobyla, form_event)
form.run()
for post_type in (
    ot.PostAnalyticalImportanceSampling,
    ot.PostAnalyticalControlledImportanceSampling,
):
    post_engine = post_type(form.getResult())
    with ott.assert_raises(TypeError):
        otexp.InverseProbabilityQuantile(post_engine, 0.95, 0.95)

# The first CDF crossing of [0, 10, 20, 30] at alpha=0.5 is 10.
dirac_output = ot.RandomVector(ot.Dirac(0.0))
fixed_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), dirac_output),
    ot.Greater(),
    0.0,
)
fixed_values = ot.Sample([[0.0], [10.0], [20.0], [30.0]])
fixed_engine = ot.ProbabilitySimulationAlgorithm(
    fixed_event, ot.FixedExperiment(fixed_values)
)
algo = otexp.InverseProbabilityQuantile(fixed_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.setRootTolerance(1.0e-10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 10.0) < 1.0e-8
# Only the four fixed rows are evaluated, and the direct order statistic
# needs no probe.
assert result.getSampleSize() == 4
assert result.getEffectiveSampleSize() == 4.0
assert result.getProbabilityEvaluationCount() == 0
assert result.getRootIterationCount() == 0
# The fixed order statistic is returned even with a single iteration
# budget, rather than a bisection midpoint.
algo = otexp.InverseProbabilityQuantile(fixed_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.setSampleSize(100)
algo.setMaximumRootIteration(1)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 10.0) < 1.0e-8
assert result.getSampleSize() == 4
assert result.getEffectiveSampleSize() == 4.0

# The fixed crossing must not depend on geometric expansion from the
# pilot: outputs far outside the pilot bracket are still exact.
large_values = ot.Sample([[1.0e15] for _ in range(4)])
large_engine = ot.ProbabilitySimulationAlgorithm(
    fixed_event, ot.FixedExperiment(large_values)
)
algo = otexp.InverseProbabilityQuantile(large_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.run()
assert algo.getResult().getQuantileEstimate() == 1.0e15

# A rejected replacement must preserve the installed orientation.
algo = otexp.InverseProbabilityQuantile(fixed_engine, 0.5, 0.95)
algo.setPilotSampleSize(10)
algo.setRootTolerance(1.0e-10)
weighted_less_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), dirac_output),
    ot.Less(),
    0.0,
)
weighted_less_engine = ot.ProbabilitySimulationAlgorithm(
    weighted_less_event, weighted_fixed
)
with ott.assert_raises(TypeError):
    algo.setAlgorithm(weighted_less_engine)
algo.run()
assert abs(algo.getResult().getQuantileEstimate() - 10.0) < 1.0e-8

# Exact order-statistic ranks avoid the 1 - alpha rounding error: the
# 0.9 quantile of [0, 10, ..., 90] is 80, not 90.
fixed_grid = ot.Sample([[10.0 * i] for i in range(10)])
grid_engine = ot.ProbabilitySimulationAlgorithm(
    fixed_event, ot.FixedExperiment(fixed_grid)
)
algo = otexp.InverseProbabilityQuantile(grid_engine, 0.9, 0.95)
algo.setPilotSampleSize(10)
algo.setRootTolerance(1.0e-10)
algo.run()
result = algo.getResult()
assert abs(result.getQuantileEstimate() - 80.0) < 1.0e-8
assert result.getRootIterationCount() == 0

# Check both sides of an empirical-CDF boundary: 3 * alpha rounds to 1
# for nextafter(1 / 3, 1), which must not select the first order statistic.
three_values = ot.Sample([[0.0], [10.0], [20.0]])
three_engine = ot.ProbabilitySimulationAlgorithm(
    fixed_event, ot.FixedExperiment(three_values)
)
for alpha, expected in [
    (1.0 / 3.0 - 2.0 ** -54, 0.0),
    (1.0 / 3.0, 0.0),
    (1.0 / 3.0 + 2.0 ** -54, 10.0),
]:
    algo = otexp.InverseProbabilityQuantile(three_engine, alpha, 0.95)
    algo.setPilotSampleSize(10)
    algo.run()
    assert abs(algo.getResult().getQuantileEstimate() - expected) < 1.0e-12

lower_grid_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), dirac_output),
    ot.Less(),
    0.0,
)
lower_grid_engine = ot.ProbabilitySimulationAlgorithm(
    lower_grid_event, ot.FixedExperiment(fixed_grid)
)
algo = otexp.InverseProbabilityQuantile(lower_grid_engine, 0.2, 0.95)
algo.setPilotSampleSize(10)
algo.setRootTolerance(1.0e-10)
algo.run()
assert abs(algo.getResult().getQuantileEstimate() - 10.0) < 1.0e-8

# The class only implements the empirical inverse estimator.
delegated_algo = otexp.InverseProbabilityQuantile(
    ot.ProbabilitySimulationAlgorithm(event), 0.95, 0.95
)
delegated_algo.setSampleSize(1000)
delegated_algo.setEstimatorType(INTERPOLATED)
assert delegated_algo.getEstimatorType() == INTERPOLATED
with ott.assert_raises(TypeError):
    delegated_algo.run()

inversion_algo = otexp.InverseProbabilityQuantile(
    ot.ProbabilitySimulationAlgorithm(event, ot.FixedExperiment(fixed_values)),
    0.5,
    0.95,
)
inversion_algo.setEstimatorType(INTERPOLATED)
with ott.assert_raises(TypeError):
    inversion_algo.run()

# ---------------------------------------------------------------------
# 6. Persistence and copy
# ---------------------------------------------------------------------
ot.RandomGenerator.SetSeed(20260421)
engine = ot.ProbabilitySimulationAlgorithm(event)
algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
algo.setSampleSize(5000)
algo.setPilotSampleSize(500)
algo.setReplicateCount(2)
algo.run()
result = algo.getResult()

if HAVE_LIBXML2:
    path = "probability_inversion_quantile.xml"
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.add("result", result)
    study.add("algo", algo)
    study.save()

    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(path))
    study.load()
    loaded_algo = otexp.InverseProbabilityQuantile()
    study.fillObject("algo", loaded_algo)
    loaded_result = otexp.QuantileSimulationResult()
    study.fillObject("result", loaded_result)
    os.remove(path)

    assert loaded_algo.hasAlgorithm()
    assert loaded_algo.getSampleSize() == 5000
    assert loaded_algo.getPilotSampleSize() == 500
    assert loaded_algo.getReplicateCount() == 2
    assert loaded_algo.getUseCommonRandomNumbers() == algo.getUseCommonRandomNumbers()
    assert loaded_result.getQuantileEstimate() == result.getQuantileEstimate()
    assert loaded_result.getCoverageType() == result.getCoverageType()
    assert (
        loaded_result.getDelegatedToDirectExtraction()
        == result.getDelegatedToDirectExtraction()
    )
    assert (
        loaded_result.getWrappedAlgorithmDescription()
        == result.getWrappedAlgorithmDescription()
    )
    assert loaded_result.getRootBracket() == result.getRootBracket()
    assert (
        loaded_result.getProbabilityEvaluationCount()
        == result.getProbabilityEvaluationCount()
    )
    assert (
        loaded_result.getReplicateEstimates()
        == result.getReplicateEstimates()
    )

copied = otexp.InverseProbabilityQuantile(algo)
assert copied.hasAlgorithm()
assert copied.getSampleSize() == 5000
assert copied.getPilotSampleSize() == 500
assert copied.getReplicateCount() == 2

# ---------------------------------------------------------------------
# 7. Invalid arguments
# ---------------------------------------------------------------------
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(engine, 0.0, 0.95)
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(engine, 1.0, 0.95)
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(engine, 0.95, 0.0)
with ott.assert_raises(TypeError):
    otexp.InverseProbabilityQuantile(engine, 0.95, 1.0)

algo = otexp.InverseProbabilityQuantile()
with ott.assert_raises(TypeError):
    algo.setRootTolerance(0.0)
with ott.assert_raises(TypeError):
    algo.setRootTolerance(float("inf"))
with ott.assert_raises(TypeError):
    algo.setMaximumRootIteration(0)
with ott.assert_raises(TypeError):
    algo.setPilotSampleSize(0)
with ott.assert_raises(TypeError):
    algo.setReplicateCount(0)
with ott.assert_raises(TypeError):
    algo.run()

equal_event = ot.ThresholdEvent(
    ot.CompositeRandomVector(ot.IdentityFunction(1), output), ot.Equal(), 0.0
)
with ott.assert_raises(TypeError):
    algo.setAlgorithm(ot.ProbabilitySimulationAlgorithm(equal_event))

print("OK")
