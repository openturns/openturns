#! /usr/bin/env python

import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

OPTIMIZATION = otexp.PushForwardDistribution.OPTIMIZATION
SAMPLING = otexp.PushForwardDistribution.SAMPLING
USER = otexp.PushForwardDistribution.USER

# Optimization is the default range mode.
doubleUniform = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
assert doubleUniform.getRangeMode() == OPTIMIZATION
rangeValue = doubleUniform.getRange()
ott.assert_almost_equal(rangeValue.getLowerBound(), [-2.0], 0.0, 1e-8)
ott.assert_almost_equal(rangeValue.getUpperBound(), [2.0], 0.0, 1e-8)
assert list(rangeValue.getFiniteLowerBound()) == [1]
assert list(rangeValue.getFiniteUpperBound()) == [1]

# A nonlinear bounded map reaches its exact extrema on or inside the support:
# sin on one period has range [-1, 1], x^2 on [-1, 1] has range [0, 1].
sine = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["sin(x)"]), ot.Uniform(0.0, 2.0 * math.pi)
)
rangeValue = sine.getRange()
ott.assert_almost_equal(rangeValue.getLowerBound(), [-1.0], 0.0, 1e-5)
ott.assert_almost_equal(rangeValue.getUpperBound(), [1.0], 0.0, 1e-5)
assert list(rangeValue.getFiniteLowerBound()) == [1]
assert list(rangeValue.getFiniteUpperBound()) == [1]

boundedSquare = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x^2"]), ot.Uniform(-1.0, 1.0)
)
rangeValue = boundedSquare.getRange()
ott.assert_almost_equal(rangeValue.getLowerBound(), [0.0], 0.0, 1e-6)
ott.assert_almost_equal(rangeValue.getUpperBound(), [1.0], 0.0, 1e-5)
assert list(rangeValue.getFiniteLowerBound()) == [1]
assert list(rangeValue.getFiniteUpperBound()) == [1]

# A multi-output map optimizes each output marginal independently.
multiOutput = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x", "x^2"]), ot.Uniform(-1.0, 1.0)
)
rangeValue = multiOutput.getRange()
ott.assert_almost_equal(rangeValue.getLowerBound(), [-2.0, 0.0], 0.0, 1e-6)
ott.assert_almost_equal(rangeValue.getUpperBound(), [2.0, 1.0], 0.0, 1e-5)

# With an unbounded antecedent support, the search box is clipped at marginal
# quantiles. An extremum reached on a clipped face is not proven finite, while
# an interior extremum is.
normalIdentity = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Normal()
)
rangeValue = normalIdentity.getRange()
assert list(rangeValue.getFiniteLowerBound()) == [0]
assert list(rangeValue.getFiniteUpperBound()) == [0]
assert -10.0 < rangeValue.getLowerBound()[0] < 0.0
assert 0.0 < rangeValue.getUpperBound()[0] < 10.0
assert rangeValue.contains([0.0])

normalSquare = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x^2"]), ot.Normal()
)
rangeValue = normalSquare.getRange()
assert list(rangeValue.getFiniteLowerBound()) == [1]
assert list(rangeValue.getFiniteUpperBound()) == [0]
assert rangeValue.getLowerBound()[0] >= 0.0
ott.assert_almost_equal(rangeValue.getLowerBound(), [0.0], 0.0, 1e-4)
assert rangeValue.getUpperBound()[0] > 1.0
assert rangeValue.contains([1.0])
assert not rangeValue.contains([-1.0])

# A singular map on a bounded support does not produce an infinite numerical
# bound: encountering the undefined corner flags both bounds as not proven
# finite, while the best finite values are kept as finite surrogates.
truncatedFlood = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["q", "k"], ["(q / (9.4868 * k))^0.6"]),
    ot.JointDistribution(
        [
            ot.TruncatedDistribution(
                ot.Gumbel(558.0, 1013.0), 0.0, ot.TruncatedDistribution.LOWER
            ),
            ot.TruncatedDistribution(
                ot.Normal(30.0, 7.5), 0.0, ot.TruncatedDistribution.LOWER
            ),
        ]
    ),
)
rangeValue = truncatedFlood.getRange()
assert rangeValue.getLowerBound()[0] >= 0.0
ott.assert_almost_equal(rangeValue.getLowerBound(), [0.0], 0.0, 1e-5)
assert math.isfinite(rangeValue.getUpperBound()[0])
assert list(rangeValue.getFiniteLowerBound()) == [0]
assert list(rangeValue.getFiniteUpperBound()) == [0]
assert rangeValue.getUpperBound()[0] > 1.0
assert rangeValue.contains([1.0])

# SAMPLING mode keeps the sampled range with a relative margin and finite flags.
sampledDistribution = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
previousSampleSize = ot.ResourceMap.GetAsUnsignedInteger(
    "PushForwardDistribution-SampleSize"
)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-SampleSize", 1000)
sampledDistribution.setRangeMode(SAMPLING)
assert sampledDistribution.getRangeMode() == SAMPLING
assert "rangeMode=SAMPLING" in repr(sampledDistribution)
sampledRange = sampledDistribution.getRange()
assert list(sampledRange.getFiniteLowerBound()) == [1]
assert list(sampledRange.getFiniteUpperBound()) == [1]
assert sampledRange.contains([-2.0])
assert sampledRange.contains([2.0])
assert sampledRange != ot.Interval([-2.0], [2.0])
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-SampleSize", previousSampleSize
)

# USER mode uses the supplied interval and keeps it across mode switches.
userDistribution = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Normal()
)
with ott.assert_raises(TypeError):
    # no user range has been supplied yet
    userDistribution.setRangeMode(USER)
with ott.assert_raises(TypeError):
    # wrong dimension
    userDistribution.setRange(ot.Interval([-1.0, -1.0], [1.0, 1.0]))
userRange = ot.Interval([-3.0], [3.0])
userDistribution.setRange(userRange)
assert userDistribution.getRangeMode() == USER
assert "rangeMode=USER" in repr(userDistribution)
assert "userRange=" in repr(userDistribution)
assert userDistribution.getRange() == userRange
# A point beyond the user range saturates the integrated CDF.
ott.assert_almost_equal(userDistribution.computeCDF([10.0]), 1.0, 0.0, 1e-12)
userDistribution.setRangeMode(SAMPLING)
assert userDistribution.getRangeMode() == SAMPLING
userDistribution.setRangeMode(USER)
assert userDistribution.getRangeMode() == USER
assert userDistribution.getRange() == userRange
userDistribution.setRangeMode(OPTIMIZATION)
assert userDistribution.getRangeMode() == OPTIMIZATION
assert userDistribution.getRange() != userRange

# Changing the output dimension invalidates a user-supplied range.
userDistribution.setRange(ot.Interval([-3.0], [3.0]))
with ott.assert_raises(TypeError):
    userDistribution.setFunction(ot.SymbolicFunction(["x"], ["x", "x"]))

# The range mode is part of the comparison operator and is serialized.
reference = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Normal()
)
sameReference = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Normal()
)
sampledReference = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Normal()
)
sampledReference.setRangeMode(SAMPLING)
assert reference == sameReference
assert reference != sampledReference

if HAVE_LIBXML2:
    studyFile = "t_PushForwardDistribution_range_modes.xml"
    if os.path.exists(studyFile):
        os.remove(studyFile)
    saved = otexp.PushForwardDistribution(
        ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
    )
    saved.setRange(ot.Interval([-2.5], [2.5]))
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(studyFile))
    study.add("distribution", saved)
    study.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager(studyFile))
    loadedStudy.load()
    loaded = otexp.PushForwardDistribution()
    loadedStudy.fillObject("distribution", loaded)
    assert loaded == saved
    assert loaded.getRangeMode() == USER
    assert loaded.getRange() == ot.Interval([-2.5], [2.5])
    os.remove(studyFile)

# The multi-start strategy explicitly includes both corners of the search box:
# a linear sum reaches its extrema at two opposite corners whatever the
# dimension.
sumDimension = 10
sumNames = [f"x{i}" for i in range(sumDimension)]
sumFunction = ot.SymbolicFunction(sumNames, ["+".join(sumNames)])
sumDistribution = otexp.PushForwardDistribution(
    sumFunction, ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * sumDimension)
)
ott.assert_almost_equal(
    sumDistribution.getRange().getLowerBound(), [-float(sumDimension)], 0.0, 1e-8
)
ott.assert_almost_equal(
    sumDistribution.getRange().getUpperBound(), [float(sumDimension)], 0.0, 1e-8
)

# Non-finite values or evaluation failures do not abort the optimization: the
# numerical bound is the best finite value seen and the bound is not flagged
# finite.
for failureMode in ["nan", "exception"]:
    def failingFunction(x, failureMode=failureMode):
        if x[0] > 0.4:
            if failureMode == "nan":
                return [math.nan]
            raise ValueError("outside the domain")
        return [x[0]]

    failingDistribution = otexp.PushForwardDistribution(
        ot.PythonFunction(1, 1, failingFunction), ot.Uniform(0.0, 1.0)
    )
    rangeValue = failingDistribution.getRange()
    assert list(rangeValue.getFiniteLowerBound()) == [0]
    assert list(rangeValue.getFiniteUpperBound()) == [0]
    assert math.isfinite(rangeValue.getLowerBound()[0])
    assert math.isfinite(rangeValue.getUpperBound()[0])
    ott.assert_almost_equal(rangeValue.getLowerBound(), [0.0], 0.0, 1e-8)
    assert 0.3 < rangeValue.getUpperBound()[0] <= 0.4 + 1e-8

# A failed switch keeps the previous mode and range unchanged.
transactionalDistribution = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
transactionalDistribution.setRangeMode(SAMPLING)
previousRange = transactionalDistribution.getRange()
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-MaximumMultiStart", 0
)
with ott.assert_raises(TypeError):
    transactionalDistribution.setRangeMode(OPTIMIZATION)
assert transactionalDistribution.getRangeMode() == SAMPLING
assert transactionalDistribution.getRange() == previousRange
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-MaximumMultiStart", 16
)
with ott.assert_raises(TypeError):
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-RangeBoundaryTolerance", -1.0
    )
    otexp.PushForwardDistribution(
        ot.SymbolicFunction(["x"], ["x"]), ot.Uniform(0.0, 1.0)
    )
ot.ResourceMap.SetAsScalar("PushForwardDistribution-RangeBoundaryTolerance", 1.0e-7)

# A failed function, antecedent or parameter update leaves the model unchanged.
rolledBack = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Uniform(0.0, 1.0)
)
previousFunction = rolledBack.getFunction()
previousAntecedent = rolledBack.getAntecedent()
previousRange = rolledBack.getRange()
previousParameter = rolledBack.getParameter()
previousParameters = rolledBack.getParametersCollection()
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 0)
with ott.assert_raises(TypeError):
    rolledBack.setFunction(ot.SymbolicFunction(["x"], ["x + 10.0"]))
assert rolledBack.getFunction() == previousFunction
assert rolledBack.getRange() == previousRange
with ott.assert_raises(TypeError):
    rolledBack.setAntecedent(ot.Uniform(10.0, 20.0))
assert rolledBack.getAntecedent() == previousAntecedent
assert rolledBack.getRange() == previousRange
with ott.assert_raises(TypeError):
    rolledBack.setParameter(ot.Uniform(10.0, 20.0).getParameter())
assert rolledBack.getParameter() == previousParameter
assert rolledBack.getAntecedent() == previousAntecedent
with ott.assert_raises(TypeError):
    rolledBack.setParametersCollection(
        ot.Uniform(10.0, 20.0).getParametersCollection()
    )
assert rolledBack.getParameter() == previousParameter
assert rolledBack.getParametersCollection() == previousParameters
assert rolledBack.getAntecedent() == previousAntecedent
assert rolledBack.getRange() == previousRange
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 16)

# The search box is rebuilt from the loaded antecedent, so switching modes after
# a load still searches the support of the antecedent.
if HAVE_LIBXML2:
    savedSearchFile = "t_PushForwardDistribution_search_interval.xml"
    if os.path.exists(savedSearchFile):
        os.remove(savedSearchFile)
    savedOptimization = otexp.PushForwardDistribution(
        ot.SymbolicFunction(["x"], ["x"]), ot.Uniform(10.0, 20.0)
    )
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(savedSearchFile))
    study.add("distribution", savedOptimization)
    study.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager(savedSearchFile))
    loadedStudy.load()
    loadedOptimization = otexp.PushForwardDistribution()
    loadedStudy.fillObject("distribution", loadedOptimization)
    assert loadedOptimization == savedOptimization
    loadedOptimization.setRangeMode(SAMPLING)
    loadedOptimization.setRangeMode(OPTIMIZATION)
    ott.assert_almost_equal(
        loadedOptimization.getRange().getLowerBound(), [10.0], 0.0, 1e-8
    )
    ott.assert_almost_equal(
        loadedOptimization.getRange().getUpperBound(), [20.0], 0.0, 1e-8
    )
    os.remove(savedSearchFile)

# An antecedent whose support is not the full bounding box needs starting
# points drawn from the antecedent: for a simplex antecedent both box corners
# are outside the support, so the deterministic low-discrepancy starts find no
# finite value and the range optimization falls back to sampled starts.
simplexAntecedent = ot.Dirichlet([2.0] * 4)


def simplexFunction(x):
    return [math.log(x[0]) + math.log(1.0 - sum(x))]


ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 2)
simplexDistribution = otexp.PushForwardDistribution(
    ot.PythonFunction(simplexAntecedent.getDimension(), 1, simplexFunction),
    simplexAntecedent,
)
simplexRange = simplexDistribution.getRange()
assert math.isfinite(simplexRange.getLowerBound()[0])
assert math.isfinite(simplexRange.getUpperBound()[0])
assert simplexRange.getLowerBound()[0] <= simplexRange.getUpperBound()[0]
assert list(simplexRange.getFiniteLowerBound()) == [0]
assert list(simplexRange.getFiniteUpperBound()) == [0]
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 16)

# When every local search fails after recording finite evaluations, the best
# finite candidates are kept and the bounds are flagged as not proven finite.
previousMaximumCalls = ot.ResourceMap.GetAsUnsignedInteger(
    "OptimizationAlgorithm-DefaultMaximumCallsNumber"
)
ot.ResourceMap.SetAsUnsignedInteger(
    "OptimizationAlgorithm-DefaultMaximumCallsNumber", 1
)
failedSearchDistribution = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Uniform(0.0, 1.0)
)
failedSearchRange = failedSearchDistribution.getRange()
ott.assert_almost_equal(failedSearchRange.getLowerBound(), [0.0], 0.0, 1e-8)
ott.assert_almost_equal(failedSearchRange.getUpperBound(), [1.0], 0.0, 1e-8)
assert list(failedSearchRange.getFiniteLowerBound()) == [0]
assert list(failedSearchRange.getFiniteUpperBound()) == [0]
ot.ResourceMap.SetAsUnsignedInteger(
    "OptimizationAlgorithm-DefaultMaximumCallsNumber", previousMaximumCalls
)

# Above the Sobol maximum dimension the starting points fall back to Halton
# instead of rejecting the distribution, and the default Cobyla solver hands
# over to TNC above its maximum dimension.
highDimension = ot.SobolSequence.MaximumDimension + 1
highAntecedent = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * highDimension)
highFunction = ot.LinearFunction(
    [0.0] * highDimension, [0.0], ot.Matrix(1, highDimension, [1.0] * highDimension)
)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 2)
highDistribution = otexp.PushForwardDistribution(highFunction, highAntecedent)
ott.assert_almost_equal(
    highDistribution.getRange().getLowerBound(), [0.0], 0.0, 1e-8
)
ott.assert_almost_equal(
    highDistribution.getRange().getUpperBound(), [float(highDimension)], 0.0, 1e-8
)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 16)

# The gradient fallback must stay inside the support of the antecedent: an
# evaluation-only function rejecting points outside [0, 1] has no centered
# finite-difference gradient at the box corners, but the bound-aware fallback
# must still direct TNC towards the interior maximum x*(1-x) = 0.25.


def rejectingParabola(x):
    value = float(x[0])
    if (value < 0.0) or (value > 1.0):
        raise ValueError("evaluation outside the antecedent support")
    return [value * (1.0 - value)]


ot.ResourceMap.SetAsString("PushForwardDistribution-OptimizationAlgorithm", "TNC")
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 2)
parabolaDistribution = otexp.PushForwardDistribution(
    ot.PythonFunction(1, 1, rejectingParabola), ot.Uniform(0.0, 1.0)
)
parabolaRange = parabolaDistribution.getRange()
ott.assert_almost_equal(parabolaRange.getLowerBound(), [0.0], 0.0, 1e-6)
ott.assert_almost_equal(parabolaRange.getUpperBound(), [0.25], 0.0, 1e-6)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 16)
ot.ResourceMap.SetAsString("PushForwardDistribution-OptimizationAlgorithm", "Cobyla")


# A non-finite or failed evaluation encountered while the fallback finite
# differences probe the box must also be recorded so that the bound is not
# reported as proven finite.
def rejectingSqrt(x):
    value = float(x[0])
    square = (value - 0.5) * (value - 0.5001)
    return [math.sqrt(square) if square >= 0.0 else float("nan")]


def unavailableGradient(x):
    raise NotImplementedError("no analytical gradient")


ot.ResourceMap.SetAsString("PushForwardDistribution-OptimizationAlgorithm", "TNC")
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 1)
sqrtDistribution = otexp.PushForwardDistribution(
    ot.PythonFunction(1, 1, rejectingSqrt, gradient=unavailableGradient),
    ot.Uniform(0.0, 1.0),
)
sqrtRange = sqrtDistribution.getRange()
assert list(sqrtRange.getFiniteLowerBound()) == [0]
assert list(sqrtRange.getFiniteUpperBound()) == [0]
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 16)
ot.ResourceMap.SetAsString("PushForwardDistribution-OptimizationAlgorithm", "Cobyla")

ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart", 4)
ot.ResourceMap.SetAsString("PushForwardDistribution-OptimizationAlgorithm", "Cobyla")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-RangeBoundaryTolerance", 1.0e-6)
configured = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
ott.assert_almost_equal(configured.getRange().getLowerBound(), [-2.0], 0.0, 1e-8)
ott.assert_almost_equal(configured.getRange().getUpperBound(), [2.0], 0.0, 1e-8)

# Cobyla is used up to the configured input dimension and TNC takes over above
# it: both settings keep the exact range of a linear sum
assert (
    ot.ResourceMap.GetAsUnsignedInteger(
        "PushForwardDistribution-CobylaMaximumDimension"
    )
    == 100
)
twoDimensionFunction = ot.SymbolicFunction(["x0", "x1"], ["x0 + x1"])
twoDimensionAntecedent = ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 2)
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-CobylaMaximumDimension", 2
)
atThreshold = otexp.PushForwardDistribution(
    twoDimensionFunction, twoDimensionAntecedent
)
thresholdRange = atThreshold.getRange()
ott.assert_almost_equal(thresholdRange.getLowerBound(), [-2.0], 0.0, 1e-8)
ott.assert_almost_equal(thresholdRange.getUpperBound(), [2.0], 0.0, 1e-8)
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-CobylaMaximumDimension", 1
)
aboveThreshold = otexp.PushForwardDistribution(
    twoDimensionFunction, twoDimensionAntecedent
)
aboveRange = aboveThreshold.getRange()
ott.assert_almost_equal(aboveRange.getLowerBound(), [-2.0], 0.0, 1e-8)
ott.assert_almost_equal(aboveRange.getUpperBound(), [2.0], 0.0, 1e-8)
ot.ResourceMap.Reset()
