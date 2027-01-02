# -*- coding: utf-8 -*-
import math

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Affine map with exposed gradient and Hessian on independent uniforms: the
# sum of two Uniform(-1, 1) variables has an exact triangular CDF.
sumFunction = ot.SymbolicFunction(["x0", "x1"], ["x0 + x1"])
sumAntecedent = ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 2)
sumDistribution = otexp.PushForwardDistribution(sumFunction, sumAntecedent)


def triangularCDF(y):
    if y <= -2.0:
        return 0.0
    if y <= 0.0:
        return (y + 2.0) ** 2 / 8.0
    if y <= 2.0:
        return 1.0 - (2.0 - y) ** 2 / 8.0
    return 1.0


for y in [-2.5, -1.0, -0.25, 0.0, 0.5, 1.5, 2.5]:
    value = sumDistribution.computeCDF([y])
    print(f"sum CDF({y})={value:.12g}")
    ott.assert_almost_equal(value, triangularCDF(y), 1e-7, 1e-9)
ott.assert_almost_equal(
    sumDistribution.computeProbability(ot.Interval([-0.5], [0.75])),
    triangularCDF(0.75) - triangularCDF(-0.5),
    1e-7,
    1e-9,
)

# Infinite interval bounds use the complementary CDF path.
ott.assert_almost_equal(
    sumDistribution.computeProbability(ot.Interval([0.0], [0.5], [False], [True])),
    triangularCDF(0.5),
    1e-7,
    1e-9,
)

# Same affine map with unbounded Gaussian marginals: the affine height
# integral must resolve the density peak through the marginal quantile
# transform, not miss it between fixed abscissas.
gaussianSum = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1"], ["x0 + x1"]), ot.Normal(2)
)
gaussianSumReference = ot.Normal(0.0, math.sqrt(2.0))
for y in [-2.0, -0.5, 0.0, 0.75, 2.5]:
    value = gaussianSum.computeCDF([y])
    print(f"gaussian sum CDF({y})={value:.12g}")
    ott.assert_almost_equal(
        value, gaussianSumReference.computeCDF([y]), 2e-5, 0.0
    )


# Gradient exposed without Hessian, and a map independent of the second
# coordinate: the local model is affine and the affine half-line branch applies.
def projectionEOF(x):
    return [x[0]]


def projectionGradient(x):
    return [[1.0], [0.0]]


projectionFunction = ot.PythonFunction(
    2, 1, projectionEOF, gradient=projectionGradient
)
projectionAntecedent = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 2)
projectionDistribution = otexp.PushForwardDistribution(
    projectionFunction, projectionAntecedent
)
for y in [-0.5, 0.0, 0.25, 0.75, 1.0, 1.5]:
    expected = min(1.0, max(0.0, y))
    value = projectionDistribution.computeCDF([y])
    print(f"projection CDF({y})={value:.12g}")
    ott.assert_almost_equal(value, expected, 1e-7, 1e-9)
ott.assert_almost_equal(
    projectionDistribution.computeProbability(ot.Interval([0.2], [0.6])),
    0.4,
    1e-7,
    1e-9,
)

# Non-injective quadratic map with Hessian: Y = X0^2 + X1^2 for independent
# standard normals is ChiSquare(2), whose CDF is 1 - exp(-y/2).
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-4)
try:
    circleFunction = ot.SymbolicFunction(["x0", "x1"], ["x0^2 + x1^2"])
    circleDistribution = otexp.PushForwardDistribution(circleFunction, ot.Normal(2))
    chiSquare = ot.ChiSquare(2)
    for y in [0.5, 1.0, 2.0, 5.0]:
        value = circleDistribution.computeCDF([y])
        expected = 1.0 - math.exp(-0.5 * y)
        print(f"circle CDF({y})={value:.12g}")
        ott.assert_almost_equal(value, chiSquare.computeCDF([y]), 2e-3, 0.0)
        ott.assert_almost_equal(value, expected, 2e-3, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )

# Value-only opaque function and singular corner: the clipped support must
# never call the map at q = 0 or k = 0. The generic constant-model estimate is
# checked against the independent conditional reference.
floodReference = 0.5371888745300836
c = 300.0 * math.sqrt((55.0 - 50.0) / 5000.0)
discharge = ot.TruncatedDistribution(
    ot.Gumbel(558.0, 1013.0), 0.0, ot.TruncatedDistribution.LOWER
)
roughness = ot.TruncatedDistribution(
    ot.Normal(30.0, 7.5), 0.0, ot.TruncatedDistribution.LOWER
)


def floodPointwise(x):
    q = x[0]
    k = x[1]
    if not (q > 0.0) or not (k > 0.0):
        raise ValueError("singular corner evaluated")
    return [(q / (c * k)) ** 0.6]


pointwiseFunction = ot.PythonFunction(2, 1, floodPointwise)
floodPointwise = otexp.PushForwardDistribution(
    pointwiseFunction, ot.JointDistribution([discharge, roughness])
)
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 5.0e-3)
try:
    value = floodPointwise.computeCDF([2.5])
    print(f"flood pointwise CDF(2.5)={value:.12g}")
    ott.assert_almost_equal(value, floodReference, 1.5e-2, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )

# Symbolic flood map with derivative information, direct scalar push-forward
# and marginal of the joint push-forward, against the same reference. All
# range modes leave the CDF path unchanged and must agree.
floodFunction = ot.SymbolicFunction(
    ["q", "k"], [f"(q / ({repr(c)} * k))^0.6"]
)
floodAntecedent = ot.JointDistribution([discharge, roughness])
floodDistribution = otexp.PushForwardDistribution(floodFunction, floodAntecedent)
value = floodDistribution.computeCDF([2.5])
print(f"flood CDF(2.5)={value:.12g}")
ott.assert_almost_equal(value, floodReference, 1e-3, 0.0)

floodDistribution.setRange(ot.Interval([0.0], [1.0e5]))
for mode in [
    otexp.PushForwardDistribution.USER,
    otexp.PushForwardDistribution.SAMPLING,
    otexp.PushForwardDistribution.OPTIMIZATION,
]:
    floodDistribution.setRangeMode(mode)
    modeValue = floodDistribution.computeCDF([2.5])
    print(f"flood CDF(2.5), mode {mode}={modeValue:.12g}")
    ott.assert_almost_equal(modeValue, value, 1e-10, 1e-12)

jointFunction = ot.SymbolicFunction(
    ["q", "k"], ["q", f"(q / ({repr(c)} * k))^0.6"]
)
jointDistribution = otexp.PushForwardDistribution(jointFunction, floodAntecedent)
marginalFlood = jointDistribution.getMarginal(1)
marginalValue = marginalFlood.computeCDF([2.5])
print(f"flood marginal CDF(2.5)={marginalValue:.12g}")
ott.assert_almost_equal(marginalValue, floodReference, 1e-3, 0.0)

# Correlated two-dimensional antecedent: the CDF route is still the generic
# adaptive one and the exact Gaussian sum reference checks the mass estimates.
correlation = 0.5
covariance = ot.CovarianceMatrix([[1.0, correlation], [correlation, 1.0]])
correlatedAntecedent = ot.Normal([0.0, 0.0], covariance)
correlatedFunction = ot.SymbolicFunction(["x0", "x1"], ["x0 + x1"])
correlatedDistribution = otexp.PushForwardDistribution(
    correlatedFunction, correlatedAntecedent
)
correlatedReference = ot.Normal(0.0, math.sqrt(3.0))
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-7)
try:
    for y in [-1.0, 0.0, 0.75]:
        value = correlatedDistribution.computeCDF([y])
        print(f"correlated CDF({y})={value:.12g}")
        ott.assert_almost_equal(value, correlatedReference.computeCDF([y]), 1e-6, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )


# Derivative availability levels on the same non-affine map Y = X0 * X1 with
# independent uniform inputs on (0, 1): the exact CDF is y * (1 - log(y)).
def productExec(x):
    return [x[0] * x[1]]


gradientCalls = [0]
hessianCalls = [0]


def productGradient(x):
    gradientCalls[0] += 1
    return [[x[1]], [x[0]]]


def productHessian(x):
    hessianCalls[0] += 1
    return [[[0.0], [1.0]], [[1.0], [0.0]]]


productTrain = [
    ("value-only", ot.PythonFunction(2, 1, productExec), 2.0e-3),
    (
        "value+gradient",
        ot.PythonFunction(2, 1, productExec, gradient=productGradient),
        1.0e-4,
    ),
    (
        "value+gradient+Hessian",
        ot.PythonFunction(
            2, 1, productExec, gradient=productGradient, hessian=productHessian
        ),
        1.0e-4,
    ),
]
productHessianTensor = productTrain[2][1].hessian([0.3, 0.4])
ott.assert_almost_equal(productHessianTensor[0, 0, 0], 0.0)
ott.assert_almost_equal(productHessianTensor[1, 1, 0], 0.0)
ott.assert_almost_equal(productHessianTensor[0, 1, 0], 1.0)
ott.assert_almost_equal(productHessianTensor[1, 0, 0], 1.0)
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
try:
    for label, productFunction, tolerance in productTrain:
        ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", tolerance)
        gradientBefore = gradientCalls[0]
        hessianBefore = hessianCalls[0]
        productDistribution = otexp.PushForwardDistribution(
            productFunction, ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 2)
        )
        for y in [0.2, 0.5, 0.8]:
            expected = y * (1.0 - math.log(y))
            value = productDistribution.computeCDF([y])
            print(f"product {label} CDF({y})={value:.12g}")
            ott.assert_almost_equal(value, expected, 2e-3, 0.0)
        if label == "value-only":
            assert gradientCalls[0] == gradientBefore
            assert hessianCalls[0] == hessianBefore
        elif label == "value+gradient":
            assert gradientCalls[0] > gradientBefore
            assert hessianCalls[0] == hessianBefore
        else:
            assert gradientCalls[0] > gradientBefore
            assert hessianCalls[0] > hessianBefore
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )


# Budget exhaustion is reported explicitly instead of returning an unresolved
# estimate, using an unattainable tolerance on a nonlinear map.
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
previousCells = ot.ResourceMap.GetAsUnsignedInteger(
    "PushForwardDistribution-CDFMaximumCells"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-14)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-CDFMaximumCells", 8)
try:
    with ott.assert_raises(RuntimeError):
        circleDistribution.computeCDF([1.0])
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )
    ot.ResourceMap.SetAsUnsignedInteger(
        "PushForwardDistribution-CDFMaximumCells", previousCells
    )

# Far-tail interval uses the difference of two CDF evaluations and keeps
# the clipped tail from producing a negative probability.
farTail = sumDistribution.computeProbability(
    ot.Interval([1.9], [2.1])
)
print(f"far tail probability={farTail:.12g}")
ott.assert_almost_equal(
    farTail, 1.0 - triangularCDF(1.9), 1e-7, 1e-9
)

# Evaluation budget exhaustion also fails explicitly.
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
previousEvaluations = ot.ResourceMap.GetAsUnsignedInteger(
    "PushForwardDistribution-CDFMaximumEvaluations"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-8)
ot.ResourceMap.SetAsUnsignedInteger(
    "PushForwardDistribution-CDFMaximumEvaluations", 20
)
try:
    with ott.assert_raises(RuntimeError):
        circleDistribution.computeCDF([1.0])
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )
    ot.ResourceMap.SetAsUnsignedInteger(
        "PushForwardDistribution-CDFMaximumEvaluations", previousEvaluations
    )

# Derivative availability must unwrap marginal wrappers: a value-only
# function reached through getMarginal() must not trigger the finite
# difference gradient wrapped by MarginalGradient, and a function with an
# analytic gradient but default Hessian must not trigger the wrapped
# finite difference Hessian.
marginalMapCalls = [0]
gradientOnlyMapCalls = [0]


def marginalExec(x):
    marginalMapCalls[0] += 1
    return [x[0] + x[1], x[0] - x[1]]


def gradientOnlyExec(x):
    gradientOnlyMapCalls[0] += 1
    return [x[0] + x[1], x[0] - x[1]]


def gradientOnlyGradient(x):
    return [[1.0, 1.0], [1.0, -1.0]]


valueOnlyMarginal = ot.PythonFunction(2, 2, marginalExec).getMarginal(0)
gradientOnlyMarginal = ot.PythonFunction(
    2, 2, gradientOnlyExec, gradient=gradientOnlyGradient
).getMarginal(0)
for marginalFunction, callCounter, maximumCalls in [
    (valueOnlyMarginal, marginalMapCalls, 3),
    (gradientOnlyMarginal, gradientOnlyMapCalls, 3),
]:
    marginalDistribution = otexp.PushForwardDistribution(
        marginalFunction, ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 2)
    )
    previousTolerance = ot.ResourceMap.GetAsScalar(
        "PushForwardDistribution-CDFTolerance"
    )
    previousEvaluations = ot.ResourceMap.GetAsUnsignedInteger(
        "PushForwardDistribution-CDFMaximumEvaluations"
    )
    ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-8)
    ot.ResourceMap.SetAsUnsignedInteger(
        "PushForwardDistribution-CDFMaximumEvaluations", 3
    )
    callsBefore = callCounter[0]
    try:
        with ott.assert_raises(RuntimeError):
            marginalDistribution.computeCDF([0.5])
    finally:
        ot.ResourceMap.SetAsScalar(
            "PushForwardDistribution-CDFTolerance", previousTolerance
        )
        ot.ResourceMap.SetAsUnsignedInteger(
            "PushForwardDistribution-CDFMaximumEvaluations", previousEvaluations
        )
    assert callCounter[0] - callsBefore <= maximumCalls

# Maximum depth exhaustion also fails explicitly.
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
previousDepth = ot.ResourceMap.GetAsUnsignedInteger(
    "PushForwardDistribution-CDFMaximumDepth"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-8)
ot.ResourceMap.SetAsUnsignedInteger("PushForwardDistribution-CDFMaximumDepth", 1)
try:
    with ott.assert_raises(RuntimeError):
        circleDistribution.computeCDF([1.0])
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )
    ot.ResourceMap.SetAsUnsignedInteger(
        "PushForwardDistribution-CDFMaximumDepth", previousDepth
    )

# Invalid resource-map entries are rejected with an explicit error.
for key, invalidValue in [
    ("PushForwardDistribution-CDFTolerance", 0.0),
    ("PushForwardDistribution-CDFTolerance", -1.0),
    ("PushForwardDistribution-CDFTailQuantileEpsilon", 0.0),
    ("PushForwardDistribution-CDFTailQuantileEpsilon", 1.0),
]:
    previousValue = ot.ResourceMap.GetAsScalar(key)
    ot.ResourceMap.SetAsScalar(key, invalidValue)
    try:
        with ott.assert_raises(TypeError):
            sumDistribution.computeCDF([0.0])
    finally:
        ot.ResourceMap.SetAsScalar(key, previousValue)
for key in [
    "PushForwardDistribution-CDFMaximumCells",
    "PushForwardDistribution-CDFMaximumEvaluations",
    "PushForwardDistribution-CDFMaximumDepth",
    "PushForwardDistribution-CDFBoundaryQuadratureNodes",
]:
    previousValue = ot.ResourceMap.GetAsUnsignedInteger(key)
    ot.ResourceMap.SetAsUnsignedInteger(key, 0)
    try:
        with ott.assert_raises(TypeError):
            sumDistribution.computeCDF([0.0])
    finally:
        ot.ResourceMap.SetAsUnsignedInteger(key, previousValue)

# Vector output (n = 2, general p): affine map with full-rank Jacobian on a
# standard Gaussian antecedent.  For [[1, 1], [1, -1]] the output covariance is
# 2 I_2, so the joint CDF has an exact product reference.
vectorFunction = ot.SymbolicFunction(["x0", "x1"], ["x0 + x1", "x0 - x1"])
vectorAntecedent = ot.Normal(2)
vectorDistribution = otexp.PushForwardDistribution(
    vectorFunction, vectorAntecedent
)
vectorMarginal = ot.Normal(0.0, math.sqrt(2.0))
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-6)
try:
    for point in [[-1.0, 0.5], [0.0, 0.0], [0.75, -1.5], [1.5, 1.0]]:
        value = vectorDistribution.computeCDF(point)
        expected = vectorMarginal.computeCDF([point[0]]) * vectorMarginal.computeCDF(
            [point[1]]
        )
        print(f"vector affine CDF({point})={value:.12g}")
        ott.assert_almost_equal(value, expected, 2.0e-5, 0.0)
    intervalProbability = vectorDistribution.computeProbability(
        ot.Interval([-0.5, 1.0], [1.5, 2.5])
    )
    expectedProbability = (
        vectorMarginal.computeCDF([1.5]) - vectorMarginal.computeCDF([-0.5])
    ) * (vectorMarginal.computeCDF([2.5]) - vectorMarginal.computeCDF([1.0]))
    print(f"vector affine interval probability={intervalProbability:.12g}")
    ott.assert_almost_equal(intervalProbability, expectedProbability, 2.0e-5, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )

# Identity map on independent uniforms exercises the component-wise
# classification and the direct rectangle probability for vector outputs.
identityFunction = ot.SymbolicFunction(["x0", "x1"], ["x0", "x1"])
uniformAntecedent = ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 2)
identityDistribution = otexp.PushForwardDistribution(
    identityFunction, uniformAntecedent
)


def uniformCDF(y):
    if y <= -1.0:
        return 0.0
    if y >= 1.0:
        return 1.0
    return 0.5 * (y + 1.0)


for point in [[-0.5, 0.25], [0.0, 0.0], [0.75, -0.25], [1.5, -0.2], [-2.0, 0.1]]:
    value = identityDistribution.computeCDF(point)
    expected = uniformCDF(point[0]) * uniformCDF(point[1])
    print(f"vector uniform CDF({point})={value:.12g}")
    ott.assert_almost_equal(value, expected, 1.0e-7, 1.0e-9)
rectProbability = identityDistribution.computeProbability(
    ot.Interval([-0.5, 0.25], [0.75, 0.5])
)
print(f"vector uniform rectangle probability={rectProbability:.12g}")
ott.assert_almost_equal(rectProbability, 1.25 * 0.25 * 0.25, 1.0e-7, 1.0e-9)

# General p > 2: duplicated outputs intersect their component constraints, and
# the direct rectangle route handles both lower and upper bounds.
vector4Function = ot.SymbolicFunction(
    ["x0", "x1"], ["x0", "x1", "x0", "x1"]
)
vector4Distribution = otexp.PushForwardDistribution(
    vector4Function, uniformAntecedent
)
value4 = vector4Distribution.computeCDF([0.25, -0.5, 0.75, 0.5])
expected4 = uniformCDF(0.25) * uniformCDF(-0.5)
print(f"vector p=4 CDF={value4:.12g}")
ott.assert_almost_equal(value4, expected4, 1.0e-7, 1.0e-9)
interval4 = vector4Distribution.computeProbability(
    ot.Interval([-0.5, -0.25, -0.75, 0.0], [0.5, 0.75, 0.25, 0.5])
)
expectedInterval4 = (0.75 * 0.5) / 4.0
print(f"vector p=4 interval probability={interval4:.12g}")
ott.assert_almost_equal(interval4, expectedInterval4, 1.0e-7, 1.0e-9)

# A slanted third output: with y0 = y1 = 1 the first two constraints are
# inactive and the joint CDF reduces to the exact triangular sum CDF.  The
# lower constraint on the sum gives an exact half probability.
vector3Function = ot.SymbolicFunction(["x0", "x1"], ["x0", "x1", "x0 + x1"])
vector3Distribution = otexp.PushForwardDistribution(
    vector3Function, uniformAntecedent
)
for y in [-1.0, 0.0, 0.5, 1.5]:
    value = vector3Distribution.computeCDF([1.0, 1.0, y])
    print(f"vector p=3 CDF({y})={value:.12g}")
    ott.assert_almost_equal(value, triangularCDF(y), 1.0e-7, 1.0e-9)
slantedInterval = vector3Distribution.computeProbability(
    ot.Interval([-2.0, -2.0, 0.0], [2.0, 2.0, 2.0])
)
print(f"vector p=3 slanted interval probability={slantedInterval:.12g}")
ott.assert_almost_equal(slantedInterval, 0.5, 1.0e-7, 1.0e-9)

# Far-tail vector interval and unbounded lower bound: the direct constraint
# classification does not subtract nearly equal CDF values.
gaussianIdentity = otexp.PushForwardDistribution(
    identityFunction, ot.Normal(2)
)
standardNormal = ot.Normal()
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 1.0e-7)
try:
    farTailVector = gaussianIdentity.computeProbability(
        ot.Interval([1.9, -0.5], [2.5, 0.5])
    )
    expectedFarTailVector = (
        standardNormal.computeCDF([2.5]) - standardNormal.computeCDF([1.9])
    ) * (standardNormal.computeCDF([0.5]) - standardNormal.computeCDF([-0.5]))
    print(f"vector far-tail interval probability={farTailVector:.12g}")
    ott.assert_almost_equal(farTailVector, expectedFarTailVector, 1.0e-7, 0.0)
    halfInfiniteVector = gaussianIdentity.computeProbability(
        ot.Interval([1.9, 0.0], [2.5, 0.5], [True, False], [True, True])
    )
    expectedHalfInfinite = (
        standardNormal.computeCDF([2.5]) - standardNormal.computeCDF([1.9])
    ) * standardNormal.computeCDF([0.5])
    print(f"vector half-infinite interval probability={halfInfiniteVector:.12g}")
    ott.assert_almost_equal(halfInfiniteVector, expectedHalfInfinite, 1.0e-7, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )

# Flood joint CDFs against the independent conditional references of the
# push-forward report.  The curved joint interface needs a tolerance loose
# enough to fit inside the default evaluation budget, as for the scalar
# pointwise flood case above; the estimate stays well inside the reference
# assertion below.
previousTolerance = ot.ResourceMap.GetAsScalar("PushForwardDistribution-CDFTolerance")
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CDFTolerance", 5.0e-3)
try:
    jointQHFunction = ot.SymbolicFunction(
        ["q", "k"], ["q", f"(q / ({repr(c)} * k))^0.6"]
    )
    jointQHDistribution = otexp.PushForwardDistribution(
        jointQHFunction, floodAntecedent
    )
    valueQH = jointQHDistribution.computeCDF([1300.0, 2.5])
    print(f"flood joint (Q,H) CDF(1300, 2.5)={valueQH:.12g}")
    ott.assert_almost_equal(valueQH, 0.4704734517539201, 1.0e-2, 0.0)
    jointKsHFunction = ot.SymbolicFunction(
        ["q", "k"], ["k", f"(q / ({repr(c)} * k))^0.6"]
    )
    jointKsHDistribution = otexp.PushForwardDistribution(
        jointKsHFunction, floodAntecedent
    )
    valueKsH = jointKsHDistribution.computeCDF([30.0, 2.5])
    print(f"flood joint (Ks,H) CDF(30, 2.5)={valueKsH:.12g}")
    ott.assert_almost_equal(valueKsH, 0.1960058420646101, 1.0e-2, 0.0)
finally:
    ot.ResourceMap.SetAsScalar(
        "PushForwardDistribution-CDFTolerance", previousTolerance
    )

# The vector interval route validates the output dimension.
with ott.assert_raises(TypeError):
    identityDistribution.computeProbability(ot.Interval([0.0], [1.0]))
