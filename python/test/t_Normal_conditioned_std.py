#!/usr/bin/env python
# The conditioned quadrature of Normal replaces the estimator where the
# tensor-product quadrature is rejected for the conditioning of the correlation
# matrix: the kernel peels the coordinate which carries the eigenvector of the
# smallest eigenvalue, so its cost follows the recursion depth instead of the
# power of the marginal node count. A dimension 5 call costs about 0.7 s, which
# does not fit in the budget of t_Normal_std.py, hence this file: it exercises
# the dimension limit of the dispatch above the default of 4, the reference of
# the value it returns, and the numerically singular matrix which the recursion
# must leave to the estimator.
#
# The reference is the one-factor integral
#     P = int f_5(t) prod_j [F((b_j - sqrt(rho) t) / sqrt(1 - rho))
#                             - F((a_j - sqrt(rho) t) / sqrt(1 - rho))] dt
# over the Student-free reduction Z_j = sqrt(rho) F + sqrt(1 - rho) E_j, with F
# standard normal, evaluated with mpmath at 40 significant digits with the
# integration line split around the layers where each factor saturates.

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

dimension = 5
correlation = 0.999
R = ot.CorrelationMatrix(dimension)
for i in range(dimension):
    for j in range(i):
        R[i, j] = correlation
distribution = ot.Normal([0.0] * dimension, [1.0] * dimension, R)
box = ot.Interval([-1.0] * dimension, [1.0] * dimension)

previous_conditioned = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-ConditionedQuadratureMaximumDimension"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")

# dimension 5 is above the default limit of 4: the estimator answers, which its
# empty sample identifies as an error, whereas the conditioned quadrature
# ignores the key
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    with ott.assert_raises(TypeError):
        distribution.computeProbability(box)
    # raising the limit to the dimension selects the conditioned quadrature,
    # whose value matches the one-factor reference to 1e-12
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", dimension
    )
    ott.assert_almost_equal(
        distribution.computeProbability(box), 0.66469834810167, 1e-12, 0.0
    )
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", previous_conditioned
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# A narrow box on independent coordinates: the conditioned leaf used to
# subtract eight nearly equal CDF products and return 1.9e-17 instead of
# 4.2e-23. The product of the marginal interval probabilities is exact there,
# and the relative tolerance is the rounding of the narrow differences
narrow_lower = [-1.0, 0.1, 0.1, 0.2]
narrow_upper = [1.0, 0.1000001, 0.1000001, 0.2000001]
narrow_reference = 1.0
for a, b in zip(narrow_lower, narrow_upper):
    narrow_reference *= ot.DistFunc.pNormal(b) - ot.DistFunc.pNormal(a)
narrow_value = ot.DistFunc.pNormalNDConditioned(
    narrow_lower, narrow_upper, ot.CorrelationMatrix(4)
)
ott.assert_almost_equal(narrow_value, narrow_reference, 1e-8, 0.0)

# A coordinate whose width is below the rounding level of the conditioning
# shift: the bounds of the kept coordinate round to the same value and the leaf
# used to answer zero. The weakest eigenspace of an equicorrelated matrix is
# degenerate, so the peel order depended on the eigenvector basis; it is now the
# narrowest box, and the value is the analytic reduction
# P = phi(0) * P(kept box | X1 = 0) * width
rho = 0.9375
equicorrelated = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        equicorrelated[i, j] = rho
thin_lower = [1.0, 0.0, -1.0, -1.0]
thin_upper = [2.0, 1e-17, 1.0, 1.0]
thin_value = ot.DistFunc.pNormalNDConditioned(
    thin_lower, thin_upper, equicorrelated
)
scale = math.sqrt(1.0 - rho * rho)
conditional_rho = rho / (1.0 + rho)
kept_probability = ot.DistFunc.pNormal3D(
    1.0 / scale, -1.0 / scale, -1.0 / scale,
    2.0 / scale, 1.0 / scale, 1.0 / scale,
    conditional_rho, conditional_rho, conditional_rho,
)
thin_reference = 1.0 / math.sqrt(2.0 * math.pi) * kept_probability * 1e-17
ott.assert_almost_equal(thin_value, thin_reference, 1e-8, 0.0)

# A correlation matrix whose smallest eigenvalue is positive but below the
# rounding level of its largest one is numerically singular: the constructor
# regularizes the Cholesky factor the estimators use, whereas the recursion
# works on the raw matrix, where the conditional scales lose the last digit and
# the triple of a leaf leaves the feasible set (measured on this matrix, whose
# smallest eigenvalue is 4e-17: delta = 1 + 1 ulp). The dispatch must leave such
# a matrix to the estimator, as the tensor quadrature does, rather than
# propagate the rejection of the leaf.
singular = [
    [1.0, 0.14447627862608411, -0.90474066045752466, -0.41494902305901771],
    [0.14447627862608411, 1.0, 0.059363233038253027, -0.35577901343687313],
    [-0.90474066045752466, 0.059363233038253027, 1.0, 0.64469913166331649],
    [-0.41494902305901771, -0.35577901343687313, 0.64469913166331649, 1.0],
]
singularR = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        singularR[i, j] = singular[i][j]
assert not singularR.isPositiveDefinite()
singularDistribution = ot.Normal([0.0] * 4, [1.0] * 4, singularR)
singularBox = ot.Interval([-1.0] * 4, [1.0] * 4)
cholesky = singularDistribution.getCholesky()
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
try:
    # an empty estimator sample raises, which identifies the route: the
    # conditioned quadrature ignores the key and would answer
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        singularDistribution.computeProbability(singularBox)
    with ott.assert_raises(TypeError):
        singularDistribution.computeCDF([1.0] * 4)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)
# both entry points answer through the estimator, at the value of a direct call:
# the threshold is a relative 1e-12 because the estimator sums its samples in
# parallel, so two calls differ in the last digits (measured spread 1e-15)
ott.assert_almost_equal(
    singularDistribution.computeProbability(singularBox),
    ot.DistFunc.pNormalND([-1.0] * 4, [1.0] * 4, cholesky),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    singularDistribution.computeCDF([1.0] * 4),
    ot.DistFunc.pNormalND([ot.SpecFunc.LowestScalar] * 4, [1.0] * 4, cholesky),
    1e-12,
    0.0,
)

# The tensor selector requires the raw matrix to be positive definite on top of
# its eigenvalue threshold: with the threshold lowered to zero, this matrix
# passes the eigenvalue test but the Cholesky factorization of the rule rejects
# it, and that exception must not escape in place of the estimator. The empty
# estimator sample identifies the fallback, and the message distinguishes it
# from the factorization exception
previous_minimum = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalue")
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
try:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", 0.0)
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    try:
        singularDistribution.computeCDF([1.0] * 4)
    except TypeError as error:
        assert "sample size" in str(error)
    else:
        raise AssertionError("the estimator was not reached")
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", previous_minimum)
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# The same numerical singularity, one rounding level higher: LAPACK accepts the
# Cholesky factorization, so the positive-definiteness gate of the dispatch
# passes, but the smallest eigenvalue compared with the conditioning threshold
# is at the rounding level of the largest one, and its sign there is a property
# of the eigensolver: measured +3.2e-16 with the reference LAPACK and -4.1e-16
# with the Accelerate framework of macOS. Where it is positive the dispatch
# reaches the kernel, a conditional scale of the recursion loses its last digit
# and the leaf triple leaves the feasible set (delta = 1 + 1 ulp), so the
# diagnostic of the kernel must be caught; where it is negative the
# positive-eigenvalue gate rejects the matrix before the kernel. The assertions
# below hold on both: no rejection of the kernel crosses the dispatch, and
# neither entry point returns a value outside [0, 1].
marginal = [
    [1.0, -0.55439565541811775, 0.33623862279368916, -0.31719362983196914],
    [-0.55439565541811775, 1.0, 0.59737695041793071, -0.60517773503401062],
    [0.33623862279368916, 0.59737695041793071, 1.0, -0.99112253598252031],
    [-0.31719362983196914, -0.60517773503401062, -0.99112253598252031, 1.0],
]
marginalR = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        marginalR[i, j] = marginal[i][j]
assert marginalR.isPositiveDefinite()
smallestEigenvalue = ot.Point(marginalR.computeEigenValues())[0]
assert abs(smallestEigenvalue) < 1e-12
marginalDistribution = ot.Normal([0.0] * 4, [1.0] * 4, marginalR)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    # an empty estimator sample raises, and no other exception may escape: a
    # TypeError which mentions the degeneracy of the leaf would mean that the
    # rejection of the kernel crossed the dispatch. Which of the two routes runs
    # depends on the sign measured above
    try:
        value = marginalDistribution.computeProbability(singularBox)
    except TypeError as error:
        assert "sample size" in str(error)
    else:
        assert math.isnan(value) or 0.0 <= value <= 1.0
    try:
        value = marginalDistribution.computeCDF([1.0] * 4)
    except TypeError as error:
        assert "sample size" in str(error)
    else:
        assert math.isnan(value) or 0.0 <= value <= 1.0
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)
# No exception crosses the dispatch, and neither entry point returns a value
# outside [0, 1]. The value is not asserted: the estimator itself is non-finite
# on this matrix (the defect tracked by #3474 and fixed by #3473), so what
# answers is the documented stopgap of #3480, whose accuracy is bounded by the
# conditioning of the matrix, not by the leaf of the recursion
for value in (
    marginalDistribution.computeProbability(singularBox),
    marginalDistribution.computeCDF([1.0] * 4),
):
    assert math.isnan(value) or 0.0 <= value <= 1.0
# the kernel itself reports the degeneracy when the leaf triple is infeasible,
# and answers a probability otherwise: which of the two happens on a matrix at
# the rounding level is a property of its Cholesky factor
try:
    value = ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, marginalR)
except TypeError as error:
    assert "numerically singular" in str(error)
else:
    assert 0.0 <= value <= 1.0

# A correlation matrix whose conditional triple leaves the feasible set through
# one coefficient while delta stays <= 1: the kernel must report its failure
# sentinel rather than let the exact leaf reject that coefficient, so the
# dispatch falls back to the estimator. The matrix is positive definite on some
# LAPACK builds and not on others, where the positive-definiteness gate rejects
# it earlier; both routes end at the estimator here.
rounded = [
    [1.0, 0.3433511475944105, -0.09766768374156695, -0.05948672126894965],
    [0.3433511475944105, 1.0, -0.9682511470443423, 0.9171190280437592],
    [-0.09766768374156695, -0.9682511470443423, 1.0, -0.9876467164014956],
    [-0.05948672126894965, 0.9171190280437592, -0.9876467164014956, 1.0],
]
roundedR = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        roundedR[i, j] = rounded[i][j]
roundedDistribution = ot.Normal([0.0] * 4, [1.0] * 4, roundedR)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
try:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    try:
        value = roundedDistribution.computeCDF([0.0] * 4)
    except TypeError as error:
        assert "sample size" in str(error)
    else:
        assert math.isnan(value) or 0.0 <= value <= 1.0
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)
try:
    ot.DistFunc.pNormalNDConditioned([-6.0] * 4, [0.0] * 4, roundedR)
except TypeError as error:
    assert "positive definite" in str(error) or "numerically singular" in str(error)
else:
    raise AssertionError("the conditioned kernel accepted an infeasible triple")

# A positive-definite matrix whose two eigenvalues of largest modulus are nearly
# equal (1.98105 and 2.01895, the other two being 1e-6) exhausted the
# preliminary largest-eigenvalue iteration of the former peel selection, which
# raised an InternalException after its default 50 iterations and took the
# whole call with it; the peel direction is read from the full symmetric
# eigensolver now. The estimator is made unusable (an empty sample raises) so
# that answering proves the conditioned route ran. The value is not asserted:
# this matrix has no independent reference here, and the defect under test is
# the aborted call, not an accuracy claim.
theta = (5.5292508914134881, 5.906120163899069, 4.3179774344462558, 0.81475918825291149)
equal_module_R = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        equal_module_R[i, j] = (1.0 - 1e-6) * math.cos(theta[i] - theta[j])
assert equal_module_R.isPositiveDefinite()
equal_module_distribution = ot.Normal([0.0] * 4, [1.0] * 4, equal_module_R)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
try:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    for value in (
        equal_module_distribution.computeProbability(
            ot.Interval([-1.0] * 4, [1.0] * 4)
        ),
        equal_module_distribution.computeCDF([1.0] * 4),
    ):
        assert math.isfinite(value)
        assert 0.0 <= value <= 1.0
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)
