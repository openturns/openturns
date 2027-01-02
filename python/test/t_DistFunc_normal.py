#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# pNormal
xMin = 0.1
xMax = 0.9
nX = 10
grid = [0.0] * nX
for iX in range(nX):
    x = xMin + (xMax - xMin) * iX / (nX - 1)
    grid[iX] = x
    print(
        f"pNormal({x:.12g})={ot.DistFunc.pNormal(x):.6g}, complementary={ot.DistFunc.pNormal(x, True):.6g}"
    )
print("pNormal(", grid, "=", ot.DistFunc.pNormal(grid))
# qNormal
qMin = 0.0
qMax = 1.0
nQ = 11
grid = [0.0] * nQ
for iQ in range(nQ):
    q = qMin + (qMax - qMin) * iQ / (nQ - 1)
    grid[iQ] = q
    print(
        f"qNormal({q:.12g})={ot.DistFunc.qNormal(q):.6g}, complementary={ot.DistFunc.qNormal(q, True):.6g}"
    )
print("qNormal(", grid, ")=", ot.DistFunc.qNormal(grid))
# extreme quantiles: the vectorized overload matches the scalar sentinel (#3426)
for tail in [False, True]:
    for p in [0.0, 1.0]:
        ott.assert_almost_equal(
            ot.DistFunc.qNormal([p], tail), [ot.DistFunc.qNormal(p, tail)]
        )
ott.assert_almost_equal(ot.DistFunc.pNormal(ot.DistFunc.qNormal(0.0)), 0.0, 0.0, 1e-300)
ott.assert_almost_equal(ot.DistFunc.pNormal(ot.DistFunc.qNormal(1.0)), 1.0, 0.0, 1e-15)
# rNormal
nR = 10
for iR in range(nR):
    print(f"rNormal()={ot.DistFunc.rNormal():.6g}")
# pNormal2D
print(
    f"pNormal2D(1.0, 1.0, 0.9)={ot.DistFunc.pNormal2D(1.0, 1.0, 0.9):.6g}, complementary={ot.DistFunc.pNormal2D(1.0, 1.0, 0.9, True):.6g}"
)
print(
    f"pNormal2D(-1.0, -1.0, 1.0, 1.0, 0.9)={ot.DistFunc.pNormal2D(-1.0, -1.0, 1.0, 1.0, 0.9):.6g}"
)
# pNormal3D rectangular
print(
    f"pNormal3D(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 0.5, 0.2, 0.0)={ot.DistFunc.pNormal3D(-1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 0.5, 0.2, 0.0):.6g}"
)

# Independent upper-tail intervals: the two lower-tail CDFs of the first
# coordinate round to the same value, so the independent shortcut subtracts
# survival probabilities when the lower bound is nonnegative. The reference is
# the normal density times the interval width, exact up to O(width^2).
width = 1e-10
tail = ot.DistFunc.pNormal3D(
    5.0, -math.inf, -math.inf, 5.0 + width, 0.0, 0.0, 0.0, 0.0, 0.0
)
tail_reference = (
    0.25 * math.exp(-0.5 * 5.0**2) / math.sqrt(2.0 * math.pi) * width
)
ott.assert_almost_equal(tail, tail_reference, 1e-5, 0.0)

# A narrow interval crossing zero has positive mass even though both marginal
# CDF values round to one half; the other two coordinates are half-lines.
crossing = ot.DistFunc.pNormal3D(
    -1e-20, -math.inf, -math.inf, 1e-20, 0.0, 0.0, 0.0, 0.0, 0.0
)
crossing_reference = 0.25 * 2e-20 / math.sqrt(2.0 * math.pi)
ott.assert_almost_equal(crossing, crossing_reference, 1e-12, 0.0)

# Near-zero intervals on either side of zero: both marginal CDF values still
# round to one half, and the centered erf difference must preserve their mass.
for lower, upper in [
    (-2e-20, -1e-20),
    (0.0, 1e-20),
    (1e-20, 2e-20),
]:
    near_zero = ot.DistFunc.pNormal3D(
        lower, -math.inf, -math.inf, upper, 0.0, 0.0, 0.0, 0.0, 0.0
    )
    near_zero_reference = (
        0.25 * 0.5 * (math.erf(upper / math.sqrt(2.0)) - math.erf(lower / math.sqrt(2.0)))
    )
    ott.assert_almost_equal(near_zero, near_zero_reference, 1e-12, 0.0)

# Adjacent endpoints whose scaled values coincide: the centered erf difference
# is zero even though the interval has one ulp of width. The density times the
# width gives the reference, accurate to O(width^2), for both signs.
adjacent_1e4 = float.fromhex("0x1.a36e2eb1c432ep-14")
for lower, upper in [
    (1e-4, adjacent_1e4),
    (-adjacent_1e4, -1e-4),
]:
    adjacent = ot.DistFunc.pNormal3D(
        lower, -math.inf, -math.inf, upper, 0.0, 0.0, 0.0, 0.0, 0.0
    )
    midpoint = 0.5 * (lower + upper)
    adjacent_reference = (
        0.25
        * (upper - lower)
        * math.exp(-0.5 * midpoint * midpoint)
        / math.sqrt(2.0 * math.pi)
    )
    ott.assert_almost_equal(adjacent, adjacent_reference, 1e-12, 0.0)

# A subnormal interval width keeps its mass: the weighted density is normalized
# before it is multiplied by the width.
subnormal = ot.DistFunc.pNormal3D(
    0.0, -math.inf, -math.inf, 1e-322, math.inf, math.inf, 0.0, 0.0, 0.0
)
assert 0.0 < subnormal < 1e-321, f"subnormal interval probability={subnormal}"
# Three minimum-subnormal units halved would round the width before the
# multiplication; the full width keeps the correctly rounded minimum.
subnormal_minimum = ot.DistFunc.pNormal3D(
    0.0, -math.inf, -math.inf, 1.5e-323, math.inf, math.inf, 0.0, 0.0, 0.0
)
ott.assert_almost_equal(subnormal_minimum, 5e-324, 0.0, 0.0)

# In the far tail the density varies too fast for the three-point rule over
# this width; the survival difference matches a high-precision integral.
tail_interval = ot.DistFunc.pNormal3D(
    37.0, -math.inf, -math.inf, 37.037, math.inf, math.inf, 0.0, 0.0, 0.0
)
ott.assert_almost_equal(tail_interval, 4.271656431237127678e-300, 1e-11, 0.0)

# pNormalND (Genz algorithm)
print("MVN d=1 exact")
L = ot.TriangularMatrix(1)
L[0, 0] = 1.0
p = ot.DistFunc.pNormalND([-1.0], [1.0], L, 100)
expected = ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
ott.assert_almost_equal(p, expected)

print("MVN d=2 independent")
L = ot.TriangularMatrix(2)
L[0, 0] = 1.0
L[1, 0] = 0.0
L[1, 1] = 1.0
p = ot.DistFunc.pNormalND([-1.0, -1.0], [1.0, 1.0], L, 10000)
p1 = ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
expected = p1 * p1
ott.assert_almost_equal(p, expected, 1e-2)

print("MVN d=2 correlated")
sigma = ot.CovarianceMatrix(2)
sigma[0, 0] = 1.0
sigma[1, 0] = 0.5
sigma[1, 1] = 2.0
L = sigma.computeCholesky()
p = ot.DistFunc.pNormalND([-1.0, -2.0], [1.0, 2.0], L, 10000)
ott.assert_almost_equal(p, 0.5, 2e-1)

print("MVN d=2 with mu")
sigma = ot.CovarianceMatrix(2)
sigma[0, 0] = 1.0
sigma[1, 0] = 0.3
sigma[1, 1] = 1.0
L = sigma.computeCholesky()
p = ot.DistFunc.pNormalND([-1.0, -1.0], [1.0, 1.0], [0.5, -0.5], L, 10000)
ott.assert_almost_equal(p, 0.3808, 2e-1)

print("Error: dimension mismatch")
L = ot.TriangularMatrix(2)
L[0, 0] = 1.0
L[1, 0] = 0.0
L[1, 1] = 1.0
with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalND([-1.0], [1.0], L)

print("Error: a > b")
L = ot.TriangularMatrix(1)
L[0, 0] = 1.0
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalND([1.0], [-1.0], L)

print("Error: n = 0")
L = ot.TriangularMatrix(1)
L[0, 0] = 1.0
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalND([-1.0], [1.0], L, 0)

print("Error: L(i,i) <= 0")
L = ot.TriangularMatrix(1)
L[0, 0] = 0.0
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalND([-1.0], [1.0], L)

print("Edge: a == b")
L = ot.TriangularMatrix(1)
L[0, 0] = 1.0
p = ot.DistFunc.pNormalND([0.0], [0.0], L)
ott.assert_almost_equal(p, 0.0, 0.0, 1e-15)

print("Edge: wide interval")
L = ot.TriangularMatrix(2)
L[0, 0] = 1.0
L[1, 0] = 0.0
L[1, 1] = 1.0
p = ot.DistFunc.pNormalND([-10.0, -10.0], [10.0, 10.0], L)
ott.assert_almost_equal(p, 1.0, 1.0, 1e-10)

print("MVN d=3 independent")
L = ot.TriangularMatrix(3)
L[0, 0] = 1.0
L[1, 0] = 0.0
L[2, 0] = 0.0
L[1, 1] = 1.0
L[2, 1] = 0.0
L[2, 2] = 1.0
p = ot.DistFunc.pNormalND([-1.0, -1.0, -1.0], [1.0, 1.0, 1.0], L, 10000)
p1 = ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
expected = p1 * p1 * p1
ott.assert_almost_equal(p, expected, 1e-2)

# pNormalNDQuadrature: tensor Gauss-Kronrod rule, measured from dimension 4 to
# dimension 6, exposed in the standardized coordinates of N(0, R)
R = ot.CorrelationMatrix(4)
p1 = ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
p = ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 4, R)
ott.assert_almost_equal(p, p1**4, 1e-12, 1e-12)

R = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        R[i, j] = 0.5
p = ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 4, R)
# one-factor reference Z_i = sqrt(rho) F + sqrt(1 - rho) E_i, independent of
# the tensor rule
root = math.sqrt(0.5)
residual = math.sqrt(0.5)
step = 0.004
reference = 0.0
for k in range(4001):
    factor = -8.0 + k * step
    conditional = ot.DistFunc.pNormal(
        (1.0 - root * factor) / residual
    ) - ot.DistFunc.pNormal((-1.0 - root * factor) / residual)
    reference += ot.DistFunc.dNormal(factor) * conditional**4
reference *= step
ott.assert_almost_equal(p, reference, 1e-10, 1e-10)

for dimension in (5, 6):
    R = ot.CorrelationMatrix(dimension)
    p = ot.DistFunc.pNormalNDQuadrature([-1.0] * dimension, [1.0] * dimension, R)
    ott.assert_almost_equal(p, p1**dimension, 1e-10, 1e-10)

R = ot.CorrelationMatrix(4)
p = ot.DistFunc.pNormalNDQuadrature([-8.0] * 4, [0.5] * 4, R)
clipped = ot.DistFunc.pNormal(0.5) - ot.DistFunc.pNormal(-6.0)
ott.assert_almost_equal(p, clipped**4, 1e-6, 1e-6)

with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDQuadrature([-1.0] * 3, [1.0] * 3, ot.CorrelationMatrix(3))

with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDQuadrature([-1.0] * 7, [1.0] * 7, ot.CorrelationMatrix(7))

with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 3, ot.CorrelationMatrix(4))
with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 4, ot.CorrelationMatrix(5))

with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature([1.0] * 4, [-1.0] * 4, ot.CorrelationMatrix(4))

# The reversed bounds are checked on the whole box before the zero-width test:
# a zero-width coordinate before a reversed one must not turn the rejection of
# the reversed box into a zero
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature(
        [0.0, 1.0, -1.0, -1.0], [0.0, -1.0, 1.0, 1.0], ot.CorrelationMatrix(4)
    )
ott.assert_almost_equal(
    ot.DistFunc.pNormalNDQuadrature(
        [0.0, 0.0, -1.0, -1.0], [0.0, 0.0, 1.0, 1.0], ot.CorrelationMatrix(4)
    ),
    0.0,
    0.0,
    0.0,
)

R = ot.CorrelationMatrix(4)
R[1, 0] = 1.0
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature([-1.0] * 4, [1.0] * 4, R)

R = ot.CorrelationMatrix(4)
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature([-10.0] * 4, [10.0] * 4, R)

with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature([6.5] * 4, [7.0] * 4, R)

# At the width threshold the rule returns 1.00015 on this dimension 5
# equicorrelated matrix: a value outside [0, 1] is not a probability, and the
# entry rejects it instead of returning it
R = ot.CorrelationMatrix(5)
for i in range(5):
    for j in range(i):
        R[i, j] = 0.89
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDQuadrature([-4.4] * 5, [4.4] * 5, R)

# Conditioned quadrature: the near-singular regime, where the tensor quadrature
# is not selected. The references are one-factor integrals evaluated with mpmath
# at 40 digits (coordinates independent given the common factor), and the issue
# #3475 reference is an independent adaptive quadrature of the conditional pair.
R = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        R[i, j] = 0.9999
p = ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, R)
ott.assert_almost_equal(p, 0.6776945771253747637, 1e-12, 0.0)
ott.assert_almost_equal(
    ot.DistFunc.pNormalNDConditioned([-8.0] * 4, [0.0] * 4, R),
    0.4958933606343827077,
    1e-12,
    0.0,
)
R = ot.CorrelationMatrix(4)
R[1, 0] = 1.0 - 1e-6
R[2, 0] = R[2, 1] = 0.5
R[3, 2] = 0.3
ott.assert_almost_equal(
    ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, R),
    0.34876305287971815,
    1e-12,
    0.0,
)
# independent coordinates: the product of the marginals
p1 = ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
ott.assert_almost_equal(
    ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, ot.CorrelationMatrix(4)),
    p1**4,
    1e-12,
    0.0,
)
# a point carries no probability
ott.assert_almost_equal(
    ot.DistFunc.pNormalNDConditioned([0.0] * 4, [0.0] * 4, R), 0.0, 0.0, 0.0
)

with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDConditioned([-1.0] * 3, [1.0] * 3, ot.CorrelationMatrix(3))

with ott.assert_raises(ValueError):
    ot.DistFunc.pNormalNDConditioned([-1.0] * 7, [1.0] * 7, ot.CorrelationMatrix(7))

with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDConditioned([1.0] * 4, [-1.0] * 4, ot.CorrelationMatrix(4))

R = ot.CorrelationMatrix(4)
R[1, 0] = 1.0
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDConditioned([-1.0] * 4, [1.0] * 4, R)

# A positive-width slice whose transformed bounds collapse at an interior
# quadrature node is not an empty slice: the integrand returns the kernel
# failure sentinel, which the entry reports instead of a finite estimate.
thin_R = ot.CorrelationMatrix(4)
thin_R[1, 0] = thin_R[2, 0] = 0.7
with ott.assert_raises(TypeError):
    ot.DistFunc.pNormalNDConditioned(
        [0.0, 0.01, -1.0, -1.0],
        [0.125, float.fromhex("0x1.47ae147ae147cp-7"), 1.0, 1.0],
        thin_R,
    )
# A box in the deep right tail, where the CDF rounds to 1: the probability is
# computed with the survival function, and the reference is a tensor product of
# Gauss-Legendre rules with 200 nodes per direction
print("MVN d=2 deep right tail")
sigma = ot.CovarianceMatrix(2)
sigma[0, 0] = 1.0
sigma[1, 0] = 0.5
sigma[1, 1] = 1.0
L = sigma.computeCholesky()
p = ot.DistFunc.pNormalND([9.0, 4.0], [10.0, 5.0], [0.0, 0.0], L, 1048576)
ott.assert_almost_equal(p, 4.9068041153547847e-20, 1e-5, 0.0)

# A narrow interval around the mean: the CDF difference rounds to zero while
# the erf representation keeps the width
L = ot.TriangularMatrix(1)
L[0, 0] = 1.0
p = ot.DistFunc.pNormalND([0.0], [1.0e-17], L)
expected = 0.5 * ot.SpecFunc.Erf(1.0e-17 / math.sqrt(2.0))
ott.assert_almost_equal(p, expected, 1e-12, 0.0)

# A narrow interval away from the mean: the endpoint erf values round equal,
# so the width must come from the narrow-interval expansion
centre = 0.8474337369372327
upper = math.nextafter(centre, math.inf)
L1 = ot.TriangularMatrix(1)
L1[0, 0] = 1.0
p = ot.DistFunc.pNormalND([centre], [upper], L1)
expected = (
    math.exp(-0.5 * centre * centre)
    / math.sqrt(2.0 * math.pi)
    * (upper - centre)
)
ott.assert_almost_equal(p, expected, 1e-12, 0.0)
# In dimension two the same narrow coordinate appears in the Genz product
L2 = ot.TriangularMatrix(2)
L2[0, 0] = 1.0
L2[1, 1] = 1.0
p = ot.DistFunc.pNormalND([centre, -1.0], [upper, 1.0], L2, 1000)
expected *= ot.DistFunc.pNormal(1.0) - ot.DistFunc.pNormal(-1.0)
ott.assert_almost_equal(p, expected, 1e-12, 0.0)

# subnormal probabilities must stay finite
previous = None
for prob in [1e-300, 1e-310, 1e-315, 1e-320, 5e-324]:
    for tail in [False, True]:
        scalar = ot.DistFunc.qNormal(prob, tail)
        assert math.isfinite(scalar), f"qNormal({prob}, {tail})={scalar}"
        vector = ot.DistFunc.qNormal([prob], tail)[0]
        ott.assert_almost_equal(vector, scalar)
    current = ot.DistFunc.qNormal(prob)
    if previous is not None:
        assert current < previous, f"qNormal not decreasing: {current} >= {previous}"
    previous = current

# Genz on an ill-conditioned matrix must stay in [0, 1]
R = ot.CorrelationMatrix(4)
R[0, 1] = 0.9999999986363121
R[0, 2] = 0.5000332997529768
R[0, 3] = 2.855879301730825e-05
R[1, 2] = 0.49998807336875883
R[1, 3] = 2.82417006470805e-05
R[2, 3] = 3.7863779782099094e-06
normal = ot.Normal([0.0] * 4, [1.0] * 4, R)
x = [-0.35354631969484374, -0.3535498551728392, -0.21212496330225616, -0.2309343342106829]
oldSmall = ot.ResourceMap.GetAsUnsignedInteger("Normal-SmallDimension")
ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", 3)
p = normal.computeCDF(x)
ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", oldSmall)
assert math.isfinite(p) and 0.0 <= p <= 1.0, f"computeCDF={p}"
