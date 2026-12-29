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
