#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1: no theta in the allowed range gives C=uv for this family
for theta in [1.0, 2.0]:
    assert not otexp.Nelsen1Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen1Copula(2.0)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Theta ", copula.getTheta())
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

print("Elliptical distribution= ", copula.isElliptical())
print("Elliptical copula= ", copula.hasEllipticalCopula())
print("Independent copula= ", copula.hasIndependentCopula())

# Test for realization of distribution
oneRealization = copula.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 1000
oneSample = copula.getSample(size)
print("oneSample=", repr(oneSample[:2]))
assert oneSample.getMin()[0] >= 0.0 and oneSample.getMax()[0] <= 1.0
assert oneSample.getMin()[1] >= 0.0 and oneSample.getMax()[1] <= 1.0

# Define a point
point = ot.Point(dim, 0.2)

# Show PDF and CDF of point
pointPDF = copula.computePDF(point)
pointCDF = copula.computeCDF(point)
print("Point = ", repr(point), " pdf=%.6f" % pointPDF, " cdf=%.6f" % pointCDF)

# CDF must match the book formula C = max(1-[(1-u)^theta+(1-v)^theta]^{1/theta}, 0)
for theta in [1.0, 2.0, 5.0, 50.0]:
    c = otexp.Nelsen1Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.05, 0.1),
        (0.0, 0.5),
        (1.0, 0.5),
    ]:
        ref = max(0.0, 1.0 - ((1.0 - u) ** theta + (1.0 - v) ** theta) ** (1.0 / theta))
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# Large theta: underflowing powers must not collapse the CDF to 1 or the
# conditional inversion/sampler to endpoint atoms
c = otexp.Nelsen1Copula(400.0)
ott.assert_almost_equal(c.computeCDF([0.9, 0.9]), 0.8998265629765304, 1e-12, 1e-12)
q = c.computeConditionalQuantile(0.5, [0.9])
ott.assert_almost_equal(q, 0.899999132143912, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(q, [0.9]), 0.5, 1e-9, 1e-9)
ot.RandomGenerator.SetSeed(42)
sample = c.getSample(1000)
assert sample.getMin()[0] > 0.0 and sample.getMax()[0] < 1.0
assert sample.getMin()[1] > 0.0 and sample.getMax()[1] < 1.0

# PDF must match the symbolic density (theta-1)(1-u)^{theta-1}(1-v)^{theta-1}S^{1/theta-2}
for theta in [2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
        a, b = 1.0 - u, 1.0 - v
        S = a**theta + b**theta
        ref = (
            (theta - 1.0)
            * a ** (theta - 1.0)
            * b ** (theta - 1.0)
            * S ** (1.0 / theta - 2.0)
        )
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        # OT's DDF convention is the gradient of the PDF
        ddfU = ref * ((2.0 * theta - 1.0) * a ** (theta - 1.0) / S - (theta - 1.0) / a)
        ddfV = ref * ((2.0 * theta - 1.0) * b ** (theta - 1.0) / S - (theta - 1.0) / b)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-12, 1e-12)
        ott.assert_almost_equal(
            c.computeLogPDF([u, v]), m.log(c.computePDF([u, v])), 1e-12, 1e-12
        )

# Off the support (S>1) the CDF and its density vanish; on the singular curve
# S=1 the density follows the Clayton W convention (Infinity)
for theta in [2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    ott.assert_almost_equal(c.computePDF([0.05, 0.05]), 0.0, 1e-12, 1e-12)
    ott.assert_almost_equal(c.computeCDF([0.05, 0.05]), 0.0, 1e-12, 1e-12)
    assert m.isinf(c.computePDF([1e-14, 1.0 - 1e-14]))

# Kendall tau = 1 - 2/theta
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    ott.assert_almost_equal(c.getKendallTau()[0, 1], 1.0 - 2.0 / theta, 1e-12, 1e-12)
    # empirical concordance of a large sample
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        sample.computeKendallTau()[0, 1], 1.0 - 2.0 / theta, 0.02, 0.02
    )

# Tail dependence: lambdaU = 2-2^{1/theta}, lambdaL = 0
for theta in [2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1],
        2.0 - 2.0 ** (1.0 / theta),
        1e-3,
        1e-3,
    )
    ott.assert_almost_equal(c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-3, 1e-3)

# The non-strict generator produces a singular component on (1-u)^theta+(1-v)^theta=1
# with conditional mass (1-u)^{theta-1}; overall mass 1/theta
for theta in [2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    sample = c.getSample(20000)
    on_curve = sum(
        1
        for p in sample
        if abs((1.0 - p[0]) ** theta + (1.0 - p[1]) ** theta - 1.0) < 1e-12
    )
    ott.assert_almost_equal(on_curve / len(sample), 1.0 / theta, 0.02, 0.02)

# W limit: theta=1 gives the Frechet-Hoeffding lower bound, v=max(1-u,0)
c = otexp.Nelsen1Copula(1.0)
sample = c.getSample(100)
for p in sample:
    ott.assert_almost_equal(p[1], max(0.0, 1.0 - p[0]), 1e-12, 1e-12)
ott.assert_almost_equal(c.getKendallTau()[0, 1], -1.0, 1e-12, 1e-12)

# Quantile round trip on the diagonal: C(u,u)=1-2^{1/theta}(1-u)
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    for p in [0.1, 0.5, 0.9]:
        q = c.computeQuantile(p)
        ott.assert_almost_equal(c.computeCDF(q), p, 1e-12, 1e-12)
        ott.assert_almost_equal(q[0], q[1], 1e-12, 1e-12)
        ott.assert_almost_equal(
            q[0], 1.0 - (1.0 - p) * 2.0 ** (-1.0 / theta), 1e-12, 1e-12
        )

# Conditional CDF/quantile consistency
for theta in [2.0, 5.0]:
    c = otexp.Nelsen1Copula(theta)
    for u in [0.0, 0.2, 0.5, 0.8, 1.0]:
        for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            # Right-continuity: the conditional CDF at the conditional quantile is >= p,
            # with equality whenever p lies above the atom of mass (1-u)^{theta-1}
            assert c.computeConditionalCDF(q, [u]) >= p - 1e-9
            if p > (1.0 - u) ** (theta - 1.0):
                ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# Get 50% quantile
quantile = copula.computeQuantile(0.5)
print("Quantile=", repr(quantile))
print("CDF(quantile)=%.6f" % copula.computeCDF(quantile))

# Get 5% quantile
quantile = copula.computeQuantile(0.95, True)
print("Quantile=", repr(quantile))

# Extract the marginals
for i in range(dim):
    margin = copula.getMarginal(i)
    print("margin=", repr(margin))
    print("margin PDF=%.6f" % margin.computePDF(ot.Point(1, 0.25)))
    print("margin CDF=%.6f" % margin.computeCDF(ot.Point(1, 0.25)))
    print("margin quantile=", repr(margin.computeQuantile(0.95)))
    print("margin realization=", repr(margin.getRealization()))

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen1Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen1Copula(2.0).setTheta(bad)
# theta<1 is outside the parameter range
with ott.assert_raises(TypeError):
    otexp.Nelsen1Copula(0.5)
with ott.assert_raises(TypeError):
    otexp.Nelsen1Copula(2.0).setTheta(0.5)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: the family has a singular component on the curve
# (1-u)^theta+(1-v)^theta=1; samples drawn on that curve see a jump of the PDF,
# so the finite-difference estimate of the DDF there is meaningless
validation.skipDDF()
# Skip the conditional check: the conditional CDF has an atom on the curve
# (1-u)^theta+(1-v)^theta=1, so CDF(conditionalQuantile(p)) != p for p inside
# the jump, by construction (same reason as MinCopula)
validation.skipConditional()
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Nelsen1Copula()
assert c_def.getTheta() == 2.0
assert c_def == otexp.Nelsen1Copula()
assert not c_def == otexp.Nelsen1Copula(3.0)
assert c_def.computeCDF([0.0, 0.5]) == 0.0
assert c_def.computeCDF([0.0, 0.0]) == 0.0
assert c_def.computeCDF([1.0, 0.5]) == 0.5
assert c_def.computeCDF([0.5, 1.0]) == 0.5
assert c_def.computeCDF([1.0, 1.0]) == 1.0
assert c_def.computePDF([0.0, 0.5]) == 0.0
assert c_def.computePDF([1.0, 0.5]) == 0.0
with ott.assert_raises(TypeError):
    c_def.computePDF([0.5])
with ott.assert_raises(TypeError):
    c_def.computeQuantile(-0.1)
c_def.computeQuantile(0.0)
c_def.computeQuantile(1.0)
assert list(c_def.computeDDF([0.0, 0.5])) == [0.0, 0.0]
with ott.assert_raises(TypeError):
    c_def.computeDDF([0.5])
with ott.assert_raises(TypeError):
    c_def.computeConditionalCDF(0.5, ot.Point([0.5, 0.5]))
with ott.assert_raises(TypeError):
    c_def.setParameter(ot.Point([0.5, 0.5]))
c_def.setParameter(ot.Point([3.0]))
assert c_def.getTheta() == 3.0

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen1Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen1Copula(4.0).getCovariance(), 1e-12, 1e-12)
