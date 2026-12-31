#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 10: C_0=Pi is a limit as theta->0+, not attained (theta>0)
for theta in [0.1, 0.5, 1.0]:
    assert not otexp.Nelsen4Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen4Copula(0.5)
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
size = 20000
oneSample = copula.getSample(size)
print("oneSample=", repr(oneSample[:2]))
assert oneSample.getMin()[0] >= 0.0 and oneSample.getMax()[0] <= 1.0
assert oneSample.getMin()[1] >= 0.0 and oneSample.getMax()[1] <= 1.0

# CDF must match the book formula C = u*v*[1+(1-u^theta)(1-v^theta)]^{-1/theta}
for theta in [0.1, 0.5, 1.0]:
    c = otexp.Nelsen4Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.05, 0.1),
        (0.0, 0.5),
        (1.0, 0.5),
    ]:
        if u <= 0.0 or v <= 0.0:
            ref = 0.0
        elif u >= 1.0 and v >= 1.0:
            ref = 1.0
        elif u >= 1.0:
            ref = v
        elif v >= 1.0:
            ref = u
        else:
            x, y = u**theta, v**theta
            ref = u * v * (1.0 + (1.0 - x) * (1.0 - y)) ** (-1.0 / theta)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# theta -> 0+ tends to the product copula; the power (1+product)^{-1/theta}
# carries ~1e-10 relative rounding at theta=1e-6, hence the looser tolerance here
c = otexp.Nelsen4Copula(1e-6)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-4, 1e-4)

# Density c = bracket * G^{-(2+1/theta)} with G=1+(1-x)(1-y), x=u^theta, y=v^theta
# and bracket = 4-2x-2y+(1-theta)*x*y; DDF is the gradient of the PDF
for theta in [0.1, 0.5, 0.9]:
    c = otexp.Nelsen4Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        x, y = u**theta, v**theta
        product = (1.0 - x) * (1.0 - y)
        G = 1.0 + product
        bracket = 4.0 - 2.0 * x - 2.0 * y + (1.0 - theta) * x * y
        ref = bracket * G ** (-(2.0 + 1.0 / theta))
        xU = theta * u ** (theta - 1.0)
        yV = theta * v ** (theta - 1.0)
        ddfU = ref * (
            xU * ((1.0 - theta) * y - 2.0) / bracket
            + (2.0 + 1.0 / theta) * xU * (1.0 - y) / G
        )
        ddfV = ref * (
            yV * ((1.0 - theta) * x - 2.0) / bracket
            + (2.0 + 1.0 / theta) * yV * (1.0 - x) / G
        )
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 0.0)

# Conditional CDF F(v|u) = v*(2-v^theta)*G^{-(theta+1)/theta} and its inversion
# round-trip (the conditional law is atom-free)
for theta in [0.1, 0.5, 0.9]:
    c = otexp.Nelsen4Copula(theta)
    for u in [0.05, 0.5, 0.95]:
        x = u**theta
        for v in [0.05, 0.5, 0.95]:
            y = v**theta
            ref = (
                v
                * (2.0 - y)
                * (1.0 + (1.0 - x) * (1.0 - y)) ** (-(theta + 1.0) / theta)
            )
            ott.assert_almost_equal(c.computeConditionalCDF(v, [u]), ref, 1e-12, 1e-12)
        for p in [0.05, 0.25, 0.5, 0.75, 0.95]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# Kendall tau: base numerical evaluation vs empirical
for theta in [0.1, 0.5, 0.9]:
    c = otexp.Nelsen4Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices are 0
for theta in [0.1, 0.5]:
    c = otexp.Nelsen4Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5, 0.9]:
    c = otexp.Nelsen4Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal, including the deep-tail regimes where
# the quadratic root cancels catastrophically
for theta in [0.1, 0.5, 0.9]:
    c = otexp.Nelsen4Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# theta -> 0 gives the product copula
c = otexp.Nelsen4Copula(1e-12)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-9, 1e-9)

# nan theta is rejected, not silently accepted
with ott.assert_raises(TypeError):
    otexp.Nelsen4Copula(float("nan"))
with ott.assert_raises(TypeError):
    otexp.Nelsen4Copula(0.5).setTheta(float("nan"))
# theta outside ]0, 1] is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen4Copula(0.0)
with ott.assert_raises(TypeError):
    otexp.Nelsen4Copula(1.5)

validation = ott.DistributionValidation(copula)
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Nelsen4Copula()
assert c_def.getTheta() == 0.5
assert c_def == otexp.Nelsen4Copula()
assert not c_def == otexp.Nelsen4Copula(1.0)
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
c_def.setParameter(ot.Point([1.0]))
assert c_def.getTheta() == 1.0

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen4Copula(0.25)
c_cov.getCovariance()
c_cov.setTheta(0.75)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen4Copula(0.75).getCovariance(), 1e-12, 1e-12)
