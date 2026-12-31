#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1: no theta in the allowed range gives C=uv for this family
for theta in [0.1, 0.5, 1.0]:
    assert not otexp.GumbelBarnettCopula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.GumbelBarnettCopula(0.5)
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

# CDF must match the book formula C = u*v*exp(-theta*log(u)*log(v))
for theta in [1e-6, 0.1, 0.5, 0.9, 1.0]:
    c = otexp.GumbelBarnettCopula(theta)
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
            ref = u * v * m.exp(-theta * m.log(u) * m.log(v))
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# Density c = E*(theta^2*log(u)*log(v) - theta*log(u) - theta*log(v) - theta + 1)
# with E = exp(-theta*log(u)*log(v)): the bracket is nonnegative on ]0,1[^2
for theta in [0.1, 0.5, 0.9]:
    c = otexp.GumbelBarnettCopula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        L, N = m.log(u), m.log(v)
        E = m.exp(-theta * L * N)
        B = theta**2 * L * N - theta * L - theta * N - theta + 1.0
        ref = E * B
        ddfU = E * theta * (theta * N - 1.0 - N * B) / u
        ddfV = E * theta * (theta * L - 1.0 - L * B) / v
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 0.0)

# Conditional CDF F(v|u) = v^(1-theta*log(u))*(1-theta*log(v)) and its
# inversion round-trip above zero (the conditional law is atom-free)
for theta in [0.1, 0.5, 0.9]:
    c = otexp.GumbelBarnettCopula(theta)
    for u in [0.05, 0.5, 0.95]:
        for v in [0.05, 0.5, 0.95]:
            ref = v ** (1.0 - theta * m.log(u)) * (1.0 - theta * m.log(v))
            ott.assert_almost_equal(c.computeConditionalCDF(v, [u]), ref, 1e-12, 1e-12)
        for p in [0.05, 0.25, 0.5, 0.75, 0.95]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# Kendall tau: base numerical evaluation vs empirical
for theta in [0.1, 0.5, 0.9]:
    c = otexp.GumbelBarnettCopula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices are 0
for theta in [0.1, 0.5]:
    c = otexp.GumbelBarnettCopula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5, 0.9]:
    c = otexp.GumbelBarnettCopula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal, including the deep-tail regimes where
# sqrt(1+x)-1 cancels catastrophically
for theta in [0.1, 0.5, 0.9]:
    c = otexp.GumbelBarnettCopula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# theta -> 0 gives the product copula
c = otexp.GumbelBarnettCopula(1e-12)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-9, 1e-9)

# nan theta is rejected, not silently accepted
with ott.assert_raises(TypeError):
    otexp.GumbelBarnettCopula(float("nan"))
with ott.assert_raises(TypeError):
    otexp.GumbelBarnettCopula(0.5).setTheta(float("nan"))
# theta outside ]0, 1] is rejected
with ott.assert_raises(TypeError):
    otexp.GumbelBarnettCopula(0.0)
with ott.assert_raises(TypeError):
    otexp.GumbelBarnettCopula(1.5)

validation = ott.DistributionValidation(copula)
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.GumbelBarnettCopula()
assert c_def.getTheta() == 0.5
assert c_def == otexp.GumbelBarnettCopula()
assert not c_def == otexp.GumbelBarnettCopula(1.0)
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
c_cov = otexp.GumbelBarnettCopula(0.25)
c_cov.getCovariance()
c_cov.setTheta(0.75)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.GumbelBarnettCopula(0.75).getCovariance(), 1e-12, 1e-12)
