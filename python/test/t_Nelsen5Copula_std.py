#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 11: C_0=Pi is a limit as theta->0+, not attained (theta>0)
for theta in [0.1, 0.25, 0.5]:
    assert not otexp.Nelsen5Copula(theta).hasIndependentCopula()

# Instantiate one distribution object; theta=0.25 leaves room for the
# validation harness to probe parameter perturbations around the interior point
dim = 2
copula = otexp.Nelsen5Copula(0.25)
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

# CDF must match the book formula C = [max(2u^theta+2v^theta-u^theta v^theta-2,0)]^{1/theta}
for theta in [0.1, 0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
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
            b = 2.0 * x + 2.0 * y - x * y - 2.0
            ref = max(b, 0.0) ** (1.0 / theta)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# Density c = (1/theta)*P*B^{1/theta-2} with B=2u^theta+2v^theta-u^theta v^theta-2,
# P=(1/theta-1)*Bu*Bv-Xu*Yv*B; DDF is the gradient of the PDF
for theta in [0.1, 0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.5, 0.9)]:
        x, y = u**theta, v**theta
        b = 2.0 * x + 2.0 * y - x * y - 2.0
        assert b > 0.0, (theta, u, v, b)
        xu = theta * u ** (theta - 1.0)
        yv = theta * v ** (theta - 1.0)
        bu = xu * (2.0 - y)
        bv = yv * (2.0 - x)
        p = (1.0 / theta - 1.0) * bu * bv - xu * yv * b
        ref = (1.0 / theta) * p * b ** (1.0 / theta - 2.0)
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 0.0)
        xuu = theta * (theta - 1.0) * u ** (theta - 2.0)
        yvv = theta * (theta - 1.0) * v ** (theta - 2.0)
        buu = xuu * (2.0 - y)
        bvv = yvv * (2.0 - x)
        buv = -xu * yv
        pu = (1.0 / theta - 1.0) * (buu * bv + bu * buv) - xuu * yv * b - xu * yv * bu
        pv = (1.0 / theta - 1.0) * (bvv * bu + bv * buv) - yvv * xu * b - xu * yv * bv
        ddfU = ref * (pu / p + (1.0 / theta - 2.0) * bu / b)
        ddfV = ref * (pv / p + (1.0 / theta - 2.0) * bv / b)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-12, 1e-12)

# In the strictly clipped region the density and its gradient vanish, without
# taking the logarithm of a negative argument
c = otexp.Nelsen5Copula(0.5)
assert c.computePDF([0.01, 0.01]) == 0.0
assert list(c.computeDDF([0.01, 0.01])) == [0.0, 0.0]
ott.assert_almost_equal(c.computePDF([0.8, 0.8]), 0.27786404500042095, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeDDF([0.8, 0.8]), [-0.9462075140626318, -0.9462075140626318], 1e-12, 1e-12
)

# Conditional CDF F(v|u) = u^{theta-1}(2-v^theta)*B^{(1-theta)/theta} and its
# inversion round-trip
for theta in [0.1, 0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    for u in [0.05, 0.5, 0.95]:
        x = u**theta
        for v in [0.05, 0.5, 0.95]:
            y = v**theta
            b = 2.0 * x + 2.0 * y - x * y - 2.0
            ref = (
                u ** (theta - 1.0) * (2.0 - y) * b ** ((1.0 - theta) / theta)
                if b > 0.0
                else 0.0
            )
            ott.assert_almost_equal(c.computeConditionalCDF(v, [u]), ref, 1e-12, 1e-12)
        for p in [0.05, 0.25, 0.5, 0.75, 0.95]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# Kendall tau: base numerical evaluation vs empirical
for theta in [0.1, 0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices are 0
for theta in [0.1, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [0.1, 0.25, 0.5]:
    c = otexp.Nelsen5Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# theta -> 0+ tends to the product copula; the deviation from Pi is O(theta)
c = otexp.Nelsen5Copula(1e-6)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-4, 1e-4)

# nan theta is rejected, not silently accepted
with ott.assert_raises(TypeError):
    otexp.Nelsen5Copula(float("nan"))
with ott.assert_raises(TypeError):
    otexp.Nelsen5Copula(0.5).setTheta(float("nan"))
# theta outside ]0, 1/2] is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen5Copula(0.0)
with ott.assert_raises(TypeError):
    otexp.Nelsen5Copula(0.75)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: its finite-difference estimate straddles the clip curve
# 2u^theta+2v^theta-u^theta v^theta-2=0 where the density jumps from 0 to Infinity
validation.skipDDF()
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Nelsen5Copula()
assert c_def.getTheta() == 0.5
assert c_def == otexp.Nelsen5Copula()
assert not c_def == otexp.Nelsen5Copula(0.25)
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
c_def.setParameter(ot.Point([0.25]))
assert c_def.getTheta() == 0.25

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen5Copula(0.1)
c_cov.getCovariance()
c_cov.setTheta(0.25)
ott.assert_almost_equal(
    c_cov.getCovariance(), otexp.Nelsen5Copula(0.25).getCovariance(), 1e-12, 1e-12
)
