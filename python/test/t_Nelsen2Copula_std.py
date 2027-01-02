#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 7: C_1=Pi at theta=1, no other theta gives the product copula
ott.assert_almost_equal(otexp.Nelsen2Copula(1.0).hasIndependentCopula(), 1.0, 0, 0)
for theta in [0.1, 0.5]:
    assert not otexp.Nelsen2Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen2Copula(0.5)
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

# CDF must match the book formula C = max(theta*u*v+(1-theta)(u+v-1),0)
for theta in [1e-6, 0.1, 0.5, 1.0]:
    c = otexp.Nelsen2Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.05, 0.1),
        (0.0, 0.5),
        (1.0, 0.5),
    ]:
        ref = (
            0.0
            if (u <= 0.0 or v <= 0.0)
            else (
                1.0
                if (u >= 1.0 and v >= 1.0)
                else (
                    v
                    if u >= 1.0
                    else (
                        u
                        if v >= 1.0
                        else max(theta * u * v + (1.0 - theta) * (u + v - 1.0), 0.0)
                    )
                )
            )
        )
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# The density is the constant theta on the unclipped region, 0 on the clipped one
for theta in [0.1, 0.5]:
    c = otexp.Nelsen2Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        unclipped = theta * u * v + (1.0 - theta) * (u + v - 1.0) > 0.0
        ott.assert_almost_equal(
            c.computePDF([u, v]), theta if unclipped else 0.0, 1e-12, 1e-12
        )
        ott.assert_almost_equal(c.computeDDF([u, v]), [0.0, 0.0], 1e-12, 1e-12)
        if unclipped:
            ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(theta), 1e-12, 0.0)

# Kendall tau: closed form vs empirical, and the small-theta series branch
for theta in [0.5, 0.01, 1e-5]:
    c = otexp.Nelsen2Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )
# W limit: theta -> 0 gives tau=-1
ott.assert_almost_equal(
    otexp.Nelsen2Copula(1e-9).getKendallTau()[0, 1], -1.0, 1e-6, 1e-6
)
# P limit: theta=1 gives tau=0
ott.assert_almost_equal(
    otexp.Nelsen2Copula(1.0).getKendallTau()[0, 1], 0.0, 1e-12, 1e-12
)

# Tail dependence indices are 0
for theta in [0.5, 0.9]:
    c = otexp.Nelsen2Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5]:
    c = otexp.Nelsen2Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [1e-8, 0.5, 0.9]:
    c = otexp.Nelsen2Copula(theta)
    for p in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        q = c.computeQuantile(p)
        ott.assert_almost_equal(c.computeCDF(q), p, 1e-9, 1e-9)
        ott.assert_almost_equal(q[0], q[1], 1e-12, 1e-12)

# theta=1 gives the product copula
c = otexp.Nelsen2Copula(1.0)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-12, 1e-12)
assert c.hasIndependentCopula()

# Conditional quantile/CDF round trip above the atom
for theta in [0.5]:
    c = otexp.Nelsen2Copula(theta)
    for u in [0.0, 0.2, 0.5, 0.8, 1.0]:
        v0 = (1.0 - theta) * (1.0 - u) / (1.0 - theta * (1.0 - u))
        atom = theta * v0 + 1.0 - theta
        for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            if p > atom:
                ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# The conditional CDF atom at the support boundary includes v=0 when u=1
c = otexp.Nelsen2Copula(0.5)
ott.assert_almost_equal(c.computeConditionalCDF(0.0, [1.0]), 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(-1.0, [1.0]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    c.computeConditionalCDF(float("nan"), [1.0]), 0.0, 0.0, 0.0
)

# Generator and pseudo-inverse: the finite endpoint clips values past phi(0),
# and the theta=1 branch preserves small representable arguments
c = otexp.Nelsen2Copula(0.5)
phi0 = -m.log(1.0 - 0.5)
t_past_endpoint = 2.0 * c.computeArchimedeanGenerator(0.1)
assert t_past_endpoint > phi0
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(phi0), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    c.computeInverseArchimedeanGenerator(t_past_endpoint), 0.0, 0.0, 0.0
)
ott.assert_almost_equal(c.computeCDF([0.1, 0.1]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    c.computeInverseArchimedeanGenerator(c.computeArchimedeanGenerator(0.3)),
    0.3,
    1e-12,
    1e-12,
)
c = otexp.Nelsen2Copula(1.0)
ott.assert_almost_equal(
    c.computeArchimedeanGenerator(1e-20), -m.log(1e-20), 1e-12, 1e-12
)
ott.assert_almost_equal(
    c.computeInverseArchimedeanGenerator(50.0), m.exp(-50.0), 1e-12, 0.0
)
ott.assert_almost_equal(
    c.computeArchimedeanGeneratorDerivative(1e-20), -1e20, 1e-12, 0.0
)
ott.assert_almost_equal(
    c.computeArchimedeanGeneratorSecondDerivative(1e-20), 1e40, 1e-12, 0.0
)
# Small positive theta retains the O(theta) generator increment
c = otexp.Nelsen2Copula(1e-20)
phi = c.computeArchimedeanGenerator(0.5)
ott.assert_almost_equal(phi, 5e-21, 1e-12, 0.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(phi), 0.5, 1e-12, 1e-12)

# nan theta is rejected, not silently accepted
with ott.assert_raises(TypeError):
    otexp.Nelsen2Copula(float("nan"))
with ott.assert_raises(TypeError):
    otexp.Nelsen2Copula(0.5).setTheta(float("nan"))
# theta outside ]0, 1] is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen2Copula(0.0)
with ott.assert_raises(TypeError):
    otexp.Nelsen2Copula(1.5)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: its finite-difference estimate straddles the clip curve
# theta*u*v+(1-theta)(u+v-1)=0 where the density jumps from 0 to theta
validation.skipDDF()
# Skip the conditional check: the conditional CDF has an atom on the curve
# theta*u*v+(1-theta)(u+v-1)=0, so CDF(conditionalQuantile(p)) != p for p
# inside the jump, by construction (same reason as MinCopula)
validation.skipConditional()
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Nelsen2Copula()
assert c_def.getTheta() == 0.5
assert c_def == otexp.Nelsen2Copula()
assert not c_def == otexp.Nelsen2Copula(1.0)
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
c_cov = otexp.Nelsen2Copula(0.25)
c_cov.getCovariance()
c_cov.setTheta(0.75)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen2Copula(0.75).getCovariance(), 1e-12, 1e-12)
