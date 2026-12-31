#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1: no theta in the allowed range gives C=uv for this family
for theta in [1.0, 2.0]:
    assert not otexp.Nelsen3Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen3Copula(2.0)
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

# CDF must match the book formula
# C = max((theta^2*u*v-(1-u)(1-v))/(theta^2-(theta-1)^2(1-u)(1-v)),0)
for theta in [1.0, 1.5, 2.0, 5.0]:
    c = otexp.Nelsen3Copula(theta)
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
            num = theta**2 * u * v - (1.0 - u) * (1.0 - v)
            den = theta**2 - (theta - 1.0) ** 2 * (1.0 - u) * (1.0 - v)
            ref = max(num / den, 0.0)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# The density is 2*theta^3*(theta-1)*(1+(theta-1)u)*(1+(theta-1)v)/den^3 on
# the unclipped region, 0 on the clipped one and Infinity on the clip curve
for theta in [1.5, 2.0, 5.0]:
    c = otexp.Nelsen3Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        num = theta**2 * u * v - (1.0 - u) * (1.0 - v)
        den = theta**2 - (theta - 1.0) ** 2 * (1.0 - u) * (1.0 - v)
        ref = (
            0.0
            if num <= 0.0
            else 2.0
            * theta**3
            * (theta - 1.0)
            * (1.0 + (theta - 1.0) * u)
            * (1.0 + (theta - 1.0) * v)
            / den**3
        )
        ddfU = (
            0.0
            if num <= 0.0
            else ref
            * (theta - 1.0)
            * (1.0 / (1.0 + (theta - 1.0) * u) - 3.0 * (theta - 1.0) * (1.0 - v) / den)
        )
        ddfV = (
            0.0
            if num <= 0.0
            else ref
            * (theta - 1.0)
            * (1.0 / (1.0 + (theta - 1.0) * v) - 3.0 * (theta - 1.0) * (1.0 - u) / den)
        )
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-12, 1e-12)
        if num > 0.0:
            ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 0.0)
    # On the clip curve theta^2*u*v=(1-u)(1-v) the PDF follows the Clayton W
    # convention (Infinity)
    u = 0.4
    v = (1.0 - u) / (theta**2 * u + 1.0 - u)
    assert m.isinf(c.computePDF([u, v]))
    assert m.isinf(c.computeDDF([u, v])[0])

# Kendall tau: base numerical evaluation vs empirical
for theta in [1.0, 1.5, 2.0, 5.0]:
    c = otexp.Nelsen3Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )
# W limit: theta=1 gives tau=-1
ott.assert_almost_equal(
    otexp.Nelsen3Copula(1.0).getKendallTau()[0, 1], -1.0, 0.02, 0.02
)
# theta -> +inf converges to uv/(u+v-uv) (the book notes P/(Sigma-P)), whose
# Kendall tau is 1/3
ott.assert_almost_equal(
    otexp.Nelsen3Copula(1e6).getKendallTau()[0, 1], 1.0 / 3.0, 0.02, 0.02
)

# Tail dependence indices are 0
for theta in [1.5, 2.0]:
    c = otexp.Nelsen3Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [1.5, 2.0]:
    c = otexp.Nelsen3Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [1.5, 2.0, 5.0]:
    c = otexp.Nelsen3Copula(theta)
    for p in [0.1, 0.5, 0.9]:
        q = c.computeQuantile(p)
        ott.assert_almost_equal(c.computeCDF(q), p, 1e-9, 1e-9)
        ott.assert_almost_equal(q[0], q[1], 1e-12, 1e-12)

# theta=1 gives the Frechet-Hoeffding lower bound W
c = otexp.Nelsen3Copula(1.0)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), max(u + v - 1.0, 0.0), 1e-12, 1e-12)
assert not c.hasIndependentCopula()

# theta -> +inf gives the limit uv/(u+v-uv)
c = otexp.Nelsen3Copula(1e6)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v / (u + v - u * v), 1e-4, 1e-4)

# Conditional quantile/CDF round trip above the atom
for theta in [1.5, 2.0]:
    c = otexp.Nelsen3Copula(theta)
    for u in [1e-12, 0.0, 0.2, 0.5, 0.8, 1.0, m.nextafter(1.0, 0.0)]:
        v0 = (1.0 - u) / (theta**2 * u + 1.0 - u)
        den = theta**2 - (theta - 1.0) ** 2 * (1.0 - u) * (1.0 - v0)
        atom = (1.0 + (theta**2 - 1.0) * v0) / den
        ott.assert_almost_equal(c.computeConditionalCDF(v0, [u]), atom, 1e-9, 1e-9)
        for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            if p > atom:
                ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)
            else:
                ott.assert_almost_equal(q, v0, 1e-12, 1e-12)

# Upper conditional probability endpoint above the atom returns the upper bound
ott.assert_almost_equal(
    otexp.Nelsen3Copula(1e10).computeConditionalQuantile(1.0, [1e-8]), 1.0, 0.0, 0.0
)

# The pseudo-inverse vanishes beyond phi(0)=1
c = otexp.Nelsen3Copula(2.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(1.0), 0.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(1.5), 0.0, 0.0, 0.0)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen3Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen3Copula(2.0).setTheta(bad)
# theta outside [1, +inf[ is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen3Copula(0.5)
with ott.assert_raises(TypeError):
    otexp.Nelsen3Copula(2.0).setTheta(0.0)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: its finite-difference estimate straddles the clip curve
# theta^2*u*v=(1-u)(1-v) where the density jumps from 0 to the ac branch
validation.skipDDF()
# Skip the conditional check: the conditional CDF has an atom on the curve
# theta^2*u*v=(1-u)(1-v), so CDF(conditionalQuantile(p)) != p for p inside
# the jump, by construction (same reason as MinCopula)
validation.skipConditional()
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Nelsen3Copula()
assert c_def.getTheta() == 2.0
assert c_def == otexp.Nelsen3Copula()
assert not c_def == otexp.Nelsen3Copula(3.0)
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
c_cov = otexp.Nelsen3Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(3.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen3Copula(3.0).getCovariance(), 1e-12, 1e-12)
