#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 6: C_1=Pi at theta=1, no other theta gives the product copula
ott.assert_almost_equal(otexp.Joe93Copula(1.0).hasIndependentCopula(), 1.0, 0, 0)
for theta in [2.0, 5.0]:
    assert not otexp.Joe93Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Joe93Copula(2.0)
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
# C = 1-[(1-u)^theta+(1-v)^theta-((1-u)(1-v))^theta]^{1/theta}
for theta in [1.0, 2.0, 5.0, 50.0]:
    c = otexp.Joe93Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.05, 0.1),
        (0.0, 0.5),
        (1.0, 0.5),
    ]:
        A = (1.0 - u) ** theta
        B = (1.0 - v) ** theta
        ref = (
            0.0
            if (u <= 0.0 or v <= 0.0)
            else (
                1.0
                if (u >= 1.0 and v >= 1.0)
                else (
                    v
                    if u >= 1.0
                    else u if v >= 1.0 else 1.0 - (A + B - A * B) ** (1.0 / theta)
                )
            )
        )
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)

# PDF must match a finite-difference estimate of the CDF (independent check)
for theta in [1.5, 2.0, 5.0]:
    c = otexp.Joe93Copula(theta)
    h = 1e-5
    for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
        fd = (
            c.computeCDF([u + h, v + h])
            - c.computeCDF([u + h, v - h])
            - c.computeCDF([u - h, v + h])
            + c.computeCDF([u - h, v - h])
        ) / (4.0 * h * h)
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-5, 1e-5)
        hd = 1e-6
        ddfU = (c.computePDF([u + hd, v]) - c.computePDF([u - hd, v])) / (2.0 * hd)
        ddfV = (c.computePDF([u, v + hd]) - c.computePDF([u, v - hd])) / (2.0 * hd)
        ott.assert_almost_equal(c.computeDDF([u, v]), [ddfU, ddfV], 1e-5, 1e-5)
        ott.assert_almost_equal(
            c.computeLogPDF([u, v]), m.log(c.computePDF([u, v])), 1e-12, 1e-12
        )

# Independently checked gradient values from high-precision differentiation
ott.assert_almost_equal(
    otexp.Joe93Copula(2.0).computeDDF([0.3, 0.4]),
    [0.03980277327787432, -0.8512568937822369],
    1e-10,
    1e-10,
)

# Tail dependence: lambdaU = 2-2^{1/theta}, lambdaL = 0
for theta in [2.0, 5.0]:
    c = otexp.Joe93Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1],
        2.0 - 2.0 ** (1.0 / theta),
        1e-6,
        1e-6,
    )
    ott.assert_almost_equal(c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-6, 1e-6)

# Kendall tau: the default numerical value must match the empirical one
for theta in [2.0, 5.0]:
    c = otexp.Joe93Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# theta=1 gives the product copula
c = otexp.Joe93Copula(1.0)
for u, v in [(0.3, 0.4), (0.5, 0.5), (0.9, 0.95)]:
    ott.assert_almost_equal(c.computeCDF([u, v]), u * v, 1e-12, 1e-12)
    ott.assert_almost_equal(c.computeDDF([u, v]), [0.0, 0.0], 1e-12, 1e-12)
sample = c.getSample(1000)
ott.assert_almost_equal(sample.computeKendallTau()[0, 1], 0.0, 0.05, 0.05)

# Quantile round trip on the diagonal:
# C(u,u)=q with u = 1-(1-(1-q)^{theta/2})^{1/theta}
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Joe93Copula(theta)
    for p in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        q = c.computeQuantile(p)
        ott.assert_almost_equal(c.computeCDF(q), p, 1e-9, 1e-9)
        ott.assert_almost_equal(q[0], q[1], 1e-12, 1e-12)
        ott.assert_almost_equal(
            q[0],
            1.0
            - (
                m.exp(theta * m.log1p(-p))
                / (1.0 + m.sqrt(-m.expm1(theta * m.log1p(-p))))
            )
            ** (1.0 / theta),
            1e-12,
            1e-12,
        )

# Conditional CDF/quantile round trip (strict generator, no atom)
for theta in [2.0, 5.0]:
    c = otexp.Joe93Copula(theta)
    for u in [0.0, 0.2, 0.5, 0.8]:
        for p in [0.0, 0.25, 0.5, 0.75, 1.0]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            if 0.0 < p < 1.0:
                ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)
    # As the conditioning coordinate approaches one, the conditional law
    # concentrates at v=1: the CDF vanishes at every interior response
    ott.assert_almost_equal(c.computeConditionalCDF(0.5, [1.0]), 0.0, 0.0, 0.0)
    ott.assert_almost_equal(c.computeConditionalCDF(1.0, [1.0]), 1.0, 0.0, 0.0)

# Large theta: the powers underflow, but the log-domain forms stay exact
c = otexp.Joe93Copula(1100.0)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.49968483381174003, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 549.8463676408977, 1e-9, 1e-6)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]), [549.8463676408977, 549.8463676408977], 1e-9, 1e-6
)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.5, [0.5]), 0.50031516618826, 1e-12, 1e-12
)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [0.5003149676539501, 0.5003149676539501], 1e-12, 1e-12
)

# Small generator values are preserved in both directions
c = otexp.Joe93Copula(50.0)
g = c.computeArchimedeanGenerator(0.6)
ott.assert_almost_equal(g, 1.2676506002282294e-20, 1e-12, 0.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(g), 0.6, 1e-12, 1e-12)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Joe93Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Joe93Copula(2.0).setTheta(bad)
# theta<1 is outside the parameter range
with ott.assert_raises(TypeError):
    otexp.Joe93Copula(0.5)
with ott.assert_raises(TypeError):
    otexp.Joe93Copula(2.0).setTheta(0.5)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: its finite-difference estimate of the DDF straddles the
# support boundary of the copula, where the density jumps from 0 to a positive
# value (same reason as Bingham/MatrixFisher skip it); the DDF is checked above
# against a finite-difference estimate of the CDF at interior points
validation.skipDDF()
validation.run()

# Edge cases: default constructor, equality, boundary values and throws
c_def = otexp.Joe93Copula()
assert c_def.getTheta() == 2.0
assert c_def == otexp.Joe93Copula()
assert not c_def == otexp.Joe93Copula(3.0)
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
c_cov = otexp.Joe93Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Joe93Copula(4.0).getCovariance(), 1e-12, 1e-12)
