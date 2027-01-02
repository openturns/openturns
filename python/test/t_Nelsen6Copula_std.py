#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 12: C_1=Pi/(Sigma-Pi) and C_inf=M; no theta gives C=uv
for theta in [1.0, 2.0, 5.0]:
    assert not otexp.Nelsen6Copula(theta).hasIndependentCopula()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen6Copula(2.0)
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

# CDF must match the book formula C=[1+[(u^-1-1)^theta+(v^-1-1)^theta]^{1/theta}]^-1
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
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
            a, b = 1.0 / u - 1.0, 1.0 / v - 1.0
            ref = 1.0 / (1.0 + (a**theta + b**theta) ** (1.0 / theta))
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def density(theta, u, v):
    # c = -phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3, the generic Archimedean
    # density formula, with psi=phi^{-1}(phi(u)+phi(v))
    def phi1(t):
        return -theta * t ** (-theta - 1.0) * (1.0 - t) ** (theta - 1.0)

    def phi2(t):
        return (
            -theta
            * t ** (-theta - 2.0)
            * (1.0 - t) ** (theta - 2.0)
            * (2.0 * t - theta - 1.0)
        )

    s = (1.0 / u - 1.0) ** theta + (1.0 / v - 1.0) ** theta
    psi = 1.0 / (1.0 + s ** (1.0 / theta))
    return -phi2(psi) * phi1(u) * phi1(v) / phi1(psi) ** 3


# Density reference vs computePDF, and an independent finite-difference check of
# computePDF against computeCDF; DDF is the gradient of the PDF
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        ref = density(theta, u, v)
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 0.0)
        h = 1e-5
        fd = (
            c.computeCDF([u + h, v + h])
            - c.computeCDF([u - h, v + h])
            - c.computeCDF([u + h, v - h])
            + c.computeCDF([u - h, v - h])
        ) / (4.0 * h * h)
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-6, 1e-6)

# DDF gradient reference, from phi, phi', phi'' and phi''' of phi(t)=(t^-1-1)^theta
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:

        def phi1(t):
            return -theta * t ** (-theta - 1.0) * (1.0 - t) ** (theta - 1.0)

        def phi2(t):
            return (
                -theta
                * t ** (-theta - 2.0)
                * (1.0 - t) ** (theta - 2.0)
                * (2.0 * t - theta - 1.0)
            )

        def phi3(t):
            return (
                -theta
                * t ** (-theta - 3.0)
                * (1.0 - t) ** (theta - 3.0)
                * (
                    6.0 * t * t
                    - 6.0 * t * theta
                    - 6.0 * t
                    + theta**2
                    + 3.0 * theta
                    + 2.0
                )
            )

        s = c.computeArchimedeanGenerator(u) + c.computeArchimedeanGenerator(v)
        psi = c.computeInverseArchimedeanGenerator(s)
        P = phi1(psi)
        Q = phi2(psi)
        R = phi3(psi)
        pu = phi1(u)
        pv = phi1(v)
        psu = pu / P
        psv = pv / P
        refU = (
            -R * psu * pu * pv / P**3
            - Q * phi2(u) * pv / P**3
            + 3.0 * Q * Q * psu * pu * pv / P**4
        )
        refV = (
            -R * psv * pu * pv / P**3
            - Q * phi2(v) * pu / P**3
            + 3.0 * Q * Q * psv * pu * pv / P**4
        )
        ott.assert_almost_equal(c.computeDDF([u, v]), [refU, refV], 1e-12, 1e-12)

# Conditional CDF F(v|u)=v^{theta+1}(1-u)^{theta-1}W0^{(1-theta)/theta}/(uv+W)^2
# and its inversion round-trip
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    for u in [0.05, 0.5, 0.95]:
        for v in [0.05, 0.5, 0.95]:
            a, b = 1.0 / u - 1.0, 1.0 / v - 1.0
            w0 = u**theta * (1.0 - v) ** theta + v**theta * (1.0 - u) ** theta
            w = w0 ** (1.0 / theta)
            ref = (
                v ** (theta + 1.0)
                * (1.0 - u) ** (theta - 1.0)
                * w0 ** ((1.0 - theta) / theta)
                / (u * v + w) ** 2
            )
            ott.assert_almost_equal(c.computeConditionalCDF(v, [u]), ref, 1e-12, 1e-12)
        for p in [0.05, 0.25, 0.5, 0.75, 0.95]:
            q = c.computeConditionalQuantile(p, [u])
            assert 0.0 <= q <= 1.0 and m.isfinite(q)
            ott.assert_almost_equal(c.computeConditionalCDF(q, [u]), p, 1e-9, 1e-9)

# Kendall tau: base numerical evaluation vs empirical
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=2-2^{1/theta}, lambda_L=2^(-1/theta)
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1],
        2.0 - 2.0 ** (1.0 / theta),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1],
        2.0 ** (-1.0 / theta),
        1e-12,
        1e-12,
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen6Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# Conditioning endpoint at theta=1: zero coefficient must not give NaN
c = otexp.Nelsen6Copula(1.0)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [1.0]), 0.25, 1e-12, 1e-12)
# Tiny coordinates at theta=1 must not underflow both squares to 0/0
ott.assert_almost_equal(
    c.computeConditionalCDF(1e-200, [1e-200]), 0.25, 1e-12, 1e-12
)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen6Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen6Copula(2.0).setTheta(bad)
# theta below 1 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen6Copula(0.5)

validation = ott.DistributionValidation(copula)
validation.run()

# Large theta: the logarithmic sampler must not create endpoint atoms
c = otexp.Nelsen6Copula(500.0)
ot.RandomGenerator.SetSeed(42)
sample = c.getSample(5000)
assert sample.getMin()[0] > 0.0 and sample.getMax()[0] < 1.0
assert sample.getMin()[1] > 0.0 and sample.getMax()[1] < 1.0
ott.assert_almost_equal(sample.computeMean(), [0.5, 0.5], 0.02, 0.02)

# Very large finite theta: the scaled quadratic must not overflow and the
# sample approaches the Frechet-Hoeffding upper bound C=M
c = otexp.Nelsen6Copula(1e155)
ot.RandomGenerator.SetSeed(43)
sample = c.getSample(1000)
assert sample.getMin()[0] > 0.0 and sample.getMax()[0] < 1.0
assert sample.getMin()[1] > 0.0 and sample.getMax()[1] < 1.0
ott.assert_almost_equal(sample.computeMean(), [0.5, 0.5], 0.05, 0.05)
for point in sample:
    ott.assert_almost_equal(point[0], point[1], 1e-12, 0.0)

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen6Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen6Copula(4.0).getCovariance(), 1e-12, 1e-12)
