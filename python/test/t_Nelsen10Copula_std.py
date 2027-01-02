#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 17: C_{-1}=Pi and C_inf=M: the product copula is attained
# exactly at theta=-1
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    assert c.hasIndependentCopula() == (theta == -1.0)
    assert c.isContinuous()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen10Copula(1.0)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Theta ", copula.getTheta())
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

print("Elliptical distribution= ", copula.isElliptical())
print("Elliptical copula= ", copula.hasEllipticalCopula())
print("Independent copula= ", copula.hasIndependentCopula())
print("Continuous=", copula.isContinuous())

# Test for realization of distribution
oneRealization = copula.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 20000
oneSample = copula.getSample(size)
print("oneSample=", repr(oneSample[:2]))
assert oneSample.getMin()[0] >= 0.0 and oneSample.getMax()[0] <= 1.0
assert oneSample.getMin()[1] >= 0.0 and oneSample.getMax()[1] <= 1.0


def A(theta, t):
    return (1.0 + t) ** (-theta) - 1.0


# CDF must match the book formula:
# C=(1+x)^{-1/theta}-1 with x=A(u)*A(v)/(2^{-theta}-1)
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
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
            A1 = 2.0 ** (-theta) - 1.0
            ref = (1.0 + A(theta, u) * A(theta, v) / A1) ** (-1.0 / theta) - 1.0
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -theta / ((1.0 + t) * ((1.0 + t) ** theta - 1.0))


def dphi2(theta, t):
    B = (1.0 + t) ** theta - 1.0
    return theta * (theta + (theta + 1.0) * B) / ((1.0 + t) ** 2 * B * B)


def dphi3(theta, t):
    B = (1.0 + t) ** theta - 1.0
    coef = (
        2.0 * theta**2
        + 3.0 * theta * (theta + 1.0) * B
        + B * B * (theta**2 + 3.0 * theta + 2.0)
    )
    return -theta * coef / ((1.0 + t) ** 3 * B * B * B)


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        s = c.computeArchimedeanGenerator(u) + c.computeArchimedeanGenerator(v)
        psi = c.computeInverseArchimedeanGenerator(s)
        P = dphi1(theta, psi)
        Q = dphi2(theta, psi)
        R = dphi3(theta, psi)
        pu = dphi1(theta, u)
        pv = dphi1(theta, v)
        ref = -Q * pu * pv / P**3
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-12, 1e-12)
        if ref > 0.0:
            ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-12, 1e-12)
        h = 1e-4
        fd = (
            c.computeCDF([u + h, v + h])
            - c.computeCDF([u - h, v + h])
            - c.computeCDF([u + h, v - h])
            + c.computeCDF([u - h, v - h])
        ) / (4.0 * h * h)
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-6, 1e-6)
        psu = pu / P
        psv = pv / P
        refU = (
            -R * psu * pu * pv / P**3
            - Q * dphi2(theta, u) * pv / P**3
            + 3.0 * Q * Q * psu * pu * pv / P**4
        )
        refV = (
            -R * psv * pu * pv / P**3
            - Q * dphi2(theta, v) * pu / P**3
            + 3.0 * Q * Q * psv * pu * pv / P**4
        )
        ott.assert_almost_equal(c.computeDDF([u, v]), [refU, refV], 1e-12, 1e-12)

# Large theta: the powers close to 1 must be combined in log space
c = otexp.Nelsen10Copula(100.0)
ott.assert_almost_equal(c.computeCDF([0.9, 0.9]), 0.8869316815129444, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.9, 0.9]), 13.276555747033735, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeDDF([0.9, 0.9]), [-1.4087829720111604, -1.4087829720111604], 1e-10, 1e-10
)
ott.assert_almost_equal(c.computeConditionalCDF(0.9, [0.9]), 0.4980352850481325, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [0.5104333250850733, 0.5104333250850733], 1e-12, 1e-12
)

# Large theta above the exp(-z) underflow threshold: log-space evaluation
c = otexp.Nelsen10Copula(400.0)
ott.assert_almost_equal(c.computePDF([0.9, 0.9]), 52.6718055479, 1e-9, 1e-9)
c = otexp.Nelsen10Copula(1200.0)
ott.assert_almost_equal(c.computeCDF([0.9, 0.9]), 0.8989028338686234, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.9, [0.9]), 0.4997112720706746, 1e-12, 1e-12
)
ott.assert_almost_equal(
    c.computeDDF([0.9, 0.9]),
    [-41.561858564935577, -41.561858564935577],
    1e-8,
    1e-8,
)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(0.0), 1.0, 0.0, 0.0)
c = otexp.Nelsen10Copula(2000.0)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [0.500519950480768, 0.500519950480768], 1e-12, 1e-12
)

# Small theta: the O(theta) corrections in the quantile and inverse generator
# must survive, and a coordinate close to zero must keep the CDF bound
for theta in [1e-16, 1e-20]:
    c = otexp.Nelsen10Copula(theta)
    ott.assert_almost_equal(
        c.computeQuantile(0.5),
        [0.6991678951780038, 0.6991678951780038],
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        c.computeInverseArchimedeanGenerator(1.0),
        0.2904546490875855,
        1e-12,
        1e-12,
    )
c = otexp.Nelsen10Copula(1.0)
ott.assert_almost_equal(
    c.computeCDF([1e-20, 0.5]), 6.666666666666667e-21, 1e-12, 0.0
)
ott.assert_almost_equal(
    c.computePDF([1e-20, 0.5]), 0.8888888888888889, 1e-10, 1e-12
)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.5, [1e-20]), 2.0 / 3.0, 1e-12, 1e-12
)

# Kendall tau: base numerical evaluation vs empirical
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=lambda_L=0
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [-3.0, -1.0, 1.0, 2.0]:
    c = otexp.Nelsen10Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf"), float("-inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen10Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen10Copula(2.0).setTheta(bad)
# theta=0 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen10Copula(0.0)

# Extreme parameters: underflowed CDF must not leak NaN into PDF/DDF
c = otexp.Nelsen10Copula(-1500.0)
assert c.computeCDF([0.1, 0.1]) == 0.0
assert c.computePDF([0.1, 0.1]) == 0.0
ott.assert_almost_equal(c.computeDDF([0.1, 0.1]), [0.0, 0.0], 0.0, 0.0)
# Large theta: cancel the O(theta) terms before forming the density
c = otexp.Nelsen10Copula(1e16)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 5.0e15 / 3.0, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]), [-5.0e15 / 9.0, -5.0e15 / 9.0], 1e-12, 1e-12
)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12)

validation = ott.DistributionValidation(copula)
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen10Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen10Copula(4.0).getCovariance(), 1e-12, 1e-12)
