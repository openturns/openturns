#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 22: theta in ]0, 1]; C_0=Pi is a limiting case only, no theta
# gives C=uv
for theta in [0.2, 0.5, 1.0]:
    c = otexp.Nelsen15Copula(theta)
    assert not c.hasIndependentCopula()
    # The generator is non-strict but phi'(0+)=-inf, so the copula is
    # absolutely continuous (Nelsen's Example 4.6(a))
    assert c.isContinuous()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen15Copula(0.5)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Theta ", copula.getTheta())
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

print("Elliptical distribution= ", copula.isElliptical())
print("Elliptical copula= ", copula.hasEllipticalCopula())
print("Independent copula= ", copula.hasIndependentCopula())
# the generator complement survives tiny thetas
assert otexp.Nelsen15Copula(1e-20).computeArchimedeanGenerator(0.5) > 0.0
assert (
    otexp.Nelsen15Copula(0.5).computeArchimedeanGeneratorSecondDerivative(1.0) == 0.25
)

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

# CDF must match the corrected formula: on the support
# (1-u^theta)^2+(1-v^theta)^2<=1,
# C=[1-(1-u^theta)*sqrt(1-(1-v^theta)^2)-(1-v^theta)*sqrt(1-(1-u^theta)^2)]^{1/theta}
# and 0 outside
for theta in [0.2, 0.5, 1.0]:
    c = otexp.Nelsen15Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.05, 0.1),
        (0.1, 0.1),
        (0.0, 0.5),
        (1.0, 0.5),
        (1.0, 1.0),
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
            a = 1.0 - u**theta
            b = 1.0 - v**theta
            if a * a + b * b > 1.0:
                ref = 0.0
            else:
                ref = (1.0 - a * m.sqrt(1.0 - b * b) - b * m.sqrt(1.0 - a * a)) ** (
                    1.0 / theta
                )
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -theta * t ** (theta / 2.0 - 1.0) / m.sqrt(2.0 - t**theta)


def dphi2(theta, t):
    x = t**theta
    return theta * t ** (theta / 2.0 - 2.0) * (2.0 - theta - x) / (2.0 - x) ** 1.5


# Density reference via c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with
# psi=C(u,v), plus an independent finite-difference check against the CDF
for theta in [0.2, 0.5, 1.0]:
    c = otexp.Nelsen15Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05), (0.1, 0.1)]:
        cVal = c.computeCDF([u, v])
        if cVal <= 0.0:
            # Outside the support the density vanishes
            assert c.computePDF([u, v]) == 0.0
            continue
        P = dphi1(theta, cVal)
        Q = dphi2(theta, cVal)
        pu = dphi1(theta, u)
        pv = dphi1(theta, v)
        ref = -Q * pu * pv / P**3
        ott.assert_almost_equal(c.computePDF([u, v]), ref, 1e-10, 1e-10)
        if ref > 0.0:
            ott.assert_almost_equal(c.computeLogPDF([u, v]), m.log(ref), 1e-10, 1e-10)
        h = 1e-5
        fd = (
            c.computeCDF([u + h, v + h])
            - c.computeCDF([u - h, v + h])
            - c.computeCDF([u + h, v - h])
            + c.computeCDF([u - h, v - h])
        ) / (4.0 * h * h)
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-6, 1e-6)

# DDF is the gradient of the PDF: checked against a central finite difference
# of the PDF, away from the support boundary
for theta in [0.5, 1.0]:
    c = otexp.Nelsen15Copula(theta)
    for u, v in [(0.5, 0.5), (0.6, 0.4)]:
        h = 1e-6
        ddf = c.computeDDF([u, v])
        refU = (c.computePDF([u + h, v]) - c.computePDF([u - h, v])) / (2.0 * h)
        refV = (c.computePDF([u, v + h]) - c.computePDF([u, v - h])) / (2.0 * h)
        ott.assert_almost_equal(ddf[0], refU, 1e-4, 1e-4)
        ott.assert_almost_equal(ddf[1], refV, 1e-4, 1e-4)

# Conditional CDF: F(v|u)=phi'(u)/phi'(C(u,v))
for theta in [0.5, 1.0]:
    c = otexp.Nelsen15Copula(theta)
    for u, v in [(0.5, 0.4), (0.9, 0.95)]:
        cVal = c.computeCDF([u, v])
        ref = dphi1(theta, u) / dphi1(theta, cVal) if cVal > 0.0 else 0.0
        ott.assert_almost_equal(c.computeConditionalCDF(v, [u]), ref, 1e-10, 1e-10)

# Kendall tau and Spearman rho: reference values of the analysis report,
# computed by adaptive quadrature
tauRef = {0.2: -0.0934471023, 0.5: -0.2258943903, 1.0: -0.4674011003}
rhoRef = {0.2: -0.1396780085, 0.5: -0.3323384297, 1.0: -0.6438055098}
for theta, tau in tauRef.items():
    c = otexp.Nelsen15Copula(theta)
    ott.assert_almost_equal(c.getKendallTau()[0, 1], tau, 1e-6, 1e-6)
    ott.assert_almost_equal(c.getSpearmanCorrelation()[0, 1], rhoRef[theta], 1e-6, 1e-6)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen15Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen15Copula(0.5).setTheta(bad)
# theta outside ]0, 1] is rejected
for bad in [0.0, -0.5, 1.5]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen15Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen15Copula(0.5).setTheta(bad)

# Small theta: expm1 keeps the independence limit u*v
c = otexp.Nelsen15Copula(1e-20)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.25, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 1.0, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12)

validation = ott.DistributionValidation(copula)
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen15Copula(0.5)
c_cov.getCovariance()
c_cov.setTheta(1.0)
ott.assert_almost_equal(
    c_cov.getCovariance(), otexp.Nelsen15Copula(1.0).getCovariance(), 1e-12, 1e-12
)
