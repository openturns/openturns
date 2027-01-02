#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 16: C_0=W and C_inf=Pi/(Sigma-Pi); no theta gives C=uv
for theta in [0.5, 1.0, 2.0]:
    assert not otexp.Nelsen9Copula(theta).hasIndependentCopula()
    assert otexp.Nelsen9Copula(theta).isContinuous()
assert not otexp.Nelsen9Copula(0.0).isContinuous()
ott.assert_almost_equal(
    otexp.Nelsen9Copula(0.0).getKendallTau()[0, 1], -1.0, 1e-12, 1e-12
)

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen9Copula(2.0)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Theta ", copula.getTheta())
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

print("Elliptical distribution= ", copula.isElliptical())
print("Elliptical copula= ", copula.hasEllipticalCopula())
print("Independent copula= ", copula.hasIndependentCopula())
# tau stays finite at the smallest normal theta
assert otexp.Nelsen9Copula(1e-310).getKendallTau()[0, 1] == -1.0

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

# CDF must match the book formula C=(S+sqrt(S^2+4*theta))/2,
# S=u+v-1-theta*(1/u+1/v-1)
for theta in [0.5, 1.0, 2.0, 5.0]:
    c = otexp.Nelsen9Copula(theta)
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
            S = u + v - 1.0 - theta * (1.0 / u + 1.0 / v - 1.0)
            ref = 0.5 * (S + m.sqrt(S * S + 4.0 * theta))
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -(t * t + theta) / (t * t)


def dphi2(theta, t):
    return 2.0 * theta / t**3


def dphi3(theta, t):
    return -6.0 * theta / t**4


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF; DDF is the gradient of the PDF
for theta in [0.5, 1.0, 2.0, 5.0]:
    c = otexp.Nelsen9Copula(theta)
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
        h = 1e-5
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

# Kendall tau: closed form vs empirical for theta>0
for theta in [0.5, 1.0, 2.0, 5.0]:
    c = otexp.Nelsen9Copula(theta)
    expr = (
        4.0 * theta
        - 4.0 * theta * m.log1p(1.0 / theta)
        - 4.0 * m.sqrt(theta) * (theta - 1.0) * m.atan(1.0 / m.sqrt(theta))
        - 1.0
    )
    ott.assert_almost_equal(c.getKendallTau()[0, 1], expr, 1e-12, 1e-12)
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen9Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=0, lambda_L=1/2 for theta>0 and 0 at theta=0
ott.assert_almost_equal(
    otexp.Nelsen9Copula(0.0).computeLowerTailDependenceMatrix()[0, 1],
    0.0,
    1e-12,
    1e-12,
)
for theta in [0.5, 1.0, 2.0]:
    c = otexp.Nelsen9Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1],
        0.5,
        1e-12,
        1e-12,
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5, 1.0, 2.0]:
    c = otexp.Nelsen9Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [0.5, 1.0, 2.0, 5.0]:
    c = otexp.Nelsen9Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# Tiny theta: the inverse generator keeps 1 at s=0 and 0.5 at the midpoint
c = otexp.Nelsen9Copula(1e-20)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(0.0), 1.0, 0.0, 0.0)
s = c.computeArchimedeanGenerator(0.7) + c.computeArchimedeanGenerator(0.8)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(s), 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.7, 0.8]), 1.6e-19, 1e-8, 0.0)

# Conditioning at u=0 with positive theta gives the positive-u limit 1
for theta in [1.0, 2.0]:
    c = otexp.Nelsen9Copula(theta)
    ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.0]), 1.0, 0.0, 0.0)

# Huge finite theta: the scaled inverse generator must not overflow to NaN
c = otexp.Nelsen9Copula(1e308)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(0.0), 1.0, 1e-12, 1e-12)
# The infinite inverse-generator argument is outside phi([0,1]) and maps to 0
for theta in [1.0, 1e308]:
    c = otexp.Nelsen9Copula(theta)
    ott.assert_almost_equal(
        c.computeInverseArchimedeanGenerator(float("inf")), 0.0, 0.0, 0.0
    )

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen9Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen9Copula(2.0).setTheta(bad)
# negative theta is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen9Copula(-1.0)

validation = ott.DistributionValidation(copula)
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen9Copula(1.0)
c_cov.getCovariance()
c_cov.setTheta(2.0)
ott.assert_almost_equal(
    c_cov.getCovariance(), otexp.Nelsen9Copula(2.0).getCovariance(), 1e-12, 1e-12
)
