#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 18: only the limit theta->+infinity gives M; no theta gives C=uv
for theta in [2.0, 5.0]:
    assert not otexp.Nelsen11Copula(theta).hasIndependentCopula()
    assert not otexp.Nelsen11Copula(theta).isContinuous()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen11Copula(3.0)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Theta ", copula.getTheta())
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

print("Elliptical distribution= ", copula.isElliptical())
print("Elliptical copula= ", copula.hasEllipticalCopula())
print("Independent copula= ", copula.hasIndependentCopula())
# the conditioning endpoint u=1 carries no mass below q<1
assert otexp.Nelsen11Copula(2.0).computeConditionalCDF(0.5, [1.0]) == 0.0
assert otexp.Nelsen11Copula(2.0).computeConditionalCDF(1.0, [1.0]) == 1.0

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

# CDF must match the book formula: C=max(1+theta/log(S),0),
# S=exp(theta/(u-1))+exp(theta/(v-1))
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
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
            S = m.exp(theta / (u - 1.0)) + m.exp(theta / (v - 1.0))
            ref = max(1.0 + theta / m.log(S), 0.0)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -theta * m.exp(theta / (t - 1.0)) / (t - 1.0) ** 2


def dphi2(theta, t):
    return theta * (2.0 * t + theta - 2.0) * m.exp(theta / (t - 1.0)) / (t - 1.0) ** 4


def dphi3(theta, t):
    d = t - 1.0
    return -theta * (theta**2 + 6.0 * theta * d + 6.0 * d**2) * m.exp(theta / d) / d**6


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        s = c.computeArchimedeanGenerator(u) + c.computeArchimedeanGenerator(v)
        if s >= m.exp(-theta):
            # outside the clip curve S=exp(-theta): the density vanishes
            assert c.computePDF([u, v]) == 0.0
            assert c.computeDDF([u, v]) == ot.Point(2, 0.0)
            continue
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

# Large theta: the clip curve must not swallow the whole square
c = otexp.Nelsen11Copula(30.0)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 29.669872425430626, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [59.69378912008058, 59.69378912008058],
    1e-12,
    1e-12,
)

# Near the upper corner the exponential sum underflows: the log-space
# representation must preserve CDF <= min(u, v) and the conditional CDF
c = otexp.Nelsen11Copula(2.0)
ott.assert_almost_equal(c.computeCDF([0.999, 0.999]), 0.9989996533062548, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.999, [0.999]), 0.5003467538433974, 1e-12, 1e-12
)

# Boundary of the exact atom: when the computed sum equals exp(-theta) the
# right-continuous conditional CDF includes the atom mass
c = otexp.Nelsen11Copula(2.0)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.06777875720669034, [0.5]),
    0.5413411329464508,
    1e-12,
    1e-12,
)

# Kendall tau: closed form 1-4/(3*theta) vs empirical (the base numerical
# evaluation is wrong here because of the clip region and the singular curve)
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], 1.0 - 4.0 / (3.0 * theta), 1e-12, 1e-12
    )
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=1, lambda_L=0
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 1.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [2.0, 5.0]:
    c = otexp.Nelsen11Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen11Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen11Copula(3.0).setTheta(bad)
# theta below 2 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen11Copula(1.0)

# Huge theta: normalized exponents keep the CDF, PDF and conditional defined
c = otexp.Nelsen11Copula(1e308)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 1e308, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12)

# Generator endpoints and the pseudo-inverse cutoff at phi(0)=exp(-theta)
c = otexp.Nelsen11Copula(2.0)
ott.assert_almost_equal(c.computeArchimedeanGenerator(1.0), 0.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeArchimedeanGeneratorDerivative(1.0), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    c.computeArchimedeanGeneratorSecondDerivative(1.0), 0.0, 0.0, 0.0
)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(0.2), 0.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(1.0), 0.0, 0.0, 0.0)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: the family has a singular component on the clip curve
# S=exp(-theta); samples drawn near that curve see a jump of the PDF, so the
# finite-difference estimate of the DDF there is meaningless
validation.skipDDF()
# Skip the conditional check: the conditional CDF has an atom on the clip curve,
# so CDF(conditionalQuantile(p)) != p for p inside the jump, by construction
# (same reason as MinCopula)
validation.skipConditional()
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen11Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(
    c_cov.getCovariance(), otexp.Nelsen11Copula(4.0).getCovariance(), 1e-12, 1e-12
)
