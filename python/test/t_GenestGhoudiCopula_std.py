#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 15: C_1=W and C_inf=M; no theta gives C=uv
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    assert not c.hasIndependentCopula()
    assert c.isContinuous() == (theta > 1.0)

# Instantiate one distribution object
dim = 2
copula = otexp.GenestGhoudiCopula(2.0)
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

# CDF must match the book formula
# C={max(1-[(1-u^{1/theta})^theta+(1-v^{1/theta})^theta]^{1/theta},0)}^theta
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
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
            x, y = 1.0 - u ** (1.0 / theta), 1.0 - v ** (1.0 / theta)
            ref = max(1.0 - (x**theta + y**theta) ** (1.0 / theta), 0.0) ** theta
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -((1.0 - t ** (1.0 / theta)) ** (theta - 1.0)) / t ** ((theta - 1.0) / theta)


def dphi2(theta, t):
    x = 1.0 - t ** (1.0 / theta)
    return ((theta - 1.0) / theta) * x ** (theta - 2.0) * t ** (1.0 / theta - 2.0)


def dphi3(theta, t):
    x = 1.0 - t ** (1.0 / theta)
    coef = (
        (theta - 1.0)
        * ((theta + 1.0) * t ** (1.0 / theta) - (2.0 * theta - 1.0))
        / theta**2
    )
    return coef * x ** (theta - 3.0) * t ** ((1.0 - 3.0 * theta) / theta)


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        s = c.computeArchimedeanGenerator(u) + c.computeArchimedeanGenerator(v)
        psi = c.computeInverseArchimedeanGenerator(s)
        if psi <= 0.0:
            # S>1: outside the clip curve, the density and its gradient vanish
            assert c.computePDF([u, v]) == 0.0
            assert c.computeDDF([u, v]) == ot.Point(2, 0.0)
            continue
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

# Large theta: the generator sum underflows in double precision, so the CDF,
# density, gradient and conditional CDF require the log-space representation
c = otexp.GenestGhoudiCopula(100.0)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.4975867999938723, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 71.81831111373887, 1e-9, 1e-9)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [31.927907502888463, 31.927907502888463],
    1e-9,
    1e-9,
)
c = otexp.GenestGhoudiCopula(200.0)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.49879614057286353, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 143.9523226837665, 1e-9, 1e-9)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.5, [0.5]), 0.5005338682839914, 1e-12, 1e-12
)

# Kendall tau: closed form (theta-2)/theta vs empirical for theta>1
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], (2.0 * theta - 3.0) / (2.0 * theta - 1.0), 1e-12, 1e-12
    )
for theta in [2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=2-2^{1/theta}, lambda_L=0
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1],
        2.0 - 2.0 ** (1.0 / theta),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [1.0, 2.0, 5.0]:
    c = otexp.GenestGhoudiCopula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# Small argument: log(t) must not be formed through t-1
c = otexp.GenestGhoudiCopula(50.0)
ott.assert_almost_equal(
    c.computeArchimedeanGenerator(1e-20), 9.461466868054800e-12, 1e-10, 0.0
)
ott.assert_almost_equal(c.computePDF([1e-20, 0.5]), 3.264826322419626e-80, 1e-10, 0.0)
ott.assert_almost_equal(
    c.computeQuantile(1e-20),
    [2.801195183690555e-20, 2.801195183690555e-20],
    1e-10,
    0.0,
)

# Huge theta: the median must retain the O(1/theta) quantile correction
c = otexp.GenestGhoudiCopula(1e16)
ott.assert_almost_equal(c.computeQuantile(0.5), [0.5, 0.5], 1e-12, 1e-12)

# Near-clip regular point at theta=2 must not be snapped to infinity
c = otexp.GenestGhoudiCopula(2.0)
ott.assert_almost_equal(
    c.computePDF([0.085786437626914999, 0.085786437626914999]),
    2.91421356237,
    1e-10,
    1e-10,
)

# Theta=1 is countermonotonic: conditional CDF includes the atom at v=1-u
c = otexp.GenestGhoudiCopula(1.0)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 1.0, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(0.499, [0.5]), 0.0, 1e-12, 1e-12)

# Very large theta: normalized logarithms retain the density, gradient and
# conditional probability, and the Kendall tau ratio does not overflow
ott.assert_almost_equal(
    otexp.GenestGhoudiCopula(1e308).getKendallTau()[0, 1], 1.0, 1e-12, 1e-12
)
c = otexp.GenestGhoudiCopula(1e16)
ott.assert_almost_equal(
    c.computePDF([0.5, 0.5]), 7.213475204444817e15, 1e-9, 1e-9
)
c = otexp.GenestGhoudiCopula(1e8)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [3.1933697004416356e7, 3.1933697004416356e7],
    1e-9,
    1e-9,
)
c = otexp.GenestGhoudiCopula(1e306)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12
)
ott.assert_almost_equal(
    c.computePDF([0.5, 0.5]), 7.213475204444817e305, 1e-9, 1e-9
)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [3.1933697005812347e305, 3.1933697005812347e305],
    1e-9,
    1e-9,
)

# An underflowing density can still have a representable gradient component
c = otexp.GenestGhoudiCopula(200.0)
ddf = c.computeDDF([1e-300, 0.0119])
ott.assert_almost_equal(ddf[0], 2.7732085859959836e-26, 1e-9, 0.0)
assert all(m.isfinite(value) for value in ddf)

# The logarithmic derivatives stay in log space until they are combined with
# the density: no inf-inf at theta=200 and both gradients vanish at theta=1e308
ddf = c.computeDDF([1e-310, 0.5])
ott.assert_almost_equal(ddf[0], 9.557294210449206e-178, 1e-9, 0.0)
assert all(m.isfinite(value) for value in ddf)
c = otexp.GenestGhoudiCopula(1e308)
ott.assert_almost_equal(c.computeDDF([0.3, 0.5]), [0.0, 0.0], 0.0, 0.0)

# Inverse generator near one keeps the small base representable
t_near_one = m.nextafter(1.0, 0.0)
ott.assert_almost_equal(
    otexp.GenestGhoudiCopula(2.0).computeInverseArchimedeanGenerator(t_near_one),
    3.0814879110195774e-33,
    1e-12,
    0.0,
)

# Endpoint limits of the generator derivatives are finite
c = otexp.GenestGhoudiCopula(1.0)
for t in [0.0, 1.0]:
    ott.assert_almost_equal(c.computeArchimedeanGeneratorDerivative(t), -1.0, 0.0, 0.0)
    ott.assert_almost_equal(
        c.computeArchimedeanGeneratorSecondDerivative(t), 0.0, 0.0, 0.0
    )
c = otexp.GenestGhoudiCopula(2.0)
ott.assert_almost_equal(c.computeArchimedeanGeneratorDerivative(1.0), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    c.computeArchimedeanGeneratorSecondDerivative(1.0), 0.5, 0.0, 0.0
)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.GenestGhoudiCopula(bad)
    with ott.assert_raises(TypeError):
        otexp.GenestGhoudiCopula(2.0).setTheta(bad)
# theta below 1 is rejected
with ott.assert_raises(TypeError):
    otexp.GenestGhoudiCopula(0.5)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: at theta=2 the density has a jump on the clip curve
# (1-u^{1/theta})^theta+(1-v^{1/theta})^theta=1, so samples drawn near that
# curve see a finite-difference estimate of the DDF that is meaningless
validation.skipDDF()
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.GenestGhoudiCopula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.GenestGhoudiCopula(4.0).getCovariance(), 1e-12, 1e-12)
