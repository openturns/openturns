#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 21: C_1=W and C_inf=M; no theta gives C=uv
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
    assert not c.hasIndependentCopula()
    assert c.isContinuous() == (theta > 1.0)

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen14Copula(2.0)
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

# CDF must match the book formula:
# C=1-(1-max(X+Y-1,0)^theta)^{1/theta}, X=[1-(1-u)^theta]^{1/theta},
# Y=[1-(1-v)^theta]^{1/theta}
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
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
            X = (1.0 - (1.0 - u) ** theta) ** (1.0 / theta)
            Y = (1.0 - (1.0 - v) ** theta) ** (1.0 / theta)
            ref = 1.0 - (1.0 - max(X + Y - 1.0, 0.0) ** theta) ** (1.0 / theta)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    Z = 1.0 - (1.0 - t) ** theta
    return -((1.0 - t) ** (theta - 1.0)) * Z ** ((1.0 - theta) / theta)


def dphi2(theta, t):
    Z = 1.0 - (1.0 - t) ** theta
    return (
        (theta - 1.0) * (1.0 - t) ** (theta - 2.0) * Z ** ((1.0 - 2.0 * theta) / theta)
    )


def dphi3(theta, t):
    Z = 1.0 - (1.0 - t) ** theta
    T = (1.0 - t) ** theta
    poly = (
        theta**2 * T * T
        - theta**2
        - 3.0 * theta * T
        + 3.0 * theta
        - T * T
        + 3.0 * T
        - 2.0
    )
    return (1.0 - t) ** (theta - 3.0) * Z ** ((1.0 - 4.0 * theta) / theta) * poly


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.05, 0.05)]:
        X = (1.0 - (1.0 - u) ** theta) ** (1.0 / theta)
        Y = (1.0 - (1.0 - v) ** theta) ** (1.0 / theta)
        if X + Y - 1.0 < -1.0e-12:
            # clip region: the density and its gradient vanish
            assert c.computePDF([u, v]) == 0.0
            assert c.computeDDF([u, v]) == ot.Point(2, 0.0)
            continue
        if theta == 1.0:
            # the W copula: the clip curve X+Y=1 is the whole diagonal u=v=1/2
            # only at (0.5,0.5)-type points; the density vanishes elsewhere
            if abs(X + Y - 1.0) <= 1.0e-12:
                assert c.computePDF([u, v]) == float("inf")
                assert c.computeDDF([u, v]) == ot.Point(2, float("inf"))
            else:
                ott.assert_almost_equal(c.computePDF([u, v]), 0.0, 1e-12, 1e-12)
            continue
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
        if theta == 1.0:
            # on the clip curve the density is Infinity and its gradient is
            # meaningless; the finite-difference check is skipped
            continue
        h = 1e-5
        fd = (
            c.computeCDF([u + h, v + h])
            - c.computeCDF([u - h, v + h])
            - c.computeCDF([u + h, v - h])
            + c.computeCDF([u - h, v - h])
        ) / (4.0 * h * h)
        # the density can peak sharply, so the O(h^2) truncation of the
        # central difference is ~1e-5 absolute here
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-4, 1e-4)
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

# Large theta: the tiny generator complements must stay available in log space
c = otexp.Nelsen14Copula(20.0)
ott.assert_almost_equal(c.computeCDF([0.9, 0.9]), 0.8964735076158623, 1e-12, 1e-12)
ott.assert_almost_equal(c.computePDF([0.9, 0.9]), 49.175083882466886, 1e-10, 1e-10)
ott.assert_almost_equal(
    c.computeDDF([0.9, 0.9]), [245.87541941244484, 245.87541941244484], 1e-10, 1e-10
)
ott.assert_almost_equal(c.computeConditionalCDF(0.9, [0.9]), 0.5176324619206908, 1e-12, 1e-12)
c = otexp.Nelsen14Copula(100.0)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [0.503453752281482, 0.503453752281482], 1e-12, 1e-12
)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 49.84429972780776, 1e-10, 1e-10)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]), [49.84429972779926, 49.84429972779926], 1e-10, 1e-10
)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.503477775028359, 1e-12, 1e-12)

# Kendall tau: base numerical evaluation vs empirical
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=2-2^{1/theta}, lambda_L=0
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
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
    c = otexp.Nelsen14Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [1.0, 2.0, 5.0]:
    c = otexp.Nelsen14Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# Near-clip regular point at theta=2 must not be snapped to infinity
c = otexp.Nelsen14Copula(2.0)
ott.assert_almost_equal(
    c.computePDF([0.1339745962155714, 0.1339745962155714]), 3.0, 1e-6, 1e-6
)

# Theta=1 is countermonotonic: conditional CDF includes the atom at v=1-u
c = otexp.Nelsen14Copula(1.0)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 1.0, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(0.499, [0.5]), 0.0, 1e-12, 1e-12)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen14Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen14Copula(2.0).setTheta(bad)
# theta below 1 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen14Copula(0.5)

# Large theta: analytically cancelled density and gradient at the diagonal
for theta in [1e10, 1e308]:
    c = otexp.Nelsen14Copula(theta)
    ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.5, 1e-9, 1e-9)
    ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 0.5 * theta, 1e-9, 1e-9)
    ott.assert_almost_equal(
        c.computeDDF([0.5, 0.5]), [0.5 * theta, 0.5 * theta], 1e-9, 1e-9
    )
    ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-9, 1e-9)
    for q in [0.1, 0.5, 0.9]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(qq[0], q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[1], q, 1e-9, 1e-9)

validation = ott.DistributionValidation(copula)
# Skip the DDF check: the family has a singular component on the clip curve
# X+Y=1; samples drawn near that curve see a jump of the PDF, so the
# finite-difference estimate of the DDF there is meaningless
validation.skipDDF()
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen14Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen14Copula(4.0).getCovariance(), 1e-12, 1e-12)
