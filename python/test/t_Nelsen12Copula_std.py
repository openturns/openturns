#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 19: C_0=Pi/(Sigma-Pi) and C_inf=M; theta=0 is not admissible,
# so no theta gives C=uv
for theta in [0.5, 2.0, 5.0]:
    assert not otexp.Nelsen12Copula(theta).hasIndependentCopula()
    assert otexp.Nelsen12Copula(theta).isContinuous()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen12Copula(1.0)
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

# CDF must match the book formula: C=theta/log(exp(theta/u)+exp(theta/v)-
# exp(theta))
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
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
            ref = theta / m.log(m.exp(theta / u) + m.exp(theta / v) - m.exp(theta))
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -theta * m.exp(theta / t) / t**2


def dphi2(theta, t):
    return theta * (2.0 * t + theta) * m.exp(theta / t) / t**4


def dphi3(theta, t):
    return -theta * (6.0 * t**2 + 6.0 * theta * t + theta**2) * m.exp(theta / t) / t**6


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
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
        # the density peaks at ~200 here, so the O(h^2) truncation of the
        # central difference is ~2e-3 absolute
        ott.assert_almost_equal(c.computePDF([u, v]), fd, 1e-2, 1e-2)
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

# Positive infinity is the generator limit at t=0: its inverse is 0
c = otexp.Nelsen12Copula(1.0)
ott.assert_almost_equal(c.computeInverseArchimedeanGenerator(float("inf")), 0.0, 0.0, 0.0)

# Large theta: the density must stay nonzero and finite over the square
c = otexp.Nelsen12Copula(1.0)
ott.assert_almost_equal(c.computePDF([0.004, 0.004]), 15662.681632825957, 1e-9, 1e-9)
c = otexp.Nelsen12Copula(250.0)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 250.30414414011034, 1e-9, 1e-9)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [-500.3068440020935, -500.3068440020935],
    1e-9,
    1e-9,
)

# Kendall tau: base numerical evaluation vs empirical
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=0, lambda_L=1
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 1.0, 1e-12, 1e-12
    )

# Small parameter: the O(theta) correction must survive
c = otexp.Nelsen12Copula(1e-16)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 1.0 / 3.0, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [2.0 / 3.0, 2.0 / 3.0], 1e-12, 1e-12
)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 4.0 / 9.0, 1e-12, 1e-12)
for theta in [1e-16, 1e-20]:
    c = otexp.Nelsen12Copula(theta)
    s = c.computeArchimedeanGenerator(0.5)
    ott.assert_almost_equal(s, theta, 1e-12, 0.0)
    ott.assert_almost_equal(
        c.computeInverseArchimedeanGenerator(s), 0.5, 1e-12, 1e-12
    )

# Conditioning coordinate at zero: the positive-u limit is 1
for theta in [1.0, 2.0]:
    c = otexp.Nelsen12Copula(theta)
    ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.0]), 1.0, 0.0, 0.0)

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [0.5, 2.0, 5.0]:
    c = otexp.Nelsen12Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen12Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen12Copula(2.0).setTheta(bad)
# theta <= 0 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen12Copula(0.0)

validation = ott.DistributionValidation(copula)
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen12Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen12Copula(4.0).getCovariance(), 1e-12, 1e-12)

# Regression checks at extreme theta and probability scales
# theta/q overflows for q=1e-310, but both diagonal quantile coordinates
# must still round to q instead of collapsing to 0
c_tiny_prob = otexp.Nelsen12Copula(1.0)
q_tiny = c_tiny_prob.computeQuantile(1e-310)
assert q_tiny[0] > 0.0 and q_tiny[1] > 0.0
ott.assert_almost_equal(q_tiny, [1e-310, 1e-310], 1e-9, 0.0)

# Large theta: -2*L+A+B must not lose the log(2) offset before cancellation
c_large = otexp.Nelsen12Copula(1e16)
ott.assert_almost_equal(c_large.computePDF([0.5, 0.5]), 1e16, 1e-12, 0.0)
ott.assert_almost_equal(
    c_large.computeDDF([0.5, 0.5]), [-2e16, -2e16], 1e-12, 0.0
)

# Huge theta: both theta/u and theta/v overflow, yet the normalized sums
# give CDF=0.5, PDF~1e308 and conditional CDF=0.5 without NaN
c_huge = otexp.Nelsen12Copula(1e308)
cdf_huge = c_huge.computeCDF([0.5, 0.5])
assert m.isfinite(cdf_huge)
ott.assert_almost_equal(cdf_huge, 0.5, 1e-12, 0.0)
pdf_huge = c_huge.computePDF([0.5, 0.5])
assert m.isfinite(pdf_huge)
ott.assert_almost_equal(pdf_huge, 1e308, 1e-12, 0.0)
cond_huge = c_huge.computeConditionalCDF(0.5, [0.5])
assert m.isfinite(cond_huge)
ott.assert_almost_equal(cond_huge, 0.5, 1e-12, 0.0)
# The exact DDF is -2*theta=-2e308, beyond binary64 range: it must overflow
# to -inf per component rather than becoming NaN
ddf_huge = c_huge.computeDDF([0.5, 0.5])
assert all(not m.isnan(value) for value in ddf_huge)
assert all(value == -m.inf for value in ddf_huge)
