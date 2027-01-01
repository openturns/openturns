#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Table 4.1 row 20: C_0=Pi and C_inf=M; theta=0 is not admissible, so no
# admissible theta gives C=uv
for theta in [0.5, 2.0]:
    assert not otexp.Nelsen13Copula(theta).hasIndependentCopula()
    assert otexp.Nelsen13Copula(theta).isContinuous()

# Instantiate one distribution object
dim = 2
copula = otexp.Nelsen13Copula(1.0)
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


def logC(theta, u, v):
    # log(exp(u^{-theta})+exp(v^{-theta})-e) evaluated with the max shift
    a = m.exp(-theta * m.log(u))
    b = m.exp(-theta * m.log(v))
    M = max(a, b)
    return M + m.log(m.exp(a - M) + m.exp(b - M) - m.exp(1.0 - M))


# CDF must match the book formula:
# C=[log(exp(u^{-theta})+exp(v^{-theta})-e)]^{-1/theta}
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    for u, v in [
        (0.3, 0.4),
        (0.5, 0.5),
        (0.9, 0.95),
        (0.3, 0.1),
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
            ref = m.exp(-m.log(logC(theta, u, v)) / theta)
        ott.assert_almost_equal(c.computeCDF([u, v]), ref, 1e-12, 1e-12)


def dphi1(theta, t):
    return -theta * m.exp(-(theta + 1.0) * m.log(t)) * m.exp(m.exp(theta * -m.log(t)))


def dphi2(theta, t):
    T = m.exp(-(theta + 1.0) * m.log(t))
    T2 = m.exp(theta * m.log(t))
    return (
        theta * T * T * (T2 * (theta + 1.0) + theta) * m.exp(m.exp(theta * -m.log(t)))
    )


def dphi3(theta, t):
    T = m.exp(-(theta + 1.0) * m.log(t))
    T2 = m.exp(theta * m.log(t))
    return (
        -theta
        * T
        * T
        * T
        * (
            T2 * T2 * (theta**2 + 3.0 * theta + 2.0)
            + 3.0 * T2 * theta * (theta + 1.0)
            + theta**2
        )
        * m.exp(m.exp(theta * -m.log(t)))
    )


# Density reference via the generic Archimedean formula c=-phi''(psi)*phi'(u)*
# phi'(v)/phi'(psi)^3, plus an independent finite-difference check against the
# CDF where the density is positive; DDF is the gradient of the PDF
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    for u, v in [(0.5, 0.5), (0.9, 0.95), (0.3, 0.3)]:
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

# Large theta: the exponential factors cancel in the density, so the
# logarithmic evaluation must keep a finite, nonzero density and gradient
c = otexp.Nelsen13Copula(5.0)
ott.assert_almost_equal(c.computePDF([0.3, 0.3]), 1716.1998364290537, 1e-9, 1e-9)
ott.assert_almost_equal(
    c.computeDDF([0.3, 0.3]),
    [-17149.413649667506, -17149.413649667506],
    1e-9,
    1e-9,
)
c = otexp.Nelsen13Copula(10.0)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 5121.682588181498, 1e-9, 1e-9)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]),
    [-56321.73354848508, -56321.73354848508],
    1e-9,
    1e-9,
)

# Kendall tau: base numerical evaluation vs empirical
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    sample = c.getSample(20000)
    ott.assert_almost_equal(
        c.getKendallTau()[0, 1], sample.computeKendallTau()[0, 1], 0.02, 0.02
    )

# Tail dependence indices: lambda_U=0, lambda_L=1
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    ott.assert_almost_equal(
        c.computeUpperTailDependenceMatrix()[0, 1], 0.0, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        c.computeLowerTailDependenceMatrix()[0, 1], 1.0, 1e-12, 1e-12
    )

# Sampler must reproduce the joint CDF at fixed points
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    sample = c.getSample(20000)
    for u0, v0 in [(0.5, 0.5), (0.2, 0.8), (0.9, 0.1)]:
        empirical = sum(1 for p in sample if p[0] <= u0 and p[1] <= v0) / float(
            sample.getSize()
        )
        ott.assert_almost_equal(empirical, c.computeCDF([u0, v0]), 0.02, 0.02)

# Quantile round trip on the diagonal
for theta in [0.5, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    for q in [1e-12, 0.1, 0.5, 0.9, m.nextafter(1.0, 0.0)]:
        qq = c.computeQuantile(q)
        ott.assert_almost_equal(c.computeCDF(qq), q, 1e-9, 1e-9)
        ott.assert_almost_equal(qq[0], qq[1], 1e-12, 1e-12)

# Small parameter: the O(theta) correction must survive
c = otexp.Nelsen13Copula(1e-16)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.25, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeQuantile(0.5), [m.sqrt(0.5), m.sqrt(0.5)], 1e-12, 1e-12
)
for theta in [1e-16, 1e-20]:
    c = otexp.Nelsen13Copula(theta)
    ott.assert_almost_equal(
        c.computeArchimedeanGenerator(0.5),
        m.e * m.expm1(theta * m.log(2.0)),
        1e-12,
        0.0,
    )
    s = c.computeArchimedeanGenerator(0.5)
    ott.assert_almost_equal(
        c.computeInverseArchimedeanGenerator(s), 0.5, 1e-12, 1e-12
    )

# Conditioning coordinate at zero: the positive-u limit is 1
for theta in [1.0, 2.0]:
    c = otexp.Nelsen13Copula(theta)
    ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.0]), 1.0, 0.0, 0.0)

# Huge finite theta: overflow of theta*(-log u) must not collapse the CDF
c = otexp.Nelsen13Copula(1e308)
ott.assert_almost_equal(c.computeCDF([0.1, 0.1]), 0.1, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeCDF([0.1, 0.2]), 0.1, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeCDF([0.5, 0.5]), 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(c.computeConditionalCDF(0.2, [0.1]), 1.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeConditionalCDF(0.1, [0.2]), 0.0, 0.0, 0.0)
for q in [0.1, 0.5, 0.9]:
    ott.assert_almost_equal(c.computeQuantile(q), [q, q], 1e-12, 1e-12)

# Off-diagonal underflow: the zero density times an exploding log derivative
# must return zero instead of zero times infinity
c = otexp.Nelsen13Copula(1000.0)
ott.assert_almost_equal(c.computePDF([0.3, 0.5]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeDDF([0.3, 0.5]), [0.0, 0.0], 0.0, 0.0)

# Large logL must stay in logarithmic form in both density calculations
c = otexp.Nelsen13Copula(0.99)
ott.assert_almost_equal(c.computePDF([1e-312, 0.5]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(c.computeDDF([1e-312, 0.5]), [0.0, 0.0], 0.0, 0.0)

# Small-theta gradient retains the theta/u factor even below the product limit
c = otexp.Nelsen13Copula(1e-151)
ott.assert_almost_equal(
    c.computeDDF([1e-200, 0.5])[0], 6.137056388800825e48, 1e-9, 0.0
)

# Small-theta DDF includes the density factor when it differs from one
c = otexp.Nelsen13Copula(9.9e-5)
ott.assert_almost_equal(
    c.computePDF([1e-20, 1e-20]), 1.4905199383436274, 1e-12, 1e-12
)
ott.assert_almost_equal(
    c.computeDDF([1e-20, 1e-20]),
    [-1.316105381677758e18, -1.316105381677758e18],
    1e-9,
    1e-9,
)

# Accepted subnormal theta: the product limit avoids forming 1/theta
c = otexp.Nelsen13Copula(1e-309)
ott.assert_almost_equal(c.computePDF([0.5, 0.5]), 1.0, 1e-12, 1e-12)
ott.assert_almost_equal(
    c.computeDDF([0.5, 0.5]), [1.22741127776023e-309, 1.22741127776023e-309], 1e-9, 0.0
)
ott.assert_almost_equal(c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12)

# Huge theta: the density coefficient is normalized before multiplication
c = otexp.Nelsen13Copula(1e308)
assert m.isinf(c.computePDF([0.5, 0.5])) and c.computePDF([0.5, 0.5]) > 0.0

# Huge theta: conditional probabilities combine the common terms before
# multiplying by theta, retaining the bounded -log(Z) correction
for theta in [1e16, 1e308]:
    c = otexp.Nelsen13Copula(theta)
    ott.assert_almost_equal(
        c.computeConditionalCDF(0.5, [0.5]), 0.5, 1e-12, 1e-12
    )

# nan and infinite theta are rejected, not silently accepted
for bad in [float("nan"), float("inf")]:
    with ott.assert_raises(TypeError):
        otexp.Nelsen13Copula(bad)
    with ott.assert_raises(TypeError):
        otexp.Nelsen13Copula(2.0).setTheta(bad)
# theta <= 0 is rejected
with ott.assert_raises(TypeError):
    otexp.Nelsen13Copula(0.0)

# Huge theta: the off-diagonal density and gradient underflow without NaN
c = otexp.Nelsen13Copula(1e308)
assert c.computePDF([0.3, 0.5]) == 0.0
ott.assert_almost_equal(c.computeDDF([0.3, 0.5]), [0.0, 0.0], 0.0, 0.0)

validation = ott.DistributionValidation(copula)
validation.run()

# Changing theta must invalidate the cached covariance
c_cov = otexp.Nelsen13Copula(2.0)
c_cov.getCovariance()
c_cov.setTheta(4.0)
ott.assert_almost_equal(c_cov.getCovariance(), otexp.Nelsen13Copula(4.0).getCovariance(), 1e-12, 1e-12)
