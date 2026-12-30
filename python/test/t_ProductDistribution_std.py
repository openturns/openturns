#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

left = ot.Uniform(-1.0, 2.0)
right = ot.Normal(1.0, 2.0)
distribution = ot.ProductDistribution(left, right)
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical =", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous =", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", oneSample[0], " last=", oneSample[size - 1])
print("mean=", oneSample.computeMean())
print("covariance=", oneSample.computeCovariance())

# Define a point
point = [2.5] * distribution.getDimension()
print("Point= ", point)

# Show PDF and CDF of point
DDF = distribution.computeDDF(point)
print("ddf      =", DDF)
PDF = distribution.computePDF(point)
print("pdf      =%.6g" % PDF)
CDF = distribution.computeCDF(point)
print("cdf      =%.6g" % CDF)
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient      =", PDFgr)
CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient      =", CDFgr)
quantile = distribution.computeQuantile(0.95)
print("quantile     =", quantile)
print("cdf(quantile)=%.6g" % distribution.computeCDF(quantile))
print("entropy=%.6g" % distribution.computeEntropy())
print(
    "entropy (MC)=%.6g"
    % -distribution.computeLogPDF(distribution.getSample(10000)).computeMean()[0]
)
mean = distribution.getMean()
print("mean      =", mean)
standardDeviation = distribution.getStandardDeviation()
print("standard deviation      =", standardDeviation)
skewness = distribution.getSkewness()
print("skewness      =", skewness)
kurtosis = distribution.getKurtosis()
print("kurtosis      =", kurtosis)
covariance = distribution.getCovariance()
print("covariance      =", covariance)
parameters = distribution.getParametersCollection()
print("parameters      =", parameters)
print("Standard representative=", distribution.getStandardRepresentative())

# Specific to this distribution
print("left=", distribution.getLeft())
print("right=", distribution.getRight())

# Probability of an interval
interval = ot.Interval(-1.0, 2.0)
ott.assert_almost_equal(distribution.computeProbability(interval), 0.641, 0.01, 0.0)

# For ticket 957
distribution = ot.Uniform() * ot.Uniform() * ot.Uniform()
print("distribution=", distribution)
print("mean=", distribution.getMean())
print("standard deviation=", distribution.getStandardDeviation())

# Exercise all the support sign patterns of computePDF
patterns = [
    (ot.Uniform(1.0, 2.0), ot.Uniform(3.0, 4.0), 5.0),  # Q1
    (ot.Uniform(-2.0, -1.0), ot.Uniform(3.0, 4.0), -5.0),  # Q2
    (ot.Uniform(-2.0, -1.0), ot.Uniform(-4.0, -3.0), 5.0),  # Q3
    (ot.Uniform(1.0, 2.0), ot.Uniform(-4.0, -3.0), -5.0),  # Q4
    (ot.Uniform(-1.0, 2.0), ot.Uniform(3.0, 4.0), 2.0),  # Q1 U Q2
    (ot.Uniform(-1.0, 2.0), ot.Uniform(-4.0, -3.0), -2.0),  # Q3 U Q4
    (ot.Uniform(1.0, 2.0), ot.Normal(), 1.0),  # Q1 U Q4
    (ot.Uniform(-2.0, -1.0), ot.Normal(), -1.0),  # Q2 U Q3
]
for left, right, x in patterns:
    pattern_dist = ot.ProductDistribution(left, right)
    pdf = pattern_dist.computePDF([x])
    print("pdf(%g)=%.6g" % (x, pdf))
    assert pdf > 0.0
    ott.assert_almost_equal(
        pattern_dist.computeCDF(pattern_dist.getRange().getUpperBound()), 1.0
    )

# Error cases
distribution = ot.ProductDistribution(ot.Uniform(-1.0, 2.0), ot.Normal(1.0, 2.0))
with ott.assert_raises(TypeError):
    distribution.computePDF([1.0, 2.0])
with ott.assert_raises(TypeError):
    distribution.computeCDF([1.0, 2.0])
with ott.assert_raises(TypeError):
    distribution.setParameter([1.0])
with ott.assert_raises(TypeError):
    distribution.setLeft(ot.Normal(2))
with ott.assert_raises(TypeError):
    distribution.setLeft(ot.Poisson(2.0))
with ott.assert_raises(TypeError):
    distribution.setRight(ot.Normal(2))

validation = ott.DistributionValidation(distribution)
validation.setMomentsSamplingSize(100000)
validation.setEntropySamplingSize(100000)
validation.setDomainSamplingSize(10000)
validation.setFittingSamplingSize(1000)
validation.run()

# --- ProductDistribution: a centered symmetric factor makes the product symmetric ---
assert ot.ProductDistribution(ot.Normal(0.0, 1.0), ot.Normal(0.0, 2.0)).isElliptical()
assert ot.ProductDistribution(ot.Laplace(), ot.Laplace()).isElliptical()
assert ot.ProductDistribution(ot.Normal(0.0, 1.0), ot.Laplace()).isElliptical()
assert ot.ProductDistribution(
    ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)
).isElliptical()
assert ot.ProductDistribution(ot.Normal(0.0, 1.0), ot.Normal(1.0, 1.0)).isElliptical()
assert not ot.ProductDistribution(
    ot.Uniform(-1.0, 2.0), ot.Normal(1.0, 2.0)
).isElliptical()

# --- Coverage: equality, characteristic function, quadrant PDF sweeps, moments ---
l_cov = ot.Uniform(-1.0, 2.0)
r_cov = ot.Normal(1.0, 2.0)
d1p_cov = ot.ProductDistribution(l_cov, r_cov)
assert d1p_cov == d1p_cov
assert d1p_cov == ot.ProductDistribution(l_cov, r_cov)
assert d1p_cov.computePDF(0.1) > 0.0
d2p_cov = ot.ProductDistribution(ot.Normal(), ot.Normal())
assert d2p_cov.computeCharacteristicFunction(1e-12) is not None
assert d2p_cov.computeCharacteristicFunction(1e6) is not None
assert d2p_cov.computeCharacteristicFunction(0.5) is not None
assert d2p_cov.getMoment(1).getSize() == 1
assert d2p_cov.getMoment(2).getSize() == 1
dq1_cov = ot.ProductDistribution(ot.Uniform(2.0, 3.0), ot.Uniform(3.0, 10.0))
for xv in [7.0, 15.0, 25.0]:
    assert dq1_cov.computePDF([xv]) > 0.0
dq2_cov = ot.ProductDistribution(ot.Uniform(-2.0, -1.0), ot.Uniform(3.0, 4.0))
for xv in [-7.0, -5.0, -3.5]:
    assert dq2_cov.computePDF([xv]) > 0.0
dq3_cov = ot.ProductDistribution(ot.Uniform(-2.0, -1.0), ot.Uniform(-4.0, -3.0))
assert dq3_cov.computePDF([5.0]) > 0.0
dq3b_cov = ot.ProductDistribution(ot.Uniform(-2.0, -1.0), ot.Uniform(-4.0, 0.0))
assert dq3b_cov.computePDF([1.0]) > 0.0
dq4_cov = ot.ProductDistribution(ot.Uniform(1.0, 2.0), ot.Uniform(-4.0, -3.0))
assert dq4_cov.computePDF([-5.0]) > 0.0
dq4b_cov = ot.ProductDistribution(ot.Uniform(1.0, 2.0), ot.Uniform(-4.0, 0.0))
assert dq4b_cov.computePDF([-1.0]) > 0.0

# --- ProductDistribution: direct logarithmic characteristic function ---
product_logcf = ot.ProductDistribution(ot.Uniform(1.0, 2.0), ot.Uniform(3.0, 4.0))
assert product_logcf.computeLogCharacteristicFunction(0.0) == 0.0
# At very small argument the cumulant expansion avoids cancellation: the
# product mean is 5.25 and its variance is 175 / 144.
small_x = 1.0e-9
small_logcf = product_logcf.computeLogCharacteristicFunction(small_x)
product_variance = 175.0 / 144.0
ott.assert_almost_equal(
    small_logcf.real, -0.5 * small_x * small_x * product_variance, 1e-12, 1e-30
)
ott.assert_almost_equal(small_logcf.imag, small_x * 5.25, 1e-12, 1e-25)
ott.assert_almost_equal(
    cmath.exp(small_logcf),
    product_logcf.computeCharacteristicFunction(small_x),
    1e-12,
    1e-12,
)
for x in [0.5, 2.0, 5.0]:
    log_cf = product_logcf.computeLogCharacteristicFunction(x)
    cf = product_logcf.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-10, 1e-12)
    ott.assert_almost_equal(
        product_logcf.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-14,
    )

# --- ProductDistribution: unbounded factors and heavy-tailed laws ---
# Student(nu) has no finite variance for nu <= 2 and an unbounded support.
# The numerical range must keep the infinite flags, and the CF must be
# evaluated on a quartile-scaled transformed domain instead of the stored
# moment-based range.  The independent references are high-precision
# integrals of the Student density against the normal CF.
student_normal_references = {
    1.0: {
        0.5: 0.69923766944079613966,
        1.0: 0.52315658373024674336,
        2.0: 0.33620400244634121285,
        10.0: 0.079013388202772005889,
    },
    2.0: {
        0.5: 0.79649701827590001291,
        1.0: 0.60345016121893808767,
        2.0: 0.38381726399583431051,
        10.0: 0.087970135069311824442,
    },
    3.0: {
        0.5: 0.83156819837420752050,
        1.0: 0.63564524932931090218,
        2.0: 0.40306346600265722408,
        10.0: 0.091526575576413707428,
    },
}
for nu, references in student_normal_references.items():
    student_product = ot.ProductDistribution(ot.Student(nu), ot.Normal())
    product_range = student_product.getRange()
    assert not product_range.getFiniteLowerBound()[0]
    assert not product_range.getFiniteUpperBound()[0]
    for t, reference in references.items():
        cf = student_product.computeCharacteristicFunction(t)
        ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12)
        ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14)
        log_cf = student_product.computeLogCharacteristicFunction(t)
        ott.assert_almost_equal(
            cmath.exp(log_cf), cf, 1e-10, 1e-12
        )
        ott.assert_almost_equal(
            student_product.computeCharacteristicFunction(-t),
            cf.conjugate(),
            1e-12,
            1e-12,
        )

# Normal x Normal has the exact CF 1 / sqrt(1 + t^2); a large argument checks
# that the unbounded transform does not truncate the Gaussian tail and still
# resolves the peak of width O(1 / t) around u = 0.
normal_product = ot.ProductDistribution(ot.Normal(), ot.Normal())
assert not normal_product.getRange().getFiniteLowerBound()[0]
assert not normal_product.getRange().getFiniteUpperBound()[0]
for t in [0.5, 1.0, 10.0, 50.0, 1.0e6]:
    cf = normal_product.computeCharacteristicFunction(t)
    reference = 1.0 / math.hypot(1.0, t)
    log_reference = -math.log(math.hypot(1.0, t))
    ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14)
    log_cf = normal_product.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(log_cf.real, log_reference, 1e-12, 1e-12)
    ott.assert_almost_equal(log_cf.imag, 0.0, 0.0, 1e-12)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12 * reference)

# A shifted narrow Gaussian peak sits between sample points; its bracket must
# straddle the peak.  For X ~ N(mu, sigma) and Y ~ N(0, 1), the exact CF is
# (1 + t^2 sigma^2)^-1/2 exp(-t^2 mu^2 / (2 (1 + t^2 sigma^2))).
shifted_normal_product = ot.ProductDistribution(ot.Normal(0.65, 1.0), ot.Normal())
t = 1000.0
denominator = 1.0 + (t * 1.0) ** 2
reference = denominator**-0.5 * math.exp(-0.5 * (t * 0.65) ** 2 / denominator)
cf = shifted_normal_product.computeCharacteristicFunction(t)
ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14)

# A narrow bimodal factor creates one narrow peak per component; every
# significant peak must be resolved, not only the dominant one.
narrow_mixture = ot.Mixture(
    [ot.Normal(-1.0, 0.001), ot.Normal(1.0, 0.001)], [0.6, 0.4]
)
mixture_product = ot.ProductDistribution(narrow_mixture, ot.Normal())
t = 1.0
denominator = 1.0 + (t * 0.001) ** 2
reference = denominator**-0.5 * math.exp(-0.5 * (t * 1.0) ** 2 / denominator)
cf = mixture_product.computeCharacteristicFunction(t)
ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12 * reference)
ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14)
log_cf = mixture_product.computeLogCharacteristicFunction(t)
ott.assert_almost_equal(log_cf.real, math.log(reference), 1e-12, 1e-12)
ott.assert_almost_equal(log_cf.imag, 0.0, 0.0, 1e-12)

# A one-sided unbounded factor exercises the double-exponential lower-bound
# branch.  The independent reference for Exp(1) x N(0, 1) is
# int_0^inf exp(-u - t^2 u^2 / 2) du.
exponential_product = ot.ProductDistribution(ot.Exponential(), ot.Normal())
assert not exponential_product.getRange().getFiniteLowerBound()[0]
assert not exponential_product.getRange().getFiniteUpperBound()[0]
for t, reference in {
    0.5: 0.84273845857610894645,
    1.0: 0.65567954241879847154,
    2.0: 0.43818222822684617336,
    10.0: 0.11592623996187363287,
}.items():
    cf = exponential_product.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf.real, reference, 1e-12, 1e-12)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 1e-14)
