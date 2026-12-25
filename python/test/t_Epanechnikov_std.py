#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.Epanechnikov()
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", repr(oneSample[0]), " last=", repr(oneSample[size - 1]))
print("mean=", repr(oneSample.computeMean()))
print("covariance=", repr(oneSample.computeCovariance()))

# Define a point
point = ot.Point(distribution.getDimension(), 0.5)
print("Point= ", repr(point))

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))

# PDF value
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.6f" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.6f" % PDF)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient     =", repr(PDFgr))

# derivative of the CDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient     =", repr(CDFgr))

# quantile
quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
print("InverseSurvival=", repr(inverseSurvival))
print(
    "Survival(inverseSurvival)=%.6f"
    % distribution.computeSurvivalFunction(inverseSurvival)
)
print("entropy=%.6f" % distribution.computeEntropy())

# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
print("Minimum volume interval=", interval)
print("threshold=", ot.Point(1, threshold))
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=", ot.Point(1, beta))
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
print("Bilateral confidence interval=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
print("Unilateral confidence interval (lower tail)=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
print("Unilateral confidence interval (upper tail)=", interval)
print("beta=", ot.Point(1, beta))

mean = distribution.getMean()
print("mean=", repr(mean))
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", repr(standardDeviation))
skewness = distribution.getSkewness()
print("skewness=", repr(skewness))
kurtosis = distribution.getKurtosis()
print("kurtosis=", repr(kurtosis))
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))
print("Standard representative=", distribution.getStandardRepresentative())

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.setEntropySamplingSize(int(1e5))
validation.setMomentsSamplingSize(100000)
validation.setDomainSamplingSize(100000)
validation.run()

# --- Epanechnikov: analytical characteristic function ---
epanechnikov = ot.Epanechnikov()
for x, reference in [
    (0.5, 0.975222183816399413),
    (-0.5, 0.975222183816399413),
    (1e-6, 0.9999999999999),
    (10.0, 0.023540082539625464),
    (100.0, -0.000260214758609634),
]:
    cf = epanechnikov.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf, complex(reference, 0.0), 1e-13, 0.0)

# --- Epanechnikov: direct logarithmic characteristic function ---
for x, reference in [
    (1e-6, complex(-1.0000000000000142e-13, 0.0)),
    (0.5, complex(-0.0250899531078512371, 0.0)),
    (10.0, complex(-3.74905067079993172, 0.0)),
    (100.0, complex(-8.25400327324215571, math.pi)),
]:
    log_cf = epanechnikov.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        epanechnikov.computeCharacteristicFunction(x),
        1e-12,
        1e-12,
    )
negativeLogCf = epanechnikov.computeLogCharacteristicFunction(-100.0)
ott.assert_almost_equal(
    negativeLogCf, complex(-8.25400327324215571, -math.pi), 1e-12, 1e-12
)
assert epanechnikov.computeLogCharacteristicFunction(0.0) == 0.0

# Scaled arithmetic keeps huge arguments finite instead of overflowing x^3.
largeCf = epanechnikov.computeCharacteristicFunction(1e110)
largeLogCf = epanechnikov.computeLogCharacteristicFunction(1e110)
ott.assert_almost_equal(largeCf, complex(6.160740970991034e-221, 0.0), 1e-12, 0.0)
ott.assert_almost_equal(largeLogCf, complex(-507.0531084938741, 0.0), 1e-12, 1e-12)
ott.assert_almost_equal(cmath.exp(largeLogCf), largeCf, 1e-12, 0.0)
