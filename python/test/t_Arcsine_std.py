#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.Arcsine(5.2, 11.6)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Get mean and covariance
print("Mean= ", repr(distribution.getMean()))
print("Covariance= ", repr(distribution.getCovariance()))

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Define a point
point = ot.Point(distribution.getDimension(), 9.1)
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

# derivative of the PDF with regards the parameters of the distribution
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
validation.run()

# --- Arcsine: setAB invalidates cached mean/covariance, kurtosis is 1.5 ---
arcsine = ot.Arcsine(0.0, 1.0)
assert arcsine.getMean()[0] == 0.5
arcsine.setA(-1.0)
ott.assert_almost_equal(arcsine.getMean(), [0.0], 0.0, 0.0)
ott.assert_almost_equal(arcsine.getKurtosis(), [1.5], 0.0, 0.0)
with ott.assert_raises(Exception):
    ot.ArcsineMuSigma().setValues([0.0, -1.0])

# --- Arcsine: direct logarithmic characteristic function ---
arcsine = ot.Arcsine(1.0, 5.0)
for x, reference in [
    (1e-6, complex(-1.0000000000002499e-12, 2.9999999999999999e-06)),
    (0.01, complex(-0.00010000250011111685, 0.03)),
    (0.5, complex(-0.26762106473743311, 1.5)),
    (1.5, complex(-1.3468738413833764, 7.641592653589793)),
    (3.0, complex(-1.8928274958064908, 9.0)),
    (10.0, complex(-1.7896137868083995, 30.0)),
]:
    log_cf = arcsine.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    cf = arcsine.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    neg_log_cf = arcsine.computeLogCharacteristicFunction(-x)
    ott.assert_almost_equal(cmath.exp(neg_log_cf), cf.conjugate(), 1e-12, 1e-12)
    phase_diff = (neg_log_cf.imag + log_cf.imag + math.pi) % (2.0 * math.pi) - math.pi
    ott.assert_almost_equal(phase_diff, 0.0, 0.0, 1e-12)
assert arcsine.computeLogCharacteristicFunction(0.0) == 0.0

# Large location: the signed Bessel factor and location phase stay separate.
largePhaseArcsine = ot.Arcsine(1e16, 1e16 + 4.0).computeCharacteristicFunction(2.0)
ott.assert_almost_equal(largePhaseArcsine.real, 0.23745274505964337, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseArcsine.imag, -0.3183459837009573, 1e-12, 0.0)

# A large location phase must not erase the centered sign in the log-CF.
roundedLocationArcsine = ot.Arcsine(1e16, 1e16 + 8.0)
cf = roundedLocationArcsine.computeCharacteristicFunction(1.0)
log_cf = roundedLocationArcsine.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    cf, complex(-0.396895902958889, 0.014199073538024753), 1e-12, 0.0
)
ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 0.0)
ott.assert_almost_equal(
    cmath.exp(roundedLocationArcsine.computeLogCharacteristicFunction(-1.0)),
    cf.conjugate(),
    1e-12,
    0.0,
)
