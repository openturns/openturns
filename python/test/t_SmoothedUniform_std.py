#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.SmoothedUniform(-0.5, 1.5, 0.5)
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
point = ot.Point(distribution.getDimension(), 1.0)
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
CF = distribution.computeCharacteristicFunction(point[0])
print("characteristic function= (%.12g%+.12gj)" % (CF.real, CF.imag))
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
# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
print("Minimum volume interval=", interval)
print("threshold=", threshold)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=%.5g" % beta)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
print("Bilateral confidence interval=", interval)
print("beta=%.5g" % beta)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
print("Unilateral confidence interval (lower tail)=", interval)
print("beta=%.5g" % beta)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
print("Unilateral confidence interval (upper tail)=", interval)
print("beta=%.5g" % beta)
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
ot.RandomGenerator.SetSeed(1)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- SmoothedUniform: direct logarithmic characteristic function ---
smoothedUniform = ot.SmoothedUniform(1.0, 3.0, 0.5)
for x, reference in [
    (1e-9, complex(-2.9166666666666671e-19, 2.0e-09)),
    (1e-5, complex(-2.9166666666722227e-11, 2.0000000000000002e-05)),
    (0.5, complex(-0.073269505825368962, 1.0)),
    (4.0, complex(-3.6649473251870144, 8.0 + math.pi)),
    (10.0, complex(-15.411352319091274, 20.0 + math.pi)),
    (100.0, complex(-1255.2856664457515, 200.0 + math.pi)),
]:
    log_cf = smoothedUniform.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    neg_log_cf = smoothedUniform.computeLogCharacteristicFunction(-x)
    ott.assert_almost_equal(neg_log_cf, log_cf.conjugate(), 1e-12, 1e-12)
    if x < 100.0:
        ott.assert_almost_equal(
            cmath.exp(log_cf),
            smoothedUniform.computeCharacteristicFunction(x),
            1e-12,
            1e-12,
        )
assert smoothedUniform.computeLogCharacteristicFunction(0.0) == 0.0

# Large location: the signed sinc factor and location phase stay separate.
largePhaseSmoothed = ot.SmoothedUniform(1e16, 1e16 + 8.0, 0.1).computeCharacteristicFunction(1.0)
ott.assert_almost_equal(largePhaseSmoothed.real, -0.18813662480931811, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseSmoothed.imag, 0.006730645871998289, 1e-12, 0.0)

# A two-unit width at a large location with Gaussian smoothing keeps the
# location and half-width phases separate.
largeOffsetSmoothed = ot.SmoothedUniform(1e16, 1e16 + 2.0, 0.1)
largeOffsetCF = largeOffsetSmoothed.computeCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeOffsetCF,
    complex(-0.8325895452236021, -0.08844557212381938),
    1e-12,
    0.0,
)
largeOffsetLogCF = largeOffsetSmoothed.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeOffsetLogCF,
    complex(-0.17760374626909167, -3.03576005801722),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cmath.exp(largeOffsetLogCF), largeOffsetCF, 1e-12, 1e-12)
