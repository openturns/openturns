#! /usr/bin/env python

import cmath

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.SquaredNormal(5.2, 11.6)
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

# --- SquaredNormal: dimension checks and absolute range ---
with ott.assert_raises(Exception):
    ot.SquaredNormal().computePDF([0.5, 0.5])
ott.assert_almost_equal(
    ot.SquaredNormal(-10.0, 1.0).getRange().getUpperBound(), [342.25], 1e-9, 0.0
)

# Roughness: the PDF behaves as C / sqrt(x) with C > 0 around zero,
# hence its square is not integrable and the roughness is infinite
with ott.assert_raises(Exception):
    ot.SquaredNormal(5.2, 11.6).getRoughness()

# --- SquaredNormal: direct logarithmic characteristic function ---
squaredNormal = ot.SquaredNormal(0.7, 1.3)
for x, reference in [
    (1e-8, complex(-4.5122999999999967e-16, 2.1799999999999988e-08)),
    (0.5, complex(-0.44478940490883184, 0.58178084042774199)),
    (5.0, complex(-1.5589952051232964, 0.76439502298080105)),
    (100.0, complex(-3.0564942812886593, 0.7843477805693896)),
    (1e6, complex(-7.6616635479307934, 0.78539805835910932)),
    (-100.0, complex(-3.0564942812886593, -0.7843477805693896)),
]:
    log_cf = squaredNormal.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    cf = squaredNormal.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(
        squaredNormal.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-12,
    )
assert squaredNormal.computeLogCharacteristicFunction(0.0) == 0.0
