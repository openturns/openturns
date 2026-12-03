#! /usr/bin/env python

import math as m
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.Beta(2.0, 3.0, -1.0, 2.0)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Define a point
point = ot.Point(distribution.getDimension(), 1.5)
print("Point= ", repr(point))

# Show PDF and CDF of point
eps = 1e-5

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

ot.RandomGenerator.SetSeed(1)
ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- Beta: endpoint density, DDF guard, Arcsine shortcut, roughness guard ---
ott.assert_almost_equal(ot.Beta(3.0, 1.0, 0.0, 2.0).computePDF(2.0), 1.5, 1e-12, 0.0)
ott.assert_almost_equal(
    ot.Beta(3.0, 1.0, 0.0, 2.0).computeLogPDF(2.0), m.log(1.5), 1e-12, 0.0
)
ott.assert_almost_equal(ot.Beta(2.0, 1.0, 0.0, 1.0).computeDDF([1.0]), [0.0], 0.0, 0.0)
assert (
    ot.Beta(0.5, 0.5, -1.0, 1.0)
    .getStandardRepresentative()
    .getImplementation()
    .getClassName()
    == "Arcsine"
)
with ott.assert_raises(Exception):
    ot.Beta(0.3, 0.4).getRoughness()
with ott.assert_raises(Exception):
    ot.BetaMuSigma().setValues([0.5, 10.0, 0.0, 1.0])
with ott.assert_raises(Exception):
    ot.BetaMuSigma()([0.5, 10.0, 0.0, 1.0])

# A point strictly below the upper bound must not be normalized to it:
# (x - a) / (b - a) rounds to 1.0 for x = nextafter(b, a), which used to
# return a zero density even though x is inside the support.
xUpper = 1.0 - 2.0**-53
for alpha, beta in [(2.0, 0.5), (0.5, 2.0), (3.0, 1.0), (2.0, 2.0)]:
    betaDistribution = ot.Beta(alpha, beta, -1.0, 1.0)
    logBeta = m.lgamma(alpha) + m.lgamma(beta) - m.lgamma(alpha + beta)
    expectedLogPDF = (
        (1.0 - alpha - beta) * m.log(2.0)
        - logBeta
        + (alpha - 1.0) * m.log(xUpper + 1.0)
        + (beta - 1.0) * m.log(1.0 - xUpper)
    )
    assert betaDistribution.computePDF(xUpper) > 0.0
    ott.assert_almost_equal(
        betaDistribution.computeLogPDF(xUpper), expectedLogPDF, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        betaDistribution.computePDF(xUpper), m.exp(expectedLogPDF), 1e-12, 1e-30
    )

# Endpoint log-densities must stay in the log domain: the beta/(b-a) ratio may
# overflow (was +inf) or underflow (was -inf) although the log-density is finite
ott.assert_almost_equal(
    ot.Beta(1.0, 2.0, 0.0, 1e-308).computeLogPDF(0.0),
    m.log(2.0) - m.log(1e-308),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.Beta(2.0, 1.0, 0.0, 1e-308).computeLogPDF(1e-308),
    m.log(2.0) - m.log(1e-308),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.Beta(1.0, 1e-300, 0.0, 1e300).computeLogPDF(0.0),
    m.log(1e-300) - m.log(1e300),
    1e-12,
    0.0,
)
