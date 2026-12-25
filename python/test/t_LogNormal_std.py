#! /usr/bin/env python

import cmath
import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.LogNormal(-1.0, 1.5, -0.5)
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
point = ot.Point(distribution.getDimension(), 1.0)
print("Point= ", repr(point))

# Show PDF and CDF at point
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
validation.setStandardDeviationTolerance(0.1)  # estimator is slow to converge
validation.setSkewnessTolerance(0.45)  # estimator is slow to converge
validation.setCorrelationTolerance(0.1)
validation.run()

# Test that setSigmaLog updates the normalization factor
dist = ot.LogNormal(0.0, 1.0, 0.0)
point = [1.0]
dist.setSigmaLog(2.0)
dist_fresh = ot.LogNormal(0.0, 2.0, 0.0)
ott.assert_almost_equal(dist.computePDF(point), dist_fresh.computePDF(point))

# NaN location parameters are rejected in all native parameter sets
with ott.assert_raises(TypeError):
    ot.LogNormalMuSigma(float("nan"), 3.3, -0.5)
with ott.assert_raises(TypeError):
    ot.LogNormalMuSigmaOverMu(float("nan"), 5.24, -0.5)
with ott.assert_raises(TypeError):
    ot.LogNormalMuErrorFactor(float("nan"), 1.5, -0.5)

# --- LogNormal helpers validate their inputs ---
with ott.assert_raises(Exception):
    ot.LogNormalMuSigma().setValues([0.0, -1.0, 0.0])
with ott.assert_raises(Exception):
    ot.LogNormalMuSigmaOverMu().setValues([0.0, 0.5, -1.0])
with ott.assert_raises(Exception):
    ot.LogNormalMuErrorFactor().setValues([0.0, 0.5, 0.0])
with ott.assert_raises(Exception):
    ot.GammaMuSigma().setValues([0.0, -1.0, 0.0])
with ott.assert_raises(Exception):
    ot.WeibullMaxMuSigma().setValues([2.0, 1.0, 0.0])
with ott.assert_raises(Exception):
    ot.WeibullMinMuSigma().setValues([0.0, 1.0, 2.0])

# Quantile at the finite lower bound is exact (no exp/log roundoff)
bounded = ot.LogNormal(0.0, 0.5, 1.0)
lower = bounded.getRange().getLowerBound()[0]
ott.assert_almost_equal(bounded.computeQuantile(0.0)[0], lower, 0.0, 0.0)
ott.assert_almost_equal(bounded.computeQuantile(1.0, True)[0], lower, 0.0, 0.0)

# LogNormalMuErrorFactor first parameter is muLog (unrestricted): negative values round-trip
for native in ([0.0, 1.0, 0.0], [-1.0, 0.5, -0.5], [-1.0, 0.246, -2.0]):
    inv = ot.LogNormalMuErrorFactor().inverse(native)
    ott.assert_almost_equal(ot.LogNormalMuErrorFactor(*inv).evaluate(), native)
    ott.assert_almost_equal(
        ot.LogNormalMuSigma(*ot.LogNormalMuSigma().inverse(native)).evaluate(), native
    )
    ott.assert_almost_equal(
        ot.LogNormalMuSigmaOverMu(
            *ot.LogNormalMuSigmaOverMu().inverse(native)
        ).evaluate(),
        native,
    )

# --- LogNormal: the location phase must be applied after conjugation ---
shifted = ot.LogNormal(0.0, 1.0, 2.0)
references = [
    (1.0, complex(-0.6028016382608262, 0.0983694534475474)),
    (-1.0, complex(-0.6028016382608262, -0.0983694534475474)),
    (2.0, complex(0.2590478275817076, -0.2863395940967027)),
    (-2.0, complex(0.2590478275817076, 0.2863395940967027)),
]
for x, reference in references:
    cf = shifted.computeCharacteristicFunction(x)
    logcf = shifted.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cf, reference, 1e-11, 1e-12)
    ott.assert_almost_equal(cmath.exp(logcf), reference, 1e-11, 1e-12)
    ott.assert_almost_equal(logcf.real, math.log(abs(reference)), 1e-11, 1e-12)
for x in [0.1, 1.0, 2.0, 5.0]:
    logcf = shifted.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(
        shifted.computeLogCharacteristicFunction(-x), logcf.conjugate(), 1e-11, 1e-12
    )
