#! /usr/bin/env python

import cmath

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.Gumbel(0.5, -0.5)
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

# Test for NaN in far left tail
far_left = [-1000.0]
ott.assert_almost_equal(distribution.computePDF(far_left), 0.0)
ott.assert_almost_equal(distribution.computeDDF(far_left), [0.0])
ott.assert_almost_equal(distribution.computePDFGradient(far_left), [0.0, 0.0])
ott.assert_almost_equal(distribution.computeCDFGradient(far_left), [0.0, 0.0])

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# Single-parameter constructor defaults the location to zero, see #2509
single = ot.Gumbel(1.0)
assert single == ot.Gumbel(1.0, 0.0)
ott.assert_almost_equal(single.getParameter(), [1.0, 0.0], 0.0, 0.0)

# --- Gumbel: continuous log-Gamma branch for large arguments ---
gumbel = ot.Gumbel(1.0, 0.0)
for x, reference in [
    (480.0, complex(-749.976405276394736, -2484.202554425190794)),
    (-480.0, complex(-749.976405276394736, 2484.202554425190794)),
    (1000.0, complex(-1566.423510622200878, -5908.540593812198389)),
    (-1000.0, complex(-1566.423510622200878, 5908.540593812198389)),
]:
    logcf = gumbel.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(logcf, reference, 1e-13, 0.0)
    ott.assert_almost_equal(
        gumbel.computeLogCharacteristicFunction(-x),
        logcf.conjugate(),
        1e-13,
        0.0,
    )

# Large location: the centered phase stays separate from the location phase.
shiftedGumbel = ot.Gumbel(1.0, 1e16)
shiftedCf = shiftedGumbel.computeCharacteristicFunction(1.0)
shiftedLogCf = shiftedGumbel.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    shiftedCf, complex(-0.4326540963004485, 0.2912721887454679), 1e-12, 0.0
)
ott.assert_almost_equal(
    shiftedLogCf, complex(-0.6509231993018564, 2.5490655696299), 1e-12, 1e-12
)
ott.assert_almost_equal(cmath.exp(shiftedLogCf), shiftedCf, 1e-12, 0.0)
ott.assert_almost_equal(
    cmath.exp(shiftedGumbel.computeLogCharacteristicFunction(-1.0)),
    shiftedCf.conjugate(),
    1e-12,
    0.0,
)
