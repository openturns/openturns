#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.WeibullMax(2.0, 1.5, -0.5)
assert distribution.getClassName() == "WeibullMax"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [-2.49188], 1e-5, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), -1.0)
ott.assert_almost_equal(point, [-1.0], 0.0, 0.0)

# Show PDF and CDF of point
eps = 1e-5

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [-0.206835], 1e-5, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -1.105829, 1e-6, 1e-6)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.330936, 1e-6, 1e-6)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.882497, 1e-6, 1e-6)
PDFgr = distribution.computePDFGradient(point)
ott.assert_almost_equal(PDFgr, [-0.217177, -0.180804, 0.206835], 1e-5, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
ott.assert_almost_equal(CDFgr, [0.0827341, 0.152925, -0.330936], 1e-5, 0.0)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [-0.776103], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 1e-6)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [-4.65622], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
)

ott.assert_almost_equal(distribution.computeEntropy(), 1.480087, 1e-6, 1e-6)
# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-4.66304], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [-0.510263], 1e-5, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-5, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(beta, 0.0537054, 1e-5, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-5.27485], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [-0.672444], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [-20.7578], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [-0.776103], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [-4.65622], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [-0.5], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [-2.30549], 1e-5, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [1.22587], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [-1.07199], 1e-5, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [4.3904], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [1.50276]), 1e-5, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [2.0, 1.5, -0.5], 0.0, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "WeibullMax"
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- WeibullMax: characteristic function matches Monte Carlo ---
ot.RandomGenerator.SetSeed(11)
weibull = ot.WeibullMax(2.0, 1.0, 0.0)
mcSample = weibull.getSample(500000)
u = 0.5
mcCF = sum(cmath.exp(1j * u * x[0]) for x in mcSample) / mcSample.getSize()
gotCF = weibull.computeCharacteristicFunction(u)
ott.assert_almost_equal([gotCF.real], [mcCF.real], 5e-3, 0.0)
ott.assert_almost_equal([gotCF.imag], [mcCF.imag], 5e-3, 0.0)

# Density at the support upper bound for alpha = 1: 1 / beta
edge = ot.WeibullMax(2.0, 1.0, -0.5)
ott.assert_almost_equal(edge.computePDF(-0.5), 0.5, 1e-12, 0.0)
ott.assert_almost_equal(edge.computeLogPDF(-0.5), -math.log(2.0), 1e-12, 0.0)
# Roughness: analytic value alpha / (2 * beta) * exp(lgamma(2 - 1/alpha) + (1/alpha - 1) * log(2))
ott.assert_almost_equal(
    ot.WeibullMax(1.0, 1.5).getRoughness(),
    1.5
    / 2.0
    * math.exp(math.lgamma(2.0 - 1.0 / 1.5) + (1.0 / 1.5 - 1.0) * math.log(2.0)),
)
# The L2 norm of the PDF diverges for alpha <= 0.5
with ott.assert_raises(Exception):
    ot.WeibullMax(1.0, 0.5).getRoughness()

# Mirror of WeibullMin: tiny |x| must stay finite, huge |x| is flat 0
tinyMax = ot.WeibullMax(1.5, 1.0, 0.0)
for x in [-1e-300, -1e-200, -1e-100]:
    assert math.isfinite(float(tinyMax.computePDF([x])))
    assert math.isfinite(float(tinyMax.computeDDF([x])[0]))
ott.assert_almost_equal(float(tinyMax.computeDDF([-1e-100])[0]), 0.4444444444444444, 1e-12, 0.0)
ott.assert_almost_equal(tinyMax.computeDDF([-1e308]), [0.0])
# Tiny beta: the DDF scale factor overflows on its own but the product
# with the other factors is representable
ott.assert_almost_equal(
    float(ot.WeibullMax(5e-155, 1.5, 0.0).computeDDF([-2.5e-155])[0]),
    1.807147502141423e307,
    1e-12,
    0.0,
)
