#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.LogUniform(-0.5, 1.5)
assert distribution.getClassName() == "LogUniform"

# Get mean and covariance
ott.assert_almost_equal(distribution.getMean(), [1.93758], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.getCovariance(), ot.CovarianceMatrix(1, [1.1752]), 1e-4, 0.0
)

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [2.1377483735183858], 1e-12, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0], 0.0, 0.0)

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [-0.5], 1e-12, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -0.693147, 1e-6, 0.0)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.5, 1e-12, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.25, 1e-12, 0.0)
CCDF = distribution.computeComplementaryCDF(point)
ott.assert_almost_equal(CCDF, 0.75, 1e-12, 0.0)
CF = distribution.computeCharacteristicFunction(point[0])
ott.assert_almost_equal([CF.real], [-0.089619617796325171], 1e-12, 0.0)
ott.assert_almost_equal([CF.imag], [0.53192379992471173], 1e-12, 0.0)
logCF = distribution.computeLogCharacteristicFunction(point[0])
ott.assert_almost_equal([logCF.real], [-0.61725964213876217], 1e-12, 0.0)
ott.assert_almost_equal([logCF.imag], [1.7377108115955473], 1e-12, 0.0)
PDFgr = distribution.computePDFGradient(point)
ott.assert_almost_equal(PDFgr, [0.25, -0.25], 1e-12, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
ott.assert_almost_equal(CDFgr, [-0.375, -0.125], 1e-12, 0.0)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [4.0552], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 0.0)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [0.67032], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 0.0
)
ott.assert_almost_equal(distribution.computeEntropy(), 1.193147, 1e-6, 0.0)

# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [0.606531], 1e-6, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [4.0552], 1e-5, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-12, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(beta, 0.12329848197059994, 1e-12, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [0.637628], 1e-6, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [4.26311], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-12, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [0.606531], 1e-6, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [4.0552], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-12, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [0.67032], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [4.48169], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-12, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [1.93758], 1e-5, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [1.08407], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [0.67539], 1e-5, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [2.300422], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [1.1752]), 1e-4, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [-0.5, 1.5], 0.0, 0.0)
standard = distribution.getStandardRepresentative()
assert standard.getImplementation().getClassName() == "LogUniform"

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipPDFAtLowerBound()  # the density is 1 / (a * (log(b) - log(a))) at the finite lower bound
validation.run()

# --- LogUniform: characteristic function at zero, DDF at the atom ---
ott.assert_almost_equal(
    [ot.LogUniform(1.0, 2.0).computeCharacteristicFunction(0.0).real],
    [1.0],
    0.0,
    0.0,
)
ott.assert_almost_equal(ot.LogUniform(1.0, 2.0).computeDDF([1.0]), [0.0], 0.0, 0.0)

# Density at the finite lower bound: 1 / (a * (log(b) - log(a)))
a = math.exp(-0.5)
ott.assert_almost_equal(distribution.computePDF(a), math.exp(0.5) / 2.0, 1e-12, 0.0)
ott.assert_almost_equal(distribution.computeLogPDF(a), -math.log(2.0) + 0.5, 1e-12, 0.0)
ott.assert_almost_equal(
    distribution.computePDFGradient([a]),
    [math.exp(0.5) / 4.0, -math.exp(0.5) / 4.0],
    1e-12,
    0.0,
)

# Kurtosis: compare with values from the exact raw moments, narrow to wide ranges
for aLog, bLog, ref in [
    (0.0, 1.0, 1.929749968),
    (-10.0, 10.0, 18.81069958),
    (0.0, 1e-3, 1.800000131),
    (5.0, 5.001, 1.800000131),
    (200.0, 201.0, 1.929749968),
    (-360.0, 0.0, 358.6741051),
    (-100.0, 100.0, 198.6801007),
    (0.0, 2.281e-8, 1.8),
    (-1e162, 0.0, 1e162),
    (0.0, 0.35, 1.816074342),
    (0.0, 4.0, 3.572823412),
    (0.0, 8.0, 7.072751457),
]:
    narrow = ot.LogUniform(aLog, bLog)
    narrow.getCovariance()  # the result must not depend on the cached covariance
    ott.assert_almost_equal(narrow.getKurtosis(), [ref], 1e-8, 0.0)

# Skewness: compare with values from the exact raw moments, narrow to wide ranges
for aLog, bLog, ref in [
    (0.0, 1e-300, 3.4641016151377546e-301),
    (0.0, 9.99e-9, 3.4606375135226165e-9),
    (0.0, 1e-7, 3.4641016151377542e-8),
    (1.0, 1.00001, 3.4641016151581117e-6),
    (0.0, 1e-3, 3.4641015917688156e-4),
    (5.0, 5.001, 3.4641015917699724e-4),
    (0.0, 1e-2, 3.4640992782481037e-3),
    (0.0, 0.35, 0.12114358722492434),
    (0.0, 1.0, 0.34411531349415034),
    (200.0, 201.0, 0.34411531349415034),
    (0.0, 7.999, 2.1805649188738766),
    (0.0, 8.0, 2.1807577753560642),
    (-10.0, 10.0, 3.9012345670530232),
    (-360.0, 0.0, 17.814008897755915),
    (-1e162, 0.0, 9.4280904158206334e80),
]:
    ott.assert_almost_equal(
        ot.LogUniform(aLog, bLog).getSkewness(), [ref], 1e-14, 0.0
    )

# Mean and standard deviation: compare with exact values, narrow to wide ranges
for aLog, bLog, refMean, refStd in [
    (0.0, 1e-7, 1.0000000500000017, 2.8867514902857006e-8),
    (1.0, 1.00001, 2.7182954199134924, 7.8470429621647767e-6),
    (0.0, 1e-3, 1.0005001667083417, 2.8881951787983398e-4),
    (5.0, 5.001, 148.48739042383955, 0.042864617059043589),
    (0.0, 1.0, 1.7182818284590452, 0.49197114493917766),
    (0.0, 8.0, 372.49474838021603, 645.468440329116),
    (-10.0, 10.0, 1101.3232874703393, 3303.969869977673),
    (-360.0, 0.0, 2.7777777777777778e-3, 0.037164133778499033),
]:
    distribution = ot.LogUniform(aLog, bLog)
    ott.assert_almost_equal(distribution.getMean(), [refMean], 1e-14, 0.0)
    ott.assert_almost_equal(distribution.getStandardDeviation(), [refStd], 1e-14, 0.0)
