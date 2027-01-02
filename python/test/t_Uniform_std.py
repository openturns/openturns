#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.Uniform(-0.5, 1.5)
assert distribution.getClassName() == "Uniform"

# Get mean and covariance
mean = distribution.getMean()
ott.assert_almost_equal(mean, [0.5], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [0.333333]), 1e-5, 0.0)

# Is this distribution elliptical ?
assert distribution.isElliptical()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [0.759753], 1e-5, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0], 0.0, 0.0)

# Show PDF and CDF of point
eps = 1e-5

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [0.0], 0.0, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -0.693147, 1e-6, 1e-6)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.500000, 1e-6, 1e-6)

# Density at the support edges, see #2928 (mixture junction values)
edge = ot.Uniform(2.0, 4.0)
ott.assert_almost_equal(edge.computePDF(2.0), 0.5, 0.0, 0.0)
ott.assert_almost_equal(edge.computePDF(4.0), 0.5, 0.0, 0.0)
ott.assert_almost_equal(edge.computeLogPDF(2.0), math.log(0.5), 1e-12, 0.0)
ott.assert_almost_equal(edge.computePDFGradient([2.0]), [0.25, -0.25], 1e-12, 0.0)
ott.assert_almost_equal(edge.computePDFGradient([4.0]), [0.25, -0.25], 1e-12, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.750000, 1e-6, 1e-6)
CCDF = distribution.computeComplementaryCDF(point)
ott.assert_almost_equal(CCDF, 0.250000, 1e-6, 1e-6)
CF = distribution.computeCharacteristicFunction(point[0])
ott.assert_almost_equal([CF.real, CF.imag], [0.738460262604, 0.403422680111], 1e-9, 0.0)
PDFgr = distribution.computePDFGradient(point)
ott.assert_almost_equal(PDFgr, [0.25, -0.25], 1e-5, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
ott.assert_almost_equal(CDFgr, [-0.125, -0.375], 1e-5, 0.0)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [1.4], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 1e-6)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [-0.4], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
)
ott.assert_almost_equal(distribution.computeEntropy(), 0.693147, 1e-6, 1e-6)
# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-0.45], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [1.45], 1e-5, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-9, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(beta, 0.5, 1e-9, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-0.45], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [1.45], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-9, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [-0.5], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [1.4], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-9, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [-0.4], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [1.5], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-9, 0.0)
mean = distribution.getMean()
ott.assert_almost_equal(mean, [0.5], 1e-5, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [0.57735], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [0.0], 0.0, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [1.8], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [0.333333]), 1e-5, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [-0.5, 1.5], 0.0, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "Uniform"
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipPDFAtLowerBound()  # the density is 1/(b-a) at the finite lower bound, see #2928
validation.run()

# --- Uniform: gradient agrees with density at the atom ---
ott.assert_almost_equal(
    ot.Uniform(0.0, 1.0).computePDFGradient([0.0]), [1.0, -1.0], 0.0, 0.0
)
with ott.assert_raises(Exception):
    ot.UniformFactory().build(ot.Sample([[1.0], [1.0], [1.0]]))

# --- Uniform: centered formula for a shifted, narrow support ---
shiftedUniform = ot.Uniform(1e6, 1e6 + 1.0)
for x, reference in [
    (1e-10, complex(0.999999994999995004, 0.000100000049833333087)),
    (-1e-10, complex(0.999999994999995004, -0.000100000049833333087)),
    (1e-12, complex(0.999999999999499999, 0.000001000000499999833)),
    (1.0, complex(0.949140941185485213, 0.136113416051658423)),
]:
    cf = shiftedUniform.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf, reference, 1e-12, 0.0)
    ott.assert_almost_equal(
        cf, shiftedUniform.computeCharacteristicFunction(-x).conjugate(), 1e-12, 0.0
    )

# --- Uniform: direct logarithmic characteristic function and branch signs ---
uniform = ot.Uniform(1.0, 3.0)
for x, reference in [
    (1e-9, complex(-1.6666666666666669e-19, 2.0e-09)),
    (1e-5, complex(-1.6666666666722225e-11, 2.0000000000000002e-05)),
    (0.5, complex(-0.042019505825368962, 1.0)),
    (4.0, complex(-1.6649473251870144, 8.0 + math.pi)),
    (10.0, complex(-2.911352319091274, 20.0 + math.pi)),
    (100.0, complex(-5.2856664457514536, 200.0 + math.pi)),
]:
    log_cf = uniform.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    neg_log_cf = uniform.computeLogCharacteristicFunction(-x)
    ott.assert_almost_equal(neg_log_cf, log_cf.conjugate(), 1e-12, 1e-12)
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        uniform.computeCharacteristicFunction(x),
        1e-12,
        1e-12,
    )
for x in [1e-10, -1e-10, 1e-12, 1.0, -1.0]:
    log_cf = shiftedUniform.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        shiftedUniform.computeCharacteristicFunction(x),
        1e-12,
        1e-12,
    )
assert uniform.computeLogCharacteristicFunction(0.0) == 0.0

# Large location: the ordinary CF keeps the signed sinc factor separate from
# the location phase instead of reconstructing it from the unwrapped log-CF.
largePhaseUniform = ot.Uniform(1e16, 1e16 + 4.0).computeCharacteristicFunction(2.0)
ott.assert_almost_equal(largePhaseUniform.real, 0.11312156364903121, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseUniform.imag, -0.15165878772467276, 1e-12, 0.0)

# A two-unit width at a large location keeps the location and half-width
# phases separate instead of rounding the midpoint first.
largeOffsetUniform = ot.Uniform(1e16, 1e16 + 2.0)
largeOffsetCF = largeOffsetUniform.computeCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeOffsetCF,
    complex(-0.8367629176863547, -0.08888890739901167),
    1e-12,
    0.0,
)
largeOffsetLogCF = largeOffsetUniform.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeOffsetLogCF,
    complex(-0.17260374626909167, -3.03576005801722),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cmath.exp(largeOffsetLogCF), largeOffsetCF, 1e-12, 1e-12)
