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

# --- WeibullMax: direct logarithmic characteristic function ---
assert ot.WeibullMax(2.0, 0.5, -0.5).computeLogCharacteristicFunction(0.0) == 0.0
# X = gamma - beta W for a standard Weibull W, so the standard WeibullMax
# characteristic function is the conjugate of the standard WeibullMin one.
for alpha_value, x in [
    (0.25, 0.001),
    (0.5, 20.0),
    (1.5, 5.0),
    (2.0, 1.0),
    (5.0, 50.0),
]:
    weibull_min = ot.WeibullMin(1.0, alpha_value, 0.0)
    weibull_max = ot.WeibullMax(1.0, alpha_value, 0.0)
    if (
        (alpha_value, x) == (5.0, 50.0)
        and not ot.PlatformInfo.HasFeature("mpfr")
        and not ot.PlatformInfo.HasFeature("boost")
    ):
        # Without either multiprecision backend, only the generic PDF
        # quadrature fallback remains; it preserves a finite result and the
        # log/CF consistency even when the tiny reference is below its noise.
        for distribution in [weibull_min, weibull_max]:
            log_cf = distribution.computeLogCharacteristicFunction(x)
            cf = distribution.computeCharacteristicFunction(x)
            assert math.isfinite(log_cf.real) and math.isfinite(log_cf.imag)
            assert math.isfinite(cf.real) and math.isfinite(cf.imag)
            ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-10, 1e-12)
        continue
    min_log_cf = weibull_min.computeLogCharacteristicFunction(x)
    max_log_cf = weibull_max.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(max_log_cf, min_log_cf.conjugate(), 1e-12, 1e-12)
    max_cf = weibull_max.computeCharacteristicFunction(x)
    ott.assert_almost_equal(max_cf, weibull_min.computeCharacteristicFunction(x).conjugate(), 1e-10, 1e-12)
    ott.assert_almost_equal(cmath.exp(max_log_cf), max_cf, 1e-10, 1e-12)

# Exponential special case (alpha = 1): X = gamma - beta W.
weibull_exponential = ot.WeibullMax(2.0, 1.0, -0.5)
for x in [0.7, -3.0]:
    expected = 1j * x * (-0.5) - cmath.log(1.0 + 1j * x * 2.0)
    ott.assert_almost_equal(
        weibull_exponential.computeLogCharacteristicFunction(x),
        expected,
        1e-12,
        1e-12,
    )

# Location and scale are factored out exactly.
weibull_standard = ot.WeibullMax(1.0, 1.5, 0.0)
weibull_shifted = ot.WeibullMax(2.0, 1.5, -0.5)
for x in [1.0e-8, 0.3, -2.0, 5.0]:
    log_cf = weibull_shifted.computeLogCharacteristicFunction(x)
    expected = 1j * x * (-0.5) + weibull_standard.computeLogCharacteristicFunction(
        x * 2.0
    )
    ott.assert_almost_equal(log_cf, expected, 1e-12, 1e-12)
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        weibull_shifted.computeCharacteristicFunction(x),
        1e-10,
        1e-12,
    )

# The saddle contribution dominates the retained endpoint beyond the double
# underflow threshold of the CF, so it must not be discarded as negligible.
largeSaddleMax = ot.WeibullMax(1.0, 200.0, 0.0)
largeSaddleMaxLogCF = largeSaddleMax.computeLogCharacteristicFunction(100000.0)
assert math.isfinite(largeSaddleMaxLogCF.real)
assert math.isfinite(largeSaddleMaxLogCF.imag)
ott.assert_almost_equal(
    largeSaddleMaxLogCF,
    complex(-806.2597348893302, 0.758049151080059),
    1e-9,
    1e-9,
)
assert abs(largeSaddleMax.computeCharacteristicFunction(100000.0)) == 0.0

# At a huge argument the characteristic function underflows to zero while
# its logarithm stays finite.
alpha_two = ot.WeibullMax(1.0, 2.0, 0.0)
huge_arg = 1.0e308
log_cf_huge = alpha_two.computeLogCharacteristicFunction(huge_arg)
assert math.isfinite(log_cf_huge.real) and math.isfinite(log_cf_huge.imag)
ott.assert_almost_equal(
    log_cf_huge.real,
    math.log(2.0) - 2.0 * math.log(huge_arg),
    1e-10,
    1e-8,
)
assert abs(alpha_two.computeCharacteristicFunction(huge_arg)) == 0.0

# The conjugate symmetry with WeibullMin also holds in the huge-argument
# asymptotic regime, where both characteristic functions underflow.
for alpha_value in [0.5, 1.5, 5.0]:
    weibull_min = ot.WeibullMin(1.0, alpha_value, 0.0)
    weibull_max = ot.WeibullMax(1.0, alpha_value, 0.0)
    min_log_cf = weibull_min.computeLogCharacteristicFunction(huge_arg)
    max_log_cf = weibull_max.computeLogCharacteristicFunction(huge_arg)
    assert math.isfinite(min_log_cf.real) and math.isfinite(min_log_cf.imag)
    assert math.isfinite(max_log_cf.real) and math.isfinite(max_log_cf.imag)
    ott.assert_almost_equal(max_log_cf, min_log_cf.conjugate(), 1e-12, 1e-12)
    if min_log_cf.real < -745.0:
        assert abs(weibull_max.computeCharacteristicFunction(huge_arg)) == 0.0
    else:
        assert abs(weibull_max.computeCharacteristicFunction(huge_arg)) > 0.0

# Large location: the ordinary CF multiplies the standard value by the
# location exponential directly.
largePhaseWeibullMax = ot.WeibullMax(1.0, 1.0, 1e16).computeCharacteristicFunction(1.0)
ott.assert_almost_equal(largePhaseWeibullMax.real, 0.07675990423694623, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseWeibullMax.imag, 0.7029281023700327, 1e-12, 0.0)
largePhaseWeibullMaxLogCF = ot.WeibullMax(1.0, 1.0, 1e16).computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largePhaseWeibullMaxLogCF,
    complex(-0.34657359027997264, 1.4620270857649185),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(largePhaseWeibullMaxLogCF),
    largePhaseWeibullMax,
    1e-12,
    0.0,
)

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
