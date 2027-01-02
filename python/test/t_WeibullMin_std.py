#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.WeibullMin(2.0, 1.5, -0.5)
assert distribution.getClassName() == "WeibullMin"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [1.49188], 1e-5, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0], 0.0, 0.0)

# Show PDF and CDF of point
eps = 1e-5

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [-0.107263], 1e-5, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -1.081042, 1e-6, 1e-6)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.339242, 1e-6, 1e-6)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.477703, 1e-6, 1e-6)
PDFgr = distribution.computePDFGradient(point)
ott.assert_almost_equal(PDFgr, [-0.0891733, 0.191956, 0.107263], 1e-5, 0.0)

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
ott.assert_almost_equal(CDFgr, [-0.254431, -0.0975938, -0.339242], 1e-5, 0.0)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [3.65622], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 1e-6)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [-0.223897], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
)

ott.assert_almost_equal(distribution.computeEntropy(), 1.480087, 1e-6, 1e-6)
# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-0.48974], 1e-4, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [3.66304], 1e-4, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-5, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(beta, 0.0537054, 1e-5, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-0.327556], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [4.27485], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [-0.5], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [3.65622], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [-0.223897], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [19.7578], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [1.30549], 1e-5, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [1.22587], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [1.07199], 1e-5, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [4.3904], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [1.50276]), 1e-5, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [2.0, 1.5, -0.5], 0.0, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "WeibullMin"
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- WeibullMin: characteristic function matches Monte Carlo ---
ot.RandomGenerator.SetSeed(11)
weibull = ot.WeibullMin(2.0, 1.0, 0.0)
mcSample = weibull.getSample(500000)
u = 0.5
mcCF = sum(cmath.exp(1j * u * x[0]) for x in mcSample) / mcSample.getSize()
gotCF = weibull.computeCharacteristicFunction(u)
ott.assert_almost_equal([gotCF.real], [mcCF.real], 5e-3, 0.0)
ott.assert_almost_equal([gotCF.imag], [mcCF.imag], 5e-3, 0.0)

# Density at the support lower bound for alpha = 1: 1 / beta
edge = ot.WeibullMin(2.0, 1.0, -0.5)
ott.assert_almost_equal(edge.computePDF(-0.5), 0.5, 1e-12, 0.0)
ott.assert_almost_equal(edge.computeLogPDF(-0.5), -math.log(2.0), 1e-12, 0.0)
# Roughness: analytic value alpha / (2 * beta) * exp(lgamma(2 - 1/alpha) + (1/alpha - 1) * log(2))
ott.assert_almost_equal(
    ot.WeibullMin(1.0, 1.5).getRoughness(),
    1.5
    / 2.0
    * math.exp(math.lgamma(2.0 - 1.0 / 1.5) + (1.0 / 1.5 - 1.0) * math.log(2.0)),
)
# The L2 norm of the PDF diverges for alpha <= 0.5
with ott.assert_raises(Exception):
    ot.WeibullMin(1.0, 0.5).getRoughness()

# --- WeibullMin: direct logarithmic characteristic function ---
assert ot.WeibullMin(2.0, 0.5, -0.5).computeLogCharacteristicFunction(0.0) == 0.0
weibull_half = ot.WeibullMin(1.0, 0.5, 0.0)
for x, expected_cf in [
    (1.0, complex(0.5348779745335176, 0.2705135801622141)),
    (20.0, complex(0.13857064877519355, 0.11686638910229838)),
]:
    cf = weibull_half.computeCharacteristicFunction(x)
    log_cf = weibull_half.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cf, expected_cf, 1e-10, 1e-12)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(
        weibull_half.computeCharacteristicFunction(-x),
        cf.conjugate(),
        1e-10,
        1e-12,
    )
    ott.assert_almost_equal(
        weibull_half.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-14,
    )

# Independent high-precision rotated-contour references span the moment
# series, asymptotic and contour regimes.
weibull_logcf_cases = [
    (0.1, 1.0, complex(0.6109572672852682, 0.05749553644669619),
     -0.48831966263562655, 0.09383095252919553),
    (0.25, 0.001, complex(0.9939189267480514, 0.01789076650800263),
     -0.005937660429573749, 0.017998283512441075),
    (0.5, 1000.0, complex(0.019811765043022504, 0.019321590036163904),
     -3.5872752536739296, 0.7728730585859768),
    (0.75, 1.0, complex(0.5047210410606743, 0.39113366260494583),
     -0.44857642828717635, 0.6592789434599261),
    (1.5, 5.0, complex(-0.0774008068582195, 0.11171088860791027),
     -1.995798124228852, 2.1767190959426064),
    (1.5, 20.0, complex(-0.010500254415214647, 0.01089296402137945),
     -4.191086436493816, 2.3378398183210968),
    (2.0, 1.0, complex(0.5755636164979777, 0.6901942235215715),
     -0.10681847701074744, 0.875714613217059),
    (5.0, 5.0, complex(-0.038288646576131744, -0.5711426897508567),
     -0.5578741487328271, -1.637734839189954),
    (0.9999, 1000.0, complex(1.1583777264361024e-6, 0.0010006473820651778),
     -6.907107436327142, 1.5696386990133726),
    (2.0001, 100.0, complex(-0.0002000464094797709, -3.144209240259972e-8),
     -8.516961158584385, -3.1414354796008905),
    (5.0, 50.0, complex(5.227877246553157e-12, 3.8398823450853803e-7),
     -14.77265392403608, 1.5707827121140903),
    (10.0, 100.0, complex(-1.0128164028775287e-8, 1.2713122620831808e-8),
     -17.934906597475379, 2.2435035106825016),
    (20.0, 1000.0, complex(4.053259915332229e-43, 2.7749795508886203e-41),
     -93.385238771825513, 1.5561909157431546),
    (50.0, 1000.0, complex(2.103132272148299e-14, -3.018941438224735e-14),
     -30.933471582267327, -0.9623251865507723),
    (100.0, 10000.0, complex(-7.832250631704324e-71, -4.134262463099766e-71),
     -161.3023983399089, -2.655913178932927),
]
mpfr_available = ot.PlatformInfo.HasFeature("mpfr")
boost_available = ot.PlatformInfo.HasFeature("boost")
for alpha_value, x, cf_ref, log_real_ref, log_imag_ref in weibull_logcf_cases:
    weibull = ot.WeibullMin(1.0, alpha_value, 0.0)
    if not mpfr_available and not boost_available and (alpha_value, x) in [
        (5.0, 50.0),
        (10.0, 100.0),
        (20.0, 1000.0),
        (50.0, 1000.0),
        (100.0, 10000.0),
    ]:
        # Without either multiprecision backend, only the generic PDF
        # quadrature fallback remains; it preserves a finite result and the
        # log/CF consistency even when the tiny reference is below its noise.
        cf = weibull.computeCharacteristicFunction(x)
        log_cf = weibull.computeLogCharacteristicFunction(x)
        assert math.isfinite(cf.real) and math.isfinite(cf.imag)
        assert math.isfinite(log_cf.real) and math.isfinite(log_cf.imag)
        ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-10, 1e-12)
        continue
    cf = weibull.computeCharacteristicFunction(x)
    log_cf = weibull.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cf, cf_ref, 1e-10, 1e-300)
    ott.assert_almost_equal(log_cf.real, log_real_ref, 1e-10, 1e-10)
    ott.assert_almost_equal(log_cf.imag, log_imag_ref, 1e-10, 1e-10)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-10, 1e-300)

# The saddle contribution dominates the retained endpoint beyond the double
# underflow threshold of the CF, so it must not be discarded as negligible.
largeSaddleMin = ot.WeibullMin(1.0, 200.0, 0.0)
largeSaddleMinLogCF = largeSaddleMin.computeLogCharacteristicFunction(100000.0)
assert math.isfinite(largeSaddleMinLogCF.real)
assert math.isfinite(largeSaddleMinLogCF.imag)
ott.assert_almost_equal(
    largeSaddleMinLogCF,
    complex(-806.2597348893302, -0.758049151080059),
    1e-9,
    1e-9,
)
assert abs(largeSaddleMin.computeCharacteristicFunction(100000.0)) == 0.0

# At an argument near the negative real axis the branch of the logarithm is
# immaterial, but the exponentiated value remains accurate.
alpha_two = ot.WeibullMin(1.0, 2.0, 0.0)
log_cf_two = alpha_two.computeLogCharacteristicFunction(20.0)
ott.assert_almost_equal(
    log_cf_two.real, -5.283045822067702, 1e-10, 1e-10
)
ott.assert_almost_equal(
    cmath.exp(log_cf_two),
    complex(-0.005076943751970562, -8.892639711457887e-19),
    1e-10,
    1e-12,
)
# At a huge argument the characteristic function underflows to zero while
# its logarithm stays finite.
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

# At huge arguments the leading endpoint term dominates for every shape and
# the logarithm stays finite even when the characteristic function underflows.
for alpha_value, phase_reference in [
    (0.5, 0.25 * math.pi),
    (1.5, 0.75 * math.pi),
    (5.0, 0.5 * math.pi),
]:
    weibull_huge = ot.WeibullMin(1.0, alpha_value, 0.0)
    log_cf_huge = weibull_huge.computeLogCharacteristicFunction(huge_arg)
    expected_real = (
        math.log(alpha_value)
        + math.lgamma(alpha_value)
        - alpha_value * math.log(huge_arg)
    )
    assert math.isfinite(log_cf_huge.real) and math.isfinite(log_cf_huge.imag)
    ott.assert_almost_equal(log_cf_huge.real, expected_real, 1e-12, 1e-9)
    ott.assert_almost_equal(
        math.remainder(log_cf_huge.imag - phase_reference, 2.0 * math.pi),
        0.0,
        1e-12,
        1e-12,
    )
    if expected_real < -745.0:
        assert abs(weibull_huge.computeCharacteristicFunction(huge_arg)) == 0.0
    else:
        cf_huge = weibull_huge.computeCharacteristicFunction(huge_arg)
        assert abs(cf_huge) > 0.0
        ott.assert_almost_equal(cf_huge, cmath.exp(log_cf_huge), 1e-12, 0.0)

# Exponential special case (alpha = 1): exponential is exact.
weibull_exponential = ot.WeibullMin(2.0, 1.0, -0.5)
for x in [0.7, -3.0]:
    expected = 1j * x * (-0.5) - cmath.log(1.0 - 1j * x * 2.0)
    ott.assert_almost_equal(
        weibull_exponential.computeLogCharacteristicFunction(x),
        expected,
        1e-12,
        1e-12,
    )
# The location phase and scale are factored out exactly.
weibull_standard = ot.WeibullMin(1.0, 1.5, 0.0)
weibull_shifted = ot.WeibullMin(2.0, 1.5, -0.5)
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

# Large location: the ordinary CF multiplies the standard value by the
# location exponential directly.
largePhaseWeibullMin = ot.WeibullMin(1.0, 1.0, 1e16).computeCharacteristicFunction(1.0)
ott.assert_almost_equal(largePhaseWeibullMin.real, -0.7029281023700326, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseWeibullMin.imag, 0.0767599042369464, 1e-12, 0.0)
largePhaseWeibullMinLogCF = ot.WeibullMin(1.0, 1.0, 1e16).computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largePhaseWeibullMinLogCF,
    complex(-0.34657359027997264, 3.032823412559815),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(largePhaseWeibullMinLogCF),
    largePhaseWeibullMin,
    1e-12,
    0.0,
)

# Tiny x: x*x underflows to 0 and 1-powX rounds to 1, DDF must stay finite not nan
tinyMin = ot.WeibullMin(1.5, 1.0, 0.0)  # ctor order (beta, alpha): exponential, lambda=1/1.5
for x in [1e-300, 1e-200, 1e-100]:
    assert math.isfinite(float(tinyMin.computePDF([x])))
    assert math.isfinite(float(tinyMin.computeDDF([x])[0]))
ott.assert_almost_equal(float(tinyMin.computeDDF([1e-100])[0]), -0.4444444444444444, 1e-12, 0.0)
ott.assert_almost_equal(tinyMin.computeDDF([1e308]), [0.0])
# Tiny beta: the DDF scale factor overflows on its own but the product
# with the other factors is representable
ott.assert_almost_equal(
    float(ot.WeibullMin(5e-155, 1.5, 0.0).computeDDF([2.5e-155])[0]),
    -1.807147502141423e307,
    1e-12,
    0.0,
)
