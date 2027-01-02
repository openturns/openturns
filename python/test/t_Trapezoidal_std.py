#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

coll = [
    ot.Trapezoidal(1.0, 1.2, 3.0, 14.0),
    ot.Trapezoidal(1.0, 1.0, 3.0, 14.0),
    ot.Trapezoidal(1.0, 1.2, 1.2, 14.0),
    ot.Trapezoidal(1.0, 1.0, 1.0, 14.0),
    ot.Trapezoidal(1.0, 1.2, 14.0, 14.0),
    ot.Trapezoidal(1.0, 1.0, 14.0, 14.0),
    ot.Trapezoidal(1.0, 14.0, 14.0, 14.0),
]
expectedElliptical = [False, False, False, False, False, True, False]
expectedRealization = [6.23752, 5.89233, 4.72556, 1.36614, 5.84072, 10.6537, 13.4634]
expectedDDF = [0.675676, 0.0, 0.769231, -0.0118343, 0.387597, 0.0, 0.0118343]
expectedLPDF = [
    -2.694627,
    -2.014903,
    -2.564949,
    -1.879524,
    -3.250374,
    -2.564949,
    -6.739337,
]
expectedPDF = [0.067568, 0.133333, 0.076923, 0.152663, 0.038760, 0.076923, 0.001183]
expectedCDF = [0.003378, 0.013333, 0.003846, 0.015325, 0.001938, 0.007692, 0.000059]
expectedCCDF = [0.996622, 0.986667, 0.996154, 0.984675, 0.998062, 0.992308, 0.999941]
expectedCF = [
    (-0.115059431951, 0.0386019620712),
    (-0.108371008362, 0.0503646282831),
    (-0.1186605461, 0.0558853713745),
    (-0.110887732511, 0.0691917799374),
    (-0.0444405891758, 0.0919845543507),
    (-0.041125105127, 0.0983600726093),
    (0.0286375222568, 0.127528365281),
]
expectedQuantile = [11.1469, 11.1277, 11.1156, 11.0931, 13.355, 13.35, 13.6708]
expectedInverseSurvival = [1.47, 1.375, 1.42701, 1.32917, 1.745, 1.65, 3.90689]
expectedEntropy = [2.379858, 2.381570, 2.371802, 2.371802, 2.561103, 2.564949, 2.371802]
expectedMVLower = [1.05141, 1.0, 1.04472, 1.0, 1.745, 1.325, 3.90689]
expectedMVUpper = [11.1725, 11.1277, 11.1378, 11.0931, 14.0, 13.675, 14.0]
expectedMVBeta = [
    0.0347356,
    0.0348155,
    0.034401,
    0.034401,
    0.0775194,
    0.0769231,
    0.034401,
]
expectedBilateralLower = [1.285, 1.1875, 1.26265, 1.16353, 1.4225, 1.325, 3.05548]
expectedBilateralUpper = [11.9826, 11.969, 11.9604, 11.9445, 13.6775, 13.675, 13.8365]
expectedUnilateralLower = [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]
expectedUnilateralUpper = [11.1469, 11.1277, 11.1156, 11.0931, 13.355, 13.35, 13.6708]
expectedSurvivalLower = [1.47, 1.375, 1.42701, 1.32917, 1.745, 1.65, 3.90689]
expectedMean = [5.48108, 5.42222, 5.4, 5.33333, 7.54987, 7.5, 9.66667]
expectedStd = [3.02371, 3.04586, 3.04083, 3.06413, 3.72413, 3.75278, 3.06413]
expectedSkewness = [
    0.548305,
    0.546649,
    0.565227,
    0.565685,
    -0.000208124,
    0.0,
    -0.565685,
]
expectedKurtosis = [2.39403, 2.39301, 2.4, 2.4, 1.80029, 1.8, 2.4]
expectedCovariance = [9.1428, 9.27728, 9.24667, 9.38889, 13.8692, 14.0833, 9.38889]
expectedRoughness = [
    0.101047,
    0.100741,
    0.102564,
    0.102564,
    0.0773191,
    0.0769231,
    0.102564,
]

# Instantiate one distribution object
for i, distribution in enumerate(coll):
    assert distribution.getClassName() == "Trapezoidal"

    # Get mean and covariance
    ott.assert_almost_equal(distribution.getMean(), [expectedMean[i]], 1e-5, 0.0)
    ott.assert_almost_equal(
        distribution.getCovariance(),
        ot.CovarianceMatrix(1, [expectedCovariance[i]]),
        1e-5,
        0.0,
    )

    # Is this distribution elliptical ?
    assert distribution.isElliptical() == expectedElliptical[i]

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    ott.assert_almost_equal(oneRealization, [expectedRealization[i]], 1e-5, 0.0)

    # Define a point
    point = ot.Point(distribution.getDimension(), 1.1)
    ott.assert_almost_equal(point, [1.1], 0.0, 0.0)

    # derivative of PDF with regards its arguments
    DDF = distribution.computeDDF(point)
    ott.assert_almost_equal(DDF, [expectedDDF[i]], 1e-5, 0.0)

    # PDF value
    LPDF = distribution.computeLogPDF(point)
    ott.assert_almost_equal(LPDF, expectedLPDF[i], 1e-6, 1e-6)
    PDF = distribution.computePDF(point)
    ott.assert_almost_equal(PDF, expectedPDF[i], 1e-6, 1e-6)

    # derivative of the PDF with regards the parameters of the distribution
    CDF = distribution.computeCDF(point)
    ott.assert_almost_equal(CDF, expectedCDF[i], 1e-6, 1e-6)
    CCDF = distribution.computeComplementaryCDF(point)
    ott.assert_almost_equal(CCDF, expectedCCDF[i], 1e-6, 1e-6)
    CF = distribution.computeCharacteristicFunction(point[0])
    ott.assert_almost_equal([CF.real, CF.imag], list(expectedCF[i]), 1e-9, 0.0)
    if i == 0:
        # gradients throw on degenerate configurations
        PDFgr = distribution.computePDFGradient(point)
        ott.assert_almost_equal(
            PDFgr, [-0.333272, -0.333272, -0.00456538, -0.00456538], 1e-5, 0.0
        )

        # derivative of the logPDF with regards the parameters of the distribution
        logPDFgr = distribution.computeLogPDFGradient(point)
        ott.assert_almost_equal(
            logPDFgr, [-4.93243, -4.93243, -0.0675676, -0.0675676], 1e-5, 0.0
        )

        # derivative of the PDF with regards the parameters of the distribution
        CDFgr = distribution.computeCDFGradient(point)
        ott.assert_almost_equal(
            CDFgr, [-0.0504474, -0.0166636, -0.000228269, -0.000228269], 1e-5, 0.0
        )
    else:
        with ott.assert_raises(Exception):
            distribution.computePDFGradient(point)

    # quantile
    quantile = distribution.computeQuantile(0.95)
    ott.assert_almost_equal(quantile, [expectedQuantile[i]], 1e-5, 0.0)
    ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 1e-6)
    # Get 95% survival function
    inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
    ott.assert_almost_equal(inverseSurvival, [expectedSurvivalLower[i]], 1e-5, 0.0)
    ott.assert_almost_equal(
        distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
    )
    ott.assert_almost_equal(
        distribution.computeEntropy(), expectedEntropy[i], 1e-6, 1e-6
    )

    # Confidence regions
    (
        interval,
        threshold,
    ) = distribution.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
    ott.assert_almost_equal(interval.getLowerBound(), [expectedMVLower[i]], 1e-5, 0.0)
    ott.assert_almost_equal(interval.getUpperBound(), [expectedMVUpper[i]], 1e-5, 0.0)
    ott.assert_almost_equal(threshold, 0.95, 1e-5, 0.0)
    levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
    ott.assert_almost_equal(beta, expectedMVBeta[i], 1e-5, 0.0)
    (
        interval,
        beta,
    ) = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(0.95)
    ott.assert_almost_equal(
        interval.getLowerBound(), [expectedBilateralLower[i]], 1e-5, 0.0
    )
    ott.assert_almost_equal(
        interval.getUpperBound(), [expectedBilateralUpper[i]], 1e-5, 0.0
    )
    ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
    (
        interval,
        beta,
    ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
        0.95, False
    )
    ott.assert_almost_equal(
        interval.getLowerBound(), [expectedUnilateralLower[i]], 1e-5, 0.0
    )
    ott.assert_almost_equal(
        interval.getUpperBound(), [expectedUnilateralUpper[i]], 1e-5, 0.0
    )
    ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
    (
        interval,
        beta,
    ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
        0.95, True
    )
    ott.assert_almost_equal(
        interval.getLowerBound(), [expectedSurvivalLower[i]], 1e-5, 0.0
    )
    ott.assert_almost_equal(interval.getUpperBound(), [14.0], 1e-5, 0.0)
    ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)

    mean = distribution.getMean()
    ott.assert_almost_equal(mean, [expectedMean[i]], 1e-5, 0.0)
    standardDeviation = distribution.getStandardDeviation()
    ott.assert_almost_equal(standardDeviation, [expectedStd[i]], 1e-5, 0.0)
    skewness = distribution.getSkewness()
    if i == 5:
        ott.assert_almost_equal(skewness, [0.0], 0.0, 0.0)
    else:
        ott.assert_almost_equal(skewness, [expectedSkewness[i]], 1e-5, 0.0)
    kurtosis = distribution.getKurtosis()
    ott.assert_almost_equal(kurtosis, [expectedKurtosis[i]], 1e-5, 0.0)
    covariance = distribution.getCovariance()
    ott.assert_almost_equal(
        covariance, ot.CovarianceMatrix(1, [expectedCovariance[i]]), 1e-5, 0.0
    )
    parameters = distribution.getParametersCollection()
    assert len(parameters) == 1
    ott.assert_almost_equal(parameters[0], list(coll[i].getParameter()), 0.0, 0.0)
    assert (
        distribution.getStandardRepresentative().getImplementation().getClassName()
        == "Trapezoidal"
    )

    roughness = distribution.getRoughness()
    ott.assert_almost_equal(roughness, expectedRoughness[i], 1e-5, 0.0)

    # check only non-degenerate cases
    if len(set(distribution.getParameter())) == 4:
        ot.Log.Show(ot.Log.TRACE)
        validation = ott.DistributionValidation(distribution)
        validation.run()

# Density at the support edges in degenerate cases: plateau height
ott.assert_almost_equal(
    ot.Trapezoidal(0.0, 0.0, 1.0, 2.0).computePDF(0.0), 2.0 / 3.0, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.Trapezoidal(0.0, 1.0, 2.0, 2.0).computePDF(2.0), 2.0 / 3.0, 1e-12, 0.0
)

# --- Trapezoidal: centered formula and zero-length ramps ---
for a, b, c, d, x, reference in [
    (1e6 - 2.0, 1e6 - 1.0, 1e6 + 1.0, 1e6 + 2.0, 1e-9, complex(0.999999500000041666, 0.000999999833333342)),
    (1e6 - 2.0, 1e6 - 1.0, 1e6 + 1.0, 1e6 + 2.0, 1e-8, complex(0.999950000416665236, 0.009999833334166664)),
    (-2.0, -2.0, 1.0, 2.0, 1.0, complex(0.533070448354561086, -0.138278079589979307)),
    (-2.0, -1.0, 2.0, 2.0, 1.0, complex(0.533070448354561086, 0.138278079589979307)),
    (-2.0, -2.0, 2.0, 2.0, 1.0, complex(0.454648713412840848, 0.0)),
]:
    trapezoidal = ot.Trapezoidal(a, b, c, d)
    cf = trapezoidal.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf, reference, 1e-12, 0.0)
    ott.assert_almost_equal(
        cf, trapezoidal.computeCharacteristicFunction(-x).conjugate(), 1e-12, 0.0
    )

# --- Trapezoidal: direct logarithmic characteristic function ---
trapezoidal = ot.Trapezoidal(-2.0, -1.0, 1.0, 2.0)
for x, reference in [
    (1e-9, complex(-4.1666666666666672e-19, 0.0)),
    (0.37, complex(-0.0575858490877662883, 0.0)),
    (1.0, complex(-0.449992770125129746, 0.0)),
    (6.0, complex(-6.14042588105357588, 0.0)),
]:
    log_cf = trapezoidal.computeLogCharacteristicFunction(x)
    # Compare the tiny real part with a relative tolerance and zero absolute
    # tolerance so that losing it to zero cannot pass unnoticed.
    ott.assert_almost_equal(log_cf.real, reference.real, 1e-12, 0.0)
    ott.assert_almost_equal(log_cf.imag, reference.imag, 1e-12, 1e-12)
    cf = trapezoidal.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    neg_log_cf = trapezoidal.computeLogCharacteristicFunction(-x)
    ott.assert_almost_equal(neg_log_cf, log_cf.conjugate(), 1e-12, 1e-12)
negativeTrapezoid = trapezoidal.computeLogCharacteristicFunction(3.0)
ott.assert_almost_equal(
    negativeTrapezoid.real, -1.9347768377627122, 1e-12, 1e-12
)
ott.assert_almost_equal(
    abs(negativeTrapezoid.imag), math.pi, 1e-12, 1e-12
)
shiftedTrapezoidal = ot.Trapezoidal(
    1e6 - 2.0, 1e6 - 1.0, 1e6 + 1.0, 1e6 + 2.0
)
for x in [1e-9, 0.37, 1.0, -1.0, 6.0]:
    log_cf = shiftedTrapezoidal.computeLogCharacteristicFunction(x)
    cf = shiftedTrapezoidal.computeCharacteristicFunction(x)
    ott.assert_almost_equal(
        cmath.exp(log_cf), cf, 1e-12, max(1e-12, 1e-14 * abs(log_cf.imag))
    )
    # The 1e6 shift adds a phase of order 1e6*x whose subtraction costs a few
    # ulps, hence the 1e-8 absolute floor; comparing the principal phase of cf
    # would instead measure libm argument reduction at a large angle.
    centered_log_cf = log_cf - 1j * 1e6 * x
    ott.assert_almost_equal(
        centered_log_cf,
        trapezoidal.computeLogCharacteristicFunction(x),
        1e-12,
        1e-8,
    )
assert trapezoidal.computeLogCharacteristicFunction(0.0) == 0.0

# Large closely spaced endpoints: the centering offset follows from the local
# lengths, so the mean formula cannot overflow.
largeTrapezoidal = ot.Trapezoidal(1e160, 1e160, 1e160 + 1e150, 1e160 + 1e150)
largeTrapezoidalCF = largeTrapezoidal.computeCharacteristicFunction(1e-150)
ott.assert_almost_equal(largeTrapezoidalCF.real, 0.9588101763729545, 1e-12, 0.0)
ott.assert_almost_equal(largeTrapezoidalCF.imag, -0.008850667893039512, 1e-12, 0.0)

# A location rounded away from the local mean must not lose the local phase.
roundedMeanTrapezoidal = ot.Trapezoidal(1e16, 1e16, 1e16 + 2.0, 1e16 + 2.0)
roundedCf = roundedMeanTrapezoidal.computeCharacteristicFunction(1.0)
roundedLogCf = roundedMeanTrapezoidal.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    roundedCf, complex(-0.8367629176863547, -0.08888890739901162), 1e-12, 0.0
)
ott.assert_almost_equal(cmath.exp(roundedLogCf), roundedCf, 1e-12, 0.0)
ott.assert_almost_equal(
    cmath.exp(roundedMeanTrapezoidal.computeLogCharacteristicFunction(-1.0)),
    roundedCf.conjugate(),
    1e-12,
    0.0,
)

# Large arguments cancel the ramp boundary terms analytically.
largeFrequencyTrapezoid = ot.Trapezoidal(-1.0, 0.0, 0.0, 1.0)
for largeX, expectedCf in [
    (100000000.1, 2.909156752897096e-16),
    (1.0000000000000002e16, 2.8967807666701245e-32),
]:
    largeCf = largeFrequencyTrapezoid.computeCharacteristicFunction(largeX)
    largeLogCf = largeFrequencyTrapezoid.computeLogCharacteristicFunction(largeX)
    ott.assert_almost_equal(largeCf.real, expectedCf, 1e-12, 0.0)
    ott.assert_almost_equal(largeCf.imag, 0.0, 0.0, 1e-20)
    ott.assert_almost_equal(
        largeLogCf.real, math.log(expectedCf), 1e-12, 0.0
    )
    ott.assert_almost_equal(cmath.exp(largeLogCf), largeCf, 1e-10, 0.0)

# A scaled argument that overflows stays on the finite ramp path.
largeCf = largeFrequencyTrapezoid.computeCharacteristicFunction(1e308)
largeLogCf = largeFrequencyTrapezoid.computeLogCharacteristicFunction(1e308)
assert math.isfinite(largeCf.real) and math.isfinite(largeCf.imag)
assert abs(largeCf) < 1e-300
assert largeLogCf.real == -math.inf
assert math.isfinite(largeLogCf.imag)
ott.assert_almost_equal(largeCf.imag, 0.0, 0.0, 1e-300)

# Compensated boundary phases preserve the magnitude for large frequencies.
compensatedTrapezoid = ot.Trapezoidal(-2.0, -1.0, 1.0, 2.0)
compensatedX = 10000000000000002.0
compensatedCf = compensatedTrapezoid.computeCharacteristicFunction(compensatedX)
compensatedLogCf = compensatedTrapezoid.computeLogCharacteristicFunction(
    compensatedX
)
ott.assert_almost_equal(compensatedCf.real, 9.966782995347199e-34, 1e-10, 0.0)
assert abs(compensatedCf.imag) < 1e-40
ott.assert_almost_equal(
    compensatedLogCf.real, -75.98863529836317, 1e-10, 1e-12
)
ott.assert_almost_equal(compensatedLogCf.imag, 0.0, 0.0, 1e-12)
ott.assert_almost_equal(
    cmath.exp(compensatedLogCf), compensatedCf, 1e-10, 0.0
)

# Exact location and midpoint phases survive large frequencies without
# overflowing the summed midpoint products.
symmetricTrapezoid = ot.Trapezoidal(-0.75, -0.25, 0.25, 0.75)
symmetricX = 10000000000000002.0
symmetricCf = symmetricTrapezoid.computeCharacteristicFunction(symmetricX)
symmetricLogCf = symmetricTrapezoid.computeLogCharacteristicFunction(symmetricX)
ott.assert_almost_equal(
    symmetricCf.real, -3.31719747116350498e-32, 1e-10, 0.0
)
ott.assert_almost_equal(symmetricCf.imag, 0.0, 0.0, 1e-40)
ott.assert_almost_equal(
    symmetricLogCf.real, -72.4836026845555182, 1e-10, 1e-12
)
ott.assert_almost_equal(abs(symmetricLogCf.imag), math.pi, 1e-12, 1e-12)
# Midpoint phases that overflow their summed product stay finite when the
# endpoint products are representable.
extremeTrapezoid = ot.Trapezoidal(-1.0, -0.5, 0.5, 1.0)
extremeCf = extremeTrapezoid.computeCharacteristicFunction(1.5e308)
extremeLogCf = extremeTrapezoid.computeLogCharacteristicFunction(1.5e308)
assert math.isfinite(extremeCf.real) and math.isfinite(extremeCf.imag)
assert math.isfinite(extremeLogCf.real) and math.isfinite(extremeLogCf.imag)
assert abs(extremeCf) < 1e-300
# A zero-length ramp keeps the boundary phases finite when width * frequency
# overflows.
zeroRampTrapezoid = ot.Trapezoidal(-1.0, -1.0, 0.5, 1.0)
for sign in [1.0, -1.0]:
    zeroRampCf = zeroRampTrapezoid.computeCharacteristicFunction(sign * 1.5e308)
    zeroRampLogCf = zeroRampTrapezoid.computeLogCharacteristicFunction(
        sign * 1.5e308
    )
    ott.assert_almost_equal(
        zeroRampCf.real, 2.89925687079999e-309, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        zeroRampCf.imag, sign * 2.471190250152314e-309, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        zeroRampLogCf.real, -710.1612895382096, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        zeroRampLogCf.imag, sign * 0.7058585085409925, 1e-12, 0.0
    )
    ott.assert_almost_equal(cmath.exp(zeroRampLogCf), zeroRampCf, 1e-10, 0.0)
# A long left ramp multiplied by a huge frequency overflows the segmented
# phase product; the boundary formula cancels the common width*u factor.
overflowingRampTrapezoid = ot.Trapezoidal(-1.0, 0.5, 0.75, 1.0)
for sign in [1.0, -1.0]:
    overflowingCf = overflowingRampTrapezoid.computeCharacteristicFunction(
        sign * 1.5e308
    )
    assert math.isfinite(overflowingCf.real) and math.isfinite(overflowingCf.imag)
    assert abs(overflowingCf) < 1e-300
# A location near 1e16 with a nonzero mean still round-trips through the
# principal branch of the separately multiplied phases.
shiftedNear1e16 = ot.Trapezoidal(1e16, 1e16 + 2.0, 1e16 + 4.0, 1e16 + 6.0)
for x in [1.0, 10000000000000002.0]:
    cf = shiftedNear1e16.computeCharacteristicFunction(x)
    log_cf = shiftedNear1e16.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)

# A support endpoint one representable step below the rounded plateau width
# keeps its difference residual through the characteristic function phases.
narrowTrapezoid = ot.Trapezoidal(-2.0**-54, -2.0**-54, 1.0, 1.0)
narrowX = 1e16
narrowCf = narrowTrapezoid.computeCharacteristicFunction(narrowX)
narrowLogCf = narrowTrapezoid.computeLogCharacteristicFunction(narrowX)
ott.assert_almost_equal(
    narrowCf,
    complex(1.3067260778973705196e-16, 1.4760098724527818561e-16),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    narrowLogCf,
    complex(-36.162653532733562272, 0.84615686842489413902),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cmath.exp(narrowLogCf), narrowCf, 1e-12, 1e-30)
ott.assert_almost_equal(
    narrowTrapezoid.computeCharacteristicFunction(-narrowX),
    narrowCf.conjugate(),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    narrowTrapezoid.computeLogCharacteristicFunction(-narrowX),
    narrowLogCf.conjugate(),
    1e-12,
    1e-12,
)

# An overflowing boundary product keeps its phase through the binary64
# Payne-Hanek reduction.
extremeBoundaryTrapezoid = ot.Trapezoidal(-1.0, -1.0, 1.0, 1.0)
for x, refReal, refLogReal, refLogImag in [
    (1e308, 4.53396490501649e-309, -709.987196923507, 0.0),
    (8e307, -7.100972336447e-310, -711.8411471046882, math.pi),
]:
    extremeBoundaryCf = extremeBoundaryTrapezoid.computeCharacteristicFunction(x)
    extremeBoundaryLogCf = extremeBoundaryTrapezoid.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(extremeBoundaryCf.real, refReal, 1e-9, 0.0)
    ott.assert_almost_equal(extremeBoundaryCf.imag, 0.0, 0.0, 1e-320)
    ott.assert_almost_equal(extremeBoundaryLogCf.real, refLogReal, 1e-10, 0.0)
    ott.assert_almost_equal(extremeBoundaryLogCf.imag, refLogImag, 1e-10, 1e-10)
