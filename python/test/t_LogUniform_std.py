#! /usr/bin/env python

import cmath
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

# --- LogUniform: small arguments must use the phase, not the linear width ---
logUniform = ot.LogUniform(0.0, math.log(1e6))
for x, reference in [
    (1e-4, complex(0.624513719433860584, 0.113070411718413698)),
    (-1e-4, complex(0.624513719433860584, -0.113070411718413698)),
    (1e-5, complex(0.788262823975860873, 0.120034477716995162)),
    (-1e-5, complex(0.788262823975860873, -0.120034477716995162)),
    (1.0, complex(-0.024422135648175700, 0.045218185535373214)),
]:
    cf = logUniform.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf, reference, 1e-13, 0.0)
    ott.assert_almost_equal(
        cf, logUniform.computeCharacteristicFunction(-x).conjugate(), 1e-13, 0.0
    )

# --- LogUniform: direct log-CF, small-argument series and Ei branches ---
for x, reference in [
    (1e-10, complex(-1.54760017450181498e-10, 7.23823412397498041e-6)),
    (-1e-10, complex(-1.54760017450181498e-10, -7.23823412397498041e-6)),
    (1e-9, complex(-1.5476001361754366e-8, 0.0000723823384302766901)),
    (-1e-9, complex(-1.5476001361754366e-8, -0.0000723823384302766901)),
    (1e-8, complex(-1.54759630353673585e-6, 0.000723820574832781023)),
    (1e-6, complex(-0.0150881444365874855, 0.0695768922712848604)),
    (1e-4, complex(-0.454654699385773695, 0.179113214676998516)),
    (1.0, complex(-2.96827515570546402, 2.06600347734359838)),
]:
    log_cf = logUniform.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-13, 1e-15)
    cf = logUniform.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-13, 1e-15)
    ott.assert_almost_equal(
        logUniform.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-13,
        1e-15,
    )
assert logUniform.computeLogCharacteristicFunction(0.0) == 0.0

# An endpoint product may underflow while its logarithmic contribution is finite.
wideLogUniform = ot.LogUniform(-400.0, 400.0)
underflowX = 0.002 / math.exp(400.0)
wideCf = wideLogUniform.computeCharacteristicFunction(underflowX)
wideLogCf = wideLogUniform.computeLogCharacteristicFunction(underflowX)
ott.assert_almost_equal(
    wideCf,
    complex(0.9999999987500002, 2.499999444444511e-06),
    1e-12,
    1e-15,
)
ott.assert_almost_equal(
    wideLogCf,
    complex(-1.2468747938290208e-09, 2.4999994475643014e-06),
    1e-12,
    1e-15,
)
ott.assert_almost_equal(
    wideLogUniform.computeLogCharacteristicFunction(-underflowX),
    wideLogCf.conjugate(),
    1e-12,
    1e-15,
)

# A nonzero subnormal endpoint product must keep its stored logarithm too.
subnormalLogUniform = ot.LogUniform(-338.0, 400.0)
subnormalX = 0.002 / math.exp(400.0)
subnormalCf = subnormalLogUniform.computeCharacteristicFunction(subnormalX)
subnormalLogCf = subnormalLogUniform.computeLogCharacteristicFunction(subnormalX)
ott.assert_almost_equal(
    subnormalCf,
    complex(0.9999999986449867, 2.7100264980428305e-06),
    1e-12,
    1e-15,
)
ott.assert_almost_equal(
    subnormalLogCf,
    complex(-1.3513412033979751e-09, 2.710026501708318e-06),
    1e-12,
    1e-15,
)
ott.assert_almost_equal(
    subnormalLogUniform.computeLogCharacteristicFunction(-subnormalX),
    subnormalLogCf.conjugate(),
    1e-12,
    1e-15,
)

# Narrow logarithmic support keeps the phase when the Ei endpoints subtract.
narrowUpperLog = 100.0 + 2.0**-46
narrowLogUniform = ot.LogUniform(100.0, narrowUpperLog)
narrowX = 0.002 / math.exp(narrowUpperLog)
for sign in [1.0, -1.0]:
    narrowCf = narrowLogUniform.computeCharacteristicFunction(sign * narrowX)
    narrowLogCf = narrowLogUniform.computeLogCharacteristicFunction(sign * narrowX)
    ott.assert_almost_equal(
        narrowCf,
        complex(0.9999980000006667, sign * 0.001999998666666919),
        1e-12,
        0.0,
    )
    ott.assert_almost_equal(cmath.exp(narrowLogCf), narrowCf, 1e-12, 0.0)
# A small detuning keeps the negative log-modulus even when the full CF rounds
# to one in double precision.
veryNarrowLogUniform = ot.LogUniform(0.0, 0.001)
veryNarrowLogCf = veryNarrowLogUniform.computeLogCharacteristicFunction(1e-8)
ott.assert_almost_equal(
    veryNarrowLogCf.real, -4.1708356954169867e-24, 1e-6, 1e-30
)
ott.assert_almost_equal(
    veryNarrowLogCf.imag, 1.0005001667083417e-8, 1e-12, 1e-20
)
ott.assert_almost_equal(
    cmath.exp(veryNarrowLogCf),
    veryNarrowLogUniform.computeCharacteristicFunction(1e-8),
    1e-12,
    0.0,
)

# A narrow support with a detuning beyond half a radian uses the inverse-power
# expansion; check both the branch close to one and the fully decayed one.
detunedNarrowLogUniform = ot.LogUniform(0.0, 0.009)
for x, cf_reference, log_cf_reference in [
    (
        115.0,
        complex(-0.7184718092468402270631, 0.6300044292938277244893),
        complex(-0.04545092848984583111976, 2.421706051176272384074),
    ),
    (
        300.0,
        complex(0.6999785269785987264548, -0.1706574579776390225735),
        complex(-0.3278352376961777895792, -0.2391385419766493087684),
    ),
    (
        800.0,
        complex(-0.1025752030045458338605, 0.07384398493666424102975),
        complex(-2.068377459299778728338, 2.517634844219074241547),
    ),
]:
    cf = detunedNarrowLogUniform.computeCharacteristicFunction(x)
    log_cf = detunedNarrowLogUniform.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cf, cf_reference, 1e-12, 1e-15)
    ott.assert_almost_equal(log_cf, log_cf_reference, 1e-12, 1e-14)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-15)
    ott.assert_almost_equal(
        detunedNarrowLogUniform.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-14,
    )

# A narrow support just above the endpoint-Ei threshold keeps the small phase
# correction through the logarithm of the characteristic function.
nearOriginLogUniform = ot.LogUniform(0.0, 0.011)
nearOriginLogCf = nearOriginLogUniform.computeLogCharacteristicFunction(0.01)
nearOriginCf = nearOriginLogUniform.computeCharacteristicFunction(0.01)
ott.assert_almost_equal(
    nearOriginLogCf,
    complex(-5.09747226225629e-10, 0.010055202222472304),
    1e-9,
    1e-12,
)
ott.assert_almost_equal(
    nearOriginCf,
    complex(0.9999494463703532, 0.010055032776161113),
    1e-12,
    1e-14,
)
ott.assert_almost_equal(cmath.exp(nearOriginLogCf), nearOriginCf, 1e-12, 1e-14)

# Endpoint phase products that overflow double precision are reported
# explicitly instead of looping in the exponential integral.
for overflowDistribution, overflowX in [
    (ot.LogUniform(700.0, 701.0), 1e10),
    (ot.LogUniform(-1.0, 1.0), 1e308),
]:
    with ott.assert_raises(Exception):
        overflowDistribution.computeCharacteristicFunction(overflowX)
    with ott.assert_raises(Exception):
        overflowDistribution.computeLogCharacteristicFunction(overflowX)

# A narrow-support center phase whose host product is finite but whose width
# increases it beyond the floating-point range is reported explicitly instead
# of producing a non-finite characteristic function.
narrowOverflowLogUniform = ot.LogUniform(0.0, 0.009)
narrowOverflowX = 1.7896127420181984e308
with ott.assert_raises(Exception):
    narrowOverflowLogUniform.computeCharacteristicFunction(narrowOverflowX)
with ott.assert_raises(Exception):
    narrowOverflowLogUniform.computeLogCharacteristicFunction(narrowOverflowX)
