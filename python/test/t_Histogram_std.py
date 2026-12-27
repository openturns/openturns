#! /usr/bin/env python

import cmath
import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
first = -1.5
ll = [1.0, 0.7, 1.2, 0.9]
h = [0.5, 1.5, 3.5, 2.5]
t = [first]
f = list()
for i in range(len(ll)):
    t.append(t[i] + ll[i])
    f.append(h[i] * ll[i])
distribution = ot.Histogram(t, f)
assert distribution.getClassName() == "Histogram"
distribution = ot.Histogram(first, ll, h)
assert distribution.getClassName() == "Histogram"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [1.19686], 1e-5, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0], 0.0, 0.0)

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [0.0], 1e-12, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -0.826679, 1e-6, 1e-6)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.437500, 1e-6, 1e-6)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.543750, 1e-6, 1e-6)
CCDF = distribution.computeComplementaryCDF(point)
ott.assert_almost_equal(CCDF, 0.456250, 1e-6, 1e-6)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [2.14], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-6, 1e-6)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [-0.7], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
)
ott.assert_almost_equal(distribution.computeEntropy(), 1.154139, 1e-6, 1e-6)

# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-0.7], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.3], 1e-5, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-5, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(levelSet.getLevel(), 2.77259, 1e-5, 0.0)
assert "MinimumVolumeLevelSetEvaluation(Histogram(origin = -1.5" in str(levelSet)
ott.assert_almost_equal(beta, 0.0625, 1e-5, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [-1.1], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.22], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [-1.5], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.14], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [-0.7], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.3], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [0.858125], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [0.720205]), 1e-5, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(
    parameters[0],
    [-1.5, 1.0, 0.0625, 0.7, 0.1875, 1.2, 0.4375, 0.9, 0.3125],
    1e-12,
    0.0,
)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "Histogram"
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
# Width/height changes renormalize heights, so the parameter roundtrip holds to ~1e-2;
# flat density pieces over-cover level sets
validation.setParameterTolerance(5e-2)
validation.setDomainTolerance(5e-2)
validation.skipPDFAtLowerBound()  # the density is the first bin height at the finite lower bound
validation.run()

# Density at the support edges: first and last bin heights
lower = distribution.getRange().getLowerBound()[0]
upper = distribution.getRange().getUpperBound()[0]
ott.assert_almost_equal(distribution.computePDF(lower), 0.0625, 1e-12, 0.0)
ott.assert_almost_equal(distribution.computePDF(upper), 0.3125, 1e-12, 0.0)
assert distribution.computePDF(lower) > 0.0
assert distribution.computePDF(upper) > 0.0


# --- Histogram: centered sinc formula for small arguments ---
tinyHistogram = ot.Histogram([0.0, 1.0, 3.0, 6.0], [0.25, 0.5, 0.25])
for t, expected in [
    (1e-8, complex(1.0, 2.25e-8)),
    (0.7, complex(0.10176701915287617, 0.5357086941119541)),
    (-2.3, complex(0.07610779703697473, -0.03759909136957379)),
    (50.0, complex(-0.004049181165265797, 0.002705991677203223)),
]:
    cf = tinyHistogram.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf, expected, 1e-10, 0.0)
    ott.assert_almost_equal(
        tinyHistogram.computeCharacteristicFunction(-t),
        expected.conjugate(),
        1e-10,
        0.0,
    )
    log_cf = tinyHistogram.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(log_cf.real, math.log(abs(cf)), 1e-12, 1e-12)
    phase_difference = (
        log_cf.imag - cmath.phase(cf) + math.pi
    ) % (2.0 * math.pi) - math.pi
    ott.assert_almost_equal(phase_difference, 0.0, 0.0, 1e-12)
    ott.assert_almost_equal(
        tinyHistogram.computeLogCharacteristicFunction(-t),
        log_cf.conjugate(),
        1e-12,
        1e-12,
    )
smallHistogramLogCF = tinyHistogram.computeLogCharacteristicFunction(1e-8)
ott.assert_almost_equal(smallHistogramLogCF.imag, 2.25e-8, 1e-12, 1e-15)
assert abs(smallHistogramLogCF.real) < 1e-15
assert tinyHistogram.computeLogCharacteristicFunction(0.0) == 0.0

# Shifted support: the centered phase is translation covariant without a
# spurious multiple of 2*pi.
shiftedHistogram = ot.Histogram(
    [1e6, 1e6 + 1.0, 1e6 + 3.0, 1e6 + 6.0], [0.25, 0.5, 0.25]
)
for t in [1e-8, 0.7, -2.3, 50.0]:
    log_cf = shiftedHistogram.computeLogCharacteristicFunction(t)
    # The 1e6 shift adds a phase of order 1e6*t whose subtraction costs a few
    # ulps, hence the 1e-8 absolute floor on the recentered phase.
    centered_log_cf = log_cf - 1j * 1e6 * t
    ott.assert_almost_equal(
        centered_log_cf,
        tinyHistogram.computeLogCharacteristicFunction(t),
        1e-12,
        1e-8,
    )
    # The unwrapped log phase is of order 1e6*t, so exp(log_cf) carries a
    # few ulps of that phase relative to the phase-preserving ordinary CF.
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        shiftedHistogram.computeCharacteristicFunction(t),
        1e-12,
        max(1e-12, 1e-14 * abs(log_cf.imag)),
    )

# Large location: the ordinary CF multiplies the local bin sum by the
# location exponential directly.
largePhaseHistogram = ot.Histogram(1e16, [4.0], [0.25]).computeCharacteristicFunction(2.0)
ott.assert_almost_equal(largePhaseHistogram.real, 0.11312156364903121, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseHistogram.imag, -0.15165878772467276, 1e-12, 0.0)

# A large one-bin location with a non-integer frequency product must keep the
# fractional phase: at 2**52 + 1 the rounded product loses half a radian while
# the split location phase recovers it.
largeLocationHistogram = ot.Histogram(2**52 + 1, [2.0], [0.5])
largeLocationCF = largeLocationHistogram.computeCharacteristicFunction(1.5)
ott.assert_almost_equal(
    largeLocationCF,
    complex(0.6557971911157514, -0.1102297551697801),
    1e-12,
    0.0,
)
largeLocationLogCF = largeLocationHistogram.computeLogCharacteristicFunction(1.5)
ott.assert_almost_equal(
    largeLocationLogCF,
    complex(math.log(math.sin(1.5) / 1.5), 6755399441055747.0),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(largeLocationLogCF), largeLocationCF, 1e-12, 0.0
)

# Large-offset and overflowing-width bins keep local phases separate.
largeOffsetHistogram = ot.Histogram(-1e16, [1e16, 2.0], [0.0, 0.5])
largeOffsetCF = largeOffsetHistogram.computeCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeOffsetCF,
    complex(0.4546487134128409, 0.7080734182735712),
    1e-12,
    0.0,
)
largeOffsetLogCF = largeOffsetHistogram.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(cmath.exp(largeOffsetLogCF), largeOffsetCF, 1e-12, 1e-12)

largeOffsetSmallMean = ot.Histogram(1e16, [1.0, 1.0, 1.0, 1.0], [0.0, 0.0, 0.0, 1.0])
ott.assert_almost_equal(largeOffsetSmallMean.getMean(), [1e16 + 4.0], 0.0, 0.0)
wideHistogram = ot.Histogram(0.0, [8e307, 8e307], [6.25e-309, 6.25e-309])
ott.assert_almost_equal(wideHistogram.getMean(), [8e307], 1e-12, 0.0)
wideCF = wideHistogram.computeCharacteristicFunction(1e-308)
ott.assert_almost_equal(
    wideCF,
    complex(0.6247335019009408, 0.6432497014383054),
    1e-12,
    0.0,
)
wideLogCF = wideHistogram.computeLogCharacteristicFunction(1e-308)
ott.assert_almost_equal(
    wideLogCF,
    complex(-0.10903937032591925, 0.8),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cmath.exp(wideLogCF), wideCF, 1e-12, 1e-12)

# A nonzero subnormal CF keeps its unrotated log-magnitude when centering.
subnormalHistogram = ot.Histogram(-5e307, [1e308], [1e-308])
subnormalCF = subnormalHistogram.computeCharacteristicFunction(1.1e15)
ott.assert_almost_equal(
    subnormalCF,
    complex(4.9406564584124654e-324, 0.0),
    0.0,
    0.0,
)
subnormalLogCF = subnormalHistogram.computeLogCharacteristicFunction(1.1e15)
ott.assert_almost_equal(
    subnormalLogCF,
    complex(-744.4400719213813, 0.0),
    1e-12,
    1e-12,
)

# A finite CF with an overflowing mean phase keeps its principal logarithm
overflowMeanHistogram = ot.Histogram(1e308, [4e307], [1.0 / 4e307])
overflowCF = overflowMeanHistogram.computeCharacteristicFunction(1.5)
ott.assert_almost_equal(
    overflowCF,
    complex(-1.065316934211504e-308, -5.730987879126907e-309),
    1e-12,
    0.0,
)
overflowLogCF = overflowMeanHistogram.computeLogCharacteristicFunction(1.5)
ott.assert_almost_equal(
    overflowLogCF,
    complex(-709.005847078083, -2.648039525495942),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cmath.exp(overflowLogCF), overflowCF, 1e-12, 1e-12)
