#! /usr/bin/env python

import cmath
import ctypes
import math as m
import os
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

ticksCollection = [[0.0, 1.0, 3.0, 6.0], [1.0, 2.0, 3.0]]

kind = [
    ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS,
    ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE,
]
probabilityTable = [0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45]
distribution = ot.MixedHistogramFiniteDiscreteDistribution(
    ticksCollection, kind, probabilityTable
)
distribution.setDescription(["A", "B"])
assert distribution.getClassName() == "MixedHistogramFiniteDiscreteDistribution"
assert distribution.getDimension() == 2

# Get mean and covariance
ott.assert_almost_equal(distribution.getMean(), [2.6, 2.4], 1e-12, 0.0)
covarianceRef = ot.CovarianceMatrix(2)
covarianceRef[0, 0] = 3.173333333333333
covarianceRef[0, 1] = -0.106666666666666
covarianceRef[1, 1] = 0.506666666666667
ott.assert_almost_equal(distribution.getCovariance(), covarianceRef, 1e-8, 1e-8)

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [1.27055270, 2.0], 1e-6, 1e-8)

# Test for sampling: empirical moments match the theoretical ones
size = 10000
oneSample = distribution.getSample(size)
assert oneSample.getSize() == size
assert oneSample.getDimension() == distribution.getDimension()
ott.assert_almost_equal(oneSample.computeMean(), distribution.getMean(), 0.0, 5e-2)
ott.assert_almost_equal(
    oneSample.computeCovariance(), distribution.getCovariance(), 2e-1, 5e-3
)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0, 1.0], 0.0, 0.0)

# PDF value
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, -3.806662, 1e-6, 1e-6)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.0222222, 1e-6, 1e-6)

# CDF value
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.0222222, 1e-6, 1e-6)
CCDF = distribution.computeComplementaryCDF(point)
ott.assert_almost_equal(CCDF, 0.9777778, 1e-6, 1e-6)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [5.625, 3.0], 1e-12, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-12, 0.0)
ott.assert_almost_equal(distribution.getMean(), [2.6, 2.4], 1e-12, 0.0)
ott.assert_almost_equal(
    distribution.getStandardDeviation(), [1.78139, 0.711805], 1e-5, 0.0
)
ott.assert_almost_equal(distribution.getSkewness(), [0.278086, -0.754198], 1e-5, 0.0)
ott.assert_almost_equal(distribution.getKurtosis(), [1.81163, 2.29778], 1e-5, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "MixedHistogramFiniteDiscreteDistribution"
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipCorrelation()  # slow
validation.skipConditional()  # slow
# validation.skipMinimumVolumeLevelSet()  # slow
validation.run()


# higher dimension
dim = 8
ticksCollection = [[0.0, 1.0, 3.0, 6.0]] * dim
kind = [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE] * dim
kind[dim - 2] = ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS
ot.RandomGenerator.SetSeed(0)
probabilityTable = ot.RandomGenerator.Generate(4 ** (dim - 1) * 3)
assert len(probabilityTable) == 4 ** (dim - 1) * 3
x = [3.0] * dim
x[dim - 2] = 5.0
distribution = ot.MixedHistogramFiniteDiscreteDistribution(
    ticksCollection, kind, probabilityTable
)
assert distribution.getDimension() == dim
pdf = distribution.computePDF(x)
cdf = distribution.computeCDF(x)
ott.assert_almost_equal(pdf, 1.0066960082001637e-05, 1e-8, 1e-12)
ott.assert_almost_equal(cdf, 0.11961497954111239, 1e-8, 1e-12)
assert m.isfinite(pdf)
assert 0.0 <= cdf <= 1.0

# test default ctor
ot.MixedHistogramFiniteDiscreteDistribution().getSample(5)

# --- MixedHistogramFiniteDiscreteDistribution: marginal masses, load rebuild ---
studyFile = "myStudyBugFixMixedHistogram.xml"
ticks = [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]
kind = [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE] * 3
mixed = ot.MixedHistogramFiniteDiscreteDistribution(ticks, kind, [0.125] * 8)
marginal01 = mixed.getMarginal([0, 1])
totalMass = sum(marginal01.computePDF([i, j]) for i in [0.0, 1.0] for j in [0.0, 1.0])
ott.assert_almost_equal(totalMass, 1.0, 1e-12, 0.0)
study = ot.Study(studyFile)
study.add("mixed", mixed)
study.save()
study2 = ot.Study(studyFile)
study2.load()
ticksR = [[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]]
mixedR = ot.MixedHistogramFiniteDiscreteDistribution(ticksR, kind, [0.125] * 8)
study2.fillObject("mixed", mixedR)
os.remove(studyFile)
assert mixedR.getRealization().getSize() == 3
assert m.isfinite(mixedR.computePDF([0.0, 0.0, 0.0]))


# --- 1D characteristic functions ---
discrete1D = ot.MixedHistogramFiniteDiscreteDistribution(
    [[0.0, 1.0, 3.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [1.0, 2.0, 1.0],
)
for t in [0.0, 0.5, -2.0, 10.0]:
    expected = (
        0.25
        + 0.5 * cmath.exp(1j * t)
        + 0.25 * cmath.exp(3j * t)
    )
    cf = discrete1D.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf, expected, 1e-14, 0.0)
    ott.assert_almost_equal(
        discrete1D.computeCharacteristicFunction(-t), expected.conjugate(), 1e-14, 0.0
    )

continuous1D = ot.MixedHistogramFiniteDiscreteDistribution(
    [[0.0, 1.0, 3.0, 6.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0, 2.0, 1.0],
)
histogramReference = ot.Histogram([0.0, 1.0, 3.0, 6.0], [0.25, 0.5, 0.25])
for t in [0.0, 1e-8, 0.7, -2.3, 50.0]:
    expected = histogramReference.computeCharacteristicFunction(t)
    # Independent sum over the three uniform bins
    manual = 0.0j
    for a, b, weight in [(0.0, 1.0, 0.25), (1.0, 3.0, 0.5), (3.0, 6.0, 0.25)]:
        center = 0.5 * (a + b)
        halfWidth = 0.5 * (b - a)
        reduced = t * halfWidth
        sinc = 1.0 - reduced**2 / 6.0 + reduced**4 / 120.0 if abs(reduced) < 1e-4 else cmath.sin(reduced) / reduced
        manual += weight * sinc * cmath.exp(1j * t * center)
    ott.assert_almost_equal(expected, manual, 1e-13, 0.0)
    cf = continuous1D.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf, manual, 1e-13, 0.0)
    ott.assert_almost_equal(
        continuous1D.computeCharacteristicFunction(-t),
        manual.conjugate(),
        1e-13,
        0.0,
    )
with ott.assert_raises(Exception):
    mixed.computeCharacteristicFunction(1.0)
with ott.assert_raises(Exception):
    mixed.computeLogCharacteristicFunction(1.0)

# --- 1D log characteristic functions, centered phase and shifted support ---
discreteLogCFReferences = [
    (0.5, complex(-0.1516934638870036, 0.605533216136057)),
    (-2.0, complex(-0.7401406311688858, -0.9384087806229165)),
    (10.0, complex(-0.6249489256977218, 10.748387633653916)),
]
for t, expected in discreteLogCFReferences:
    log_cf = discrete1D.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(log_cf, expected, 1e-13, 1e-13)
    cf = discrete1D.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(log_cf.real, m.log(abs(cf)), 1e-12, 1e-12)
    ott.assert_almost_equal(
        discrete1D.computeLogCharacteristicFunction(-t),
        log_cf.conjugate(),
        1e-13,
        1e-13,
    )
smallDiscreteLogCF = discrete1D.computeLogCharacteristicFunction(1e-8)
ott.assert_almost_equal(smallDiscreteLogCF.imag, 1.25e-8, 1e-12, 1e-15)
assert abs(smallDiscreteLogCF.real) < 1e-15
assert discrete1D.computeLogCharacteristicFunction(0.0) == 0.0

continuousLogCFReferences = [
    (0.5, complex(-0.30979200823209757, 1.0640862097936197)),
    (-2.0, complex(-3.0642813232623882, -2.9295602979243243)),
    (10.0, complex(-3.3291345939418413, 20.979628178327008)),
]
for t, expected in continuousLogCFReferences:
    log_cf = continuous1D.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(log_cf, expected, 1e-13, 1e-13)
    cf = continuous1D.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(log_cf.real, m.log(abs(cf)), 1e-12, 1e-12)
    ott.assert_almost_equal(
        continuous1D.computeLogCharacteristicFunction(-t),
        log_cf.conjugate(),
        1e-13,
        1e-13,
    )
smallContinuousLogCF = continuous1D.computeLogCharacteristicFunction(1e-8)
ott.assert_almost_equal(smallContinuousLogCF.imag, 2.25e-8, 1e-12, 1e-15)
assert abs(smallContinuousLogCF.real) < 1e-15
assert continuous1D.computeLogCharacteristicFunction(0.0) == 0.0

shift = 1e6
shiftedDiscrete1D = ot.MixedHistogramFiniteDiscreteDistribution(
    [[shift, shift + 1.0, shift + 3.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [1.0, 2.0, 1.0],
)
shiftedContinuous1D = ot.MixedHistogramFiniteDiscreteDistribution(
    [[shift, shift + 1.0, shift + 3.0, shift + 6.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0, 2.0, 1.0],
)
for t in [1e-8, 0.5, -2.0, 10.0]:
    # The 1e6 shift adds a phase of order 1e6*t whose subtraction costs a few
    # ulps, hence the 1e-8 absolute floor on the recentered phase.
    discreteLogCF = discrete1D.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(
        shiftedDiscrete1D.computeLogCharacteristicFunction(t) - 1j * shift * t,
        discreteLogCF,
        1e-12,
        1e-8,
    )
    # The unwrapped log phase is of order shift*t, so exp(logCF) carries a
    # few ulps of that phase relative to the phase-preserving ordinary CF.
    ott.assert_almost_equal(
        cmath.exp(discreteLogCF + 1j * shift * t),
        shiftedDiscrete1D.computeCharacteristicFunction(t),
        1e-12,
        max(1e-12, 1e-14 * abs(discreteLogCF.imag + shift * t)),
    )
    continuousLogCF = continuous1D.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(
        shiftedContinuous1D.computeLogCharacteristicFunction(t) - 1j * shift * t,
        continuousLogCF,
        1e-12,
        1e-8,
    )
    ott.assert_almost_equal(
        cmath.exp(continuousLogCF + 1j * shift * t),
        shiftedContinuous1D.computeCharacteristicFunction(t),
        1e-12,
        max(1e-12, 1e-14 * abs(continuousLogCF.imag + shift * t)),
    )

# Large discrete location: the ordinary CF keeps the weighted phase sum.
largePhaseDiscrete = ot.MixedHistogramFiniteDiscreteDistribution(
    [[0.0, 1.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [0.7, 0.3],
).computeCharacteristicFunction(1e16)
ott.assert_almost_equal(largePhaseDiscrete.real, 0.5121495405600741, 1e-12, 0.0)
ott.assert_almost_equal(largePhaseDiscrete.imag, 0.23390640198209361, 1e-12, 0.0)

# Large discrete ticks: direct atom phases avoid reference-subtraction loss.
largeDiscreteTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1.0, 1e16]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [0.5, 0.5],
)
largeDiscreteCF = largeDiscreteTicks.computeCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeDiscreteCF,
    complex(-0.042932946132473227, 0.81057949570743763),
    1e-12,
    0.0,
)
largeDiscreteLogCF = largeDiscreteTicks.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    largeDiscreteLogCF,
    complex(-0.20860513914195867, 1.6237126245811833),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(largeDiscreteLogCF), largeDiscreteCF, 1e-12, 1e-12
)

# Nearby large discrete ticks: the exact product residual preserves the small
# relative phase that the rounded absolute products lose.
nearbyDiscreteTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1e16, 1e16 + 2.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [0.5, 0.5],
)
nearbyDiscreteCF = nearbyDiscreteTicks.computeCharacteristicFunction(0.1)
ott.assert_almost_equal(
    abs(nearbyDiscreteCF), m.cos(0.1), 1e-12, 0.0
)
nearbyDiscreteLogCF = nearbyDiscreteTicks.computeLogCharacteristicFunction(0.1)
ott.assert_almost_equal(
    nearbyDiscreteLogCF.real, m.log(abs(nearbyDiscreteCF)), 1e-12, 0.0
)
ott.assert_almost_equal(
    cmath.exp(nearbyDiscreteLogCF), nearbyDiscreteCF, 1e-12, 1e-12
)
nearbyContinuousTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1e16, 1e16 + 2.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
nearbyContinuousCF = nearbyContinuousTicks.computeCharacteristicFunction(0.1)
ott.assert_almost_equal(
    abs(nearbyContinuousCF), m.sin(0.1) / 0.1, 1e-12, 0.0
)
nearbyContinuousLogCF = nearbyContinuousTicks.computeLogCharacteristicFunction(0.1)
ott.assert_almost_equal(
    nearbyContinuousLogCF.real,
    m.log(abs(nearbyContinuousCF)),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    cmath.exp(nearbyContinuousLogCF), nearbyContinuousCF, 1e-12, 1e-12
)

# Large continuous ticks: interval-local midpoint phases avoid overflow and
# preserve the finite separation between ticks.
largeContinuousTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1e308, 1.00000000000001e308]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
ott.assert_almost_equal(
    largeContinuousTicks.getMean(), [1.000000000000005e308], 1e-12, 0.0
)
largeContinuousCF = largeContinuousTicks.computeCharacteristicFunction(1e-308)
ott.assert_almost_equal(
    largeContinuousCF,
    complex(0.5403023058681356, 0.8414709848078992),
    1e-12,
    0.0,
)
largeContinuousLogCF = largeContinuousTicks.computeLogCharacteristicFunction(
    1e-308
)
ott.assert_almost_equal(
    largeContinuousLogCF,
    complex(-4.149352647045464e-30, 1.0000000000000049),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(largeContinuousLogCF), largeContinuousCF, 1e-12, 1e-12
)

# An overflowing mean phase must not turn the log-CF into NaN.
overflowingMeanTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1.0e308, 1.4e308]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
for x in [1.5, -1.5]:
    cf = overflowingMeanTicks.computeCharacteristicFunction(x)
    log_cf = overflowingMeanTicks.computeLogCharacteristicFunction(x)
    assert m.isfinite(cf.real) and m.isfinite(cf.imag)
    assert 0.0 < abs(cf) < 1.0e-300
    assert m.isfinite(log_cf.real) and m.isfinite(log_cf.imag)
    ott.assert_almost_equal(log_cf.real, m.log(abs(cf)), 1e-12, 1e-12)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 0.0)
    ott.assert_almost_equal(
        overflowingMeanTicks.computeCharacteristicFunction(-x), cf.conjugate(), 1e-12, 0.0
    )

# Products beyond the double range require an extended-range phase evaluation:
# Boost multiprecision or an extended-precision long double.
phase_evaluation_available = (
    ot.PlatformInfo.HasFeature("boost")
    or ctypes.sizeof(ctypes.c_longdouble) > ctypes.sizeof(ctypes.c_double)
)

# A point mass with an overflowing product still has a unit-modulus phase
# when an overflow-safe phase evaluation is available.
overflowingDiscreteAtom = ot.MixedHistogramFiniteDiscreteDistribution(
    [[2.0]],
    [ot.MixedHistogramFiniteDiscreteDistribution.DISCRETE],
    [1.0],
)
if phase_evaluation_available:
    for x in [1.0e308, -1.0e308]:
        cf = overflowingDiscreteAtom.computeCharacteristicFunction(x)
        log_cf = overflowingDiscreteAtom.computeLogCharacteristicFunction(x)
        assert m.isfinite(cf.real) and m.isfinite(cf.imag)
        ott.assert_almost_equal(abs(cf), 1.0, 1e-12, 0.0)
        assert m.isfinite(log_cf.real) and m.isfinite(log_cf.imag)
        ott.assert_almost_equal(log_cf.real, 0.0, 0.0, 1e-12)
        ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 0.0)
        ott.assert_almost_equal(
            overflowingDiscreteAtom.computeCharacteristicFunction(-x),
            cf.conjugate(),
            1e-12,
            0.0,
        )
else:
    for x in [1.0e308, -1.0e308]:
        with ott.assert_raises(Exception):
            overflowingDiscreteAtom.computeCharacteristicFunction(x)
        with ott.assert_raises(Exception):
            overflowingDiscreteAtom.computeLogCharacteristicFunction(x)

# An overflowing continuous half-width keeps its subnormal sinc contribution.
overflowingContinuousBin = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1.0e300, 2.0e300]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
if phase_evaluation_available:
    for x, expected_cf, expected_log_cf in [
        (
            1.0e10,
            complex(1.7600803795241238e-310, -3.136851340470714e-311),
            complex(-713.2203848071107, -0.17637025401204123),
        ),
        (
            -1.0e10,
            complex(1.7600803795241238e-310, 3.136851340470714e-311),
            complex(-713.2203848071107, 0.17637025401204123),
        ),
    ]:
        cf = overflowingContinuousBin.computeCharacteristicFunction(x)
        log_cf = overflowingContinuousBin.computeLogCharacteristicFunction(x)
        assert m.isfinite(cf.real) and m.isfinite(cf.imag)
        assert abs(cf) > 0.0
        assert m.isfinite(log_cf.real) and m.isfinite(log_cf.imag)
        ott.assert_almost_equal(cf, expected_cf, 1e-10, 0.0)
        ott.assert_almost_equal(log_cf, expected_log_cf, 1e-10, 1e-12)
        ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-10, 0.0)
else:
    for x in [1.0e10, -1.0e10]:
        with ott.assert_raises(Exception):
            overflowingContinuousBin.computeCharacteristicFunction(x)
        with ott.assert_raises(Exception):
            overflowingContinuousBin.computeLogCharacteristicFunction(x)

# A subnormal bin contribution keeps its unrotated log-magnitude.
subnormalScaledBin = ot.MixedHistogramFiniteDiscreteDistribution(
    [[-1.0e308, 1.0e308]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
if phase_evaluation_available:
    subnormalScaledCf = subnormalScaledBin.computeCharacteristicFunction(1.1e15)
    subnormalScaledLogCf = subnormalScaledBin.computeLogCharacteristicFunction(
        1.1e15
    )
    assert m.isfinite(subnormalScaledCf.real) and m.isfinite(
        subnormalScaledCf.imag
    )
    ott.assert_almost_equal(subnormalScaledCf, complex(5e-324, 0.0), 0.0, 0.0)
    ott.assert_almost_equal(
        subnormalScaledLogCf,
        complex(m.log(5e-324), 0.0),
        0.0,
        1e-12,
    )
    ott.assert_almost_equal(
        cmath.exp(subnormalScaledLogCf), subnormalScaledCf, 1e-12, 0.0
    )

# Compose the half-width and half-width-error product residuals as phases.
denseWideContinuousTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1.0, 1.0e16]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
denseWideCF = denseWideContinuousTicks.computeCharacteristicFunction(1.0e18 + 128.0)
denseWideLogCF = denseWideContinuousTicks.computeLogCharacteristicFunction(
    1.0e18 + 128.0
)
ott.assert_almost_equal(
    denseWideCF,
    complex(-2.0877801772302944e-35, 1.4593156290735641e-34),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    denseWideLogCF,
    complex(-77.89979501051505, 1.7128977652755832),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(denseWideLogCF), denseWideCF, 1e-12, 0.0
)

halfWidthErrorTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[0.2, 1.0e16]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
halfWidthErrorCF = halfWidthErrorTicks.computeCharacteristicFunction(1.0e16)
halfWidthErrorLogCF = halfWidthErrorTicks.computeLogCharacteristicFunction(1.0e16)
ott.assert_almost_equal(
    halfWidthErrorCF,
    complex(1.3181289807115922e-32, 5.479817543153571e-33),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    halfWidthErrorLogCF,
    complex(-73.32680033439677, 0.39399015602443535),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(halfWidthErrorLogCF), halfWidthErrorCF, 1e-12, 0.0
)

# Half-width subtraction and product residuals must reach the sinc numerator
# and bin phase of both continuous methods.
wideContinuousTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[1.0, 1e16]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
wideContinuousCF = wideContinuousTicks.computeCharacteristicFunction(1.0)
wideContinuousLogCF = wideContinuousTicks.computeLogCharacteristicFunction(1.0)
ott.assert_almost_equal(
    wideContinuousCF,
    complex(-6.178297820091776e-18, 1.166470504001226e-16),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    wideContinuousLogCF,
    complex(-36.685978240471865, 1.6237126245811833),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(wideContinuousLogCF), wideContinuousCF, 1e-12, 1e-12
)

productResidualTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[0.0, 0.2]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
productResidualCF = productResidualTicks.computeCharacteristicFunction(1e16)
productResidualLogCF = productResidualTicks.computeLogCharacteristicFunction(1e16)
ott.assert_almost_equal(
    productResidualCF,
    complex(-4.639659776391145e-16, 6.863748148044168e-16),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    productResidualLogCF,
    complex(-34.72694210651071, 2.1652092683013704),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cmath.exp(productResidualLogCF), productResidualCF, 1e-12, 1e-12
)

# The midpoint of the smallest subnormal interval must not underflow.
smallestSubnormal = 5e-324
subnormalMidpointTicks = ot.MixedHistogramFiniteDiscreteDistribution(
    [[smallestSubnormal, 2.0 * smallestSubnormal]],
    [ot.MixedHistogramFiniteDiscreteDistribution.CONTINUOUS],
    [1.0],
)
assert subnormalMidpointTicks.getMean()[0] == 2.0 * smallestSubnormal
