#! /usr/bin/env python

import cmath
import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.Rayleigh(2.5, -0.5)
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

# Show PDF and CDF of point
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))

PDF = distribution.computePDF(point)
print("pdf     = %.12g" % PDF)

CDF = distribution.computeCDF(point)
print("cdf= %.12g" % CDF)
CF = distribution.computeCharacteristicFunction(point[0])
print("characteristic function= (%.12g%+.12gj)" % (CF.real, CF.imag))
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient     =", repr(PDFgr))

CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient     =", repr(CDFgr))

quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("cdf(quantile)=", distribution.computeCDF(quantile))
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
ott.assert_almost_equal(interval.getLowerBound(), [-0.2238], 1e-3, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [5.7505], 1e-3, 0.0)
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
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))
print("Standard representative=", distribution.getStandardRepresentative())

# Specific to this distribution
gamma = distribution.getGamma()
print("gamma=", gamma)
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", repr(standardDeviation))
skewness = distribution.getSkewness()
print("skewness=", repr(skewness))
kurtosis = distribution.getKurtosis()
print("kurtosis=", repr(kurtosis))
beta = distribution.getBeta()
print("beta=", beta)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- Rayleigh: asymptotic real part for large arguments ---
largeRayleigh = ot.Rayleigh(1.0, 0.0)
for x, reference in [
    (1e6, -1.000000000003e-12),
    (1e7, -1.00000000000003e-14),
    (1e8, -1.0000000000000003e-16),
]:
    cf = largeRayleigh.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf.real, reference, 1e-12, 0.0)
    ott.assert_almost_equal(cf.imag, 0.0, 0.0, 0.0)
    ott.assert_almost_equal(
        largeRayleigh.computeCharacteristicFunction(-x),
        cf.conjugate(),
        1e-12,
        0.0,
    )

# --- Rayleigh: direct logarithmic characteristic function ---
unshiftedRayleigh = ot.Rayleigh(1.7, 0.0)
for x, reference in [
    (0.5, complex(-0.154030908271131058, 1.0470146292285538)),
    (3.0, complex(-3.1208191929210162, 3.1412668281878757)),
    (10.0, complex(-5.6559173953653965, math.pi)),
]:
    log_cf = unshiftedRayleigh.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    cf = unshiftedRayleigh.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(
        unshiftedRayleigh.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-12,
    )
shiftedRayleigh = ot.Rayleigh(1.7, 0.4)
for x in [0.5, 3.0, -3.0, 20.0, 100.0, 1e6]:
    log_cf = shiftedRayleigh.computeLogCharacteristicFunction(x)
    assert cmath.isfinite(log_cf)
    cf = shiftedRayleigh.computeCharacteristicFunction(x)
    if abs(cf) > 1e-250:
        ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
        ott.assert_almost_equal(log_cf.real, math.log(abs(cf)), 1e-12, 1e-12)
        phase_diff = (
            log_cf.imag - cmath.phase(cf) + math.pi
        ) % (2.0 * math.pi) - math.pi
        ott.assert_almost_equal(phase_diff, 0.0, 0.0, 1e-12)
largeLogCf = largeRayleigh.computeLogCharacteristicFunction(1e6)
ott.assert_almost_equal(
    largeLogCf.real, math.log(1e-12), 1e-12, 1e-12
)
ott.assert_almost_equal(largeLogCf.imag, math.pi, 1e-12, 1e-12)
assert largeRayleigh.computeLogCharacteristicFunction(0.0) == 0.0

# A large location phase must preserve the centered phase in the log-CF.
largeShiftedRayleigh = ot.Rayleigh(1.0, 1e16)
shiftedCf = largeShiftedRayleigh.computeCharacteristicFunction(32.0)
shiftedLogCf = largeShiftedRayleigh.computeLogCharacteristicFunction(32.0)
ott.assert_almost_equal(
    shiftedCf,
    complex(0.0009236880139770498, -0.0003257275607655467),
    1e-12,
    1e-18,
)
ott.assert_almost_equal(cmath.exp(shiftedLogCf), shiftedCf, 1e-12, 1e-18)
ott.assert_almost_equal(
    cmath.exp(largeShiftedRayleigh.computeLogCharacteristicFunction(-32.0)),
    shiftedCf.conjugate(),
    1e-12,
    1e-18,
)
