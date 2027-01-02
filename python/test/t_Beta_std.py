#! /usr/bin/env python

import cmath
import math as m
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.Beta(2.0, 3.0, -1.0, 2.0)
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
point = ot.Point(distribution.getDimension(), 1.5)
print("Point= ", repr(point))

# Show PDF and CDF of point
eps = 1e-5

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))

# PDF value
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.6f" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.6f" % PDF)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient     =", repr(PDFgr))

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient     =", repr(CDFgr))

# quantile
quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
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
print("Minimum volume interval=", interval)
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
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", repr(standardDeviation))
skewness = distribution.getSkewness()
print("skewness=", repr(skewness))
kurtosis = distribution.getKurtosis()
print("kurtosis=", repr(kurtosis))
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))
print("Standard representative=", distribution.getStandardRepresentative())

ot.RandomGenerator.SetSeed(1)
ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- Beta: endpoint density, DDF guard, Arcsine shortcut, roughness guard ---
ott.assert_almost_equal(ot.Beta(3.0, 1.0, 0.0, 2.0).computePDF(2.0), 1.5, 1e-12, 0.0)
ott.assert_almost_equal(
    ot.Beta(3.0, 1.0, 0.0, 2.0).computeLogPDF(2.0), m.log(1.5), 1e-12, 0.0
)
ott.assert_almost_equal(ot.Beta(2.0, 1.0, 0.0, 1.0).computeDDF([1.0]), [0.0], 0.0, 0.0)
assert (
    ot.Beta(0.5, 0.5, -1.0, 1.0)
    .getStandardRepresentative()
    .getImplementation()
    .getClassName()
    == "Arcsine"
)
with ott.assert_raises(Exception):
    ot.Beta(0.3, 0.4).getRoughness()
with ott.assert_raises(Exception):
    ot.BetaMuSigma().setValues([0.5, 10.0, 0.0, 1.0])
with ott.assert_raises(Exception):
    ot.BetaMuSigma()([0.5, 10.0, 0.0, 1.0])

# A point strictly below the upper bound must not be normalized to it:
# (x - a) / (b - a) rounds to 1.0 for x = nextafter(b, a), which used to
# return a zero density even though x is inside the support.
xUpper = 1.0 - 2.0**-53
for alpha, beta in [(2.0, 0.5), (0.5, 2.0), (3.0, 1.0), (2.0, 2.0)]:
    betaDistribution = ot.Beta(alpha, beta, -1.0, 1.0)
    logBeta = m.lgamma(alpha) + m.lgamma(beta) - m.lgamma(alpha + beta)
    expectedLogPDF = (
        (1.0 - alpha - beta) * m.log(2.0)
        - logBeta
        + (alpha - 1.0) * m.log(xUpper + 1.0)
        + (beta - 1.0) * m.log(1.0 - xUpper)
    )
    assert betaDistribution.computePDF(xUpper) > 0.0
    ott.assert_almost_equal(
        betaDistribution.computeLogPDF(xUpper), expectedLogPDF, 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        betaDistribution.computePDF(xUpper), m.exp(expectedLogPDF), 1e-12, 1e-30
    )

# Endpoint log-densities must stay in the log domain: the beta/(b-a) ratio may
# overflow (was +inf) or underflow (was -inf) although the log-density is finite
ott.assert_almost_equal(
    ot.Beta(1.0, 2.0, 0.0, 1e-308).computeLogPDF(0.0),
    m.log(2.0) - m.log(1e-308),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.Beta(2.0, 1.0, 0.0, 1e-308).computeLogPDF(1e-308),
    m.log(2.0) - m.log(1e-308),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.Beta(1.0, 1e-300, 0.0, 1e300).computeLogPDF(0.0),
    m.log(1e-300) - m.log(1e300),
    1e-12,
    0.0,
)

# Large-argument characteristic function: the hypergeometric series overflows
# while the result is bounded by one, so the asymptotic branch is required.
# Reference values from mpmath with 80 digits.
betaCFCases = [
    (2.0, 3.0, 1000.0, -1.2019813600266261e-5, 6.14375625040585676e-8),
    (2.0, 3.0, 3000.0, -1.33352641270407372e-6, 9.10309875679970402e-10),
    (0.5, 0.5, 3000.0, 0.00177374513806666742, 0.0159877599688504925),
    (10.0, 10.0, 3000.0, -1.00666311461445635e-25, -9.07361937211209743e-25),
    (0.1, 0.2, 10000.0, 0.206390170323216532, 0.0407636631814787417),
]
for alphaValue, betaValue, argument, expectedReal, expectedImag in betaCFCases:
    betaCF = ot.Beta(alphaValue, betaValue, 0.0, 1.0).computeCharacteristicFunction(
        argument
    )
    assert m.isfinite(betaCF.real) and m.isfinite(betaCF.imag)
    ott.assert_almost_equal(betaCF.real, expectedReal, 1e-10, 1e-300)
    ott.assert_almost_equal(betaCF.imag, expectedImag, 1e-10, 1e-300)
    betaCFNegative = ot.Beta(
        alphaValue, betaValue, 0.0, 1.0
    ).computeCharacteristicFunction(-argument)
    ott.assert_almost_equal(betaCFNegative.real, betaCF.real, 1e-10, 1e-300)
    ott.assert_almost_equal(betaCFNegative.imag, -betaCF.imag, 1e-10, 1e-300)
# Shifted Beta: location phase and width scaling (reference from mpmath)
shiftedCF = ot.Beta(2.0, 3.0, -2.0, 5.0).computeCharacteristicFunction(3000.0)
ott.assert_almost_equal(shiftedCF.real, -2.46007632861226428e-8, 1e-10, 1e-300)
ott.assert_almost_equal(shiftedCF.imag, -1.16351054899805231e-8, 1e-10, 1e-300)

# Direct log-CF in the large-argument regime (reference values from mpmath)
betaLogCFCases = [
    (2.0, 3.0, 3000.0, -13.527683453474094634, 3.140910020140909298),
    (2.0, 3.0, 1.0e6, -25.146115166110927656, 3.141586780079326895),
    (10.0, 10.0, 1.0e100, -2275.373071344206829, 2.946349731993730439),
]
for alphaValue, betaValue, argument, expectedReal, expectedImag in betaLogCFCases:
    betaLogCF = ot.Beta(alphaValue, betaValue, 0.0, 1.0).computeLogCharacteristicFunction(
        argument
    )
    assert m.isfinite(betaLogCF.real) and m.isfinite(betaLogCF.imag)
    ott.assert_almost_equal(betaLogCF.real, expectedReal, 1e-10, 1e-12)
    ott.assert_almost_equal(betaLogCF.imag, expectedImag, 1e-10, 1e-12)
    betaLogCFNegative = ot.Beta(
        alphaValue, betaValue, 0.0, 1.0
    ).computeLogCharacteristicFunction(-argument)
    ott.assert_almost_equal(betaLogCFNegative.real, betaLogCF.real, 1e-12, 1e-12)
    ott.assert_almost_equal(betaLogCFNegative.imag, -betaLogCF.imag, 1e-10, 1e-12)
# Rejected asymptotic expansion: non-MPC builds retain generic quadrature
betaMid = ot.Beta(20.0, 20.0, 0.0, 1.0)
betaMidCF = betaMid.computeCharacteristicFunction(50.0)
betaMidLogCF = betaMid.computeLogCharacteristicFunction(50.0)
ott.assert_almost_equal(betaMidCF.real, -3.3646768012166005e-06, 1e-8, 1e-300)
ott.assert_almost_equal(betaMidCF.imag, 4.492732040551672e-07, 1e-8, 1e-300)
ott.assert_almost_equal(betaMidLogCF.real, -12.593342534823483, 1e-8, 0.0)
ott.assert_almost_equal(betaMidLogCF.imag, 3.0088514248714473, 1e-8, 0.0)
betaCF = ot.Beta(2.0, 3.0, 0.0, 1.0).computeCharacteristicFunction(3000.0)
betaLogCF = ot.Beta(2.0, 3.0, 0.0, 1.0).computeLogCharacteristicFunction(3000.0)
ott.assert_almost_equal(cmath.exp(betaLogCF), betaCF, 1e-12, 1e-18)
# Shifted Beta: the location phase is factored out exactly
shiftedDistribution = ot.Beta(2.0, 3.0, -2.0, 5.0)
shiftedLogCF = shiftedDistribution.computeLogCharacteristicFunction(3000.0)
ott.assert_almost_equal(shiftedLogCF.real, -17.419553573501193716, 1e-10, 1e-12)
ott.assert_almost_equal(
    shiftedLogCF.imag, -5996.858595514436099906, 1e-10, 1e-9
)
ott.assert_almost_equal(
    cmath.exp(shiftedLogCF),
    shiftedDistribution.computeCharacteristicFunction(3000.0),
    1e-10,
    1e-12,
)
assert (
    ot.Beta(2.0, 3.0, 0.0, 1.0).computeLogCharacteristicFunction(0.0) == 0.0
)

# Large location: the bounded hypergeometric phase must survive the location
# phase.  Beta(1, 1, 1, 2) is Uniform(1, 2), whose CF is known analytically.
largeLocationBeta = ot.Beta(1.0, 1.0, 1.0, 2.0)
for x in [1.0e16, -1.0e16]:
    cf = largeLocationBeta.computeCharacteristicFunction(x)
    log_cf = largeLocationBeta.computeLogCharacteristicFunction(x)
    uniform_cf = ot.Uniform(1.0, 2.0).computeCharacteristicFunction(x)
    ott.assert_almost_equal(cf, uniform_cf, 1e-12, 1e-30)
    ott.assert_almost_equal(
        cmath.exp(log_cf),
        cf,
        1e-12,
        1e-30,
    )
largeLocationBetaLogCF = largeLocationBeta.computeLogCharacteristicFunction(1.0e16)
ott.assert_almost_equal(
    largeLocationBetaLogCF.real, -36.251674673293734, 1e-12, 1e-12
)
ott.assert_almost_equal(
    largeLocationBetaLogCF.imag, -2.9120474334360367, 1e-12, 1e-12
)
