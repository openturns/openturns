#! /usr/bin/env python

import cmath
import math as m

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.Chi(1.5)
assert distribution.getClassName() == "Chi"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [1.66733], 1e-5, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
ott.assert_almost_equal(point, [1.0], 0.0, 0.0)

# Show PDF and CDF of point
eps = 1e-5
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [-0.294304], 1e-5, 0.0)

PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.588608409324, 1e-9, 0.0)

CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.527937109835, 1e-9, 0.0)
CF = distribution.computeCharacteristicFunction(point[0])
ott.assert_almost_equal([CF.real, CF.imag], [0.433495931529, 0.694719223625], 1e-9, 0.0)
PDFgr = distribution.computePDFGradient(point)
ott.assert_almost_equal(PDFgr, [0.115577], 1e-5, 0.0)

CDFgr = distribution.computeCDFGradient(point)
ott.assert_almost_equal(CDFgr, [-0.291714], 1e-5, 0.0)

quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [2.23164], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-9, 0.0)
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
ott.assert_almost_equal(inverseSurvival, [0.182299], 1e-5, 0.0)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(inverseSurvival), 0.95, 1e-6, 1e-6
)
ott.assert_almost_equal(distribution.computeEntropy(), 0.878173, 1e-6, 1e-6)
# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [0.0147509], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.24137], 1e-5, 0.0)
ott.assert_almost_equal(threshold, 0.95, 1e-5, 0.0)
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
ott.assert_almost_equal(beta, 0.117852, 1e-5, 0.0)
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
ott.assert_almost_equal(interval.getLowerBound(), [0.114512], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.50516], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
ott.assert_almost_equal(interval.getLowerBound(), [0.0], 0.0, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [2.23164], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
ott.assert_almost_equal(interval.getLowerBound(), [0.182299], 1e-5, 0.0)
ott.assert_almost_equal(interval.getUpperBound(), [7.89498], 1e-5, 0.0)
ott.assert_almost_equal(beta, 0.95, 1e-5, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [1.04605], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [0.40578]), 1e-5, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [1.5], 0.0, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName() == "Chi"
)

# Specific to this distribution
nu = distribution.getNu()
ott.assert_almost_equal(nu, 1.5, 0.0, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [0.637009], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [0.762585], 1e-5, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [3.42425], 1e-5, 0.0)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- Chi family: gradients valid for small shapes ---
assert m.isfinite(ot.Chi(0.01).computeCDFGradient([0.5])[0])
assert m.isfinite(ot.ChiSquare(0.01).computeCDFGradient([0.5])[0])
assert m.isfinite(ot.NonCentralChiSquare(0.01, 0.0).computePDFGradient([0.5])[0])
with ott.assert_raises(Exception):
    ot.ChiFactory().build(ot.Sample([[1.0], [-2.0], [3.0]]))
with ott.assert_raises(Exception):
    ot.ChiSquareFactory().build(ot.Sample([[1.0], [-2.0], [3.0]]))

# Density at the support lower bound for nu = 1: sqrt(2 / pi)
edge = ot.Chi(1.0)
ott.assert_almost_equal(edge.computePDF(0.0), m.sqrt(2.0 / m.pi), 1e-12, 0.0)
ott.assert_almost_equal(edge.computeLogPDF(0.0), m.log(m.sqrt(2.0 / m.pi)), 1e-12, 0.0)
# Roughness: analytic value 2^(1-nu) * Gamma(nu-1/2) / Gamma(nu/2)^2 for nu > 0.5
ott.assert_almost_equal(
    ot.Chi(3.0).getRoughness(),
    m.exp((1.0 - 3.0) * m.log(2.0) + m.lgamma(2.5) - 2.0 * m.lgamma(1.5)),
)
# The L2 norm of the PDF diverges for nu <= 0.5
with ott.assert_raises(Exception):
    ot.Chi(0.5).getRoughness()

# Large-argument characteristic function: the alternating hypergeometric
# series overflows; the asymptotic branch keeps the result finite and accurate
# (reference values from mpmath with 80 digits).
chiCFCases = [
    (1.0, 48.0, 0.0, 0.016629819099249979),
    (1.0, 50.0, 0.0, 0.0159640819675979467),
    (2.0, 50.0, -0.000400480962697719601, 0.0),
    (5.0, 50.0, 0.0, 2.05490902787040596e-8),
    (10.0, 50.0, -9.89305781395504571e-15, 0.0),
]
for nuValue, argument, expectedReal, expectedImag in chiCFCases:
    chiCF = ot.Chi(nuValue).computeCharacteristicFunction(argument)
    assert m.isfinite(chiCF.real) and m.isfinite(chiCF.imag)
    ott.assert_almost_equal(chiCF.real, expectedReal, 1e-12, 1e-300)
    ott.assert_almost_equal(chiCF.imag, expectedImag, 1e-12, 1e-300)
    chiCFNegative = ot.Chi(nuValue).computeCharacteristicFunction(-argument)
    ott.assert_almost_equal(chiCFNegative.real, chiCF.real, 1e-12, 1e-300)
    ott.assert_almost_equal(chiCFNegative.imag, -chiCF.imag, 1e-12, 1e-300)

# Direct log-CF in the large-argument regime (reference values from mpmath),
# including cases where the CF itself underflows.
chiLogCFCases = [
    (1.0, 50.0, -4.137413957281272562, 0.5 * m.pi, False),
    (2.0, 50.0, -7.822844326424031885, m.pi, False),
    (5.0, 1000.0, -32.685111205778075639, 0.5 * m.pi, False),
    (10.0, 1000.0, -62.226312861695115208, m.pi, False),
    (100.0, 10000.0, -740.429737121773823414, 0.0, True),
]
for nuValue, argument, expectedReal, expectedImag, underflows in chiLogCFCases:
    chiDistribution = ot.Chi(nuValue)
    chiLogCF = chiDistribution.computeLogCharacteristicFunction(argument)
    assert m.isfinite(chiLogCF.real) and m.isfinite(chiLogCF.imag)
    ott.assert_almost_equal(chiLogCF.real, expectedReal, 1e-10, 1e-10)
    ott.assert_almost_equal(chiLogCF.imag, expectedImag, 1e-10, 1e-10)
    if not underflows:
        ott.assert_almost_equal(
            cmath.exp(chiLogCF),
            chiDistribution.computeCharacteristicFunction(argument),
            1e-10,
            1e-14,
        )
    chiLogCFNegative = chiDistribution.computeLogCharacteristicFunction(-argument)
    ott.assert_almost_equal(chiLogCFNegative.real, chiLogCF.real, 1e-12, 1e-12)
    assert abs(m.remainder(chiLogCFNegative.imag + chiLogCF.imag, 2.0 * m.pi)) < 1e-10
# Rejected asymptotic expansion at t=-50: Kummer transform keeps both CF APIs accurate
chi20 = ot.Chi(20.0)
chi20CF = chi20.computeCharacteristicFunction(10.0)
chi20LogCF = chi20.computeLogCharacteristicFunction(10.0)
ott.assert_almost_equal(chi20CF.real, 1.2235521373208328e-10, 1e-8, 1e-300)
ott.assert_almost_equal(chi20CF.imag, -1.5217345081848803e-12, 1e-8, 1e-300)
ott.assert_almost_equal(chi20LogCF.real, -22.824015379910406, 1e-8, 0.0)
ott.assert_almost_equal(chi20LogCF.imag, -0.0124363809981116, 1e-8, 0.0)
assert ot.Chi(1.0).computeLogCharacteristicFunction(0.0) == 0.0
