#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
dim = 2
copula = ot.PlackettCopula(2.5)
print("Copula ", repr(copula))
print("Copula ", copula)
print("Mean ", repr(copula.getMean()))
print("Covariance ", repr(copula.getCovariance()))

# Is this copula an elliptical distribution?
print("Elliptical distribution= ", copula.isElliptical())

# Is this copula elliptical ?
print("Elliptical copula= ", copula.hasEllipticalCopula())

# Is this copula independent ?
print("Independent copula= ", copula.hasIndependentCopula())

# Test for realization of distribution
oneRealization = copula.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 10
oneSample = copula.getSample(size)
print("oneSample=", repr(oneSample))

# Define a point
point = ot.Point(dim, 0.2)

# Show PDF and CDF of point
pointPDF = copula.computePDF(point)
pointCDF = copula.computeCDF(point)
print("Point = ", repr(point), " pdf=%.6f" % pointPDF, " cdf=%.6f" % pointCDF)

# Get 50% quantile
quantile = copula.computeQuantile(0.5)
print("Quantile=", repr(quantile))
print("CDF(quantile)=%.6f" % copula.computeCDF(quantile))

# Get 5% quantile
quantile = copula.computeQuantile(0.95, True)
print("Quantile=", repr(quantile))

# Get 95% survival function
inverseSurvival = ot.Point(copula.computeInverseSurvivalFunction(0.95))
print("InverseSurvival=", repr(inverseSurvival))
print(
    "Survival(inverseSurvival)=%.6f" % copula.computeSurvivalFunction(inverseSurvival)
)
print("entropy=%.6f" % copula.computeEntropy())

# Confidence regions
interval, threshold = copula.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
print("Minimum volume interval=", interval)
print("threshold=", ot.Point(1, threshold))
levelSet, beta = copula.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=", ot.Point(1, beta))
interval, beta = copula.computeBilateralConfidenceIntervalWithMarginalProbability(0.95)
print("Bilateral confidence interval=", interval)
print("beta=", ot.Point(1, beta))
interval, beta = copula.computeUnilateralConfidenceIntervalWithMarginalProbability(
    0.95, False
)
print("Unilateral confidence interval (lower tail)=", interval)
print("beta=", ot.Point(1, beta))
interval, beta = copula.computeUnilateralConfidenceIntervalWithMarginalProbability(
    0.95, True
)
print("Unilateral confidence interval (upper tail)=", interval)
print("beta=", ot.Point(1, beta))

# Extract the marginals
for i in range(dim):
    margin = copula.getMarginal(i)
    print("margin=", repr(margin))
    print("margin PDF=%.6f" % margin.computePDF([0.25]))
    print("margin CDF=%.6f" % margin.computeCDF([0.25]))
    print("margin quantile=", repr(margin.computeQuantile(0.95)))
    print("margin realization=", repr(margin.getRealization()))

# Extract a 2-D marginal
indices = [1, 0]
print("indices=", repr(indices))
margins = copula.getMarginal(indices)
print("margins=", repr(margins))
print("margins PDF=%.6f" % margins.computePDF([0.25] * 2))
print("margins CDF=%.6f" % margins.computeCDF([0.25] * 2))
quantile = ot.Point(margins.computeQuantile(0.95))
print("margins quantile=", repr(quantile))
print("margins CDF(qantile)=%.6f" % margins.computeCDF(quantile))
print("margins realization=", repr(margins.getRealization()))
ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(copula)
validation.run()

# CDF near theta=1 must use correct first-order expansion
for theta in [1.0 + 1e-10, 1.0 - 1e-10]:
    cop = ot.PlackettCopula(theta)
    a = theta - 1.0
    for u, v in [(0.3, 0.7), (0.5, 0.5), (0.1, 0.9)]:
        cdf = cop.computeCDF([u, v])
        expansion = u * v * (1.0 + a * (1.0 - u) * (1.0 - v))
        ott.assert_almost_equal(cdf, expansion, 1e-12, 1e-12)

# CDF formula for theta away from 1 (no cancellation)
for theta in [0.5, 2.0, 5.0]:
    cop = ot.PlackettCopula(theta)
    a = theta - 1.0
    for u, v in [(0.3, 0.7), (0.5, 0.5), (0.1, 0.9)]:
        cdf = cop.computeCDF([u, v])
        S = 1.0 + a * (u + v)
        exact = (S - math.sqrt(S * S - 4.0 * theta * a * u * v)) / (2.0 * a)
        ott.assert_almost_equal(cdf, exact, 1e-12, 1e-12)

# hasIndependentCopula at theta=0 and theta=1
assert not ot.PlackettCopula(0.0).hasIndependentCopula()
assert ot.PlackettCopula(1.0).hasIndependentCopula()

# --- PlackettCopula: entropy at independence is zero ---
ott.assert_almost_equal(ot.PlackettCopula(1.0).computeEntropy(), 0.0, 1e-12, 0.0)

# Degenerate conditioning u=1: closed form is valid there, not 0
# (roundtrip: quantile(CDF(0.5)) == 0.5, with CDF(0.5|1) == 1/3)
ott.assert_almost_equal(
    ot.PlackettCopula(2.0).computeConditionalCDF(0.5, [1.0]), 1.0 / 3.0, 1e-12, 0.0
)
ott.assert_almost_equal(
    ot.PlackettCopula(2.0).computeConditionalQuantile(1.0 / 3.0, [1.0]),
    0.5,
    1e-12,
    0.0,
)

# nan theta is rejected, not silently accepted
with ott.assert_raises(TypeError):
    ot.PlackettCopula(float("nan"))
with ott.assert_raises(TypeError):
    ot.PlackettCopula(2.0).setTheta(float("nan"))

# --- PlackettCopula singular limits: theta=0 is W, theta=inf is M ---
# W limit: sampler/quantile on the anti-diagonal, singular PDF, -1 dependence
ot.RandomGenerator.SetSeed(0)
w0 = ot.PlackettCopula(0.0)
r0 = w0.getRealization()
ott.assert_almost_equal(r0[1], 1.0 - r0[0], 1e-12, 0.0)
ott.assert_almost_equal(w0.computeQuantile(0.5), [0.75, 0.75], 1e-12, 0.0)
assert math.isinf(w0.computePDF([0.5, 0.5]))
ott.assert_almost_equal(w0.computePDF([0.5, 0.7]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(w0.computeCDF([0.5, 0.7]), 0.2, 1e-12, 0.0)
ott.assert_almost_equal(w0.getKendallTau()[0, 1], -1.0, 0.0, 0.0)
ott.assert_almost_equal(w0.getSpearmanCorrelation()[0, 1], -1.0, 1e-12, 0.0)
ott.assert_almost_equal(
    w0.computeConditionalCDF(0.5, ot.Point([0.5])), 1.0, 0.0, 0.0
)
ott.assert_almost_equal(
    w0.computeConditionalQuantile(0.3, ot.Point([0.5])), 0.5, 0.0, 0.0
)
# M limit: sampler/quantile on the diagonal, singular PDF, +1 dependence
winf = ot.PlackettCopula(float("inf"))
ott.assert_almost_equal(winf.computeCDF([0.5, 0.7]), 0.5, 0.0, 0.0)
assert math.isinf(winf.computePDF([0.5, 0.5]))
ott.assert_almost_equal(winf.computePDF([0.5, 0.7]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(winf.getKendallTau()[0, 1], 1.0, 0.0, 0.0)
ott.assert_almost_equal(winf.getSpearmanCorrelation()[0, 1], 1.0, 1e-9, 0.0)
ott.assert_almost_equal(
    winf.computeConditionalQuantile(0.3, ot.Point([0.5])), 0.5, 0.0, 0.0
)
