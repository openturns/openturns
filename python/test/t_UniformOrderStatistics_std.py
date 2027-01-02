#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.UniformOrderStatistics(4)
assert distribution.getClassName() == "UniformOrderStatistics"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(
    oneRealization, [0.128996, 0.204795, 0.217965, 0.4246], 1e-5, 0.0
)

# Define a point
point = [0.1, 0.15, 0.25, 0.45]

# Show PDF and CDF of point
DDF = distribution.computeDDF(point)
ott.assert_almost_equal(DDF, [0.0, 0.0, 0.0, 0.0], 0.0, 0.0)
LPDF = distribution.computeLogPDF(point)
ott.assert_almost_equal(LPDF, 3.17805, 1e-5, 0.0)
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 24.0, 1e-12, 0.0)
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 1.04e-02, 1e-5, 0.0)
# Too expensive for a test
CCDF = distribution.computeComplementaryCDF(point)
ott.assert_almost_equal(CCDF, 9.896e-01, 1e-5, 0.0)
Survival = distribution.computeSurvivalFunction(point)
ott.assert_almost_equal(Survival, 6.25831e-01, 1e-5, 0.0)
InverseSurvival = distribution.computeInverseSurvivalFunction(0.95)
ott.assert_almost_equal(
    InverseSurvival, [0.00386121, 0.0524168, 0.163562, 0.35202], 1e-5, 0.0
)
ott.assert_almost_equal(
    distribution.computeSurvivalFunction(InverseSurvival), 0.95, 1e-5, 0.0
)
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [0.64798, 0.836438, 0.947583, 0.996139], 1e-5, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 0.95, 1e-5, 0.0)

mean = distribution.getMean()
ott.assert_almost_equal(mean, [0.2, 0.4, 0.6, 0.8], 1e-12, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [0.163299, 0.2, 0.2, 0.163299], 1e-5, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [1.04978, 0.285714, -0.285714, -1.04978], 1e-5, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [3.69643, 2.35714, 2.35714, 3.69643], 1e-5, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(
    covariance,
    ot.CovarianceMatrix(
        4,
        [
            0.0266667,
            0.02,
            0.0133333,
            0.00666667,
            0.02,
            0.04,
            0.0266667,
            0.0133333,
            0.0133333,
            0.0266667,
            0.04,
            0.02,
            0.00666667,
            0.0133333,
            0.02,
            0.0266667,
        ],
    ),
    1e-5,
    0.0,
)
correlation = distribution.getCorrelation()
ott.assert_almost_equal(
    correlation,
    ot.CorrelationMatrix(
        4,
        [
            1,
            0.612372,
            0.408248,
            0.25,
            0.612372,
            1,
            0.666667,
            0.408248,
            0.408248,
            0.666667,
            1,
            0.612372,
            0.25,
            0.408248,
            0.612372,
            1,
        ],
    ),
    1e-5,
    0.0,
)
# Too slow for a test
# spearman = distribution.getSpearmanCorrelation()
# kendall = distribution.getKendallTau()
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
standard = distribution.getStandardRepresentative()
assert standard.getImplementation().getClassName() == "UniformOrderStatistics"

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipCorrelation()  # slow
validation.skipMoments()  # slow
validation.run()

# --- UniformOrderStatistics: CDF is one above the support ---
ott.assert_almost_equal(
    ot.UniformOrderStatistics(3).computeCDF([1.5, 2.0, 2.5]), 1.0, 0.0, 0.0
)

# --- UniformOrderStatistics: out-of-range sequential conditionals ---
uos = ot.UniformOrderStatistics(3)
ott.assert_almost_equal(
    uos.computeSequentialConditionalCDF([0.5, 1.5, 2.0]), [0.875, 1.0, 1.0], 1e-12, 0.0
)
ott.assert_almost_equal(
    uos.computeSequentialConditionalPDF([2.0, 2.5, 3.0]), [0.0, 0.0, 0.0], 0.0, 0.0
)

# Fix #3497: the CDF of all order statistics uses a polynomial
# dynamic-programming recursion instead of the exponential interval tree.
large = ot.UniformOrderStatistics(36)
largePoint = [0.2 + 0.6 * i / 35.0 for i in range(36)]
ott.assert_almost_equal(
    large.computeCDF(largePoint), 0.00017039608134070635, 1e-10, 0.0
)
hundred = ot.UniformOrderStatistics(100)
hundredPoint = [0.2 + 0.6 * i / 99.0 for i in range(100)]
ott.assert_almost_equal(
    hundred.computeCDF(hundredPoint), 1.0750581953272406e-10, 1e-8, 0.0
)

# Monotonicity tightening, redundant constraints and NaN propagation
ott.assert_almost_equal(
    ot.UniformOrderStatistics(4).computeCDF([0.4, 0.2, 0.5, 0.6]),
    0.05039999999999997,
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    ot.UniformOrderStatistics(4).computeCDF([0.3, 2.0, 2.0, 2.0]), 1.0 - 0.7**4, 1e-12, 0.0
)
assert math.isnan(
    ot.UniformOrderStatistics(4).computeCDF([math.nan, 0.2, 0.3, 0.4])
)
# A representable subnormal probability must survive the computation: the
# binomial seed of the fallback is dBinomial(2, 1e-320, 1) = 2e-320, which
# Loader's formula only reaches if the large deviation term does not divide by
# the expected count n p, since 1 / (2e-320) overflows. The quantum of the
# subnormal range is 5e-324, i.e. a relative 2.5e-4 at 2e-320. The check is
# direct, as Noe's recursion no longer calls dBinomial for this dimension.
ott.assert_almost_equal(ot.DistFunc.dBinomial(2, 1e-320, 1), 2e-320, 1.0e-3, 0.0)
subnormal = ot.UniformOrderStatistics(2).computeCDF([1e-320, 1.0])
assert subnormal > 0.0
ott.assert_almost_equal(subnormal, 2e-320, 1.0e-3, 0.0)
ott.assert_almost_equal(
    ot.UniformOrderStatistics(2).computeProbability(
        ot.Interval([0.0, 0.0], [1e-320, 1.0])
    ),
    subnormal,
    1.0e-12,
    0.0,
)
# Intermediate powers may underflow before the binomial coefficient that
# multiplies them brings the term back into the normal range: 0.01**170 is below
# the smallest subnormal number, while C(200, 170) * 0.01**170 * 0.99**30 is a
# normal probability. The count recursion must be selected rather than returning
# the zero of the direct recursion.
ott.assert_almost_equal(
    ot.UniformOrderStatistics(200).computeCDF([0.01] * 170 + [1.0] * 30),
    3.0357964861e-305,
    1e-8,
    0.0,
)


# Box probability uses the same polynomial recursion instead of Poincare
# inclusion-exclusion over 2**n corners.
box = ot.Interval([0.1, 0.15, 0.25, 0.45], [0.5, 0.6, 0.7, 0.8])
ott.assert_almost_equal(
    ot.UniformOrderStatistics(4).computeProbability(box), 0.18128125, 1e-12, 0.0
)
largeBox = ot.Interval([0.0] * 36, largePoint)
ott.assert_almost_equal(
    large.computeProbability(largeBox), 0.00017039608134070635, 1e-10, 0.0
)
lowerBox = ot.Interval([0.5] * 36, [1.0] * 36)
ott.assert_almost_equal(
    large.computeProbability(lowerBox), 0.5**36, 1e-12, 0.0
)
assert large.computeProbability(ot.Interval([0.5] * 36, [0.5] * 36)) == 0.0

# A NaN bound is propagated, never read as the numeric placeholder 0 through
# the clipping of the bounds; the same holds for an upper bound
for nanBox in [
    ot.Interval([math.nan, 0.0], [1.0, 1.0]),
    ot.Interval([0.0, 0.0], [math.nan, 1.0]),
]:
    assert math.isnan(ot.UniformOrderStatistics(2).computeProbability(nanBox))

# Subnormal terms must be combined in scaled arithmetic before the final
# rounding: the three-dimensional event U_(0) <= 8e-163, U_(1) <= 1.3e-162 has
# probability 4.32e-324, which rounds to 5e-324, whereas each leading term
# rounds to zero on its own. The CDF and the box must agree, and the marginal
# recursion uses the same scaled arithmetic.
subnormalX = 8e-163
subnormalY = 1.3e-162
three = ot.UniformOrderStatistics(3)
ott.assert_almost_equal(
    three.computeCDF([subnormalX, subnormalY, 1.0]), 5e-324, 0.0, 0.0
)
ott.assert_almost_equal(
    three.computeProbability(
        ot.Interval([0.0, 0.0, 0.0], [subnormalX, subnormalY, 1.0])
    ),
    5e-324,
    0.0,
    0.0,
)

# Intermediate powers entering the subnormal range lose relative precision
# that the binomial coefficient later scales back up: the direct Noe recursion
# gave a decreasing CDF for these two thresholds, 4.10669e-283 and 4.10354e-283,
# instead of the reference values below.
normalized = ot.UniformOrderStatistics(200)
lowerY = 0.01018
upperY = 0.0102
lowerCDF = normalized.computeCDF([0.01] * 161 + [lowerY] + [1.0] * 38)
upperCDF = normalized.computeCDF([0.01] * 161 + [upperY] + [1.0] * 38)
ott.assert_almost_equal(lowerCDF, 3.2711266641470006e-283, 1e-10, 0.0)
ott.assert_almost_equal(upperCDF, 3.540333368475549e-283, 1e-10, 0.0)
assert lowerCDF <= upperCDF

# The conditional transition near one must use the failure probability
# (1 - b) / (1 - a): the success ratio (b - a) / (1 - a) rounds to 1 - 2**-52
# and doubles the probability of the narrow tail box.
transitionA = 2.0**-54
transitionB = 1.0 - 2.0**-53
ott.assert_almost_equal(
    ot.UniformOrderStatistics(2).computeProbability(
        ot.Interval([transitionA, transitionB], [transitionB, 1.0])
    ),
    2.0 * (transitionB - transitionA) * (1.0 - transitionB),
    1e-12,
    0.0,
)
