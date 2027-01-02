#! /usr/bin/env python

import pickle

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Force the use of the approximation to avoid timeout
ot.ResourceMap.SetAsBool(
    "MaximumEntropyOrderStatisticsDistribution-UseApproximation", True
)

# Instantiate one distribution object
distribution = ot.MaximumEntropyOrderStatisticsDistribution(
    [
        ot.Trapezoidal(-2.0, -1.1, -1.0, 1.0),
        ot.LogUniform(1.0, 1.2),
        ot.Triangular(3.0, 4.5, 5.0),
        ot.Beta(2.5, 3.5, 4.7, 5.2),
    ]
)

dim = distribution.getDimension()
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", repr(oneSample[0]), " last=", repr(oneSample[size - 1]))
print("mean=", repr(oneSample.computeMean()))
print("covariance=", repr(oneSample.computeCovariance()))

# Define a point
point = ot.Point([0.0, 3.2, 4.2, 5.0])
print("Point= ", point)

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))
# PDF value
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.6f" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.6f" % PDF)
condPDF = distribution.computeConditionalPDF(4.0, [0.0, 2.0])
print("condPDF     =%.6f" % condPDF)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
condCDF = distribution.computeConditionalCDF(4.0, [0.0, 2.0])
print("condCDF     =%.6f" % condCDF)
# PDFgr = distribution.computePDFGradient(point)
# print "pdf gradient     =", repr(PDFgr)
# quantile
quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
condQuantile = distribution.computeConditionalQuantile(0.4, [0.0, 2.0])
print("condQuantile     =%.6f" % condQuantile)

mean = distribution.getMean()
print("mean=", repr(mean))
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", repr(standardDeviation))
skewness = distribution.getSkewness()
print("skewness=", repr(skewness))
kurtosis = distribution.getKurtosis()
print("kurtosis=", repr(kurtosis))
# The covariance, correlation, Spearman and Kendall accessors are exercised on
# the two-dimensional instance built at the end of this file. The density of a
# marginal taken on non-consecutive indices is an integral over the removed
# coordinates, and these accessors integrate such densities over a two
# dimensional box, so they are not affordable in this dimension.
ot.ResourceMap.SetAsUnsignedInteger("GaussKronrod-MaximumSubIntervals", 100)
ot.ResourceMap.SetAsScalar("GaussKronrod-MaximumError", 1.0e-12)
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))

# Extract the marginals
for i in range(dim):
    margin = distribution.getMarginal(i)
    print("margin=", repr(margin))
    print("margin PDF=%.6f" % margin.computePDF(point[i]))
    print("margin CDF=%.6f" % margin.computeCDF(point[i]))
    print("margin quantile=", repr(margin.computeQuantile(0.5)))
    print("margin realization=", repr(margin.getRealization()))
    print("margin range=", repr(margin.getRange()))

# Extract a 2-D marginal
indices = [0, 1]
print("indices=", repr(indices))
margins = distribution.getMarginal(indices)
print("margins=", repr(margins))
print("margins PDF=%.6f" % margins.computePDF([point[i] for i in indices]))
print("margins CDF=%.6f" % margins.computeCDF([point[i] for i in indices]))
quantile = ot.Point(margins.computeQuantile(0.8))
print("margins quantile=", repr(quantile))
print("margins CDF(qantile)=%.6f" % margins.computeCDF(quantile))
print("margins realization=", repr(margins.getRealization()))

# with Beta(i, n-i+1) marginals the distribution is the joint order statistics of a uniform sample
collBeta = [
    ot.Beta(1.0, 3.0, 0.0, 1.0),
    ot.Beta(2.0, 2.0, 0.0, 1.0),
    ot.Beta(3.0, 1.0, 0.0, 1.0),
]
betaDist = ot.MaximumEntropyOrderStatisticsDistribution(collBeta, False)
ott.assert_almost_equal(betaDist.computeConditionalCDF(0.5, [0.7]), 0.0)
ott.assert_almost_equal(betaDist.computeConditionalPDF(0.5, [0.2]), 1.5625)
ott.assert_almost_equal(
    betaDist.computeCDF([0.2, 0.9, 0.5]), betaDist.computeCDF([0.2, 0.5, 0.5])
)
ott.assert_almost_equal(betaDist.computeCDF([0.2, 0.5, 0.8]), 0.242)
# the marginals of the Beta case are the marginals of the uniform order statistics
unifDist = ot.UniformOrderStatistics(3)
for indices in ([0, 1], [0, 2], [1, 2]):
    betaMarginal = betaDist.getMarginal(indices)
    unifMarginal = unifDist.getMarginal(indices)
    pointBeta = [[0.2, 0.5, 0.8][i] for i in indices]
    ott.assert_almost_equal(
        betaMarginal.computeCDF(pointBeta), unifMarginal.computeCDF(pointBeta)
    )
    ott.assert_almost_equal(
        betaMarginal.computePDF(pointBeta), unifMarginal.computePDF(pointBeta)
    )

# check setParameter preserves custom description
distribution.setDescription(["z0", "z1", "z2", "z3"])
distribution.setParameter(distribution.getParameter())
assert distribution.getDescription() == [
    "z0",
    "z1",
    "z2",
    "z3",
], "description lost by setParameter"

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipMoments()  # slow
validation.skipCorrelation()  # slow
validation.skipParameters()  # slow
validation.skipGradient()  # slow PDF/CDF gradient FD over ~13 params
validation.skipRoughness()  # slow 100k-sample Monte Carlo check
validation.run()

# CDF grid overflow is rejected in integer arithmetic before any allocation
highDim = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, float(i + 1)) for i in range(17)]
)
ot.ResourceMap.SetAsBool(
    "MaximumEntropyOrderStatisticsDistribution-UseApproximation", False
)
try:
    with ott.assert_raises(TypeError):
        highDim.computeCDF([0.1 * (i + 1) for i in range(17)])
finally:
    ot.ResourceMap.SetAsBool(
        "MaximumEntropyOrderStatisticsDistribution-UseApproximation", True
    )

# --- MaximumEntropyOrderStatisticsDistribution: equality sees its flags ---
coll = [ot.Uniform(0.0, 1.0), ot.Uniform(2.0, 3.0)]
m1 = ot.MaximumEntropyOrderStatisticsDistribution(coll, False)
m2 = ot.MaximumEntropyOrderStatisticsDistribution(coll, False)
m3 = ot.MaximumEntropyOrderStatisticsDistribution(coll, True)
assert m1 == m2
assert m1 != m3

# Fix #3499: a non-consecutive marginal must be the true marginal of the
# parent, not another maximum entropy distribution with the same marginals.
uniformDist = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, 1.0), ot.Uniform(0.5, 1.5), ot.Uniform(1.0, 2.0)]
)
uniformMarginal = uniformDist.getMarginal([0, 2])
# The marginal is an internal implementation class, not a wrapped one, so it is
# identified by its behaviour: its CDF is the parent CDF once the removed
# coordinates are pushed to their upper bound, whereas the maximum entropy
# reconstruction of the two selected marginals gives another distribution
assert uniformMarginal.getDimension() == 2
ott.assert_almost_equal(
    uniformMarginal.getRange().getLowerBound(), [0.0, 1.0], 0.0, 0.0
)
ott.assert_almost_equal(
    uniformMarginal.getRange().getUpperBound(), [1.0, 2.0], 0.0, 0.0
)
ott.assert_almost_equal(
    uniformMarginal.computeCDF([0.2, 1.2]),
    uniformDist.computeCDF([0.2, 1.2, 1.2]),
    1e-12,
    0.0,
)
# The density is the integral over the removed coordinate of the joint density,
# computed with the tolerance of MarginalDistribution-MaximumError (1.0e-7) by
# default. A high order quadrature with a 1.0e-13 tolerance gives 1.0900111186.
ott.assert_almost_equal(
    uniformMarginal.computePDF([0.2, 1.2]), 1.0900111186, 1e-6, 0.0
)
assert not uniformMarginal.hasIndependentCopula()
# The string conversions and the persistence round-trip exercise the internal
# marginal distribution itself
assert "OrderStatisticsMarginalDistribution" in repr(uniformMarginal)
assert "OrderStatisticsMarginalDistribution" in str(uniformMarginal)
roundTrippedMarginal = pickle.loads(pickle.dumps(uniformMarginal))
ott.assert_almost_equal(
    roundTrippedMarginal.computePDF([0.2, 1.2]),
    uniformMarginal.computePDF([0.2, 1.2]),
    1e-12,
    0.0,
)
# An unordered kept point gives a zero density, and the point and index
# arguments are validated
ott.assert_almost_equal(uniformMarginal.computePDF([1.2, 0.2]), 0.0, 0.0, 0.0)
with ott.assert_raises(TypeError):
    uniformMarginal.computePDF([0.2])
with ott.assert_raises(TypeError):
    uniformMarginal.getMarginal([0, 0])
# Without the density integration path, the generic marginal density is used
ot.ResourceMap.SetAsBool("MarginalDistribution-UsePDF", False)
try:
    fallbackMarginal = uniformDist.getMarginal([0, 2])
    assert fallbackMarginal.computePDF([0.2, 1.2]) > 0.0
finally:
    ot.ResourceMap.SetAsBool("MarginalDistribution-UsePDF", True)
# The constrained density must stay positive in the narrow window where the two
# selected coordinates are almost equal, which is where the joint density
# concentrates: sampling the whole box returned zero there
ott.assert_almost_equal(
    uniformMarginal.computePDF([0.9996, 1.0004]), 3.1961623883e-3, 1e-6, 0.0
)
ott.assert_almost_equal(
    uniformMarginal.computeCDF([0.9996, 1.0004]),
    uniformDist.computeCDF([0.9996, 1.0004, 1.0004]),
    1e-12,
    0.0,
)
# A marginal of a marginal composes the indices: the ordered integration of the
# removed coordinate must survive the selection, as the plain marginal of the
# parent integrates it over its whole range and gives a zero density in the same
# narrow window
composedMarginal = uniformMarginal.getMarginal([0, 1])
assert composedMarginal.getDimension() == 2
ott.assert_almost_equal(
    composedMarginal.computePDF([0.9996, 1.0004]),
    uniformMarginal.computePDF([0.9996, 1.0004]),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    composedMarginal.computeCDF([0.9996, 1.0004]),
    uniformDist.computeCDF([0.9996, 1.0004, 1.0004]),
    1e-12,
    0.0,
)
# A permutation of the kept coordinates selects the same pair in another order
permutedMarginal = uniformMarginal.getMarginal([1, 0])
ott.assert_almost_equal(
    permutedMarginal.computePDF([1.0004, 0.9996]),
    uniformMarginal.computePDF([0.9996, 1.0004]),
    1e-9,
    0.0,
)
# An identity selection is a clone: it preserves the description of the current
# marginal, including through the scalar overload, and also for a one-dimensional
# marginal
uniformMarginal.setDescription(["first", "last"])
identityMarginal = uniformMarginal.getMarginal([0, 1])
assert list(identityMarginal.getDescription()) == ["first", "last"]
singleMarginal = uniformMarginal.getMarginal([0])
singleMarginal.setDescription(["custom"])
assert list(singleMarginal.getMarginal([0]).getDescription()) == ["custom"]
assert list(singleMarginal.getMarginal(0).getDescription()) == ["custom"]

# A parameter update of the parent refreshes the marginal bounds, range and
# cached moments while preserving the marginal description
translatedParent = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, 1.0), ot.Uniform(0.5, 1.5), ot.Uniform(1.0, 2.0)]
)
translatedMarginal = translatedParent.getMarginal([0, 2])
translatedMarginal.setDescription(["first", "last"])
translatedMarginal.getMean()
translatedMarginal.setParameter([v + 10.0 for v in translatedMarginal.getParameter()])
assert list(translatedMarginal.getDescription()) == ["first", "last"]
ott.assert_almost_equal(
    translatedMarginal.getRange().getLowerBound(), [10.0, 11.0], 0.0, 0.0
)
ott.assert_almost_equal(
    translatedMarginal.getRange().getUpperBound(), [11.0, 12.0], 0.0, 0.0
)
ott.assert_almost_equal(translatedMarginal.computeCDF([11.0, 12.0]), 1.0, 0.0, 0.0)
ott.assert_almost_equal(translatedMarginal.getMean(), [10.5, 11.5], 1e-12, 0.0)

# Infinite bound flags of a marginal box must be expanded together with the
# points: the removed coordinate uses the parent range flags and the kept ones
# the interval flags. The box covers the support of the [0, 2] marginal here.
infiniteParent = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, 1.0), ot.Uniform(0.5, 1.5), ot.Exponential(1.0, 1.0)]
)
infiniteMarginal = infiniteParent.getMarginal([0, 2])
ott.assert_almost_equal(
    infiniteMarginal.computeProbability(
        ot.Interval([0.0, 1.0], [1.0, 1.0], [True, True], [True, False])
    ),
    1.0,
    1e-12,
    0.0,
)

normalDist = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Normal(0.0, 1.0), ot.Normal(1.0, 1.0), ot.Normal(2.0, 1.0)]
)
normalMarginal = normalDist.getMarginal([0, 2])
ott.assert_almost_equal(
    normalMarginal.computeCDF([0.0, 2.0]),
    normalDist.computeCDF([0.0, 2.0, 2.0]),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    normalMarginal.computePDF([0.0, 2.0]), 0.1646602824, 1e-6, 0.0
)

# A consecutive block remains a maximum entropy order statistics distribution
consecutiveMarginal = normalDist.getMarginal([0, 1])
assert (
    consecutiveMarginal.getImplementation().getClassName()
    == "MaximumEntropyOrderStatisticsDistribution"
)

# A selection that only crosses independent blocks keeps the exact and cheap
# reconstruction: the marginal factorises over the blocks
blocksDist = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, 1.0), ot.Uniform(0.5, 1.5), ot.Uniform(10.0, 14.0)]
)
blocksMarginal = blocksDist.getMarginal([0, 2])
assert (
    blocksMarginal.getImplementation().getClassName()
    == "MaximumEntropyOrderStatisticsDistribution"
)
ott.assert_almost_equal(blocksMarginal.computeCDF([0.3, 12.0]), 0.15, 1e-12, 0.0)
ott.assert_almost_equal(blocksMarginal.computePDF([0.3, 12.0]), 0.25, 1e-12, 0.0)

# The covariance of the parent integrates the densities of its bivariate
# marginals. With a gap, that density is itself an integral over the removed
# coordinate: the quadrature settings are tightened down from the defaults so
# that the three-dimensional case stays far below the test timeout.
ot.ResourceMap.SetAsUnsignedInteger("GaussKronrod-MaximumSubIntervals", 20)
ot.ResourceMap.SetAsScalar("GaussKronrod-MaximumError", 1.0e-4)
uniformCovariance = uniformDist.getCovariance()
# The variances are the ones of the collection
for i in range(3):
    ott.assert_almost_equal(uniformCovariance[i, i], 1.0 / 12.0, 1e-12, 0.0)
ott.assert_almost_equal(uniformCovariance[0, 1], 3.0170344559e-2, 1e-4, 0.0)
# The joint distribution only depends on the marginals through their CDFs, which
# are translated copies of each other for the two last components, so both pairs
# have the same covariance
ott.assert_almost_equal(
    uniformCovariance[0, 1], uniformCovariance[1, 2], 1e-6, 0.0
)
# The maximum entropy reconstruction used to return 0 here, its selected
# marginals having disjoint ranges, whereas the parent couples the first and the
# last component through the middle one. Monte Carlo on the parent, 10**6
# draws, gives 8.518e-3.
ott.assert_almost_equal(uniformCovariance[0, 2], 8.4584554001e-3, 1e-4, 0.0)
ott.assert_almost_equal(
    uniformDist.getCorrelation()[0, 2], 1.0150146480e-1, 1e-4, 0.0
)

# The covariance, correlation, Spearman and Kendall accessors integrate the
# densities of the marginals, so they are exercised on a two-dimensional
# instance, where the only pair is consecutive. Monte Carlo, 10**6 draws, gives
# a covariance of 1.4437e-2, a Pearson correlation of 0.24495, a Spearman
# correlation of 0.24485 and a Kendall tau of 0.16719. The tolerance covers the
# differences between the parallel and the sequential quadrature.
ot.ResourceMap.SetAsUnsignedInteger("GaussKronrod-MaximumSubIntervals", 100)
ot.ResourceMap.SetAsScalar("GaussKronrod-MaximumError", 1.0e-12)
smallDist = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Uniform(0.0, 1.0), ot.Triangular(0.5, 1.0, 1.5)]
)
smallCovariance = smallDist.getCovariance()
ott.assert_almost_equal(smallCovariance[0, 0], 1.0 / 12.0, 1e-12, 0.0)
ott.assert_almost_equal(smallCovariance[1, 1], 1.0 / 24.0, 1e-12, 0.0)
ott.assert_almost_equal(smallCovariance[0, 1], 1.4391175846e-2, 1e-4, 0.0)
ott.assert_almost_equal(
    smallDist.getCorrelation()[0, 1], 2.4422635272e-1, 1e-4, 0.0
)
ott.assert_almost_equal(
    smallDist.getSpearmanCorrelation()[0, 1], 2.4402818707e-1, 1e-4, 0.0
)
ott.assert_almost_equal(smallDist.getKendallTau()[0, 1], 1.6629117670e-1, 1e-4, 0.0)

# Fix #3498: box probabilities must use the CDF inclusion-exclusion, not the
# generic integration of the density which is discontinuous on the diagonal.
normalDist = ot.MaximumEntropyOrderStatisticsDistribution(
    [ot.Normal(0.0, 1.0), ot.Normal(1.0, 1.0)], False
)
for lower, upper in (
    ([-1.0, 0.0], [0.5, 1.5]),
    ([-0.5, 0.5], [1.0, 2.5]),
    ([0.0, 0.0], [0.5, 1.5]),
):
    expected = (
        normalDist.computeCDF(upper)
        - normalDist.computeCDF([lower[0], upper[1]])
        - normalDist.computeCDF([upper[0], lower[1]])
        + normalDist.computeCDF(lower)
    )
    ott.assert_almost_equal(
        normalDist.computeProbability(ot.Interval(lower, upper)),
        expected,
        1e-12,
        0.0,
    )
