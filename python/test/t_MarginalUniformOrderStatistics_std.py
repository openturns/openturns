#! /usr/bin/env python

import math

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = otexp.MarginalUniformOrderStatistics(4, [0, 1, 3])
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)

parameters = distribution.getParametersCollection()
print("parameters=", parameters)
print("Standard representative=", distribution.getStandardRepresentative())

marginal = distribution.getMarginal([0, 2])
print("Marginal [0, 2]=", marginal)

validation = ott.DistributionValidation(distribution)
validation.skipDependenceMeasures()  # too slow
validation.run()

# Fix #3495: the CDF is exact above the former LargeCaseCDF threshold, in the
# bulk and in the tail, instead of being a cubature result.
large = otexp.MarginalUniformOrderStatistics(1001, [250, 500, 750])
ott.assert_almost_equal(
    large.computeCDF([0.375, 0.5, 0.625]),
    2.3393927874125362e-17,
    1e-10,
    0.0,
)

# Fix #3496: the cost is polynomial in the number of marginal indices. With
# the former exact route this case took about 8 seconds.
many = otexp.MarginalUniformOrderStatistics(
    100, [11, 22, 33, 44, 55, 66, 77, 88]
)
ott.assert_almost_equal(
    many.computeCDF([0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]),
    0.99333392357720984,
    1e-12,
    0.0,
)

# Boundary, monotonicity and redundancy cases of the dynamic programming route
two = otexp.MarginalUniformOrderStatistics(10, [2, 7])
beta = ot.Beta(8.0, 3.0, 0.0, 1.0)
ott.assert_almost_equal(two.computeCDF([0.5, 0.5]), beta.computeCDF(0.5), 1e-12, 0.0)
ott.assert_almost_equal(two.computeCDF([0.8, 0.5]), beta.computeCDF(0.5), 1e-12, 0.0)
ott.assert_almost_equal(
    two.computeCDF([0.5, 1.5]),
    ot.Beta(3.0, 8.0, 0.0, 1.0).computeCDF(0.5),
    1e-12,
    0.0,
)
ott.assert_almost_equal(two.computeCDF([1.0, 2.0]), 1.0, 0.0, 0.0)
ott.assert_almost_equal(two.computeCDF([0.0, 0.5]), 0.0, 0.0, 0.0)
assert math.isnan(two.computeCDF([math.nan, 0.5]))

# The inherited setters accept an out-of-order selection or a replacement
# parent: both must leave the specialized order-statistics recursion and
# delegate to the generic marginal implementation.
reordered = otexp.MarginalUniformOrderStatistics(2, [0, 1])
reordered.setIndices([1, 0])
ott.assert_almost_equal(reordered.computeCDF([0.8, 0.2]), 0.28, 1e-12, 0.0)

replaced = otexp.MarginalUniformOrderStatistics(2, [0, 1])
replaced.setDistribution(
    ot.JointDistribution([ot.Uniform(0.0, 1.0), ot.Uniform(0.0, 1.0)])
)
ott.assert_almost_equal(replaced.computeCDF([0.25, 0.75]), 0.1875, 1e-12, 0.0)

# Subnormal terms of the count propagation must be combined before rounding to
# a Scalar: the joint event U_(0) <= 8e-163 and U_(1) <= 1.3e-162 has
# probability 4.32e-324, which rounds to 5e-324 once, not zero term by term.
subnormalMarginal = otexp.MarginalUniformOrderStatistics(3, [0, 1])
ott.assert_almost_equal(
    subnormalMarginal.computeCDF([8e-163, 1.3e-162]), 5e-324, 0.0, 0.0
)

# The conditional transition near one must use the failure probability
# (1 - b) / (1 - a): the success ratio (b - a) / (1 - a) rounds to 1 - 2**-52
# and doubles the probability of the narrow tail box.
transitionA = 2.0**-54
transitionB = 1.0 - 2.0**-53
transitionParent = otexp.MarginalUniformOrderStatistics(2, [0, 1])
ott.assert_almost_equal(
    transitionParent.computeProbability(
        ot.Interval([transitionA, transitionB], [transitionB, 1.0])
    ),
    2.0 * (transitionB - transitionA) * (1.0 - transitionB),
    1e-12,
    0.0,
)

# A mismatched interval dimension must be rejected before the bound flags are
# mapped from the marginal coordinates to the parent coordinates.
with ott.assert_raises(TypeError):
    transitionParent.computeProbability(ot.Interval([transitionA], [transitionB]))
