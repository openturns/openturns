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
