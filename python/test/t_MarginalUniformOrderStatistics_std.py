#! /usr/bin/env python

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

# Large-N case: the CDF is integrated over the ordered support (simplex
# mesh), as the cubature rules only sample points with repeated coordinates
# where the density vanishes
defaultLargeCaseCDF = ot.ResourceMap.GetAsUnsignedInteger(
    "MarginalUniformOrderStatistics-LargeCaseCDF"
)
ot.ResourceMap.SetAsUnsignedInteger("MarginalUniformOrderStatistics-LargeCaseCDF", 10)
largeDistribution = otexp.MarginalUniformOrderStatistics(12, [1, 3, 5, 7, 9])
# P(min selected order statistic bound) = P(U_(10) <= 0.99), near one
ott.assert_almost_equal(
    largeDistribution.computeCDF([0.99] * 5),
    1.0 - ot.DistFunc.pBeta(10, 3, 0.99, True),
    1.0e-3,
    1.0e-3,
)
ot.ResourceMap.SetAsUnsignedInteger(
    "MarginalUniformOrderStatistics-LargeCaseCDF", defaultLargeCaseCDF
)
