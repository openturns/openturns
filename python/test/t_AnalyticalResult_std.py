#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# We create a numerical math function
myFunction = ot.SymbolicFunction(["E", "F", "L", "I"], ["-F*L^3/(3*E*I)"])

dim = myFunction.getInputDimension()
# We create a normal distribution point of dimension 1
mean = [50.0, 1.0, 10.0, 5.0]
sigma = ot.Point(dim, 1.0)
R = ot.IdentityMatrix(dim)
myDistribution = ot.Normal(mean, sigma, R)

# We create a 'usual' RandomVector from the Distribution
vect = ot.RandomVector(myDistribution)

# We create a composite random vector
output = ot.CompositeRandomVector(myFunction, vect)

# We create an Event from this RandomVector
myEvent = ot.ThresholdEvent(output, ot.Less(), -3.0)

# We create an AnalyticalResult based on fictive results
result = ot.AnalyticalResult(sigma, myEvent, False)

assert result.getStandardSpaceDesignPoint() == ot.Point([1.0, 1.0, 1.0, 1.0])
assert result.getPhysicalSpaceDesignPoint() == ot.Point([51.0, 2.0, 11.0, 6.0])
assert not result.getIsStandardPointOriginInFailureSpace()
ott.assert_almost_equal(result.getImportanceFactors(), [0.25, 0.25, 0.25, 0.25])
ott.assert_almost_equal(result.getImportanceFactors(ot.AnalyticalResult.CLASSICAL), [0.25, 0.25, 0.25, 0.25])
ott.assert_almost_equal(result.getImportanceFactors(ot.AnalyticalResult.PHYSICAL), [0.00109055676978887, 0.709134539555215, 0.21098217705775, 0.0787927266172461])
ott.assert_almost_equal(result.getHasoferReliabilityIndex(), 2.0)
result.drawImportanceFactors()
result.drawImportanceFactors(ot.AnalyticalResult.CLASSICAL)
assert len(result.drawHasoferReliabilityIndexSensitivity()) == 2
