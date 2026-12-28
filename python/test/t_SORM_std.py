#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott


ot.TESTPREAMBLE()


# We create a numerical math function
myFunction = ot.SymbolicFunction(["E", "F", "L", "I"], ["-F*L^3/(3*E*I)"])

dim = myFunction.getInputDimension()

# We create a normal distribution point of dimension 1
mean = [50.0, 1.0, 10.0, 5.0]
sigma = [1.0] * dim
R = ot.IdentityMatrix(dim)
myDistribution = ot.Normal(mean, sigma, R)

# We create a 'usual' RandomVector from the Distribution
vect = ot.RandomVector(myDistribution)

# We create a composite random vector
output = ot.CompositeRandomVector(myFunction, vect)

# We create an Event from this RandomVector
myEvent = ot.ThresholdEvent(output, ot.Less(), -1.5)

# We create a NearestPoint algorithm
myAbdoRackwitz = ot.AbdoRackwitz()
myAbdoRackwitz.setStartingPoint(mean)
myAbdoRackwitz.setMaximumIterationNumber(100)
myAbdoRackwitz.setMaximumAbsoluteError(1.0e-10)
myAbdoRackwitz.setMaximumRelativeError(1.0e-10)
myAbdoRackwitz.setMaximumResidualError(1.0e-10)
myAbdoRackwitz.setMaximumConstraintError(1.0e-10)
print("myAbdoRackwitz=", myAbdoRackwitz)

# We create a FORM algorithm
# The first parameter is an OptimizationAlgorithm
# The second parameter is an event
# The third parameter is a starting point for the design point research
myAlgo = ot.SORM(myAbdoRackwitz, myEvent)

# Perform the simulation
myAlgo.run()

# Stream out the result
result = myAlgo.getResult()
ott.assert_almost_equal(result.getEventProbabilityBreitung(), 0.4511728326404071)
ott.assert_almost_equal(result.getGeneralisedReliabilityIndexBreitung(), 0.12269873543019472)
ott.assert_almost_equal(result.getEventProbabilityHohenbichler(), 0.4352301530400754)
ott.assert_almost_equal(result.getGeneralisedReliabilityIndexHohenbichler(), 0.16307382810679144)
ott.assert_almost_equal(result.getEventProbabilityTvedt(), 0.4335480517680634)
ott.assert_almost_equal(result.getGeneralisedReliabilityIndexTvedt(), 0.16734817099358693)
curvatures = result.getSortedCurvatures()
curvatures[2] = 0.0
ott.assert_almost_equal(curvatures, [-0.0256775675750655, -0.000272770313574456, 0.0, 0.128950479390542])
ott.assert_almost_equal(result.getStandardSpaceDesignPoint(), [-0.00238525915926736, 0.107665369967787, 0.035650093005424, -0.0239663279888931])
ott.assert_almost_equal(result.getPhysicalSpaceDesignPoint(), [49.9976147408407, 1.10766536996779, 10.0356500930054, 4.97603367201111])
assert not result.getIsStandardPointOriginInFailureSpace()
ott.assert_almost_equal(result.getImportanceFactors(), [0.000423233722980199, 0.862305576149942, 0.0945432341651228, 0.0427279559619547])
ott.assert_almost_equal(result.getImportanceFactors(ot.AnalyticalResult.CLASSICAL), [0.000423233722979734, 0.862305576149942, 0.0945432341651223, 0.0427279559619561])
ott.assert_almost_equal(result.getHasoferReliabilityIndex(), 0.115943241976943)
