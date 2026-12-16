#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()
ot.Log.Show(ot.Log.NONE)

# The minimum of exp(x) + exp(-2x) is located at log(2) / 3
expected = math.log(2.0) / 3.0
objective = ot.SymbolicFunction(["x"], ["exp(x) + exp(-2.0 * x)"])
problem = ot.OptimizationProblem(objective)
problem.setBounds(ot.Interval([-5.0], [5.0]))
search = ot.GoldenSectionSearch(problem)
print("search=", search)
search.setMaximumAbsoluteError(1.0e-13)
search.setMaximumRelativeError(0.0)
search.run()
result = search.getResult()
print("x*=", result.getOptimalPoint()[0], "f(x*)=", result.getOptimalValue()[0])
ott.assert_almost_equal(result.getOptimalPoint(), [expected], 0.0, 5.0e-7)
ott.assert_almost_equal(
    result.getOptimalValue(), [objective([expected])[0]], 1.0e-15, 0.0
)
# the requested width is below the resolution of the objective values around the
# minimum: the search stops there, as documented, before reaching it
assert result.getAbsoluteError() > 1.0e-13, result.getAbsoluteError()
assert "floating point resolution" in result.getStatusMessage()
# the relative error is measured with respect to the width of the initial interval
assert result.getRelativeError() == result.getAbsoluteError() / 10.0
assert result.getStatus() == ot.OptimizationResult.SUCCESS
# one evaluation per iteration, plus the two initial ones and the final
# evaluation at the optimal point
assert result.getCallsNumber() == result.getIterationNumber() + 3

# the default tolerances locate a smooth extremum within the width of the
# final interval, here 1e-5 + 1e-5 * 10
defaultSearch = ot.GoldenSectionSearch(problem)
defaultSearch.run()
ott.assert_almost_equal(
    defaultSearch.getResult().getOptimalPoint(), [expected], 0.0, 1.2e-4
)
print("default tolerance, x*=", defaultSearch.getResult().getOptimalPoint()[0])

# the same function maximized on the same interval: the maximum is at the lower
# bound, which the search approaches without ever evaluating it
maxProblem = ot.OptimizationProblem(objective)
maxProblem.setBounds(ot.Interval([-5.0], [5.0]))
maxProblem.setMinimization(False)
maximizer = ot.GoldenSectionSearch(maxProblem)
maximizer.run()
ott.assert_almost_equal(maximizer.getResult().getOptimalPoint(), [-5.0], 0.0, 1.2e-4)

# the function needs not be unimodal on the bracket: sin has a maximum and a
# minimum on [0, 2 pi], and the search converges to the minimum
nonUnimodal = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["sin(x)"]))
nonUnimodal.setBounds(ot.Interval([0.0], [2.0 * math.pi]))
nonUnimodalSearch = ot.GoldenSectionSearch(nonUnimodal)
nonUnimodalSearch.run()
ott.assert_almost_equal(
    nonUnimodalSearch.getResult().getOptimalPoint(), [1.5 * math.pi], 0.0, 5.0e-4
)

# the maximum calls number is reported in the status of the result
shortSearch = ot.GoldenSectionSearch(problem)
shortSearch.setMaximumCallsNumber(3)
shortSearch.setCheckStatus(False)
shortSearch.run()
assert shortSearch.getResult().getStatus() == ot.OptimizationResult.MAXIMUMCALLS
assert shortSearch.getResult().getCallsNumber() == 4
print("status=", shortSearch.getResult().getStatusMessage())

# and it raises when the status check is enabled
raisingSearch = ot.GoldenSectionSearch(problem)
raisingSearch.setMaximumCallsNumber(3)
try:
    raisingSearch.run()
except RuntimeError:
    pass
else:
    raise AssertionError("A failed search must raise when the status is checked")


# a user stop is reported as INTERRUPTION, without exception
def stopNow():
    return True


stopSearch = ot.GoldenSectionSearch(problem)
stopSearch.setCheckStatus(True)
stopSearch.setStopCallback(stopNow)
stopSearch.run()
assert stopSearch.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
assert stopSearch.getResult().getCallsNumber() == 3

# an abscissa where the objective cannot be evaluated is ranked last, and the
# number of such failures is reported in the status message
partial = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["sqrt(x - 1.0)"]))
partial.setBounds(ot.Interval([-1.0], [3.0]))
partialSearch = ot.GoldenSectionSearch(partial)
partialSearch.run()
partialResult = partialSearch.getResult()
print("partial x*=", partialResult.getOptimalPoint()[0], partialResult.getStatusMessage())
assert partialResult.getOptimalPoint()[0] > 1.0
ott.assert_almost_equal(partialResult.getOptimalPoint(), [1.0], 0.0, 1.0e-2)
assert partialResult.getOptimalValue()[0] < 1.0e-1
assert "evaluations failed" in partialResult.getStatusMessage()

# invalid problems are rejected by the constructor
invalidProblems = [
    ot.OptimizationProblem(objective),  # no bound
    ot.OptimizationProblem(
        ot.SymbolicFunction(["x", "y"], ["x + y"]),
        ot.Function(),
        ot.Function(),
        ot.Interval([-1.0, -1.0], [1.0, 1.0]),
    ),  # two variables
    ot.OptimizationProblem(
        ot.SymbolicFunction(["x"], ["x", "x"]),
        ot.Function(),
        ot.Function(),
        ot.Interval([-1.0], [1.0]),
    ),  # two outputs
    ot.OptimizationProblem(
        ot.SymbolicFunction(["x"], ["x"]),
        ot.SymbolicFunction(["x"], ["x"]),
        ot.Function(),
        ot.Interval([-1.0], [1.0]),
    ),  # inequality constraint
]
for invalidProblem in invalidProblems:
    try:
        ot.GoldenSectionSearch(invalidProblem)
    except TypeError:
        pass
    else:
        raise AssertionError("An invalid problem must be rejected")

# the copy constructor and the object converter agree
copy = ot.GoldenSectionSearch(search)
assert copy.getMaximumAbsoluteError() == search.getMaximumAbsoluteError()
print(search)
print("OK")

# The comparison of the two inner values stops the search once they differ by
# less than their numerical resolution. That resolution is proportional to the
# magnitude of the values: an absolute threshold of a few machine epsilons
# stopped the search on its first comparison as soon as the objective was
# scaled below one, and returned the middle of the initial interval
scaled_problem = ot.OptimizationProblem(
    ot.SymbolicFunction(["x"], ["1.0e-20 * (x - 0.3)^2"]),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
scaled_search = ot.GoldenSectionSearch(scaled_problem)
scaled_search.run()
ott.assert_almost_equal(
    scaled_search.getResult().getOptimalPoint(), [0.3], 1.0e-5, 0.0
)
# The same holds for a maximum, whose values are negative
scaled_maximum_problem = ot.OptimizationProblem(
    ot.SymbolicFunction(["x"], ["-1.0e-20 * (x - 0.7)^2"]),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
scaled_maximum_problem.setMinimization(False)
scaled_maximum_search = ot.GoldenSectionSearch(scaled_maximum_problem)
scaled_maximum_search.run()
ott.assert_almost_equal(
    scaled_maximum_search.getResult().getOptimalPoint(), [0.7], 1.0e-5, 0.0
)
