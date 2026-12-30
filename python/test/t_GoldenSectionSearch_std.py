#! /usr/bin/env python

import math
import os
import pickle
import time

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")
ot.Log.Show(ot.Log.NONE)

# The minimum of exp(x) + exp(-2x) is located at log(2) / 3
expected = math.log(2.0) / 3.0
objective = ot.SymbolicFunction(["x"], ["exp(x) + exp(-2.0 * x)"])
problem = ot.OptimizationProblem(objective)
problem.setBounds(ot.Interval([-5.0], [5.0]))
search = otexp.GoldenSectionSearch(problem)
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
# The requested width is reached: the search is not stopped by the resolution
# of the objective values, which is far below it here
assert result.getAbsoluteError() <= 1.0e-13, result.getAbsoluteError()
# the relative error is measured with respect to the width of the initial interval
assert result.getRelativeError() == result.getAbsoluteError() / 10.0
assert result.getStatus() == ot.OptimizationResult.SUCCESS
# one evaluation per iteration, plus the two initial ones and the final
# evaluation at the optimal point
assert result.getCallsNumber() == result.getIterationNumber() + 3
# the reported optimum is part of the evaluation history, last because the
# midpoint refinement is evaluated after the search loop
inputHistory = result.getInputSample()
outputHistory = result.getOutputSample()
assert inputHistory.getSize() == result.getCallsNumber()
assert outputHistory.getSize() == result.getCallsNumber()
ott.assert_almost_equal(
    inputHistory[inputHistory.getSize() - 1], result.getOptimalPoint(), 0.0, 0.0
)
ott.assert_almost_equal(
    outputHistory[outputHistory.getSize() - 1], result.getOptimalValue(), 0.0, 0.0
)

# a zero tolerance does not suppress the stopping criterion: the search stops
# when the width of the interval can no longer be reduced, which happens at the
# floating point resolution around the abscissas
stalledSearch = otexp.GoldenSectionSearch(problem)
stalledSearch.setMaximumAbsoluteError(0.0)
stalledSearch.setMaximumRelativeError(0.0)
stalledSearch.run()
stalledResult = stalledSearch.getResult()
assert stalledResult.getStatus() == ot.OptimizationResult.SUCCESS
assert 0.0 < stalledResult.getAbsoluteError() < 1.0e-14, stalledResult.getAbsoluteError()
ott.assert_almost_equal(stalledResult.getOptimalPoint(), [expected], 0.0, 1.0e-7)

# the default tolerances locate a smooth extremum within the width of the
# final interval, here 1e-5 + 1e-5 * 10
defaultSearch = otexp.GoldenSectionSearch(problem)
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
maximizer = otexp.GoldenSectionSearch(maxProblem)
maximizer.run()
ott.assert_almost_equal(maximizer.getResult().getOptimalPoint(), [-5.0], 0.0, 1.2e-4)

# on a non-unimodal bracket the discard rule is a heuristic: sin has a maximum
# and a minimum on [0, 2 pi], and here the search converges to the minimum
nonUnimodal = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["sin(x)"]))
nonUnimodal.setBounds(ot.Interval([0.0], [2.0 * math.pi]))
nonUnimodalSearch = otexp.GoldenSectionSearch(nonUnimodal)
nonUnimodalSearch.run()
ott.assert_almost_equal(
    nonUnimodalSearch.getResult().getOptimalPoint(), [1.5 * math.pi], 0.0, 5.0e-4
)

# the maximum calls number is reported in the status of the result, and it is a
# bound: the refinement of the abscissa at the midpoint is not started once the
# budget is spent
shortSearch = otexp.GoldenSectionSearch(problem)
shortSearch.setMaximumCallsNumber(3)
shortSearch.setCheckStatus(False)
shortSearch.run()
assert shortSearch.getResult().getStatus() == ot.OptimizationResult.MAXIMUMCALLS
assert shortSearch.getResult().getCallsNumber() == 3, (
    shortSearch.getResult().getCallsNumber()
)
print("status=", shortSearch.getResult().getStatusMessage())

# and it raises when the status check is enabled
raisingSearch = otexp.GoldenSectionSearch(problem)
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


stopSearch = otexp.GoldenSectionSearch(problem)
stopSearch.setCheckStatus(True)
stopSearch.setStopCallback(stopNow)
stopSearch.run()
assert stopSearch.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
assert stopSearch.getResult().getCallsNumber() == 3

# an abscissa where the objective cannot be evaluated is ranked last, and the
# number of such failures is reported in the status message
partial = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["sqrt(x - 1.0)"]))
partial.setBounds(ot.Interval([-1.0], [3.0]))
partialSearch = otexp.GoldenSectionSearch(partial)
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
        otexp.GoldenSectionSearch(invalidProblem)
    except TypeError:
        pass
    else:
        raise AssertionError("An invalid problem must be rejected")

# the copy constructor and the object converter agree
copy = otexp.GoldenSectionSearch(search)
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
scaled_search = otexp.GoldenSectionSearch(scaled_problem)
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
scaled_maximum_search = otexp.GoldenSectionSearch(scaled_maximum_problem)
scaled_maximum_search.run()
ott.assert_almost_equal(
    scaled_maximum_search.getResult().getOptimalPoint(), [0.7], 1.0e-5, 0.0
)

# Two inner values which agree do not prove that the extremum lies at the
# midpoint of the interval: the search does not stop on a tie, it keeps
# discarding half of the interval until the requested width is reached. Here the
# objective is constant at the rounding level of one and increasing, so its
# minimum is the lower bound, not the middle of the initial interval
tie_problem = ot.OptimizationProblem(
    ot.SymbolicFunction(["x"], ["1.0 + 1.0e-17 * x"]),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
tie_search = otexp.GoldenSectionSearch(tie_problem)
tie_search.run()
tie_result = tie_search.getResult()
assert tie_result.getStatus() == ot.OptimizationResult.SUCCESS
assert tie_result.getOptimalPoint()[0] < 1.0e-3, tie_result.getOptimalPoint()[0]
assert tie_result.getAbsoluteError() < 1.0e-3, tie_result.getAbsoluteError()

# A symmetric objective ties at the first comparison as well, and the search
# still converges to the middle of the interval, which is its minimum
symmetric_problem = ot.OptimizationProblem(
    ot.SymbolicFunction(["x"], ["(x - 0.5)^2"]),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
symmetric_search = otexp.GoldenSectionSearch(symmetric_problem)
symmetric_search.run()
ott.assert_almost_equal(
    symmetric_search.getResult().getOptimalPoint(), [0.5], 1.0e-4, 0.0
)

# The deadline is checked before every evaluation, the first one included: no
# evaluation is started once it is expired, and the result keeps the best
# abscissa evaluated so far
calls = []


def slowObjective(x):
    calls.append(x[0])
    time.sleep(0.002)
    return [(x[0] - 0.3) ** 2]


slow_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, slowObjective),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
slow_search = otexp.GoldenSectionSearch(slow_problem)
slow_search.setMaximumTimeDuration(0.02)
slow_search.setCheckStatus(False)
slow_search.run()
slow_result = slow_search.getResult()
assert slow_result.getStatus() == ot.OptimizationResult.TIMEOUT, slow_result.getStatus()
assert slow_result.getCallsNumber() == len(calls)
assert len(calls) < 20, len(calls)
assert slow_result.getAbsoluteError() > 0.0

# A deadline reached before the first evaluation leaves the objective
# unevaluated instead of raising the exception of an objective which cannot be
# evaluated anywhere
early_calls = []


def countedObjective(x):
    early_calls.append(x[0])
    return [(x[0] - 0.3) ** 2]


early_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, countedObjective),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
early_search = otexp.GoldenSectionSearch(early_problem)
early_search.setMaximumTimeDuration(1.0e-300)
early_search.setCheckStatus(False)
early_search.run()
early_result = early_search.getResult()
assert early_result.getStatus() == ot.OptimizationResult.TIMEOUT
# No evaluation is started once the deadline is expired, whatever the
# granularity of the clock: at most the one which was in flight
assert early_result.getCallsNumber() == len(early_calls)
assert early_result.getCallsNumber() <= 1, early_result.getCallsNumber()

# Both initial probes failing with a budget of two calls reports the budget
# instead of raising as if no abscissa could be evaluated


def alwaysFails(x):
    raise RuntimeError("failure")


fail_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, alwaysFails),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
fail_search = otexp.GoldenSectionSearch(fail_problem)
fail_search.setMaximumCallsNumber(2)
fail_search.setCheckStatus(False)
fail_search.run()
fail_result = fail_search.getResult()
assert fail_result.getStatus() == ot.OptimizationResult.MAXIMUMCALLS, fail_result.getStatus()
assert fail_result.getCallsNumber() == 2, fail_result.getCallsNumber()

# A final midpoint failure is counted with the interior failures: here the two
# initial probes succeed, the user stops the loop, and the midpoint call throws
midpoint_calls = [0]


def midpointFails(x):
    midpoint_calls[0] += 1
    if midpoint_calls[0] == 3:
        raise RuntimeError("midpoint failure")
    return [x[0]]


midpoint_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, midpointFails),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
midpoint_search = otexp.GoldenSectionSearch(midpoint_problem)
midpoint_search.setStopCallback(lambda: True)
midpoint_search.run()
midpoint_result = midpoint_search.getResult()
assert midpoint_result.getStatus() == ot.OptimizationResult.INTERRUPTION
assert midpoint_result.getCallsNumber() == 3, midpoint_result.getCallsNumber()
assert "1 evaluations failed" in midpoint_result.getStatusMessage()
ott.assert_almost_equal(
    midpoint_result.getOptimalPoint(), [(3.0 - math.sqrt(5.0)) / 2.0], 0.0, 1.0e-15
)

# A callback which uses up the remaining time cannot start a refinement
# evaluation: the search stops with the two initial probes
callback_called = [False]


def slowStopCallback():
    callback_called[0] = True
    time.sleep(0.6)
    return False


callback_calls = []


def countObjective(x):
    callback_calls.append(x[0])
    return [(x[0] - 0.3) ** 2]


callback_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, countObjective),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
callback_search = otexp.GoldenSectionSearch(callback_problem)
callback_search.setMaximumTimeDuration(0.5)
callback_search.setStopCallback(slowStopCallback)
callback_search.setCheckStatus(False)
callback_search.run()
callback_result = callback_search.getResult()
assert callback_called[0]
assert callback_result.getStatus() == ot.OptimizationResult.TIMEOUT
assert callback_result.getCallsNumber() == 2, callback_result.getCallsNumber()
assert len(callback_calls) == 2

# A midpoint evaluation which finishes after the deadline is kept only when its
# value is better than the best finite evaluation from the history


def midpointAfterDeadline(x):
    if x[0] == 0.5:
        time.sleep(0.6)
    return [x[0]]


timeout_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, midpointAfterDeadline),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
timeout_search = otexp.GoldenSectionSearch(timeout_problem)
timeout_search.setMaximumTimeDuration(0.5)
timeout_search.setStopCallback(lambda: True)
timeout_search.setCheckStatus(False)
timeout_search.run()
timeout_result = timeout_search.getResult()
assert timeout_result.getStatus() == ot.OptimizationResult.TIMEOUT
assert timeout_result.getCallsNumber() == 3, timeout_result.getCallsNumber()
ott.assert_almost_equal(
    timeout_result.getOptimalPoint(), [(3.0 - math.sqrt(5.0)) / 2.0], 0.0, 1.0e-15
)

# A finite midpoint evaluation after the deadline replaces the history optimum
# when its value is better


def betterMidpointAfterDeadline(x):
    if x[0] == 0.5:
        time.sleep(0.6)
    return [(x[0] - 0.5) ** 2]


better_timeout_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, betterMidpointAfterDeadline),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
better_timeout_search = otexp.GoldenSectionSearch(better_timeout_problem)
better_timeout_search.setMaximumTimeDuration(0.5)
better_timeout_search.setStopCallback(lambda: True)
better_timeout_search.setCheckStatus(False)
better_timeout_search.run()
better_timeout_result = better_timeout_search.getResult()
assert better_timeout_result.getStatus() == ot.OptimizationResult.TIMEOUT
assert better_timeout_result.getCallsNumber() == 3
ott.assert_almost_equal(better_timeout_result.getOptimalPoint(), [0.5], 0.0, 1.0e-15)
ott.assert_almost_equal(better_timeout_result.getOptimalValue(), [0.0], 0.0, 1.0e-15)

# A non-finite midpoint is counted as a failed evaluation as well
nan_calls = [0]


def nanAtMidpoint(x):
    nan_calls[0] += 1
    if nan_calls[0] == 3:
        return [math.nan]
    return [x[0]]


nan_problem = ot.OptimizationProblem(
    ot.PythonFunction(1, 1, nanAtMidpoint),
    ot.Function(),
    ot.Function(),
    ot.Interval([0.0], [1.0]),
)
nan_search = otexp.GoldenSectionSearch(nan_problem)
nan_search.setStopCallback(lambda: True)
nan_search.run()
nan_result = nan_search.getResult()
assert nan_result.getStatus() == ot.OptimizationResult.INTERRUPTION
assert nan_result.getCallsNumber() == 3
assert "1 evaluations failed" in nan_result.getStatusMessage()


# The search reports its class and configuration, and its copy is independent
persistingSearch = otexp.GoldenSectionSearch(problem)
persistingSearch.setMaximumAbsoluteError(1.0e-9)
persistingSearch.setMaximumRelativeError(1.0e-8)
persistingSearch.setMaximumIterationNumber(77)
persistingSearch.setMaximumCallsNumber(123)
assert "class=GoldenSectionSearch" in repr(persistingSearch)
assert "class=GoldenSectionSearch" in str(persistingSearch)
copiedSearch = otexp.GoldenSectionSearch(persistingSearch)
assert copiedSearch is not persistingSearch
assert repr(copiedSearch) == repr(persistingSearch)
copiedSearch.setMaximumAbsoluteError(1.0e-3)
assert persistingSearch.getMaximumAbsoluteError() == 1.0e-9

# The search round-trips through pickle
unpickledSearch = pickle.loads(pickle.dumps(persistingSearch))
assert repr(unpickledSearch) == repr(persistingSearch)
assert unpickledSearch.getMaximumCallsNumber() == 123
assert unpickledSearch.getMaximumIterationNumber() == 77

# The search is saved and loaded under its own name by a study
if HAVE_LIBXML2:
    filename = "golden_section_search_study.xml"
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(filename))
    study.add("search", persistingSearch)
    study.save()
    with open(filename) as file:
        assert 'class="GoldenSectionSearch"' in file.read()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager(filename))
    loadedStudy.load()
    assert loadedStudy.hasObject("search")
    loadedAlgorithm = ot.OptimizationAlgorithm()
    loadedStudy.fillObject("search", loadedAlgorithm)
    loadedSearch = loadedAlgorithm.getImplementation()
    assert repr(loadedSearch) == repr(persistingSearch)
    assert loadedSearch.getMaximumAbsoluteError() == 1.0e-9
    assert loadedSearch.getMaximumRelativeError() == 1.0e-8
    assert loadedSearch.getMaximumIterationNumber() == 77
    assert loadedSearch.getMaximumCallsNumber() == 123
    os.remove(filename)
