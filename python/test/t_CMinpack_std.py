#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott
import sys
import os
import time

ot.TESTPREAMBLE()
ot.PlatformInfo.SetNumericalPrecision(3)
ot.Log.Show(ot.Log.ALL)


def progress(percent):
    sys.stderr.write("-- progress=" + str(percent) + "%\n")


def stop():
    sys.stderr.write("-- stop?\n")
    return False


n = 3
m = 10

x = [[0.5 + i] for i in range(m)]


model = ot.SymbolicFunction(["a", "b", "c", "x"], ["a + b * exp(c * x)"])
p_ref = [2.8, 1.2, 0.5]  # a, b, c
modelx = ot.ParametricFunction(model, [0, 1, 2], p_ref)
y = modelx(x)


def residualFunction_py(p):
    modelx = ot.ParametricFunction(model, [0, 1, 2], p)
    return [modelx(x[i])[0] - y[i, 0] for i in range(m)]


residualFunction = ot.PythonFunction(n, m, residualFunction_py)

bounds = ot.Interval([0, 0, 0], [2.5, 8.0, 19])


for bound in [True, False]:
    problem = ot.LeastSquaresProblem(residualFunction)
    if bound:
        problem.setBounds(bounds)
    startingPoint = [1.0] * n
    algo = ot.CMinpack(problem)
    algo.setStartingPoint(startingPoint)
    # algo.setProgressCallback(progress)
    # algo.setStopCallback(stop)
    algo.run()
    result = algo.getResult()
    # print(result.getInputSample())
    # print(result.getOutputSample())
    x_star = result.getOptimalPoint()
    print(result)
    if bound:
        assert x_star in bounds, "optimal point not in bounds"
    else:
        ott.assert_almost_equal(x_star, p_ref)

# CMinpack error paths and accessors (deterministic)
print("repr=", repr(algo))
assert "CMinpack" in repr(algo)
assert "CMinpack" in str(algo)

# only least-squares problems are supported
with ott.assert_raises(Exception):
    ot.CMinpack(ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["x^2"])))

# underdetermined problems are rejected
with ott.assert_raises(Exception):
    ot.CMinpack(
        ot.LeastSquaresProblem(ot.SymbolicFunction(["x1", "x2", "x3"], ["x1+x2+x3"]))
    )

# one-sided and mixed bounds are supported via variable transformation
# use a linear least-squares problem with unique minimum for robustness
linearResidual = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0-2.8", "x1-1.2", "x2-0.5"])


def runWithBounds(bounds, startingPoint):
    problem = ot.LeastSquaresProblem(linearResidual)
    problem.setBounds(bounds)
    algo = ot.CMinpack(problem)
    algo.setStartingPoint(startingPoint)
    algo.run()
    return algo.getResult().getOptimalPoint()


# lower-only bounds, optimum strictly inside
lowerOnly = ot.Interval([0.0] * n, [1.0] * n)
lowerOnly.setFiniteUpperBound([False] * n)
x_star = runWithBounds(lowerOnly, [1.0] * n)
assert x_star in lowerOnly, "optimal point not in lower-only bounds"
ott.assert_almost_equal(x_star, p_ref)

# upper-only bounds, optimum strictly inside
upperOnly = ot.Interval([0.0] * n, [10.0, 10.0, 20.0])
upperOnly.setFiniteLowerBound([False] * n)
x_star = runWithBounds(upperOnly, [1.0] * n)
assert x_star in upperOnly, "optimal point not in upper-only bounds"
ott.assert_almost_equal(x_star, p_ref)

# mixed bounds: box + lower-only + upper-only, optimum strictly inside
mixed = ot.Interval([0.0, 0.0, -1.0], [5.0, 1.0, 19.0])
mixed.setFiniteLowerBound([True, True, False])
mixed.setFiniteUpperBound([True, False, True])
x_star = runWithBounds(mixed, [1.0] * n)
assert x_star in mixed, "optimal point not in mixed bounds"
ott.assert_almost_equal(x_star, p_ref)

# active lower bound: optimum pushed to the bound, check feasibility and value
activeLower = ot.Interval([3.0, 0.0, 0.0], [1.0] * n)
activeLower.setFiniteUpperBound([False] * n)
x_star = runWithBounds(activeLower, [4.0, 1.0, 1.0])
assert x_star in activeLower, "optimal point not in active lower bounds"
ott.assert_almost_equal(x_star, [3.0, p_ref[1], p_ref[2]])

# active upper bound: optimum pushed to the bound, check feasibility and value
upperActive = ot.Interval([0.0] * n, [2.5, 8.0, 19.0])
x_star = runWithBounds(upperActive, [1.0] * n)
assert x_star in upperActive, "optimal point not in active upper bounds"
ott.assert_almost_equal(x_star, [2.5, p_ref[1], p_ref[2]])

# starting point on the active upper bound still converges to it
x_star = runWithBounds(upperActive, [2.5, 1.0, 1.0])
assert x_star in upperActive, "optimal point not in active upper bounds"
ott.assert_almost_equal(x_star, [2.5, p_ref[1], p_ref[2]])

# optimum close to (but inside) a bound is not projected onto it
nearResidual = ot.SymbolicFunction(
    ["x0", "x1", "x2"], ["x0-2.4999", "x1-1.2", "x2-0.5"]
)
nearProblem = ot.LeastSquaresProblem(nearResidual)
nearProblem.setBounds(ot.Interval([0.0] * n, [2.5, 8.0, 19.0]))
nearAlgo = ot.CMinpack(nearProblem)
nearAlgo.setStartingPoint([1.0] * n)
nearAlgo.run()
ott.assert_almost_equal(
    nearAlgo.getResult().getOptimalPoint(), [2.4999, p_ref[1], p_ref[2]]
)

# starting point on the bound is moved inside and still converges to the optimum
x_star = runWithBounds(lowerOnly, [0.0, 1.0, 1.0])
assert x_star in lowerOnly, "optimal point not in lower-only bounds"
ott.assert_almost_equal(x_star, p_ref)

# starting point near the bound still converges
x_star = runWithBounds(lowerOnly, [1e-3, 1.0, 1.0])
assert x_star in lowerOnly, "optimal point not in lower-only bounds"
ott.assert_almost_equal(x_star, p_ref)

# constrained problems are rejected
ineqProblem = ot.LeastSquaresProblem(residualFunction)
ineqProblem.setInequalityConstraint(ot.SymbolicFunction(["a", "b", "c"], ["a"]))
with ott.assert_raises(Exception):
    ot.CMinpack(ineqProblem)
eqProblem = ot.LeastSquaresProblem(residualFunction)
eqProblem.setEqualityConstraint(ot.SymbolicFunction(["a", "b", "c"], ["a"]))
with ott.assert_raises(Exception):
    ot.CMinpack(eqProblem)

# invalid starting point dimension
badStartAlgo = ot.CMinpack(ot.LeastSquaresProblem(residualFunction))
badStartAlgo.setStartingPoint([1.0] * (n + 1))
with ott.assert_raises(Exception):
    badStartAlgo.run()

# starting point outside bounds
outProblem = ot.LeastSquaresProblem(residualFunction)
outProblem.setBounds(bounds)
outAlgo = ot.CMinpack(outProblem)
outAlgo.setStartingPoint([10.0] * n)
with ott.assert_raises(Exception):
    outAlgo.run()

# progress/stop callbacks and user stop
unboundProblem = ot.LeastSquaresProblem(residualFunction)
cbAlgo = ot.CMinpack(unboundProblem)
cbAlgo.setStartingPoint([1.0] * n)
cbAlgo.setProgressCallback(progress)
cbAlgo.setStopCallback(stop)
cbAlgo.run()
ott.assert_almost_equal(cbAlgo.getResult().getOptimalPoint(), p_ref)


def stopNow():
    return True


stopAlgo = ot.CMinpack(ot.LeastSquaresProblem(residualFunction))
stopAlgo.setStartingPoint([1.0] * n)
stopAlgo.setMaximumCallsNumber(10000)
stopAlgo.setStopCallback(stopNow)
stopAlgo.run()
assert stopAlgo.getResult().getStatusMessage() == "user stop"

# exhausted evaluation budget aborts with MAXIMUMCALLS, not INTERRUPTION
maxCallsAlgo = ot.CMinpack(ot.LeastSquaresProblem(residualFunction))
maxCallsAlgo.setStartingPoint([1.0] * n)
maxCallsAlgo.setMaximumCallsNumber(2)
maxCallsAlgo.run()
assert maxCallsAlgo.getResult().getStatus() == ot.OptimizationResult.MAXIMUMCALLS

# maximum time duration aborts with TIMEOUT


def slowResidual(p):
    time.sleep(0.02)
    return residualFunction(p)


slowFunction = ot.PythonFunction(n, m, slowResidual)
timeoutAlgo = ot.CMinpack(ot.LeastSquaresProblem(slowFunction))
timeoutAlgo.setStartingPoint([1.0] * n)
timeoutAlgo.setMaximumCallsNumber(10000)
timeoutAlgo.setMaximumTimeDuration(0.2)
timeoutAlgo.run()
assert timeoutAlgo.getResult().getStatus() == ot.OptimizationResult.TIMEOUT


# a user stop concurrent with the time limit is reported as INTERRUPTION,
# not TIMEOUT: the first slow evaluation already crosses the tiny budget
# while the callback requests the stop
def stopImmediately():
    return True


crossAlgo = ot.CMinpack(ot.LeastSquaresProblem(slowFunction))
crossAlgo.setStartingPoint([1.0] * n)
crossAlgo.setMaximumCallsNumber(10000)
crossAlgo.setMaximumTimeDuration(0.01)
crossAlgo.setStopCallback(stopImmediately)
crossAlgo.run()
assert crossAlgo.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION

# call budget and time limit both reached: timeout is reported
bothAlgo = ot.CMinpack(ot.LeastSquaresProblem(slowFunction))
bothAlgo.setStartingPoint([1.0] * n)
bothAlgo.setMaximumCallsNumber(2)
bothAlgo.setMaximumTimeDuration(0.001)
bothAlgo.run()
assert bothAlgo.getResult().getStatus() == ot.OptimizationResult.TIMEOUT

# persistence
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("cminpack_std.xml"))
study.add("algo", cbAlgo)
study.save()

os.remove("cminpack_std.xml")
