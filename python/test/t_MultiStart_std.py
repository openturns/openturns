#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()
# ot.Log.Show(ot.Log.ALL)

dim = 2

# problem
model = ot.SymbolicFunction(
    ["x", "y"],
    ["3*(1-x)^2*exp(-x^2-(y+1)^2)-10*(x/5-x^3-y^5)*exp(-x^2-y^2)-exp(-(x+1)^2-y^2)/3"],
)
bounds = ot.Interval([-3.0] * dim, [3.0] * dim)
problem = ot.OptimizationProblem(model)
problem.setBounds(bounds)

# solver
solver = ot.TNC(problem)

# run locally
solver.setStartingPoint([0.0] * dim)
algo = solver
algo.run()
result = algo.getResult()
local_optimal_point = [0.296446, 0.320196]
local_optimal_value = [-0.0649359]
ott.assert_almost_equal(result.getOptimalPoint(), local_optimal_point, 1e-5, 0.0)
ott.assert_almost_equal(result.getOptimalValue(), local_optimal_value, 1e-5, 0.0)


# multistart
lower_bound = bounds.getLowerBound()
upper_bound = bounds.getUpperBound()
dist_collection = []
for i in range(dim):
    dist_collection.append(ot.Uniform(lower_bound[i], upper_bound[i]))
distribution = ot.JointDistribution(dist_collection)
size = 20
experiment = ot.LHSExperiment(distribution, size)
startingSample = experiment.generate()
algo = ot.MultiStart(solver, startingSample)
algo.setMaximumCallsNumber(2000)
algo.run()
result = algo.getResult()
true_optimal_point = [0.228279, -1.62553]
true_optimal_value = [-6.55113]
ott.assert_almost_equal(result.getOptimalPoint(), true_optimal_point, 1e-5, 0.0)
ott.assert_almost_equal(result.getOptimalValue(), true_optimal_value, 1e-5, 0.0)
n_local_results = algo.getResultCollection().getSize()
assert n_local_results == 20, "n_local_results is wrong"
algo.setKeepResults(False)
algo.run()
n_local_results_nokeep = algo.getResultCollection().getSize()
assert n_local_results_nokeep == 0, "n_local_results_nokeep is wrong"
assert result.getCallsNumber() < 400, "wrong calls number"

# inner progress is rescaled to the global budget and stays monotonic
progress_calls = []


def progress(p):
    progress_calls.append(p)


def no_stop():
    return False


def stop_now():
    return True


ot.RandomGenerator.SetSeed(0)
small_distribution = ot.JointDistribution([ot.Uniform(-3.0, 3.0)] * dim)
small_sample = small_distribution.getSample(5)
cb_algo = ot.MultiStart(ot.TNC(problem), small_sample)
cb_algo.setMaximumCallsNumber(2000)
cb_algo.setProgressCallback(progress)
cb_algo.setStopCallback(no_stop)
cb_algo.run()
assert cb_algo.getResult().getStatus() == ot.OptimizationResult.SUCCESS
assert len(progress_calls) > 0, "progress callback was not invoked"
assert all(0.0 <= p <= 100.0 for p in progress_calls), "progress out of range"
assert all(
    b >= a for a, b in zip(progress_calls, progress_calls[1:])
), "progress not monotonic"

# user stop interrupts the current local search, not just between restarts
inner = ot.TNC(problem)
inner.setCheckStatus(False)
stop_algo = ot.MultiStart(inner, small_sample)
stop_algo.setMaximumCallsNumber(2000)
stop_algo.setCheckStatus(False)
stop_algo.setKeepResults(True)
stop_algo.setStopCallback(stop_now)
stop_algo.run()
assert stop_algo.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
assert stop_algo.getResultCollection().getSize() == 1, "wrong restarts number"
assert stop_algo.getResult().getCallsNumber() < 2000, "stop was not honored"

# a one-time stop request is not lost between restarts: the local
# INTERRUPTION is latched and stops the outer loop as well.
# Dlib reports a user stop as INTERRUPTION without throwing.
if ot.PlatformInfo.HasFeature("dlib"):
    stop_calls = []

    def stop_once():
        stop_calls.append(1)
        return len(stop_calls) == 1

    once_inner = ot.Dlib(problem, "bfgs")
    once_inner.setCheckStatus(False)
    once_algo = ot.MultiStart(once_inner, small_sample)
    once_algo.setMaximumCallsNumber(2000)
    once_algo.setCheckStatus(False)
    once_algo.setKeepResults(True)
    once_algo.setStopCallback(stop_once)
    once_algo.run()
    assert once_algo.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
    assert once_algo.getResultCollection().getSize() == 1, "stop request was lost"

# stop before any feasible point is retained: the empty local optimum must
# not break the best-point update, and the stop is still latched
infeasibleProblem = ot.OptimizationProblem(
    ot.SymbolicFunction(["x", "y"], ["x + y"]),
    ot.Function(),
    ot.SymbolicFunction(["x", "y"], ["-x - y - 10.0"]),
    bounds,
)
empty_calls = []


def stop_once_empty():
    empty_calls.append(1)
    return len(empty_calls) == 1


empty_inner = ot.Cobyla(infeasibleProblem)
empty_inner.setCheckStatus(False)
empty_algo = ot.MultiStart(empty_inner, small_sample)
empty_algo.setMaximumCallsNumber(2000)
empty_algo.setCheckStatus(False)
empty_algo.setKeepResults(True)
empty_algo.setStopCallback(stop_once_empty)
empty_algo.run()
assert empty_algo.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
assert empty_algo.getResultCollection().getSize() == 1, "stop request was lost"

# The local solver can carry the stop callback itself, with no outer callback on
# the MultiStart: the latched local interruption still ends the run, so no
# further local search starts after the caller asked to stop
inner_calls = []


def stop_inner_after_first():
    inner_calls.append(1)
    return len(inner_calls) >= 2


local_stop_inner = ot.TNC(problem)
local_stop_inner.setCheckStatus(False)
local_stop_inner.setStopCallback(stop_inner_after_first)
local_stop_algo = ot.MultiStart(local_stop_inner, small_sample)
local_stop_algo.setMaximumCallsNumber(2000)
local_stop_algo.setCheckStatus(False)
local_stop_algo.setKeepResults(True)
local_stop_algo.run()
assert (
    local_stop_algo.getResult().getStatus() == ot.OptimizationResult.INTERRUPTION
), local_stop_algo.getResult().getStatus()
assert len(inner_calls) >= 2, inner_calls
assert (
    local_stop_algo.getResultCollection().getSize() == 1
), "the local interruption did not stop the restarts"
