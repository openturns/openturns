#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import math
import os
import openturns.testing as ott

ot.TESTPREAMBLE()

# Testing on a function from R^3 to R.
f = ot.SymbolicFunction(["x", "y", "z"], ["sin(x) * cos(y) * exp(z)"])
lbIntegration = [0.0, 0.0, 0.0]
ubIntegration = [1.0, 1.0, 1.0]
valueRef = -math.sin(1.0) * (math.cos(1.0) - 1.0) * (math.e - 1.0)

algoC = otexp.CuhreIntegration()
value = algoC.integrate(f, ot.Interval(lbIntegration, ubIntegration))
ott.assert_almost_equal(value[0], valueRef, 1.0e-3, 1.0e-3)

# Testing on a function from R^3 to R^2.
f = ot.SymbolicFunction(
    ["x", "y", "z"],
    [
        "exp(-(x * x + y * y + z *z))",
        "(x / 2 * x / 2 + y / 3 * y / 3 + z / 4 * z / 4 - 1.125)",
    ],
)
lbIntegration = [0.0, 0.0, 1.0]
ubIntegration = [2.0, 3.0, 4.0]
valueRef = [0.108972129575688278, -0.375]

algoC = otexp.CuhreIntegration()
value = algoC.integrate(f, ot.Interval(lbIntegration, ubIntegration))
ott.assert_almost_equal(value, valueRef, 1.0e-3, 1.0e-3)

# Testing explicit degree-9 rule in 2D (no three-coordinate set there).
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", 9)
f = ot.SymbolicFunction(["x", "y"], ["sin(x) * cos(y)"])
valueRef = (1.0 - math.cos(1.0)) * math.sin(1.0)
algoC = otexp.CuhreIntegration()
value = algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))
ott.assert_almost_equal(value[0], valueRef, 1.0e-3, 1.0e-3)
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", 0)

# Testing null integrand with tight tolerance (exact zero must be preserved).
f = ot.SymbolicFunction(["x", "y"], ["0.0 * x"])
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
algoC.setMaximumCallsNumber(195)
value = algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))
ott.assert_almost_equal(value[0], 0.0, 0.0, 0.0)

# Non-finite integrand values are rejected instead of being returned.
for badValue in (float("nan"), float("inf")):
    f = ot.PythonFunction(2, 2, lambda x, badValue=badValue: [0.0, badValue])
    algoC = otexp.CuhreIntegration()
    with ott.assert_raises(RuntimeError):
        algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))

# A budget smaller than a single region (65 points in 2D) is rejected
# before any evaluation.
f = ot.SymbolicFunction(["x", "y"], ["0.0 * x"])
algoC = otexp.CuhreIntegration()
algoC.setMaximumCallsNumber(64)
with ott.assert_raises(RuntimeError):
    algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))


def make_counting_function(input_dimension, func):
    calls = []

    def integrand(x):
        calls.append(1)
        return func(x)

    return ot.PythonFunction(input_dimension, 1, integrand), calls


def sin_cos(x):
    return [math.sin(x[0]) * math.cos(x[1])]


# Getters/setters, including invalid values.
algoC = otexp.CuhreIntegration()
ott.assert_almost_equal(algoC.getMaximumRelativeError(), 1.0e-4, 0.0, 0.0)
ott.assert_almost_equal(algoC.getMaximumAbsoluteError(), 1.0e-4, 0.0, 0.0)
assert algoC.getMaximumCallsNumber() == 1000000
algoC.setMaximumRelativeError(1.0e-6)
algoC.setMaximumAbsoluteError(2.0e-6)
algoC.setMaximumCallsNumber(12345)
ott.assert_almost_equal(algoC.getMaximumRelativeError(), 1.0e-6, 0.0, 0.0)
ott.assert_almost_equal(algoC.getMaximumAbsoluteError(), 2.0e-6, 0.0, 0.0)
assert algoC.getMaximumCallsNumber() == 12345
assert "CuhreIntegration" in str(algoC)
with ott.assert_raises(TypeError):
    algoC.setMaximumRelativeError(0.0)
with ott.assert_raises(TypeError):
    algoC.setMaximumRelativeError(-1.0)
with ott.assert_raises(TypeError):
    algoC.setMaximumAbsoluteError(0.0)
with ott.assert_raises(TypeError):
    algoC.setMaximumCallsNumber(0)

# Minimum budget of the default rule per dimension: 3 times its point
# number (65 in dimension 2, 127 in dimension 3, degree-9 otherwise).
assert otexp.CuhreIntegration.GetMinimumCallsNumber(0) == 0
assert otexp.CuhreIntegration.GetMinimumCallsNumber(1) == 0
assert otexp.CuhreIntegration.GetMinimumCallsNumber(2) == 3 * 65
assert otexp.CuhreIntegration.GetMinimumCallsNumber(3) == 3 * 127
assert otexp.CuhreIntegration.GetMinimumCallsNumber(18) == 3 * 270653
assert otexp.CuhreIntegration.GetMinimumCallsNumber(19) == 3 * 534245
assert otexp.CuhreIntegration.GetMinimumCallsNumber(20) == 3 * 1060137

# Save/load round-trip.
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("cuhre_integration.xml"))
study.add("algo", algoC)
study.save()
loaded_study = ot.Study()
loaded_study.setStorageManager(ot.XMLStorageManager("cuhre_integration.xml"))
loaded_study.load()
loaded = otexp.CuhreIntegration()
loaded_study.fillObject("algo", loaded)
ott.assert_almost_equal(loaded.getMaximumRelativeError(), 1.0e-6, 0.0, 0.0)
ott.assert_almost_equal(loaded.getMaximumAbsoluteError(), 2.0e-6, 0.0, 0.0)
assert loaded.getMaximumCallsNumber() == 12345
os.remove("cuhre_integration.xml")

# Explicit rules for degrees 13, 11, 9, 7 and unsupported-key fallbacks.
f2 = ot.SymbolicFunction(["x", "y"], ["sin(x) * cos(y)"])
ref2 = (1.0 - math.cos(1.0)) * math.sin(1.0)
f3 = ot.SymbolicFunction(["x", "y", "z"], ["sin(x) * cos(y) * exp(z)"])
ref3 = -math.sin(1.0) * (math.cos(1.0) - 1.0) * (math.e - 1.0)
f4 = ot.SymbolicFunction(
    ["x", "y", "z", "t"], ["sin(x) * cos(y) * exp(z) * sin(t)"]
)
ref4 = ((1.0 - math.cos(1.0)) ** 2) * math.sin(1.0) * (math.e - 1.0)
unitCases = [
    (13, f2, ref2),  # explicit degree-13 rule in 2D
    (11, f2, ref2),  # 11 outside 3D falls back to the 2D default rule
    (11, f3, ref3),  # explicit degree-11 rule in 3D
    (13, f3, ref3),  # 13 outside 2D falls back to the 3D default rule
    (9, f4, ref4),  # degree-9 rule in 4D (three-coordinate and corner sets)
    (99, f4, ref4),  # unsupported key falls back to the default rule
    (7, f4, ref4),  # explicit degree-7 rule in 4D
]
for key, func, ref in unitCases:
    ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", key)
    dimension = func.getInputDimension()
    algoC = otexp.CuhreIntegration()
    value = algoC.integrate(
        func, ot.Interval([0.0] * dimension, [1.0] * dimension)
    )
    ott.assert_almost_equal(value[0], ref, 1.0e-3, 1.0e-3)
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", 0)

# Polynomial exactness of the degree-13, 11, 9 and 7 rules: the integrals
# are products of monomial moments on [0, 1]^d and the returned values are
# asserted at near machine precision (the adaptive error estimator of the
# lower-degree null rules floors well above that, hence the 1e-8 request).
polyCases = [
    (13, ["x", "y"], "x*x*x*x*x*y*y*y*y*y", 1.0 / 36.0),
    (11, ["x", "y", "z"], "x*x*x*y*y*y*z*z*z", 1.0 / 64.0),
    (9, ["x", "y", "z", "t"], "x*x*y*y*z*z*t*t", 1.0 / 81.0),
    (7, ["x", "y", "z", "t"], "x*x*y*z*t", 1.0 / 24.0),
]
for key, variables, expression, ref in polyCases:
    ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", key)
    func = ot.SymbolicFunction(variables, [expression])
    dimension = len(variables)
    algoC = otexp.CuhreIntegration()
    algoC.setMaximumRelativeError(1.0e-8)
    algoC.setMaximumAbsoluteError(1.0e-8)
    value = algoC.integrate(
        func, ot.Interval([0.0] * dimension, [1.0] * dimension)
    )
    ott.assert_almost_equal(value[0], ref, 1.0e-12, 1.0e-13)
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-key", 0)

# Cuba flags bit 2 (value 4): only the last iteration contributes.
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-flags", 4)
algoC = otexp.CuhreIntegration()
value = algoC.integrate(f3, ot.Interval([0.0] * 3, [1.0] * 3))
ott.assert_almost_equal(value[0], ref3, 1.0e-3, 1.0e-3)
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-flags", 0)

# mineval: at least that many evaluations are spent, even for a null
# integrand whose error estimate vanishes on the first region.
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-mineval", 200)
func, calls = make_counting_function(2, lambda x: [0.0])
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
value = algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
ott.assert_almost_equal(value[0], 0.0, 0.0, 0.0)
assert len(calls) >= 200
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-mineval", 0)

# Evaluation-budget boundaries in 2D (65 points per region, default rule).
# 64 calls: undersized budget, rejected before any evaluation.
func, calls = make_counting_function(2, lambda x: [0.0])
algoC = otexp.CuhreIntegration()
algoC.setMaximumCallsNumber(64)
with ott.assert_raises(RuntimeError):
    algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
assert len(calls) == 0

# 65 calls: the first region fits but no subdivision is affordable.
func, calls = make_counting_function(2, sin_cos)
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
algoC.setMaximumCallsNumber(65)
with ott.assert_raises(RuntimeError):
    algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
assert len(calls) == 65

# 194 calls with mineval=200: after the initial region (65 calls) the
# first subdivision would already exceed the budget (65 + 130 > 194).
func, calls = make_counting_function(2, lambda x: [0.0])
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-mineval", 200)
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
algoC.setMaximumCallsNumber(194)
with ott.assert_raises(RuntimeError):
    algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
assert len(calls) == 65
ot.ResourceMap.SetAsUnsignedInteger("CuhreIntegration-mineval", 0)

# 195 calls: the null integrand converges after one subdivision
# (the minimum of rule points + 1 evaluations forces that subdivision).
func, calls = make_counting_function(2, lambda x: [0.0])
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
algoC.setMaximumCallsNumber(195)
value = algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
ott.assert_almost_equal(value[0], 0.0, 0.0, 0.0)
assert len(calls) == 195

# Non-convergence within the budget raises, after spending it exactly.
func, calls = make_counting_function(2, sin_cos)
algoC = otexp.CuhreIntegration()
algoC.setMaximumRelativeError(1.0e-20)
algoC.setMaximumAbsoluteError(1.0e-20)
algoC.setMaximumCallsNumber(195)
with ott.assert_raises(RuntimeError):
    algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
assert len(calls) == 195

# Dimension validation.
func = ot.SymbolicFunction(["x"], ["x"])
algoC = otexp.CuhreIntegration()
with ott.assert_raises(TypeError):
    algoC.integrate(func, ot.Interval([0.0], [1.0]))
with ott.assert_raises(TypeError):
    algoC.integrate(f2, ot.Interval([0.0] * 3, [1.0] * 3))
func = ot.PythonFunction(2, 1025, lambda x: [0.0] * 1025)
with ott.assert_raises(TypeError):
    algoC.integrate(func, ot.Interval([0.0, 0.0], [1.0, 1.0]))
func, calls = make_counting_function(64, lambda x: [0.0])
with ott.assert_raises(TypeError):
    algoC.integrate(func, ot.Interval([0.0] * 64, [1.0] * 64))
assert len(calls) == 0

# Dimension 21 has no a priori limit, but its degree-9 rule needs
# 2110481 points in a single subregion: rejected by the default budget
# before any evaluation.
func, calls = make_counting_function(21, lambda x: [0.0])
algoC = otexp.CuhreIntegration()
with ott.assert_raises(RuntimeError):
    algoC.integrate(func, ot.Interval([0.0] * 21, [1.0] * 21))
assert len(calls) == 0
