#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import math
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
f = ot.PythonFunction(2, 2, lambda x: [0.0, float("nan")])
algoC = otexp.CuhreIntegration()
with ott.assert_raises(TypeError):
    algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))

# A budget smaller than a single region (65 points in 2D) is rejected
# before any evaluation.
f = ot.SymbolicFunction(["x", "y"], ["0.0 * x"])
algoC = otexp.CuhreIntegration()
algoC.setMaximumCallsNumber(64)
with ott.assert_raises(RuntimeError):
    algoC.integrate(f, ot.Interval([0.0, 0.0], [1.0, 1.0]))
