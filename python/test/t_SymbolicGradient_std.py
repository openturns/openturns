#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

ot.ResourceMap.Set("SymbolicParser-Backend", "ExprTk")
evaluation = ot.SymbolicEvaluation(["x0", "x1", "x2"], ["y0"], ["x0^2+2*x1+3*x2^3"])
gradient = ot.SymbolicGradient(evaluation)
point = [-1.0, 4.0, -4.0]
print("gradient=", gradient)
print("value at point", point, "=", gradient.gradient(point))
grad = gradient.gradient(point)
ott.assert_almost_equal(grad[0, 0], -2.0)
ott.assert_almost_equal(grad[1, 0], 2.0)
ott.assert_almost_equal(grad[2, 0], 144.0)
# Check for symbolic differentiation with constants
f = ot.SymbolicEvaluation(["x"], ["y"], ["e_*x^2+x*_e+cos(pi_*x)+sin(x*pi_)"])
fGradient = ot.SymbolicGradient(f)
print("symbolic derivative=", fGradient.getFormula(0, 0))
ott.assert_almost_equal(fGradient.gradient([0.0])[0, 0], math.e + math.pi, 0.0, 1.0e-14)
