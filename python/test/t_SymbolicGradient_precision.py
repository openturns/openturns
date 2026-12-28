#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

scale = 9.486832980505138

for backend in ot.SymbolicFunction.GetValidParsers():
    ot.ResourceMap.Set("SymbolicParser-Backend", backend)

    # Gradient of a variable divided by a constant
    f = ot.SymbolicFunction(["x"], ["x/" + repr(scale)])
    ott.assert_almost_equal(f.gradient([1.0])[0, 0], 1.0 / scale, 0.0, 1.0e-15)

    # Gradient involving predefined constants
    g = ot.SymbolicFunction(["x"], ["e_*x^2+x*_e+cos(pi_*x)+sin(x*pi_)"])
    x = 0.3
    dg = 2.0 * math.e * x + math.e - math.pi * math.sin(math.pi * x) + math.pi * math.cos(math.pi * x)
    ott.assert_almost_equal(g.gradient([x])[0, 0], dg, 0.0, 1.0e-14)

    # Hessian of a scaled square
    h = ot.SymbolicFunction(["x"], ["x^2/" + repr(scale)])
    ott.assert_almost_equal(h.hessian([1.0])[0, 0, 0], 2.0 / scale, 0.0, 1.0e-15)

    # Hessian cross derivative with a scaled product
    k = ot.SymbolicFunction(["x", "y"], ["x*y/" + repr(scale)])
    ott.assert_almost_equal(k.hessian([1.0, 2.0])[1, 0, 0], 1.0 / scale, 0.0, 1.0e-15)
