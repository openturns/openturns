#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Joe93Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [1.0, 2.0, 5.0]:
    distribution = otexp.Joe93Copula(theta)
    sample = distribution.getSample(20000)
    factory = otexp.Joe93CopulaFactory()
    estimated = factory.buildAsJoe93Copula(sample)
    print("Joe93Copula        =", distribution)
    print("Estimated Joe93Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.25, 0.25)

# The factory also builds from parameters and from the default parameter
factory = otexp.Joe93CopulaFactory()
print("Default Joe93Copula=", factory.buildAsJoe93Copula())
fromParameters = factory.buildAsJoe93Copula(ot.Point(1, 2.5))
print("Joe93Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.5, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsJoe93Copula(ot.Point(1, 0.5))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsJoe93Copula(ot.Normal().getSample(100))
