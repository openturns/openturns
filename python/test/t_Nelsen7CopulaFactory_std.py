#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen7Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.5, 2.0, 5.0]:
    distribution = otexp.Nelsen7Copula(theta)
    sample = distribution.getSample(20000)
    factory = otexp.Nelsen7CopulaFactory()
    estimated = factory.buildAsNelsen7Copula(sample)
    print("Nelsen7Copula        =", distribution)
    print("Estimated Nelsen7Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.25, 0.25)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen7CopulaFactory()
print("Default Nelsen7Copula=", factory.buildAsNelsen7Copula())
fromParameters = factory.buildAsNelsen7Copula(ot.Point(1, 2.0))
print("Nelsen7Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.0, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen7Copula(ot.Point(1, 0.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen7Copula(ot.Normal().getSample(100))
