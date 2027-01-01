#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen6Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [1.0, 2.0, 5.0]:
    distribution = otexp.Nelsen6Copula(theta)
    sample = distribution.getSample(20000)
    factory = otexp.Nelsen6CopulaFactory()
    estimated = factory.buildAsNelsen6Copula(sample)
    print("Nelsen6Copula        =", distribution)
    print("Estimated Nelsen6Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.25, 0.25)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen6CopulaFactory()
print("Default Nelsen6Copula=", factory.buildAsNelsen6Copula())
fromParameters = factory.buildAsNelsen6Copula(ot.Point(1, 2.0))
print("Nelsen6Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.0, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen6Copula(ot.Point(1, 0.5))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen6Copula(ot.Normal().getSample(100))
