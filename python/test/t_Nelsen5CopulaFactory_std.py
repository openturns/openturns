#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen5Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.1, 0.3, 0.5]:
    distribution = otexp.Nelsen5Copula(theta)
    sample = distribution.getSample(20000)
    factory = otexp.Nelsen5CopulaFactory()
    estimated = factory.buildAsNelsen5Copula(sample)
    print("Nelsen5Copula        =", distribution)
    print("Estimated Nelsen5Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.25, 0.25)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen5CopulaFactory()
print("Default Nelsen5Copula=", factory.buildAsNelsen5Copula())
fromParameters = factory.buildAsNelsen5Copula(ot.Point(1, 0.3))
print("Nelsen5Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 0.3, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen5Copula(ot.Point(1, 0.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen5Copula(ot.Normal().getSample(100))
