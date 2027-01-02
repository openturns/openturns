#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen15Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.2, 0.5, 1.0]:
    distribution = otexp.Nelsen15Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen15CopulaFactory()
    estimated = factory.buildAsNelsen15Copula(sample)
    print("Nelsen15Copula        =", distribution)
    print("Estimated Nelsen15Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.5, 0.5)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen15CopulaFactory()
print("Default Nelsen15Copula=", factory.buildAsNelsen15Copula())
fromParameters = factory.buildAsNelsen15Copula(ot.Point(1, 0.5))
print("Nelsen15Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 0.5, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen15Copula(ot.Point(1, 0.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen15Copula(ot.Normal().getSample(100))
