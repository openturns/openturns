#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen1Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [1.0, 2.0, 5.0]:
    distribution = otexp.Nelsen1Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen1CopulaFactory()
    estimated = factory.buildAsNelsen1Copula(sample)
    print("Nelsen1Copula        =", distribution)
    print("Estimated Nelsen1Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.05, 0.05)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen1CopulaFactory()
print("Default Nelsen1Copula=", factory.buildAsNelsen1Copula())
fromParameters = factory.buildAsNelsen1Copula(ot.Point(1, 2.5))
print("Nelsen1Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.5, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen1Copula(ot.Point(1, 0.5))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen1Copula(ot.Normal().getSample(100))
