#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen13Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.5, 2.0, 5.0]:
    distribution = otexp.Nelsen13Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen13CopulaFactory()
    estimated = factory.buildAsNelsen13Copula(sample)
    print("Nelsen13Copula        =", distribution)
    print("Estimated Nelsen13Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.5, 0.5)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen13CopulaFactory()
print("Default Nelsen13Copula=", factory.buildAsNelsen13Copula())
fromParameters = factory.buildAsNelsen13Copula(ot.Point(1, 2.0))
print("Nelsen13Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.0, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen13Copula(ot.Point(1, 0.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen13Copula(ot.Normal().getSample(100))
