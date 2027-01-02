#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen11Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [2.0, 5.0, 10.0]:
    distribution = otexp.Nelsen11Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen11CopulaFactory()
    estimated = factory.buildAsNelsen11Copula(sample)
    print("Nelsen11Copula        =", distribution)
    print("Estimated Nelsen11Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.5, 0.5)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen11CopulaFactory()
print("Default Nelsen11Copula=", factory.buildAsNelsen11Copula())
fromParameters = factory.buildAsNelsen11Copula(ot.Point(1, 5.0))
print("Nelsen11Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 5.0, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen11Copula(ot.Point(1, 1.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen11Copula(ot.Normal().getSample(100))
