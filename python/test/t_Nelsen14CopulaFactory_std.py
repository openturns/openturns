#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen14Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [1.0, 2.0, 5.0]:
    distribution = otexp.Nelsen14Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen14CopulaFactory()
    estimated = factory.buildAsNelsen14Copula(sample)
    print("Nelsen14Copula        =", distribution)
    print("Estimated Nelsen14Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.5, 0.5)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen14CopulaFactory()
print("Default Nelsen14Copula=", factory.buildAsNelsen14Copula())
fromParameters = factory.buildAsNelsen14Copula(ot.Point(1, 2.0))
print("Nelsen14Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 2.0, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen14Copula(ot.Point(1, 0.5))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen14Copula(ot.Normal().getSample(100))
