#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the GumbelBarnettCopula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.2, 0.5, 1.0]:
    distribution = otexp.GumbelBarnettCopula(theta)
    sample = distribution.getSample(20000)
    factory = otexp.GumbelBarnettCopulaFactory()
    estimated = factory.buildAsGumbelBarnettCopula(sample)
    print("GumbelBarnettCopula        =", distribution)
    print("Estimated GumbelBarnettCopula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.25, 0.25)

# The factory also builds from parameters and from the default parameter
factory = otexp.GumbelBarnettCopulaFactory()
print("Default GumbelBarnettCopula=", factory.buildAsGumbelBarnettCopula())
fromParameters = factory.buildAsGumbelBarnettCopula(ot.Point(1, 0.5))
print("GumbelBarnettCopula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 0.5, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsGumbelBarnettCopula(ot.Point(1, 0.0))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsGumbelBarnettCopula(ot.Normal().getSample(100))
