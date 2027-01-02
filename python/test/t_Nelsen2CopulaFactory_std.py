#! /usr/bin/env python

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Kendall's tau of the Nelsen2Copula is 1-2/theta, inverted in closed form by
# the factory: the recovered parameter must be close to the generating one
for theta in [0.2, 0.5, 1.0]:
    distribution = otexp.Nelsen2Copula(theta)
    sample = distribution.getSample(50000)
    factory = otexp.Nelsen2CopulaFactory()
    estimated = factory.buildAsNelsen2Copula(sample)
    print("Nelsen2Copula        =", distribution)
    print("Estimated Nelsen2Copula=", estimated)
    ott.assert_almost_equal(estimated.getTheta(), theta, 0.1, 0.1)

# The factory also builds from parameters and from the default parameter
factory = otexp.Nelsen2CopulaFactory()
print("Default Nelsen2Copula=", factory.buildAsNelsen2Copula())
fromParameters = factory.buildAsNelsen2Copula(ot.Point(1, 0.5))
print("Nelsen2Copula from parameters=", fromParameters)
ott.assert_almost_equal(fromParameters.getTheta(), 0.5, 1e-12, 1e-12)

# Out-of-range parameters are rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen2Copula(ot.Point(1, 2.5))

# A sample of the wrong dimension is rejected
with ott.assert_raises(TypeError):
    factory.buildAsNelsen2Copula(ot.Normal().getSample(100))

# a known parameter overrides the fitting cascade
factory = otexp.Nelsen2CopulaFactory()
factory.setKnownParameter([0], [0.5])
assert factory.build(sample).getParameter()[0] == 0.5

# a sample whose rank correlations lie outside the tau and rho relations is
# fitted by the likelihood stage alone, at the boundary theta=1
bad = ot.Sample([[0.1, 0.1], [0.2, 0.2]])
assert otexp.Nelsen2CopulaFactory().build(bad).getParameter()[0] == 1.0
