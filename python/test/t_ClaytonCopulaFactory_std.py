#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

distribution = ot.ClaytonCopula(1.5)
size = 1000
sample = distribution.getSample(size)
factory = ot.ClaytonCopulaFactory()
estimatedDistribution = factory.build(sample)
print("distribution=", repr(distribution))
print("Estimated distribution=", repr(estimatedDistribution))
estimatedDistribution = factory.build()
print("Default distribution=", estimatedDistribution)
estimatedDistribution = factory.build(distribution.getParameter())
print("Distribution from parameters=", estimatedDistribution)
estimatedClaytonCopula = factory.buildAsClaytonCopula(sample)
print("ClaytonCopula          =", distribution)
print("Estimated claytonCopula=", estimatedClaytonCopula)
estimatedClaytonCopula = factory.buildAsClaytonCopula()
print("Default claytonCopula=", estimatedClaytonCopula)
estimatedClaytonCopula = factory.buildAsClaytonCopula(distribution.getParameter())
print("ClaytonCopula from parameters=", estimatedClaytonCopula)

# A NaN anywhere in the sample is rejected (Kendall's tau alone would stay finite)
with ott.assert_raises(TypeError):
    factory.build(ot.Sample([[0.5, 0.5], [float("nan"), 0.5], [0.2, 0.3]]))
