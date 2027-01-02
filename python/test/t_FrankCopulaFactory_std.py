#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

distribution = ot.FrankCopula(1.5)
size = 1000
sample = distribution.getSample(size)
factory = ot.FrankCopulaFactory()
estimatedDistribution = factory.build(sample)
print("distribution=", repr(distribution))
print("Estimated distribution=", repr(estimatedDistribution))
estimatedFrankCopula = factory.buildAsFrankCopula(sample)
print("FrankCopula          =", distribution)
print("Estimated frankCopula=", estimatedFrankCopula)
estimatedFrankCopula = factory.buildAsFrankCopula()
print("Default frankCopula=", estimatedFrankCopula)
estimatedFrankCopula = factory.buildAsFrankCopula(distribution.getParameter())
print("FrankCopula from parameters=", estimatedFrankCopula)

# The inversion bracket expands beyond the maximum-likelihood box
xcoords = [(i + 1) / 26.0 for i in range(25)]
ycoords = [(i + 1) / 26.0 for i in range(25)]
ycoords[23], ycoords[24] = ycoords[24], ycoords[23]
highTauSample = ot.Sample([[x, y] for x, y in zip(xcoords, ycoords)])
highTauTheta = factory.build(highTauSample).getParameter()[0]
assert highTauTheta > 100.0
ott.assert_almost_equal(highTauTheta, factory.buildAsFrankCopula(highTauSample).getTheta())
