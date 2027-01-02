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

# Out-of-range tau is rejected before expanding the bracket
for invalidTau in (2.0, -2.0):
    with ott.assert_raises(TypeError):
        factory.thetaFromKendallTau(invalidTau)

# The typed sample builder applies a known theta before computing Kendall's tau
typedKnownFactory = ot.FrankCopulaFactory()
typedKnownFactory.setKnownParameter([0], [2.5])
tauOneSample = ot.Sample([[0.2, 0.2], [0.8, 0.8]])
tauOneSample.setDescription(["X", "Y"])
typedResult = typedKnownFactory.buildAsFrankCopula(tauOneSample)
assert isinstance(typedResult, ot.FrankCopula)
ott.assert_almost_equal(typedResult.getTheta(), 2.5)
assert list(typedResult.getDescription()) == ["X", "Y"]
