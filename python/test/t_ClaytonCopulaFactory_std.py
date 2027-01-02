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

# A fit whose parameter exceeds the maximum-likelihood box is preserved
xcoords = [(i + 1) / 26.0 for i in range(25)]
ycoords = [(i + 1) / 26.0 for i in range(25)]
ycoords[23], ycoords[24] = ycoords[24], ycoords[23]
highTauSample = ot.Sample([[x, y] for x, y in zip(xcoords, ycoords)])
ott.assert_almost_equal(factory.build(highTauSample).getParameter()[0], 298.0)

# A valid known parameter is returned directly, invalid indices are rejected
knownFactory = ot.ClaytonCopulaFactory()
knownFactory.setKnownParameter([0], [2.5])
ott.assert_almost_equal(knownFactory.build(highTauSample).getParameter()[0], 2.5)
for badIndices in ([1], [0, 0]):
    badKnownFactory = ot.ClaytonCopulaFactory()
    badKnownFactory.setKnownParameter(badIndices, [1.0] * len(badIndices))
    with ott.assert_raises(TypeError):
        badKnownFactory.build(highTauSample)

# The typed sample builder applies a known theta before computing Kendall's tau
typedKnownFactory = ot.ClaytonCopulaFactory()
typedKnownFactory.setKnownParameter([0], [2.5])
tauOneSample = ot.Sample([[0.2, 0.2], [0.8, 0.8]])
tauOneSample.setDescription(["X", "Y"])
typedResult = typedKnownFactory.buildAsClaytonCopula(tauOneSample)
assert isinstance(typedResult, ot.ClaytonCopula)
ott.assert_almost_equal(typedResult.getTheta(), 2.5)
assert list(typedResult.getDescription()) == ["X", "Y"]
