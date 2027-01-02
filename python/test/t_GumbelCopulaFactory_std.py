#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

distribution = ot.GumbelCopula(1.5)
size = 1000
sample = distribution.getSample(size)
factory = ot.GumbelCopulaFactory()
estimatedDistribution = factory.build(sample)
print("distribution=", repr(distribution))
print("Estimated distribution=", repr(estimatedDistribution))
estimatedDistribution = factory.build()
print("Default distribution=", estimatedDistribution)
estimatedDistribution = factory.build(distribution.getParameter())
print("Distribution from parameters=", estimatedDistribution)
estimatedGumbelCopula = factory.buildAsGumbelCopula(sample)
print("GumbelCopula          =", distribution)
print("Estimated gumbelCopula=", estimatedGumbelCopula)
estimatedGumbelCopula = factory.buildAsGumbelCopula()
print("Default gumbelCopula=", estimatedGumbelCopula)
estimatedGumbelCopula = factory.buildAsGumbelCopula(distribution.getParameter())
print("GumbelCopula from parameters=", estimatedGumbelCopula)

# A fit whose parameter exceeds the maximum-likelihood box is preserved
xcoords = [(i + 1) / 26.0 for i in range(25)]
ycoords = [(i + 1) / 26.0 for i in range(25)]
ycoords[23], ycoords[24] = ycoords[24], ycoords[23]
highTauSample = ot.Sample([[x, y] for x, y in zip(xcoords, ycoords)])
ott.assert_almost_equal(factory.build(highTauSample).getParameter()[0], 150.0)

# The maximum-likelihood fallback does not depend on the marginal scales
antiSample = ot.Sample([[0.2, 0.8], [0.8, 0.2]])
shiftedSample = antiSample + ot.Point([10.0, 10.0])
antiTheta = factory.build(antiSample).getParameter()[0]
shiftedTheta = factory.build(shiftedSample).getParameter()[0]
ott.assert_almost_equal(antiTheta, shiftedTheta)
assert 1.0 <= antiTheta <= 100.0

# The typed sample builder applies a known theta before computing Kendall's tau
typedKnownFactory = ot.GumbelCopulaFactory()
typedKnownFactory.setKnownParameter([0], [2.5])
negativeTauSample = ot.Sample([[0.2, 0.8], [0.8, 0.2]])
negativeTauSample.setDescription(["X", "Y"])
typedResult = typedKnownFactory.buildAsGumbelCopula(negativeTauSample)
assert isinstance(typedResult, ot.GumbelCopula)
ott.assert_almost_equal(typedResult.getTheta(), 2.5)
assert list(typedResult.getDescription()) == ["X", "Y"]
