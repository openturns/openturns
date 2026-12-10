#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.KPermutationsDistribution(5, 12)
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)

# Define a point
point = ot.Point(distribution.getDimension(), 4.0)
print("Point= ", point)

# Show PDF and CDF of point
LPDF = distribution.computeLogPDF(point)
assert LPDF == ot.SpecFunc.LowestScalar
PDF = distribution.computePDF(point)
print("pdf     =", PDF)
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
quantile = distribution.computeQuantile(0.95)
print("quantile=", quantile)
print("cdf(quantile)=", distribution.computeCDF(quantile))
print("entropy=%.6f" % distribution.computeEntropy())
mean = distribution.getMean()
print("mean=", mean)
covariance = distribution.getCovariance()
print("covariance=", covariance)
parameters = distribution.getParametersCollection()
print("parameters=", parameters)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipMoments()  # slow
validation.skipCorrelation()  # slow
validation.run()

# 1d check
distribution1d = ot.KPermutationsDistribution(1, 9)
validation1d = ott.DistributionValidation(distribution1d)
validation1d.skipMoments()  # slow
validation1d.skipCorrelation()  # slow
validation1d.run()

# --- KPermutationsDistribution: setK refreshes the range ---
kp = ot.KPermutationsDistribution(3, 5)
kp.setK(2)
assert kp.getRange().getDimension() == 2

# getRealizationAsIndices
ot.RandomGenerator.SetSeed(123)
realizationAsIndices = distribution.getRealizationAsIndices()
assert isinstance(realizationAsIndices, ot.Indices)
assert len(realizationAsIndices) == distribution.getDimension()
assert len(set(realizationAsIndices)) == len(realizationAsIndices)
assert all(0 <= i < 12 for i in realizationAsIndices)
ot.RandomGenerator.SetSeed(123)
realization = distribution.getRealization()
assert [int(x) for x in realization] == list(realizationAsIndices)
