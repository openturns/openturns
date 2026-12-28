#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.Poisson(10.0)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Define a point
point = ot.Point(distribution.getDimension(), 12.0)
print("Point= ", repr(point))

# PDF value
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.6f" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.6f" % PDF)

# derivative of the PDF with regards the parameters of the distribution
CDF = distribution.computeCDF(point)
print("cdf=%.6f" % CDF)
CCDF = distribution.computeComplementaryCDF(point)
print("ccdf=%.6f" % CCDF)
PDFgr = distribution.computePDFGradient(point)
print("pdf gradient     =", repr(PDFgr))

# derivative of the PDF with regards the parameters of the distribution
CDFgr = distribution.computeCDFGradient(point)
print("cdf gradient     =", repr(CDFgr))

# quantile
quantile = distribution.computeQuantile(0.95)
print("quantile=", repr(quantile))
print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
print("entropy=%.6f" % distribution.computeEntropy())
mean = distribution.getMean()
print("mean=", repr(mean))
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", repr(standardDeviation))
skewness = distribution.getSkewness()
print("skewness=", repr(skewness))
kurtosis = distribution.getKurtosis()
print("kurtosis=", repr(kurtosis))
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))
print("Standard representative=", distribution.getStandardRepresentative())
print("probabilities=", distribution.getProbabilities())

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# Test CDF/complementaryCDF for small negative k near 0
dist = ot.Poisson(2.5)
ott.assert_almost_equal(dist.computeCDF([-1e-14]), 0.0)
ott.assert_almost_equal(dist.computeComplementaryCDF([-1e-14]), 1.0)

# Roughness of a discrete law is the sum of squared probabilities
dist = ot.Poisson(4.0)
ott.assert_almost_equal(
    dist.getRoughness(), sum(p * p for p in dist.getProbabilities())
)

# Infinite tails carry no atom / all mass, not nan/garbage
p1 = ot.Poisson(1.0)
ott.assert_almost_equal(p1.computeCDF([float("inf")]), 1.0, 0.0, 0.0)
ott.assert_almost_equal(p1.computeCDF([float("-inf")]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(p1.computePDF([float("inf")]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(p1.computePDF([float("-inf")]), 0.0, 0.0, 0.0)
