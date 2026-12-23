#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
distribution = ot.NonCentralStudent(7.2, 4.8, -3.7)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", repr(oneRealization))

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", repr(oneSample[0]), " last=", repr(oneSample[size - 1]))
print("mean=", repr(oneSample.computeMean()))
print("covariance=", repr(oneSample.computeCovariance()))

# Define a point
point = ot.Point(distribution.getDimension(), 1.0)
print("Point= ", repr(point))

# derivative of PDF with regards its arguments
DDF = distribution.computeDDF(point)
print("ddf     =", repr(DDF))

# Collapsed FD step at a shifted location: derivative via representable
# neighbors, not a spurious 0 (true value at 1e12+1 for gamma=1e12)
ott.assert_almost_equal(
    float(ot.NonCentralStudent(4.0, 0.0, 1e12).computeDDF([1e12 + 1.0])[0]),
    -0.214662526,
    1e-3,
    0.0,
)
# DDF rejects a point of the wrong dimension before any shortcut
with ott.assert_raises(TypeError):
    ot.NonCentralStudent().computeDDF([float("nan"), 0.0])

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
# Get 95% survival function
inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
print("InverseSurvival=", repr(inverseSurvival))
print(
    "Survival(inverseSurvival)=%.6f"
    % distribution.computeSurvivalFunction(inverseSurvival)
)
print("entropy=%.2f" % distribution.computeEntropy())

# Confidence regions
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
print("Minimum volume interval=", interval)
print("threshold=", ot.Point(1, threshold))
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=", ot.Point(1, beta))
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
print("Bilateral confidence interval=", interval)
print("beta=", ot.Point(1, beta))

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

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipMinimumVolumeLevelSet()  # slow
validation.setMomentsSamplingSize(100000)
validation.setDomainSamplingSize(100000)
validation.setEntropySamplingSize(100000)
validation.run()

# --- NonCentralStudent: higher moments are guarded ---
d = ot.NonCentralStudent(5.0, 0.5, 0.0)
d.setNu(2.5)
with ott.assert_raises(Exception):
    d.getSkewness()
d.setNu(3.5)
with ott.assert_raises(Exception):
    d.getKurtosis()

# Huge finite x underflows to 0: PDF must stay 0, not nan
hugeNCT = ot.NonCentralStudent(5.0, 1.0)
for x in [1e308, -1e308]:
    assert math.isfinite(float(hugeNCT.computePDF([x])))
    ott.assert_almost_equal(float(hugeNCT.computePDF([x])), 0.0)
    assert math.isinf(float(hugeNCT.computeLogPDF([x])))
