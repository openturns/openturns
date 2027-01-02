#! /usr/bin/env python

import cmath
import math
import os

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.Bernoulli(0.7)
assert distribution.getClassName() == "Bernoulli"

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert not distribution.isContinuous()

# Test for realization of distribution
oneRealization = distribution.getRealization()
ott.assert_almost_equal(oneRealization, [1.0], 0.0, 0.0)

# Define a point
point = ot.Point(distribution.getDimension(), 0.0)
ott.assert_almost_equal(point, [0.0], 0.0, 0.0)

# PDF value
PDF = distribution.computePDF(point)
ott.assert_almost_equal(PDF, 0.3, 1e-6, 0.0)

# CDF value
CDF = distribution.computeCDF(point)
ott.assert_almost_equal(CDF, 0.3, 1e-6, 0.0)

# quantile
quantile = distribution.computeQuantile(0.95)
ott.assert_almost_equal(quantile, [1.0], 0.0, 0.0)
ott.assert_almost_equal(distribution.computeCDF(quantile), 1.0, 1e-6, 0.0)
ott.assert_almost_equal(distribution.computeEntropy(), 0.610864, 1e-6, 0.0)
mean = distribution.getMean()
ott.assert_almost_equal(mean, [0.7], 0.0, 0.0)
standardDeviation = distribution.getStandardDeviation()
ott.assert_almost_equal(standardDeviation, [0.458258], 1e-6, 0.0)
skewness = distribution.getSkewness()
ott.assert_almost_equal(skewness, [-0.872872], 1e-6, 0.0)
kurtosis = distribution.getKurtosis()
ott.assert_almost_equal(kurtosis, [1.761905], 1e-6, 0.0)
covariance = distribution.getCovariance()
ott.assert_almost_equal(covariance, ot.CovarianceMatrix(1, [0.21]), 1e-12, 0.0)
parameters = distribution.getParametersCollection()
assert len(parameters) == 1
ott.assert_almost_equal(parameters[0], [0.7], 0.0, 0.0)
assert (
    distribution.getStandardRepresentative().getImplementation().getClassName()
    == "Bernoulli"
)
ott.assert_almost_equal(distribution.getProbabilities(), [0.3, 0.7], 1e-12, 0.0)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.run()

# --- Bernoulli: kurtosis sign, load recomputes range ---
ott.assert_almost_equal(
    ot.Bernoulli(0.7).getKurtosis(), [1.761904761904762], 1e-12, 0.0
)
ott.assert_almost_equal(ot.Bernoulli(0.5).getKurtosis(), [1.0], 1e-12, 0.0)
studyFile = "myStudyBugFixBernoulli.xml"
study = ot.Study(studyFile)
study.add("bernoulli", ot.Bernoulli(0.0))
study.save()
study2 = ot.Study(studyFile)
study2.load()
reloaded = ot.Bernoulli()
study2.fillObject("bernoulli", reloaded)
os.remove(studyFile)
ott.assert_almost_equal(reloaded.getRange().getLowerBound(), [0.0], 0.0, 0.0)
ott.assert_almost_equal(reloaded.getRange().getUpperBound(), [0.0], 0.0, 0.0)

# --- Bernoulli: direct logarithmic characteristic function ---
bernoulli = ot.Bernoulli(0.3)
for x, reference in [
    (1e-9, complex(-1.0500000000000001e-19, 3.0000000000000002e-10)),
    (1e-4, complex(-1.0500000002275001e-09, 2.9999999986000001e-05)),
    (0.5, complex(-0.026392110004105103, 0.1482161857853208)),
    (math.pi, complex(-0.9162907318741551, 9.1848509936051488e-17)),
    (2.0 * math.pi + 1e-8, complex(-1.0499999358021464e-17, 2.9999999082887791e-09)),
    (1e4, complex(-0.8571361018105627, -0.21776213858597014)),
]:
    log_cf = bernoulli.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(log_cf, reference, 1e-12, 1e-12)
    cf = bernoulli.computeCharacteristicFunction(x)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-12)
    ott.assert_almost_equal(
        cmath.exp(bernoulli.computeLogCharacteristicFunction(-x)),
        cf.conjugate(),
        1e-12,
        1e-12,
    )
negativeLife = ot.Bernoulli(0.7).computeLogCharacteristicFunction(math.pi)
ott.assert_almost_equal(
    negativeLife, complex(-0.9162907318741551, math.pi), 1e-12, 1e-12
)
assert ot.Bernoulli(0.0).computeLogCharacteristicFunction(0.5) == 0.0
ott.assert_almost_equal(
    ot.Bernoulli(1.0).computeLogCharacteristicFunction(0.5),
    complex(0.0, 0.5),
    0.0,
    0.0,
)

# Degenerate Bernoulli(1): quantile(0) is the single atom [1], not [0]
ott.assert_almost_equal(ot.Bernoulli(1.0).computeQuantile(0.0), [1.0], 0.0, 0.0)
ott.assert_almost_equal(ot.Bernoulli(0.0).computeQuantile(0.0), [0.0], 0.0, 0.0)
