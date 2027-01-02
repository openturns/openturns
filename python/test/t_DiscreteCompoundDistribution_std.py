#! /usr/bin/env python

import cmath
import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


# Instantiate one distribution object
distribution = ot.DiscreteCompoundDistribution(ot.Bernoulli(0.5), ot.Poisson(20.0))
upper_bound = int(distribution.getRange().getUpperBound()[0])
print("Upper bound : {!r}".format(upper_bound))

# Compare with mathematically equal distribution
poisson_distribution = ot.Poisson(10.0)

for i in range(upper_bound):
    ott.assert_almost_equal(
        distribution.computePDF([i]), poisson_distribution.computePDF([i])
    )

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
print("Standard representative=", distribution.getStandardRepresentative())
# print("probabilities=", distribution.getProbabilities())

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipParameters()  # see FiniteDiscreteDistribution
validation.skipInverseSurvival()  # numerical artifact ?
validation.run()

# Oversized range products are rejected before conversion
with ott.assert_raises(TypeError):
    ot.DiscreteCompoundDistribution(ot.Binomial(2**40), ot.Binomial(2**40))

# --- DiscreteCompoundDistribution: huge transforms are rejected ---
with ott.assert_raises(Exception):
    ot.DiscreteCompoundDistribution(ot.Binomial(2097152, 0.5), ot.Poisson(2.0))

# --- DiscreteCompoundDistribution: characteristic and log-characteristic functions ---
# Bernoulli(0.5) thinned Poisson(20) is Poisson(10); the checked support is
# reconstructed by FFT from computeProbabilities, so the agreement with the
# closed-form Poisson law is limited by the FFT probability accuracy.
for t in [0.0, 0.3, -1.7, 5.0, 100.0]:
    cf = distribution.computeCharacteristicFunction(t)
    poissonCF = poisson_distribution.computeCharacteristicFunction(t)
    ott.assert_almost_equal(cf, poissonCF, 1e-6, 0.0)
    logCF = distribution.computeLogCharacteristicFunction(t)
    poissonLogCF = poisson_distribution.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(cmath.exp(logCF), cf, 1e-12, 1e-15)
    ott.assert_almost_equal(logCF.real, poissonLogCF.real, 1e-6, 1e-12)
    phaseDifference = (
        logCF.imag - poissonLogCF.imag + math.pi
    ) % (2.0 * math.pi) - math.pi
    ott.assert_almost_equal(phaseDifference, 0.0, 0.0, 1e-6)
    ott.assert_almost_equal(
        distribution.computeCharacteristicFunction(-t),
        cf.conjugate(),
        1e-12,
        1e-15,
    )
    ott.assert_almost_equal(
        distribution.computeLogCharacteristicFunction(-t),
        logCF.conjugate(),
        1e-12,
        1e-15,
    )
assert distribution.computeLogCharacteristicFunction(0.0) == 0.0
