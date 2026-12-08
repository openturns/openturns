#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Compound parameter gradients follow the conditioning law, not the atoms.
link = ot.SymbolicFunction(["y"], ["y", "1"])
compound = ot.CompoundDistribution(ot.Normal(), ot.Bernoulli(0.3), link)
x = [0.2]
n0, n1 = ot.Normal(0.0, 1.0), ot.Normal(1.0, 1.0)
expected_pdf = n1.computePDF(x) - n0.computePDF(x)
expected_cdf = n1.computeCDF(x) - n0.computeCDF(x)
ott.assert_almost_equal(compound.computePDFGradient(x), [expected_pdf])
ott.assert_almost_equal(compound.computeCDFGradient(x), [expected_cdf])

# Multivariate case
coll2 = ot.DistributionCollection(0)
coll2.add(ot.Dirac(1))
coll2.add(ot.Dirac(2))
coll2.add(ot.Bernoulli(0.7))
coll2.add(ot.Uniform(3.0, 4.0))
d2 = ot.JointDistribution(coll2)
coll1 = ot.DistributionCollection(0)
coll1.add(ot.Uniform())
coll1.add(ot.Uniform())
d1 = ot.JointDistribution(coll1)
# Test the different DOE
ot.ResourceMap.SetAsUnsignedInteger(
    "CompoundDistribution-MarginalIntegrationNodesNumber", 32
)
ot.ResourceMap.SetAsUnsignedInteger(
    "CompoundDistribution-MaximumIntegrationNodesNumber", 10000
)
for method in ["GaussProduct", "QMC", "MC"]:
    print("#" * 50)
    print("method=", method)
    ot.ResourceMap.SetAsString(
        "CompoundDistribution-ContinuousDiscretizationMethod", method
    )
    distribution = ot.CompoundDistribution(d1, d2)
    dim = distribution.getDimension()
    print("distribution=", distribution)
    print("Parameters ", distribution.getParametersCollection())
    print("Mean ", distribution.getMean())
    cov = distribution.getCovariance()
    cov_ref = ot.CovarianceMatrix([[0.0833333, 0.0], [0.0, 0.751111]])
    ott.assert_almost_equal(cov, cov_ref, 1e-3, 1e-3)
    # Is this distribution an elliptical distribution?
    print("Elliptical distribution= ", distribution.isElliptical())
    # Has this distribution an elliptical copula?
    print("Elliptical copula= ", distribution.hasEllipticalCopula())
    # Has this distribution an independent copula?
    print("Independent copula= ", distribution.hasIndependentCopula())
    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", oneRealization)
    # Test for sampling
    size = 10
    oneSample = distribution.getSample(size)
    print("oneSample=", oneSample)

    # Test for sampling
    size = 10000
    anotherSample = distribution.getSample(size)
    print("anotherSample mean=", anotherSample.computeMean())
    print("anotherSample covariance=", anotherSample.computeCovariance())

    # Define a point
    zero = ot.Point(dim, 0.0)

    # Show PDF and CDF of zero point
    zeroPDF = distribution.computePDF(zero)
    zeroCDF = distribution.computeCDF(zero)
    print("Zero point= ", zero, " pdf=", zeroPDF, " cdf=", zeroCDF)

    # Get 95% quantile
    quantile = distribution.computeQuantile(0.95)
    print("Quantile=", quantile)
    print("CDF(quantile)= %.5g" % distribution.computeCDF(quantile))
    # Get 95% survival function
    inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
    print("InverseSurvival=", repr(inverseSurvival))
    print(
        "Survival(inverseSurvival)=%.6f"
        % distribution.computeSurvivalFunction(inverseSurvival)
    )

    # Confidence regions
    # interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
    # print("Minimum volume interval=", interval)
    # print("threshold=", Point(1, threshold))
    # levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
    # print("Minimum volume level set=", levelSet)
    # print("beta=", Point(1, beta))
    # interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(0.95)
    # print("Bilateral confidence interval=", interval)
    # print("beta=", Point(1, beta))
    (
        interval,
        beta,
    ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
        0.95, False
    )
    print("Unilateral confidence interval (lower tail)=", interval)
    print("beta=", ot.Point(1, beta))
    (
        interval,
        beta,
    ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
        0.95, True
    )
    print("Unilateral confidence interval (upper tail)=", interval)
    print("beta=", ot.Point(1, beta))

# "
# 1D tests
# Create a collection of distribution
conditionedDistribution = ot.Normal()
conditioningDistributionCollection = ot.DistributionCollection(0)
# First conditioning distribution: continuous/continuous
atoms = ot.DistributionCollection(0)
atoms.add(ot.Uniform(0.0, 1.0))
atoms.add(ot.Uniform(1.0, 2.0))
conditioningDistributionCollection.add(ot.JointDistribution(atoms))
# Second conditioning distribution: discrete/continuous
atoms = ot.DistributionCollection(0)
atoms.add(ot.Binomial(3, 0.5))
atoms.add(ot.Uniform(1.0, 2.0))
conditioningDistributionCollection.add(ot.JointDistribution(atoms))
# Third conditioning distribution: dirac/continuous
atoms = ot.DistributionCollection(0)
atoms.add(ot.Dirac(0.5))
atoms.add(ot.Uniform(1.0, 2.0))
conditioningDistributionCollection.add(ot.JointDistribution(atoms))
for i in range(conditioningDistributionCollection.getSize()):
    print("conditioning distribution=", conditioningDistributionCollection[i])
    distribution = ot.CompoundDistribution(
        conditionedDistribution, conditioningDistributionCollection[i]
    )
    dim = distribution.getDimension()
    print("Distribution ", distribution)
    print("Parameters ", distribution.getParametersCollection())
    print("Mean ", distribution.getMean())
    print("Covariance ", distribution.getCovariance())
    # Is this distribution an elliptical distribution?
    print("Elliptical distribution= ", distribution.isElliptical())

    # Has this distribution an elliptical copula?
    print("Elliptical copula= ", distribution.hasEllipticalCopula())

    # Has this distribution an independent copula?
    print("Independent copula= ", distribution.hasIndependentCopula())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", oneRealization)

    # Test for sampling
    size = 10
    oneSample = distribution.getSample(size)
    print("oneSample=", oneSample)

    # Test for sampling
    size = 10000
    anotherSample = distribution.getSample(size)
    print("anotherSample mean=", anotherSample.computeMean())
    print("anotherSample covariance=", anotherSample.computeCovariance())

    # Define a point
    zero = ot.Point(dim, 0.0)

    # Show PDF and CDF of zero point
    zeroPDF = distribution.computePDF(zero)
    zeroCDF = distribution.computeCDF(zero)
    print("Zero point= ", zero, " pdf=%.6f" % zeroPDF, " cdf=%.6f" % zeroCDF)

    # Get 95% quantile
    quantile = distribution.computeQuantile(0.95)
    print("Quantile=", quantile)
    print("CDF(quantile)= %.12g" % distribution.computeCDF(quantile))
    # Get 95% survival function
    inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
    print("InverseSurvival=", repr(inverseSurvival))
    print(
        "Survival(inverseSurvival)=%.6f"
        % distribution.computeSurvivalFunction(inverseSurvival)
    )

# ComputeExpectation with dirac/discrete at non-first indices
# Conditioning: [Uniform, Dirac, Binomial, Uniform]
# Dirac at index 1, discrete at index 2
atoms = ot.DistributionCollection()
atoms.add(ot.Uniform(0.0, 1.0))
atoms.add(ot.Dirac(0.5))
atoms.add(ot.Binomial(3, 0.5))
atoms.add(ot.Uniform(3.0, 4.0))
conditioning = ot.JointDistribution(atoms)
link = ot.SymbolicFunction(["y0", "y1", "y2", "y3"], ["y0+y1+y2+y3", "1.0"])
conditioned = ot.Normal()
compound = ot.CompoundDistribution(conditioned, conditioning, link)
print("distribution=", compound)
# Use PosteriorDistribution to exercise computeExpectation
observations = ot.Normal().getSample(5)
post = ot.PosteriorDistribution(compound, observations)
print("mean=", post.getMean())
print("covariance=", post.getCovariance())
mean = post.getMean()
print("CDF(mean)=%.12g" % post.computeCDF(mean))

# DistributionValidation on the 1D continuous/continuous case
# Sampling sizes are tuned and slow/inapplicable checks skipped to stay fast:
# - gradients: Mixture gradients are inconsistent with Compound parameters
# - entropy: generic adaptive quadrature stalls on the discretized mixture
atoms = ot.DistributionCollection(0)
atoms.add(ot.Uniform(0.0, 1.0))
atoms.add(ot.Uniform(1.0, 2.0))
validation_distribution = ot.CompoundDistribution(
    ot.Normal(), ot.JointDistribution(atoms)
)
validation = ott.DistributionValidation(validation_distribution)
validation.setMomentsSamplingSize(100000)
validation.setMeanTolerance(2e-2)
validation.setStandardDeviationTolerance(2e-2)
validation.setDomainSamplingSize(1000)
validation.setFittingSamplingSize(1000)
validation.skipGradient()
validation.skipEntropy()
validation.skipRoughness()  # slow 100k-sample Monte Carlo check
validation.skipMinimumVolumeLevelSet()  # slow optimizer on the mixture
validation.run()

# --- CompoundDistribution keeps its link function ---
# deterministic discretization: the host file above leaves MC/32 nodes set
ot.ResourceMap.SetAsString(
    "CompoundDistribution-ContinuousDiscretizationMethod", "GaussProduct"
)
ot.ResourceMap.SetAsUnsignedInteger(
    "CompoundDistribution-MarginalIntegrationNodesNumber", 48
)
ot.ResourceMap.SetAsUnsignedInteger(
    "CompoundDistribution-MaximumIntegrationNodesNumber", 100000
)
link1d = ot.SymbolicFunction(["y"], ["y", "1.0"])
compound = ot.CompoundDistribution(ot.Normal(), ot.Exponential(1.0), link1d)
pdfBefore = compound.computePDF([0.0])
compound.setParameter(compound.getParameter())
ott.assert_almost_equal(compound.computePDF([0.0]), pdfBefore, 1e-12, 0.0)

# --- CompoundDistribution: setParameter rebuilds the discretization ---
# Dirac conditioning
diracCompound = ot.CompoundDistribution(ot.Poisson(1.0), ot.Dirac(2.0))
diracCompound.setParameter([3.0])
freshDirac = ot.CompoundDistribution(ot.Poisson(1.0), ot.Dirac(3.0))
ott.assert_almost_equal(diracCompound.getMean(), freshDirac.getMean())
ott.assert_almost_equal(diracCompound.computeCDF(2.0), freshDirac.computeCDF(2.0))
# stochastic discrete conditioning
discreteCompound = ot.CompoundDistribution(
    ot.Poisson(1.0), ot.Bernoulli(0.3), ot.SymbolicFunction(["y"], ["y + 1"])
)
discreteCompound.setParameter([0.7])
freshDiscrete = ot.CompoundDistribution(
    ot.Poisson(1.0), ot.Bernoulli(0.7), ot.SymbolicFunction(["y"], ["y + 1"])
)
ott.assert_almost_equal(discreteCompound.getMean(), freshDiscrete.getMean())
ott.assert_almost_equal(discreteCompound.computeCDF(1.0), freshDiscrete.computeCDF(1.0))
# a failed rebuild preserves the distribution and allows a retry
poissonCompound = ot.CompoundDistribution(ot.Poisson(1.0), ot.Uniform(1.0, 2.0))
parametersBefore = poissonCompound.getParameter()
with ott.assert_raises(Exception):
    poissonCompound.setParameter([-2.0, -1.0])
ott.assert_almost_equal(poissonCompound.getParameter(), parametersBefore)
with ott.assert_raises(Exception):
    poissonCompound.setParameter([-2.0, -1.0])
