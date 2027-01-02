#! /usr/bin/env python

import math
import os
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()
ot.RandomGenerator.SetSeed(0)

# The default configuration comes from the ResourceMap
factory = otexp.MixtureFactory()
assert str(factory.getMarginalFactory()) == "NormalFactory"
assert str(factory.getCopulaFactory()) == "NormalCopulaFactory"
assert factory.getNbClusters() == ot.Indices([1, 2, 3, 4, 5, 6, 7, 8, 9, 10])
assert factory.getModelTypes() == ot.Indices([0, 1, 2])
assert factory.getAlgorithms() == ot.Indices([0])
assert factory.getMaximumIterations() == ot.Indices([200])
ott.assert_almost_equal(factory.getEpsilons(), ot.Point([1.0e-3]))
assert factory.getCriterion() == otexp.MixtureFactory.BIC
assert factory.getProportions() == otexp.MixtureFactory.FREE_PROPORTIONS
assert factory.getInitialization() == otexp.MixtureFactory.SMALL_EM
assert factory.getNbTry() == 1
assert factory.getNbTryInInit() == 10
assert factory.getMaximumIterationsInInit() == 5
ott.assert_almost_equal(factory.getEpsilonInInit(), 1.0e-3)
assert factory.getMaximumIterationsInInitSem() == 100
assert factory.getMaximumReinitializations() == 10
assert factory.getMaximumPartitionDraws() == 10
assert factory.getMStepMode() == otexp.MixtureFactory.TIGHT
assert factory.getOptimizerFailurePolicy() == otexp.MixtureFactory.THROW
# The optimization boxes of the M-step are unset by default: an empty interval
assert factory.getMarginalOptimizationBounds().getDimension() == 0
assert factory.getCopulaOptimizationBounds().getDimension() == 0
assert factory.getRandomSeed() == 0
assert not factory.getKeepCandidates()
assert factory.getUserPartition() == ot.Indices()

# The dependence structures and the criteria are exposed as class constants
assert otexp.MixtureFactory.INDEPENDENT == 0
assert otexp.MixtureFactory.COMMON == 1
assert otexp.MixtureFactory.FREE == 2
assert otexp.MixtureFactory.EM == 0
assert otexp.MixtureFactory.SEM == 2
assert otexp.MixtureFactory.NEC == 2
assert otexp.MixtureFactory.FREE_PROPORTIONS == 0
assert otexp.MixtureFactory.EQUAL_PROPORTIONS == 1
assert otexp.MixtureFactory.USER_PARTITION == 4
assert otexp.MixtureFactory.FAST == 1
assert otexp.MixtureFactory.REVERT == 1

# The setter sorts and deduplicates the candidate numbers of components
factory.setNbClusters([3, 1, 2, 2])
assert factory.getNbClusters() == ot.Indices([1, 2, 3])

# Accessors round-trip
factory.setModelTypes([otexp.MixtureFactory.COMMON, otexp.MixtureFactory.FREE])
assert factory.getModelTypes() == ot.Indices([1, 2])
factory.setAlgorithms(
    [otexp.MixtureFactory.EM, otexp.MixtureFactory.CEM, otexp.MixtureFactory.SEM]
)
assert factory.getAlgorithms() == ot.Indices([0, 1, 2])
factory.setMaximumIterations([100, 50, 20])
assert factory.getMaximumIterations() == ot.Indices([100, 50, 20])
factory.setEpsilons([1.0e-4, 0.0, 1.0e-5])
ott.assert_almost_equal(factory.getEpsilons(), ot.Point([1.0e-4, 0.0, 1.0e-5]))
factory.setCriterion(otexp.MixtureFactory.ICL)
assert factory.getCriterion() == otexp.MixtureFactory.ICL
factory.setProportions(otexp.MixtureFactory.EQUAL_PROPORTIONS)
assert factory.getProportions() == otexp.MixtureFactory.EQUAL_PROPORTIONS
factory.setProportions(otexp.MixtureFactory.FREE_PROPORTIONS)
assert factory.getProportions() == otexp.MixtureFactory.FREE_PROPORTIONS
factory.setInitialization(otexp.MixtureFactory.SEM_INIT)
assert factory.getInitialization() == otexp.MixtureFactory.SEM_INIT
factory.setNbTry(3)
assert factory.getNbTry() == 3
factory.setNbTryInInit(4)
assert factory.getNbTryInInit() == 4
factory.setMaximumIterationsInInit(7)
assert factory.getMaximumIterationsInInit() == 7
factory.setEpsilonInInit(0.0)
ott.assert_almost_equal(factory.getEpsilonInInit(), 0.0)
factory.setMaximumIterationsInInitSem(150)
assert factory.getMaximumIterationsInInitSem() == 150
factory.setMaximumReinitializations(5)
assert factory.getMaximumReinitializations() == 5
factory.setMaximumPartitionDraws(8)
assert factory.getMaximumPartitionDraws() == 8
factory.setMStepMode(otexp.MixtureFactory.FAST)
assert factory.getMStepMode() == otexp.MixtureFactory.FAST
factory.setOptimizerFailurePolicy(otexp.MixtureFactory.REVERT)
assert factory.getOptimizerFailurePolicy() == otexp.MixtureFactory.REVERT
# The optimization boxes round-trip, and the interval equality is by value
marginalBounds = ot.Interval([-10.0, 0.05], [10.0, 5.0])
factory.setMarginalOptimizationBounds(marginalBounds)
assert factory.getMarginalOptimizationBounds() == marginalBounds
copulaBounds = ot.Interval([-0.95], [0.95])
factory.setCopulaOptimizationBounds(copulaBounds)
assert factory.getCopulaOptimizationBounds() == copulaBounds
# Unsetting a box is done with the empty interval, and a box of a dimension
# which does not match the family is the estimation problem, not the setter one
factory.setMarginalOptimizationBounds(ot.Interval())
assert factory.getMarginalOptimizationBounds().getDimension() == 0
factory.setMarginalOptimizationBounds(marginalBounds)
factory.setRandomSeed(42)
assert factory.getRandomSeed() == 42
factory.setKeepCandidates(True)
assert factory.getKeepCandidates()
labels = ot.Indices([0, 1, 0, 1, 2])
factory.setUserPartition(labels)
assert factory.getUserPartition() == labels

# The families are the ones given to the constructor
otherFactory = otexp.MixtureFactory(ot.LogNormalFactory(), ot.NormalCopulaFactory())
assert str(otherFactory.getMarginalFactory()) == "LogNormalFactory"
assert str(otherFactory.getCopulaFactory()) == "NormalCopulaFactory"
otherFactory.setNbClusters([2, 4, 6])
assert otherFactory.getNbClusters() == ot.Indices([2, 4, 6])

factory.setMarginalFactory(ot.ExponentialFactory())
assert str(factory.getMarginalFactory()) == "ExponentialFactory"
factory.setCopulaFactory(ot.NormalCopulaFactory())
assert str(factory.getCopulaFactory()) == "NormalCopulaFactory"

# Invalid configuration is rejected by the setters
with ott.assert_raises(Exception):
    factory.setNbClusters(ot.Indices())
with ott.assert_raises(Exception):
    factory.setNbClusters([0, 1, 2])
with ott.assert_raises(Exception):
    factory.setNbClusters([-1, 2])
with ott.assert_raises(Exception):
    factory.setModelTypes([3])
with ott.assert_raises(Exception):
    factory.setModelTypes(ot.Indices())
with ott.assert_raises(Exception):
    factory.setAlgorithms([3])
with ott.assert_raises(Exception):
    factory.setMaximumIterations([100, 0])
with ott.assert_raises(Exception):
    factory.setMaximumIterations(ot.Indices())
with ott.assert_raises(Exception):
    factory.setEpsilons([-1.0])
with ott.assert_raises(Exception):
    factory.setEpsilons(ot.Point())
with ott.assert_raises(Exception):
    factory.setCriterion(3)
with ott.assert_raises(Exception):
    factory.setProportions(2)
with ott.assert_raises(Exception):
    factory.setInitialization(5)
with ott.assert_raises(Exception):
    factory.setNbTry(0)
with ott.assert_raises(Exception):
    factory.setNbTryInInit(0)
with ott.assert_raises(Exception):
    factory.setMaximumIterationsInInit(0)
with ott.assert_raises(Exception):
    factory.setEpsilonInInit(-1.0)
# A SEM stage stops by iteration count only: a short budget is legitimate, but
# a zero budget is not
factory.setMaximumIterationsInInitSem(1)
assert factory.getMaximumIterationsInInitSem() == 1
factory.setMaximumIterationsInInitSem(100)
with ott.assert_raises(Exception):
    factory.setMaximumIterationsInInitSem(0)
with ott.assert_raises(Exception):
    factory.setMaximumReinitializations(0)
with ott.assert_raises(Exception):
    factory.setMaximumPartitionDraws(0)
with ott.assert_raises(Exception):
    factory.setMStepMode(2)
with ott.assert_raises(Exception):
    factory.setOptimizerFailurePolicy(2)
# A box which cannot be normalized to the unit cube is rejected by the setter:
# an open coordinate, a coordinate whose bounds are equal, an inverted interval,
# because the finiteness of a bound is given by its flags, never by its value,
# and a coordinate whose width overflows although both bounds are finite,
# because the unit cube map divides and multiplies by that width.
with ott.assert_raises(Exception):
    factory.setMarginalOptimizationBounds(
        ot.Interval([0.0, -10.0], [10.0, 10.0], [False, True], [True, True])
    )
with ott.assert_raises(Exception):
    factory.setMarginalOptimizationBounds(ot.Interval([0.0], [0.0]))
with ott.assert_raises(Exception):
    factory.setCopulaOptimizationBounds(ot.Interval([1.0], [0.5]))
with ott.assert_raises(Exception):
    factory.setMarginalOptimizationBounds(
        ot.Interval([0.0, -1.0e308], [1.0, 1.0e308])
    )
with ott.assert_raises(Exception):
    factory.setCopulaOptimizationBounds(
        ot.Interval([-1.0e308], [1.0e308])
    )

# build() with no argument is the registration and persistence path
emptyMixture = factory.build()
assert emptyMixture.getImplementation().getClassName() == "Mixture"
assert emptyMixture.getDimension() == 1

# build() from a parameter vector is not defined
with ott.assert_raises(Exception):
    factory.build(ot.Point([0.0, 1.0]))

# checkConfiguration() runs at build time, before the estimation
sample2d = ot.Sample([[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0]])

factory.setNbClusters([1, 2])
factory.setAlgorithms([otexp.MixtureFactory.EM])
factory.setMaximumIterations([100])
factory.setEpsilons([1.0e-3])

# The per stage settings must match the algorithm chain
factory.setMaximumIterations([100, 50])
with ott.assert_raises(Exception):
    factory.buildAsMixture(sample2d)
factory.setMaximumIterations([100])
factory.setEpsilons([1.0e-3, 1.0e-4])
with ott.assert_raises(Exception):
    factory.buildAsMixture(sample2d)
factory.setEpsilons([1.0e-3])

# Empty sample, too few observations, a zero dimensional sample, non finite value
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample(0, 2))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample([[0.0, 1.0]]))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample(3, 0))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample([[0.0, 1.0], [2.0, float("inf")]]))

# The USER_PARTITION initialization requires a partition
factory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
factory.setUserPartition(ot.Indices())
with ott.assert_raises(Exception):
    factory.buildAsMixture(sample2d)
factory.setUserPartition(ot.Indices([0, 1, 0, 1]))
factory.setInitialization(otexp.MixtureFactory.SMALL_EM)

# A plain fit on a Gaussian sample: the model is identifiable and the chain
# must converge to a feasible candidate
gaussianSample = ot.Normal(2).getSample(100)
fitFactory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2])
fitFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
fitFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
fitFactory.setMaximumIterations([50])
fitFactory.setEpsilons([1.0e-4])
mixture, diagnostics = fitFactory.buildAsMixture(gaussianSample)
assert mixture.getDimension() == 2
assert diagnostics.getFeasible()
assert diagnostics.getCriterion() == otexp.MixtureFactory.BIC
assert diagnostics.getAlgorithmChain() == ot.Indices([otexp.MixtureFactory.EM])
assert 1 <= len(mixture.getDistributionCollection()) <= 2
assert diagnostics.getLogLikelihood() < 0.0

# The reported likelihood, responsibilities and criteria score the density the
# factory returns, not the clamped objective. A large clamp changes the copula
# score used by the optimization, while the returned joint distribution
# evaluates the raw marginal CDF: the diagnostics must match the returned
# mixture on the sample, otherwise the selection would rank a model the caller
# never receives.
clampFactory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory(), [2])
clampFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
clampFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
clampFactory.setModelTypes([otexp.MixtureFactory.FREE])
clampFactory.setAlgorithms([otexp.MixtureFactory.EM])
clampFactory.setMaximumIterations([50])
clampFactory.setEpsilons([1.0e-4])
previousClamp = ot.ResourceMap.GetAsScalar("MixtureFactory-UniformScoreClamp")
ot.ResourceMap.SetAsScalar("MixtureFactory-UniformScoreClamp", 0.25)
try:
    clampedMixture, clampedDiagnostics = clampFactory.buildAsMixture(gaussianSample)
finally:
    ot.ResourceMap.SetAsScalar("MixtureFactory-UniformScoreClamp", previousClamp)
assert clampedDiagnostics.getFeasible()
publishedLogPdf = clampedMixture.computeLogPDF(gaussianSample)
publishedLogLikelihood = 0.0
for i in range(gaussianSample.getSize()):
    publishedLogLikelihood += publishedLogPdf[i, 0]
ott.assert_almost_equal(
    clampedDiagnostics.getLogLikelihood(),
    publishedLogLikelihood,
    1.0e-9,
    1.0e-9,
    "the reported log-likelihood must be the one of the returned mixture",
)
clampedAtoms = clampedMixture.getDistributionCollection()
clampedWeights = clampedMixture.getWeights()
clampedResponsibilities = clampedDiagnostics.getResponsibilities()
for i in range(gaussianSample.getSize()):
    totalDensity = 0.0
    componentDensities = []
    for k in range(len(clampedAtoms)):
        density = clampedWeights[k] * clampedAtoms[k].computePDF(gaussianSample[i])
        componentDensities.append(density)
        totalDensity += density
    assert totalDensity > 0.0
    for k in range(len(clampedAtoms)):
        ott.assert_almost_equal(
            clampedResponsibilities[i, k],
            componentDensities[k] / totalDensity,
            1.0e-9,
            1.0e-9,
            "the reported responsibilities must be the posterior of the returned mixture",
        )

# B2: the seed of the factory is applied to the fit, so two identical calls
# give the same result, and the global random stream is restored on exit
randomFactory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory(), [2])
randomFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
randomFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
randomFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
randomFactory.setInitialization(otexp.MixtureFactory.RANDOM)
randomFactory.setAlgorithms([otexp.MixtureFactory.SEM])
randomFactory.setMaximumIterations([10])
randomFactory.setRandomSeed(1234)
firstMixture, firstDiagnostics = randomFactory.buildAsMixture(gaussianSample)
secondMixture, secondDiagnostics = randomFactory.buildAsMixture(gaussianSample)
ott.assert_almost_equal(
    firstMixture.getWeights(),
    secondMixture.getWeights(),
    1.0e-12,
    1.0e-12,
    "the same seed must give the same weights",
)
ott.assert_almost_equal(
    firstDiagnostics.getLogLikelihood(),
    secondDiagnostics.getLogLikelihood(),
    1.0e-12,
    1.0e-12,
    "the same seed must give the same log-likelihood",
)
# The fit must not perturb the global random stream seen by the caller
ot.RandomGenerator.SetSeed(7)
expectedDraw = ot.RandomGenerator.Generate()
ot.RandomGenerator.SetSeed(7)
randomFactory.buildAsMixture(gaussianSample)
assert ot.RandomGenerator.Generate() == expectedDraw
# Two different seeds give different draws and different fitted models
randomFactory.setRandomSeed(4321)
thirdMixture, thirdDiagnostics = randomFactory.buildAsMixture(gaussianSample)
assert (
    abs(firstDiagnostics.getLogLikelihood() - thirdDiagnostics.getLogLikelihood())
    > 1.0e-6
)

# B3: the FREE initialization must fit the copula of a component on the scores
# of its own observations. The marginals of the two components are identical
# standard normals, so only the dependence distinguishes them: the first
# component has correlation 0.9 and the second is independent. With the scores
# of every observation, both initialized copulas are diluted around the pooled
# correlation 0.45 and the first E-step cannot separate the components.
correlation = ot.CorrelationMatrix(2)
correlation[0, 1] = 0.9
ot.RandomGenerator.SetSeed(13)
componentSize = 100
correlatedSample = ot.JointDistribution(
    [ot.Normal(), ot.Normal()], ot.NormalCopula(correlation)
).getSample(componentSize)
independentSample = ot.JointDistribution(
    [ot.Normal(), ot.Normal()], ot.IndependentCopula(2)
).getSample(componentSize)
twoComponentSample = correlatedSample
for row in independentSample:
    twoComponentSample.add(row)
twoComponentFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
twoComponentFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
twoComponentFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
twoComponentFactory.setModelTypes([otexp.MixtureFactory.FREE])
twoComponentFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
twoComponentFactory.setUserPartition(
    ot.Indices([0] * componentSize + [1] * componentSize)
)
twoComponentFactory.setAlgorithms([otexp.MixtureFactory.EM])
twoComponentFactory.setMaximumIterations([1])
twoComponentFactory.setEpsilons([1.0e-3])
twoComponentMixture, twoComponentDiagnostics = twoComponentFactory.buildAsMixture(
    twoComponentSample
)
copulaParameters = [
    atom.getCopula().getParameter()[0]
    for atom in twoComponentMixture.getDistributionCollection()
]
assert max(copulaParameters) > 0.7, copulaParameters
assert min(copulaParameters) < 0.2, copulaParameters

# B4: the first candidate of the collection is the selected one. A tolerance
# large enough to make every feasible criterion equivalent forces the selection
# to the smallest parameter count, while the raw criterion would select another
# candidate: the sort must use the comparison of the selection, not the raw
# criterion value.
orderingFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 3]
)
orderingFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
orderingFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
orderingFactory.setModelTypes(
    [otexp.MixtureFactory.INDEPENDENT, otexp.MixtureFactory.FREE]
)
orderingFactory.setAlgorithms([otexp.MixtureFactory.EM])
orderingFactory.setMaximumIterations([30])
orderingFactory.setEpsilons([1.0e-4])
orderingFactory.setKeepCandidates(True)
previousTolerance = ot.ResourceMap.GetAsScalar(
    "MixtureFactory-CriterionComparisonTolerance"
)
ot.ResourceMap.SetAsScalar("MixtureFactory-CriterionComparisonTolerance", 100.0)
try:
    orderingMixture, orderingDiagnostics = orderingFactory.buildAsMixture(
        twoComponentSample
    )
finally:
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-CriterionComparisonTolerance", previousTolerance
    )
candidates = orderingDiagnostics.getCandidates()
assert len(candidates) == 4
assert candidates[0].getLogLikelihood() == orderingDiagnostics.getLogLikelihood()
assert candidates[0].getBIC() == orderingDiagnostics.getBIC()
assert candidates[0].getNEC() == orderingDiagnostics.getNEC()
assert candidates[0].getModelType() == orderingDiagnostics.getModelType()
assert candidates[0].getEffectiveModelType() == orderingDiagnostics.getEffectiveModelType()
assert candidates[0].getResponsibilities() == orderingDiagnostics.getResponsibilities()
# The case is discriminating: the raw criterion order would put another
# candidate first
rawBest = min(candidates, key=lambda candidate: candidate.getBIC())
assert rawBest.getBIC() < candidates[0].getBIC()

# S2: the criteria are normalized by the sample size, the NEC is the entropy
# divided by the total gain over the best one component candidate, and a one
# component candidate has no gain
criterionFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2]
)
criterionFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
criterionFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
criterionFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
criterionFactory.setAlgorithms([otexp.MixtureFactory.EM])
criterionFactory.setMaximumIterations([50])
criterionFactory.setEpsilons([1.0e-6])
criterionFactory.setKeepCandidates(True)
_, criterionDiagnostics = criterionFactory.buildAsMixture(gaussianSample)
criterionCandidates = criterionDiagnostics.getCandidates()
criterionSampleSize = gaussianSample.getSize()
oneComponentCandidates = [
    candidate
    for candidate in criterionCandidates
    if candidate.getResponsibilities().getDimension() == 1
]
assert len(oneComponentCandidates) == 1
oneComponentCandidate = oneComponentCandidates[0]
assert oneComponentCandidate.getNEC() == float("inf")
logLikelihoodOne = oneComponentCandidate.getLogLikelihood()
for candidate in criterionCandidates:
    responsibilities = candidate.getResponsibilities()
    nbComponents = responsibilities.getDimension()
    # The model type is INDEPENDENT and the marginal family is NormalFactory,
    # so the parameter count is (K - 1) + K d q_m with d = 2 and q_m = 2
    parameterCount = (nbComponents - 1) + nbComponents * 2 * 2
    expectedBIC = (
        -2.0 * candidate.getLogLikelihood()
        + parameterCount * math.log(criterionSampleSize)
    ) / criterionSampleSize
    ott.assert_almost_equal(candidate.getBIC(), expectedBIC, 1.0e-12, 1.0e-12)
    entropy = 0.0
    for row in responsibilities:
        for responsibility in row:
            if responsibility > 0.0:
                entropy -= responsibility * math.log(responsibility)
    expectedICL = expectedBIC + 2.0 * entropy / criterionSampleSize
    ott.assert_almost_equal(candidate.getICL(), expectedICL, 1.0e-12, 1.0e-12)
    if nbComponents > 1 and candidate.getLogLikelihood() > logLikelihoodOne:
        expectedNEC = entropy / (candidate.getLogLikelihood() - logLikelihoodOne)
        ott.assert_almost_equal(candidate.getNEC(), expectedNEC, 1.0e-12, 1.0e-12)

# A candidate without a positive gain has an infinite NEC, which is never
# better than a finite one: the selection must keep a multiple component
# candidate when one of them improves on the one component fit, even though the
# one component candidate is in the grid. Comparing two infinite criteria must
# not go through the tolerance either, since inf - inf is NaN.
necFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2, 3]
)
necFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
necFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
necFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
necFactory.setAlgorithms([otexp.MixtureFactory.EM])
necFactory.setMaximumIterations([50])
necFactory.setEpsilons([1.0e-6])
necFactory.setCriterion(otexp.MixtureFactory.NEC)
necFactory.setKeepCandidates(True)
_, necDiagnostics = necFactory.buildAsMixture(gaussianSample)
necFeasibleCandidates = [
    candidate for candidate in necDiagnostics.getCandidates() if candidate.getFeasible()
]
necInfinite = [
    candidate
    for candidate in necFeasibleCandidates
    if candidate.getNEC() == float("inf")
]
necFinite = [
    candidate
    for candidate in necFeasibleCandidates
    if candidate.getNEC() != float("inf")
]
assert necInfinite, "the one component candidate must have an infinite NEC"
assert necFinite, "a multiple component candidate must improve on one component"
bestNEC = min(candidate.getNEC() for candidate in necFinite)
ott.assert_almost_equal(necDiagnostics.getNEC(), bestNEC, 1.0e-12, 1.0e-12)
assert necDiagnostics.getResponsibilities().getDimension() > 1

# S2: a CEM candidate ends with hard responsibilities, so its entropy is zero
# and its ICL is exactly its BIC
cemFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
cemFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
cemFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
cemFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
cemFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
cemFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
cemFactory.setAlgorithms([otexp.MixtureFactory.CEM])
cemFactory.setMaximumIterations([30])
cemFactory.setEpsilons([1.0e-4])
_, cemDiagnostics = cemFactory.buildAsMixture(twoComponentSample)
assert cemDiagnostics.getFeasible()
for row in cemDiagnostics.getResponsibilities():
    assert max(row) == 1.0, row
    assert min(row) == 0.0, row
assert cemDiagnostics.getICL() == cemDiagnostics.getBIC()

# S2: SEM stops by iteration count, keeps the best state it visited and never
# reports convergence. Its best state includes the initial state, so a longer
# budget on the same seed cannot give a worse observed log-likelihood.
assert not firstDiagnostics.getConverged()
randomFactory.setRandomSeed(1234)
randomFactory.setMaximumIterations([1])
_, oneStepDiagnostics = randomFactory.buildAsMixture(gaussianSample)
assert oneStepDiagnostics.getLogLikelihood() <= firstDiagnostics.getLogLikelihood()
assert oneStepDiagnostics.getLogLikelihood() > -float("inf")

# Q6: monotonicity through the public sequence, which replaces the white test.
# EM, whose M-step is the ECM split, maximizes the observed log-likelihood, so a
# longer budget from the same start cannot report a smaller one. CEM maximizes
# the classification log-likelihood, computed here from the returned mixture and
# labels. SEM is deliberately not tested: its non-monotonicity is a documented
# property of the algorithm.


def classificationLogLikelihood(fittedMixture, fittedDiagnostics, sample):
    atoms = fittedMixture.getDistributionCollection()
    weights = fittedMixture.getWeights()
    labels = fittedDiagnostics.getLabels()
    total = 0.0
    for i in range(sample.getSize()):
        label = labels[i]
        total += math.log(weights[label]) + atoms[label].computeLogPDF(sample[i])
    return total


def fitWithBudget(algorithm, budget):
    sequenceFactory = otexp.MixtureFactory(
        ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
    )
    sequenceFactory.setMarginalOptimizationBounds(
        ot.Interval([-5.0, 0.05], [5.0, 5.0])
    )
    sequenceFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
    sequenceFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
    sequenceFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
    sequenceFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
    sequenceFactory.setAlgorithms([algorithm])
    sequenceFactory.setMaximumIterations([budget])
    sequenceFactory.setEpsilons([0.0])
    fittedMixture, fittedDiagnostics = sequenceFactory.buildAsMixture(
        twoComponentSample
    )
    return fittedMixture, fittedDiagnostics


previousObserved = -float("inf")
previousClassification = -float("inf")
for iterations in [1, 2, 3, 5, 10]:
    emMixture, emDiagnostics = fitWithBudget(otexp.MixtureFactory.EM, iterations)
    assert emDiagnostics.getLogLikelihood() >= previousObserved - 1.0e-6
    previousObserved = emDiagnostics.getLogLikelihood()
    cemMixture, cemSequenceDiagnostics = fitWithBudget(
        otexp.MixtureFactory.CEM, iterations
    )
    classification = classificationLogLikelihood(
        cemMixture, cemSequenceDiagnostics, twoComponentSample
    )
    assert classification >= previousClassification - 1.0e-6
    previousClassification = classification

# S2: the stopping rule is the relative change of the objective, so a large
# epsilon stops EM before its budget
fastFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
fastFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
fastFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
fastFactory.setAlgorithms([otexp.MixtureFactory.EM])
fastFactory.setMaximumIterations([50])
fastFactory.setEpsilons([1.0e-2])
_, fastDiagnostics = fastFactory.buildAsMixture(gaussianSample)
assert fastDiagnostics.getConverged()
assert fastDiagnostics.getIterations() < 50

# S2: the derived minimum component size is enforced. A sample too small for
# two Normal components of dimension 2 cannot be fitted: every cell is
# infeasible and the final error names the bound, which the early family bound
# knows before any workspace is allocated.
smallFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
smallFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
smallFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
smallFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
smallFactory.setAlgorithms([otexp.MixtureFactory.EM])
smallFactory.setMaximumIterations([10])
smallFactory.setEpsilons([1.0e-3])
with ott.assert_raises(RuntimeError):
    try:
        smallFactory.buildAsMixture(ot.Normal(2).getSample(7))
    except RuntimeError as error:
        assert "each component needs at least 4 observations" in str(error), error
        raise

# S2: a USER_PARTITION below the bound is a configuration error and throws
# instead of being recorded as an infeasible cell
partitionFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
partitionFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
partitionFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
partitionFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
partitionFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
partitionFactory.setUserPartition(ot.Indices([0] * 98 + [1] * 2))
partitionFactory.setAlgorithms([otexp.MixtureFactory.EM])
partitionFactory.setMaximumIterations([10])
partitionFactory.setEpsilons([1.0e-3])
with ott.assert_raises(TypeError):
    try:
        partitionFactory.buildAsMixture(gaussianSample)
    except TypeError as error:
        assert "derived minimum" in str(error), error
        raise

assert "MixtureFactory" in str(factory)

# The initialization is an unconstrained fit, so its parameters can lie outside
# of the optimization box. The initializer is projected on the box before the
# bounded iterations, so the fit returns the constrained estimate instead of an
# out-of-box initializer that the monotonicity guard would keep.
outOfBoxSample = ot.JointDistribution(
    [ot.Normal(100.0, 1.0), ot.Normal(100.0, 1.0)], ot.IndependentCopula(2)
).getSample(20)
boundedFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
boundedFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
boundedFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
boundedFactory.setUserPartition(ot.Indices([0] * 20))
boundedFactory.setAlgorithms([otexp.MixtureFactory.EM])
boundedFactory.setMaximumIterations([20])
boundedFactory.setEpsilons([1.0e-6])
boundedFactory.setMarginalOptimizationBounds(ot.Interval([-1.0, 0.5], [1.0, 2.0]))
boundedMixture, boundedDiagnostics = boundedFactory.buildAsMixture(outOfBoxSample)
assert boundedDiagnostics.getFeasible()
boundedParameter = boundedMixture.getDistributionCollection()[0].getMarginal(0).getParameter()
assert -1.0 <= boundedParameter[0] <= 1.0, boundedParameter
assert 0.5 <= boundedParameter[1] <= 2.0, boundedParameter

# A block which has free parameters and no optimization box is a configuration
# error: no failure policy can fit it, so it is reported as such instead of
# being absorbed by REVERT and turned into the initializer of the cell.
noBoxFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
noBoxFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
noBoxFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
noBoxFactory.setUserPartition(ot.Indices([0] * componentSize + [1] * componentSize))
noBoxFactory.setAlgorithms([otexp.MixtureFactory.EM])
noBoxFactory.setMaximumIterations([5])
noBoxFactory.setEpsilons([1.0e-3])
noBoxFactory.setOptimizerFailurePolicy(otexp.MixtureFactory.REVERT)
with ott.assert_raises(TypeError):
    try:
        noBoxFactory.buildAsMixture(twoComponentSample)
    except TypeError as error:
        assert "box" in str(error), error
        raise

# A CEM stage whose MAP labels collapse on one component is a size failure of
# the state, not an optimizer failure: the REVERT policy must not restore the
# soft masses and report the hard assignment as a feasible fit.
collapseSample = ot.Sample(
    [[0.0, 0.0], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0],
     [0.0, 0.0], [1.0, 1.0], [0.0, 0.0], [1.0, 1.0]]
)
collapseFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
collapseFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
collapseFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
collapseFactory.setUserPartition(ot.Indices([0] * 4 + [1] * 4))
collapseFactory.setAlgorithms([otexp.MixtureFactory.CEM])
collapseFactory.setMaximumIterations([20])
collapseFactory.setEpsilons([1.0e-6])
collapseFactory.setOptimizerFailurePolicy(otexp.MixtureFactory.REVERT)
collapseFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
with ott.assert_raises(RuntimeError):
    try:
        collapseFactory.buildAsMixture(collapseSample)
    except RuntimeError as error:
        assert "derived minimum" in str(error), error
        raise

# A size failure in one start does not discard the cell: with the same sample
# and a random initialization, a start can collapse a component to no mass
# after an earlier start has already fitted it. The fit keeps the best state of
# the successful starts instead of ending on the first failed attempt.
mixedFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
mixedFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
mixedFactory.setInitialization(otexp.MixtureFactory.RANDOM)
mixedFactory.setRandomSeed(0)
mixedFactory.setNbTry(5)
mixedFactory.setAlgorithms([otexp.MixtureFactory.CEM])
mixedFactory.setMaximumIterations([3])
mixedFactory.setEpsilons([1.0e-3])
mixedFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
mixedMixture, mixedDiagnostics = mixedFactory.buildAsMixture(collapseSample)
assert mixedDiagnostics.getFeasible()
assert len(mixedMixture.getDistributionCollection()) == 2

# The same starts with equal proportions: a component left without mass is
# detected from the responsibility mass, not from the weight, which equal
# proportions fix to 1/K and which is therefore positive even for a component
# the data abandoned. The cells must come out feasible with the constrained
# weights, as they do with the estimated ones.
equalMixedFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
equalMixedFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
equalMixedFactory.setProportions(otexp.MixtureFactory.EQUAL_PROPORTIONS)
equalMixedFactory.setInitialization(otexp.MixtureFactory.RANDOM)
equalMixedFactory.setRandomSeed(0)
equalMixedFactory.setNbTry(5)
equalMixedFactory.setAlgorithms([otexp.MixtureFactory.CEM])
equalMixedFactory.setMaximumIterations([3])
equalMixedFactory.setEpsilons([1.0e-3])
equalMixedFactory.setMarginalOptimizationBounds(
    ot.Interval([-5.0, 0.05], [5.0, 5.0])
)
equalMixedMixture, equalMixedDiagnostics = equalMixedFactory.buildAsMixture(
    collapseSample
)
assert equalMixedDiagnostics.getFeasible()
assert len(equalMixedMixture.getDistributionCollection()) == 2
ott.assert_almost_equal(
    equalMixedMixture.getWeights(), ot.Point([0.5, 0.5]), 1.0e-12, 1.0e-12
)

# Every component needs at least q_m + 2 observations, q_m = 2 for the Normal
# marginal, so a candidate whose components cannot reach that bound is
# infeasible before the responsibility workspace is allocated, and the
# diagnostic says so. The bound is a necessary condition, not the exact one:
# the copula part is still checked once the candidates are fitted.
tooManyFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [50]
)
tooManyFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
tooManyFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
tooManySample = ot.Normal(2).getSample(10)
with ott.assert_raises(RuntimeError):
    try:
        tooManyFactory.buildAsMixture(tooManySample)
    except RuntimeError as error:
        assert "each component needs at least 4 observations" in str(error), error
        raise

# A candidate whose weight would be pruned by the Mixture constructor is not
# published: the returned mixture would have one atom less than the
# responsibilities and labels of the diagnostics, so the candidate is
# infeasible with the pruning threshold as its reason. The 5/35 split gives the
# weights 0.125 and 0.875, and Mixture-SmallWeight is raised to 0.2 so that
# 0.125 < 0.2 * 0.875. The same fit with the default threshold keeps both atoms.
pruningSample = ot.Sample(0, 2)
for i in range(5):
    pruningSample.add([-5.0 + 0.1 * i, -5.0 + 0.1 * i])
for i in range(35):
    pruningSample.add([5.0 + 0.01 * i, 5.0 + 0.01 * i])
pruningFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
pruningFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
pruningFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
pruningFactory.setUserPartition(ot.Indices([0] * 5 + [1] * 35))
pruningFactory.setAlgorithms([otexp.MixtureFactory.EM])
pruningFactory.setMaximumIterations([10])
pruningFactory.setEpsilons([1.0e-6])
pruningFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
pruningMixture, pruningDiagnostics = pruningFactory.buildAsMixture(pruningSample)
assert pruningDiagnostics.getFeasible()
assert len(pruningMixture.getDistributionCollection()) == 2
previousSmallWeight = ot.ResourceMap.GetAsScalar("Mixture-SmallWeight")
ot.ResourceMap.SetAsScalar("Mixture-SmallWeight", 0.2)
try:
    with ott.assert_raises(RuntimeError):
        try:
            pruningFactory.buildAsMixture(pruningSample)
        except RuntimeError as error:
            assert "pruning threshold" in str(error), error
            raise
finally:
    ot.ResourceMap.SetAsScalar("Mixture-SmallWeight", previousSmallWeight)

# A copula which its family cannot estimate on the pseudo-data makes the
# candidate infeasible instead of aborting the grid: the two columns are
# perfectly concordant, so the Clayton family rejects a Kendall tau of one,
# while the independent cell remains feasible.
concordantSample = ot.Sample(
    [[0.0, 0.0], [1.0, 1.0], [2.0, 2.0], [3.0, 3.0]]
)
copulaFailureFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.ClaytonCopulaFactory(), [1]
)
copulaFailureFactory.setModelTypes(
    [otexp.MixtureFactory.INDEPENDENT, otexp.MixtureFactory.COMMON]
)
copulaFailureFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
copulaFailureFactory.setUserPartition(ot.Indices([0] * 4))
copulaFailureFactory.setKeepCandidates(True)
copulaFailureFactory.setMarginalOptimizationBounds(
    ot.Interval([-5.0, 0.05], [5.0, 5.0])
)
copulaFailureFactory.setCopulaOptimizationBounds(ot.Interval([0.01], [10.0]))
copulaFailureMixture, copulaFailureDiagnostics = copulaFailureFactory.buildAsMixture(
    concordantSample
)
assert copulaFailureDiagnostics.getFeasible()
assert copulaFailureDiagnostics.getModelType() == otexp.MixtureFactory.INDEPENDENT
copulaFailureCandidates = copulaFailureDiagnostics.getCandidates()
commonCandidate = [
    candidate
    for candidate in copulaFailureCandidates
    if candidate.getModelType() == otexp.MixtureFactory.COMMON
][0]
assert not commonCandidate.getFeasible()
assert "copula family" in commonCandidate.getDiagnostic()

# A projection of the initial copula which its family rejects makes the
# candidate infeasible instead of aborting the grid: the third correlation is
# clamped to zero and the resulting matrix is not positive definite, while the
# independent cell remains feasible.
projectionSample = ot.Sample(
    [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 1.0],
        [2.0, 3.0, 2.0],
        [3.0, 2.0, 3.0],
        [4.0, 4.0, 5.0],
        [5.0, 5.0, 4.0],
        [6.0, 6.0, 6.0],
        [7.0, 7.0, 7.0],
    ]
)
projectionFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
projectionFactory.setModelTypes(
    [otexp.MixtureFactory.INDEPENDENT, otexp.MixtureFactory.COMMON]
)
projectionFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
projectionFactory.setUserPartition(ot.Indices([0] * 8))
projectionFactory.setKeepCandidates(True)
projectionFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
projectionFactory.setCopulaOptimizationBounds(
    ot.Interval([0.5, 0.5, -0.5], [0.99, 0.99, 0.0])
)
projectionMixture, projectionDiagnostics = projectionFactory.buildAsMixture(
    projectionSample
)
assert projectionDiagnostics.getFeasible()
assert projectionDiagnostics.getModelType() == otexp.MixtureFactory.INDEPENDENT
projectionCandidates = projectionDiagnostics.getCandidates()
projectedCandidate = [
    candidate
    for candidate in projectionCandidates
    if candidate.getModelType() == otexp.MixtureFactory.COMMON
][0]
assert not projectedCandidate.getFeasible()
assert "projection" in projectedCandidate.getDiagnostic()

# The marginal part of the size bound is checked before the pooled copula fit,
# so an undersized user partition stays a configuration error even when the
# copula family rejects the pseudo-data first: three observations cannot hold a
# bivariate Normal component, whose derived bound is four, and the perfectly
# concordant columns would also make Clayton reject them.
overlapFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.ClaytonCopulaFactory(), [1]
)
overlapFactory.setModelTypes([otexp.MixtureFactory.COMMON])
overlapFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
overlapFactory.setUserPartition(ot.Indices([0] * 3))
overlapFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
overlapFactory.setCopulaOptimizationBounds(ot.Interval([0.01], [10.0]))
with ott.assert_raises(TypeError):
    try:
        overlapFactory.buildAsMixture(
            ot.Sample([[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]])
        )
    except TypeError as error:
        assert "derived minimum" in str(error), error
        raise

# A copula family which does not exist in the dimension of the sample is a
# configuration error, not a property of the data: Clayton only builds
# bivariate copulas, so the COMMON cell cannot be reported as infeasible while
# the independent cell is fitted.
dimensionFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.ClaytonCopulaFactory(), [1]
)
dimensionFactory.setModelTypes(
    [otexp.MixtureFactory.INDEPENDENT, otexp.MixtureFactory.COMMON]
)
dimensionFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
dimensionFactory.setUserPartition(ot.Indices([0] * 6))
dimensionFactory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
dimensionFactory.setCopulaOptimizationBounds(ot.Interval([0.01], [10.0]))
with ott.assert_raises(TypeError):
    try:
        dimensionFactory.buildAsMixture(ot.Normal(3).getSample(6))
    except TypeError as error:
        assert "dimension" in str(error), error
        raise

# A user partition is validated before the universal size guard skips the
# cell: three Normal components of dimension 2 need four observations each,
# which twelve observations exceed, and the well formed partition is reported
# as undersized instead of leaving the grid empty.
oversizedFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [3]
)
oversizedFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
oversizedFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
oversizedFactory.setUserPartition(ot.Indices([0] * 4))
with ott.assert_raises(TypeError):
    try:
        oversizedFactory.buildAsMixture(ot.Normal(2).getSample(4))
    except TypeError as error:
        assert "derived minimum of 4 observations" in str(error), error
        raise

# The pooled copula is fitted for the COMMON structure only: the FREE structure
# fits the copula of each component on its own pseudo-data. The pooled scores of
# these two groups have a negative Kendall tau, which Gumbel rejects, while each
# component has a tau of 1/3, so the FREE cell used to be discarded before its
# two component copulas could be fitted.
freeSample = ot.Sample(
    [
        [0.0, 10.0],
        [10.0, 7.0],
        [7.0, 3.0],
        [13.0, 14.0],
        [107.0, 113.0],
        [115.0, 110.0],
        [104.0, 109.0],
        [105.0, 111.0],
    ]
)
freeFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.GumbelCopulaFactory(), [2]
)
freeFactory.setModelTypes([otexp.MixtureFactory.FREE])
freeFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
freeFactory.setUserPartition(ot.Indices([0] * 4 + [1] * 4))
freeFactory.setMarginalOptimizationBounds(
    ot.Interval([-500.0, 0.05], [500.0, 50.0])
)
freeFactory.setCopulaOptimizationBounds(ot.Interval([1.0], [10.0]))
freeFactory.setAlgorithms([otexp.MixtureFactory.EM])
freeFactory.setMaximumIterations([1])
freeFactory.setEpsilons([1.0e-3])
freeMixture, freeDiagnostics = freeFactory.buildAsMixture(freeSample)
assert freeDiagnostics.getFeasible()
assert freeDiagnostics.getModelType() == otexp.MixtureFactory.FREE
freeCopulaParameters = [
    atom.getCopula().getParameter()[0]
    for atom in freeMixture.getDistributionCollection()
]
assert min(freeCopulaParameters) >= 1.0, freeCopulaParameters
assert max(freeCopulaParameters) > 1.0, freeCopulaParameters

# A one dimensional sample is supported. Its copula is the identity, so the
# dependence structure has nothing to model: every candidate is optimized as the
# INDEPENDENT structure, the returned atoms are the univariate marginals
# themselves, and the copula family is never asked for a copula of dimension one.
# The two modes are drawn separately and concatenated, so that the user
# partition below describes the true clusters: a shuffled sample would make the
# first half of the labels a mixture of both modes
ot.RandomGenerator.SetSeed(2024)
bimodalSample = ot.Normal(-3.0, 1.0).getSample(100)
for row in ot.Normal(3.0, 1.0).getSample(100):
    bimodalSample.add(row)
univariateForcedFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
# The Normal copula family only builds copulas of dimension two or more, so a
# 1D candidate which kept the requested structure could not be fitted at all
univariateForcedFactory.setModelTypes([otexp.MixtureFactory.COMMON])
univariateForcedFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
univariateForcedFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
univariateForcedFactory.setAlgorithms([otexp.MixtureFactory.EM])
univariateForcedFactory.setMaximumIterations([100])
univariateForcedFactory.setEpsilons([1.0e-6])
univariateForcedFactory.setMarginalOptimizationBounds(
    ot.Interval([-10.0, 0.05], [10.0, 5.0])
)
univariateMixture, univariateDiagnostics = univariateForcedFactory.buildAsMixture(
    bimodalSample
)
assert univariateMixture.getDimension() == 1
assert univariateDiagnostics.getFeasible()
# The requested structure is reported as is, and the effective one as fitted
assert univariateDiagnostics.getModelType() == otexp.MixtureFactory.COMMON
assert (
    univariateDiagnostics.getEffectiveModelType() == otexp.MixtureFactory.INDEPENDENT
)
assert len(univariateMixture.getDistributionCollection()) == 2
# A component of a one dimensional mixture is its marginal: no joint
# distribution wrapping an identity copula is inserted
for atom in univariateMixture.getDistributionCollection():
    assert atom.getDimension() == 1
    assert atom.getImplementation().getClassName() == "Normal", atom
# The two modes are recovered
univariateMeans = sorted(
    atom.getParameter()[0] for atom in univariateMixture.getDistributionCollection()
)
assert abs(univariateMeans[0] + 3.0) < 0.5, univariateMeans
assert abs(univariateMeans[1] - 3.0) < 0.5, univariateMeans
assert univariateDiagnostics.getLabels().getSize() == bimodalSample.getSize()
assert set(univariateDiagnostics.getLabels()) == {0, 1}
assert univariateDiagnostics.getResponsibilities().getDimension() == 2

# The chain of the three algorithms and a grid of numbers of components also run
# on a one dimensional sample, with the requested structures forced to
# INDEPENDENT
univariateGridFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2, 3]
)
univariateGridFactory.setModelTypes(
    [otexp.MixtureFactory.COMMON, otexp.MixtureFactory.FREE]
)
univariateGridFactory.setAlgorithms(
    [otexp.MixtureFactory.CEM, otexp.MixtureFactory.SEM, otexp.MixtureFactory.EM]
)
univariateGridFactory.setMaximumIterations([20, 10, 100])
univariateGridFactory.setEpsilons([1.0e-4, 0.0, 1.0e-6])
univariateGridFactory.setMaximumIterationsInInit(10)
univariateGridFactory.setMaximumIterationsInInitSem(50)
univariateGridFactory.setMarginalOptimizationBounds(
    ot.Interval([-10.0, 0.05], [10.0, 5.0])
)
univariateGridFactory.setKeepCandidates(True)
univariateGridMixture, univariateGridDiagnostics = (
    univariateGridFactory.buildAsMixture(bimodalSample)
)
assert univariateGridDiagnostics.getFeasible()
assert univariateGridMixture.getDimension() == 1
assert 1 <= len(univariateGridMixture.getDistributionCollection()) <= 3
for candidate in univariateGridDiagnostics.getCandidates():
    if candidate.getFeasible():
        assert (
            candidate.getEffectiveModelType() == otexp.MixtureFactory.INDEPENDENT
        ), candidate

# The entropy is the total over the observations and the components of the
# responsibility times its logarithm, the completed log-likelihood is the log
# likelihood of the observations assigned to their MAP component, and the
# entropy form of the ICL is BIC plus twice the entropy divided by the sample
# size. The completed log-likelihood and the observed one differ by the sum of
# the logarithms of the largest responsibilities, which is exact and gives the
# identity a test which does not restate the implementation.
univariateSize = bimodalSample.getSize()
univariateResponsibilities = univariateDiagnostics.getResponsibilities()
univariateEntropy = 0.0
univariateLogLargest = 0.0
for row in univariateResponsibilities:
    largest = max(row)
    assert largest > 0.0
    univariateLogLargest += math.log(largest)
    for responsibility in row:
        if responsibility > 0.0:
            univariateEntropy -= responsibility * math.log(responsibility)
ott.assert_almost_equal(
    univariateDiagnostics.getEntropy(), univariateEntropy, 1.0e-9, 1.0e-12
)
assert univariateDiagnostics.getCompletedLogLikelihood() <= (
    univariateDiagnostics.getLogLikelihood()
)
ott.assert_almost_equal(
    univariateDiagnostics.getCompletedLogLikelihood(),
    univariateDiagnostics.getLogLikelihood() + univariateLogLargest,
    1.0e-9,
    1.0e-9,
)
# The ICL is built from the same entropy, so the two cannot disagree
ott.assert_almost_equal(
    univariateDiagnostics.getICL(),
    univariateDiagnostics.getBIC()
    + 2.0 * univariateDiagnostics.getEntropy() / univariateSize,
    1.0e-12,
    1.0e-12,
)
# The completed log-likelihood is also the log-likelihood of the observations
# assigned to their MAP component, read on the returned mixture and labels: this
# is the definition, independently of how the engine accumulates it
ott.assert_almost_equal(
    univariateDiagnostics.getCompletedLogLikelihood(),
    classificationLogLikelihood(
        univariateMixture, univariateDiagnostics, bimodalSample
    ),
    1.0e-9,
    1.0e-9,
)

# A CEM stage ends with hard responsibilities: zero entropy, ICL equal to BIC,
# and a completed log-likelihood which stays the classification log-likelihood
# of the labels, so it remains below the observed one: the classification
# orders the observations, it does not make their posterior degenerate
hardFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
hardFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
hardFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
hardFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
hardFactory.setAlgorithms([otexp.MixtureFactory.CEM])
hardFactory.setMaximumIterations([50])
hardFactory.setEpsilons([1.0e-6])
hardFactory.setMarginalOptimizationBounds(ot.Interval([-10.0, 0.05], [10.0, 5.0]))
hardMixture, hardDiagnostics = hardFactory.buildAsMixture(bimodalSample)
assert hardDiagnostics.getFeasible()
ott.assert_almost_equal(hardDiagnostics.getEntropy(), 0.0, 0.0, 0.0)
assert hardDiagnostics.getCompletedLogLikelihood() <= (
    hardDiagnostics.getLogLikelihood()
)
ott.assert_almost_equal(
    hardDiagnostics.getCompletedLogLikelihood(),
    classificationLogLikelihood(hardMixture, hardDiagnostics, bimodalSample),
    1.0e-9,
    1.0e-9,
)
ott.assert_almost_equal(
    hardDiagnostics.getICL(), hardDiagnostics.getBIC(), 1.0e-12, 1.0e-12
)

# Equal proportions fix every weight to 1/K and remove the weight term from the
# parameter count: the two component model has 4 parameters for a one
# dimensional Normal marginal instead of 5
equalFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
equalFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
equalFactory.setProportions(otexp.MixtureFactory.EQUAL_PROPORTIONS)
equalFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
equalFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
equalFactory.setAlgorithms([otexp.MixtureFactory.EM])
equalFactory.setMaximumIterations([100])
equalFactory.setEpsilons([1.0e-6])
equalFactory.setMarginalOptimizationBounds(ot.Interval([-10.0, 0.05], [10.0, 5.0]))
equalMixture, equalDiagnostics = equalFactory.buildAsMixture(bimodalSample)
assert equalDiagnostics.getFeasible()
ott.assert_almost_equal(
    equalMixture.getWeights(), ot.Point([0.5, 0.5]), 1.0e-12, 1.0e-12
)
equalMeans = sorted(
    atom.getParameter()[0] for atom in equalMixture.getDistributionCollection()
)
assert abs(equalMeans[0] + 3.0) < 0.5, equalMeans
assert abs(equalMeans[1] - 3.0) < 0.5, equalMeans
equalSize = bimodalSample.getSize()
equalParameterCount = 2 * 2
ott.assert_almost_equal(
    equalDiagnostics.getBIC(),
    (-2.0 * equalDiagnostics.getLogLikelihood()
     + equalParameterCount * math.log(equalSize)) / equalSize,
    1.0e-9,
    1.0e-12,
)
# The free proportions fit has one more parameter for the same components: the
# two weights are estimated instead of being fixed, which is one free parameter
freeProportionFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
freeProportionFactory.setModelTypes([otexp.MixtureFactory.INDEPENDENT])
freeProportionFactory.setProportions(otexp.MixtureFactory.FREE_PROPORTIONS)
freeProportionFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
freeProportionFactory.setUserPartition(ot.Indices([0] * 100 + [1] * 100))
freeProportionFactory.setAlgorithms([otexp.MixtureFactory.EM])
freeProportionFactory.setMaximumIterations([100])
freeProportionFactory.setEpsilons([1.0e-6])
freeProportionFactory.setMarginalOptimizationBounds(
    ot.Interval([-10.0, 0.05], [10.0, 5.0])
)
freeProportionsMixture, freeProportionsDiagnostics = (
    freeProportionFactory.buildAsMixture(bimodalSample)
)
freeProportionsParameterCount = 1 + 2 * 2
ott.assert_almost_equal(
    freeProportionsDiagnostics.getBIC(),
    (-2.0 * freeProportionsDiagnostics.getLogLikelihood()
     + freeProportionsParameterCount * math.log(equalSize)) / equalSize,
    1.0e-9,
    1.0e-12,
)
assert len(freeProportionsMixture.getDistributionCollection()) == 2
# The weights of the balanced sample are close to the equal ones, so the two
# fits score the same density and only the penalty differs: the equal model has
# one parameter less, hence the smaller BIC
assert (
    abs(freeProportionsDiagnostics.getLogLikelihood()
        - equalDiagnostics.getLogLikelihood()) < 1.0e-6
)
assert equalDiagnostics.getBIC() < freeProportionsDiagnostics.getBIC()

# The weight term of the parameter count is the only term the proportions
# change: the marginal and copula terms are the same in both settings, which the
# BIC of every feasible cell of the two grids below checks, a copula parameter
# per component included
for proportions, weightTerm in [
    (otexp.MixtureFactory.EQUAL_PROPORTIONS, 0),
    (otexp.MixtureFactory.FREE_PROPORTIONS, 1),
]:
    countedFactory = otexp.MixtureFactory(
        ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2, 3]
    )
    countedFactory.setModelTypes([otexp.MixtureFactory.FREE])
    countedFactory.setProportions(proportions)
    countedFactory.setAlgorithms([otexp.MixtureFactory.EM])
    countedFactory.setMaximumIterations([30])
    countedFactory.setEpsilons([1.0e-5])
    countedFactory.setMarginalOptimizationBounds(
        ot.Interval([-5.0, 0.05], [5.0, 5.0])
    )
    countedFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
    countedFactory.setKeepCandidates(True)
    _, countedDiagnostics = countedFactory.buildAsMixture(gaussianSample)
    countedComponents = set()
    for candidate in countedDiagnostics.getCandidates():
        if not candidate.getFeasible():
            continue
        nbComponents = candidate.getResponsibilities().getDimension()
        countedComponents.add(nbComponents)
        # One correlation per component for FREE, one marginal pair per
        # component, and the weight term of the proportions
        parameterCount = (
            weightTerm * max(nbComponents - 1, 0) + 4 * nbComponents + nbComponents
        )
        ott.assert_almost_equal(
            candidate.getBIC(),
            (-2.0 * candidate.getLogLikelihood()
             + parameterCount * math.log(gaussianSample.getSize()))
            / gaussianSample.getSize(),
            1.0e-9,
            1.0e-12,
        )
    assert len(countedComponents) >= 2, countedComponents

# An unbalanced sample is misspecified by the equal proportions, which still
# recover the two modes: the weights are the constrained ones, not the observed
# proportions
unbalancedSample = ot.Normal(-3.0, 1.0).getSample(40)
for row in ot.Normal(3.0, 1.0).getSample(160):
    unbalancedSample.add(row)
equalFactory.setUserPartition(ot.Indices([0] * 40 + [1] * 160))
unbalancedEqualMixture, unbalancedEqualDiagnostics = (
    equalFactory.buildAsMixture(unbalancedSample)
)
assert unbalancedEqualDiagnostics.getFeasible()
ott.assert_almost_equal(
    unbalancedEqualMixture.getWeights(), ot.Point([0.5, 0.5]), 1.0e-12, 1.0e-12
)
unbalancedMeans = sorted(
    atom.getParameter()[0]
    for atom in unbalancedEqualMixture.getDistributionCollection()
)
assert abs(unbalancedMeans[0] + 3.0) < 1.0, unbalancedMeans
assert abs(unbalancedMeans[1] - 3.0) < 1.0, unbalancedMeans

# The partition helper keeps the signature of the otmixmod one: one sample per
# cluster, in the order of the data, and empty clusters are kept
partitionData = ot.Sample([[0.0, 1.0], [2.0, 3.0], [4.0, 5.0], [6.0, 7.0]])
partitionLabels = ot.Indices([0, 1, 0, 1])
clusters = otexp.MixtureFactory.BuildClusters(partitionData, partitionLabels, 2)
assert len(clusters) == 2
assert clusters[0] == ot.Sample([[0.0, 1.0], [4.0, 5.0]]), clusters[0]
assert clusters[1] == ot.Sample([[2.0, 3.0], [6.0, 7.0]]), clusters[1]
emptyClusters = otexp.MixtureFactory.BuildClusters(partitionData, ot.Indices([0, 0, 2, 2]), 3)
assert len(emptyClusters) == 3
assert emptyClusters[0].getSize() == 2
assert emptyClusters[1].getSize() == 0
assert emptyClusters[1].getDimension() == 2
assert emptyClusters[2].getSize() == 2
with ott.assert_raises(Exception):
    otexp.MixtureFactory.BuildClusters(partitionData, ot.Indices([0, 1]), 2)
with ott.assert_raises(Exception):
    otexp.MixtureFactory.BuildClusters(partitionData, partitionLabels, 0)
with ott.assert_raises(Exception):
    otexp.MixtureFactory.BuildClusters(partitionData, ot.Indices([0, 1, 2, 0]), 2)

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    factory.setNbClusters([2, 3, 4])
    factory.setCriterion(otexp.MixtureFactory.NEC)
    factory.setProportions(otexp.MixtureFactory.EQUAL_PROPORTIONS)
    factory.setRandomSeed(42)
    factory.setKeepCandidates(True)
    factory.setUserPartition(ot.Indices([0, 1, 0, 1]))
    factory.setMarginalOptimizationBounds(ot.Interval([-10.0, 0.05], [10.0, 5.0]))
    factory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
    fileName = "t_MixtureFactory_std.xml"
    study = ot.Study(fileName)
    study.add("factory", factory)
    study.save()
    study2 = ot.Study(fileName)
    study2.load()
    loaded = otexp.MixtureFactory()
    study2.fillObject("factory", loaded)
    assert loaded.getNbClusters() == ot.Indices([2, 3, 4])
    assert loaded.getCriterion() == otexp.MixtureFactory.NEC
    assert loaded.getProportions() == otexp.MixtureFactory.EQUAL_PROPORTIONS
    assert loaded.getRandomSeed() == 42
    assert loaded.getKeepCandidates()
    assert loaded.getUserPartition() == ot.Indices([0, 1, 0, 1])
    assert loaded.getMarginalOptimizationBounds() == ot.Interval([-10.0, 0.05], [10.0, 5.0])
    assert loaded.getCopulaOptimizationBounds() == ot.Interval([-0.95], [0.95])
    assert str(loaded.getMarginalFactory()) == "ExponentialFactory"
    assert str(loaded.getCopulaFactory()) == "NormalCopulaFactory"
    os.remove(fileName)

# The default criterion, initialization, proportions, M-step mode and failure
# policy are read from the ResourceMap at the construction of the factory, so a
# caller can change the default of every factory of a script. The ResourceMap
# key declares its allowed values, so a misspelled name is rejected when it is
# written, before any factory reads it.
ot.ResourceMap.SetAsString("MixtureFactory-DefaultCriterion", "ICL")
assert otexp.MixtureFactory().getCriterion() == otexp.MixtureFactory.ICL
ot.ResourceMap.SetAsString("MixtureFactory-DefaultCriterion", "NEC")
assert otexp.MixtureFactory().getCriterion() == otexp.MixtureFactory.NEC
with ott.assert_raises(Exception):
    ot.ResourceMap.SetAsString("MixtureFactory-DefaultCriterion", "AIC")
ot.ResourceMap.SetAsString("MixtureFactory-DefaultCriterion", "BIC")
assert otexp.MixtureFactory().getCriterion() == otexp.MixtureFactory.BIC
for initializationName, initialization in (
    ("RANDOM", otexp.MixtureFactory.RANDOM),
    ("SEM_INIT", otexp.MixtureFactory.SEM_INIT),
    ("CEM_INIT", otexp.MixtureFactory.CEM_INIT),
    ("USER_PARTITION", otexp.MixtureFactory.USER_PARTITION),
):
    ot.ResourceMap.SetAsString("MixtureFactory-DefaultInitialization", initializationName)
    assert otexp.MixtureFactory().getInitialization() == initialization
with ott.assert_raises(Exception):
    ot.ResourceMap.SetAsString("MixtureFactory-DefaultInitialization", "KMEANS")
ot.ResourceMap.SetAsString("MixtureFactory-DefaultInitialization", "SMALL_EM")
for proportionsName, proportions in (
    ("EQUAL", otexp.MixtureFactory.EQUAL_PROPORTIONS),
    ("FREE", otexp.MixtureFactory.FREE_PROPORTIONS),
):
    ot.ResourceMap.SetAsString("MixtureFactory-DefaultProportions", proportionsName)
    assert otexp.MixtureFactory().getProportions() == proportions
with ott.assert_raises(Exception):
    ot.ResourceMap.SetAsString("MixtureFactory-DefaultProportions", "UNIFORM")
for modeName, mode in (
    ("FAST", otexp.MixtureFactory.FAST),
    ("TIGHT", otexp.MixtureFactory.TIGHT),
):
    ot.ResourceMap.SetAsString("MixtureFactory-MStepMode", modeName)
    assert otexp.MixtureFactory().getMStepMode() == mode
with ott.assert_raises(Exception):
    ot.ResourceMap.SetAsString("MixtureFactory-MStepMode", "LOOSE")
for policyName, policy in (
    ("REVERT", otexp.MixtureFactory.REVERT),
    ("THROW", otexp.MixtureFactory.THROW),
):
    ot.ResourceMap.SetAsString("MixtureFactory-OptimizerFailurePolicy", policyName)
    assert otexp.MixtureFactory().getOptimizerFailurePolicy() == policy
with ott.assert_raises(Exception):
    ot.ResourceMap.SetAsString("MixtureFactory-OptimizerFailurePolicy", "IGNORE")

# The textual description carries the whole configuration of the factory
description = repr(otexp.MixtureFactory())
assert "marginalFactory=" in description, description
assert "keepCandidates=" in description, description
assert "randomSeed=" in description, description

# A two dimensional sample used by the checks below
twoDimensionalSample = ot.Normal(2).getSample(120)

# buildEstimator() returns the selected mixture, with a placeholder parameter
# distribution: a mixture has no finite dimensional asymptotic parameter
# distribution, so the default constructed distribution is what the result
# carries. The log-likelihood of the fit is published by the diagnostics, not by
# the base result the binding returns.
estimatorFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2]
)
estimatorFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
estimatorFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
estimatorFactory.setRandomSeed(0)
estimatorResult = estimatorFactory.buildEstimator(twoDimensionalSample)
fittedDistribution = estimatorResult.getDistribution()
assert fittedDistribution.getImplementation().getClassName() == "Mixture"
assert fittedDistribution.getDimension() == 2
assert estimatorResult.getParameterDistribution().getDimension() == 1

# A marginal box whose dimension is not the parameter dimension of the family is
# a configuration error: the M-step cannot normalize the box of a family whose
# parameter vector has another length
wrongBoxFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
wrongBoxFactory.setMarginalOptimizationBounds(ot.Interval([-1.0], [1.0]))
wrongBoxFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
with ott.assert_raises(Exception):
    wrongBoxFactory.build(twoDimensionalSample)

# A discrete marginal family cannot feed the copula: the uniform scores of a
# discrete distribution are not continuous, so the family is rejected with a
# message which names the family
discreteFactory = otexp.MixtureFactory(
    ot.PoissonFactory(), ot.NormalCopulaFactory(), [1]
)
discreteFactory.setMarginalOptimizationBounds(ot.Interval([0.01], [10.0]))
discreteFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
countsSample = ot.JointDistribution(
    [ot.Poisson(3.0), ot.Poisson(5.0)]
).getSample(120)
with ott.assert_raises(Exception):
    discreteFactory.build(countsSample)

# A user partition with a label outside of the range of the candidate is
# rejected before the partition is fitted
labelRangeFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
labelRangeFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
labelRangeFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
labelRangeFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
labelRangeFactory.setUserPartition(ot.Indices([0, 1, 2] * 40))
with ott.assert_raises(Exception):
    labelRangeFactory.build(twoDimensionalSample)

# A copula family without parameter is fitted as the independent structure: the
# rule is reported by a warning and the effective structure of the diagnostics,
# while the requested one is kept as asked
degenerateFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.IndependentCopulaFactory(), [1]
)
degenerateFactory.setModelTypes([otexp.MixtureFactory.COMMON])
degenerateFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
degenerateFactory.setCopulaOptimizationBounds(ot.Interval())
degenerateMixture, degenerateDiagnostics = degenerateFactory.buildAsMixture(
    twoDimensionalSample
)
assert degenerateDiagnostics.getModelType() == otexp.MixtureFactory.COMMON
assert degenerateDiagnostics.getEffectiveModelType() == otexp.MixtureFactory.INDEPENDENT
assert degenerateMixture.getDistributionCollection()[0].hasIndependentCopula()

# The configuration values which the ResourceMap owns are validated where they
# are used: the clamp of the uniform scores keeps the scores inside the open unit
# cube, and a clamp which would collapse the cube onto its boundary is a
# configuration error reported by the fit
clampFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
clampFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
clampFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
ot.ResourceMap.SetAsScalar("MixtureFactory-UniformScoreClamp", 0.6)
with ott.assert_raises(TypeError):
    clampFactory.build(twoDimensionalSample)
ot.ResourceMap.SetAsScalar("MixtureFactory-UniformScoreClamp", 1.0e-12)

# The FAST mode reads its own inner budget, and a budget of zero calls cannot
# optimize a block: the fit reports the configuration error instead of letting
# the solver return the starting point silently
fastBudgetFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
fastBudgetFactory.setMStepMode(otexp.MixtureFactory.FAST)
fastBudgetFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
fastBudgetFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-FastInnerMaximumCallsNumber", 0)
with ott.assert_raises(TypeError):
    fastBudgetFactory.build(twoDimensionalSample)
ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-FastInnerMaximumCallsNumber", 50)

# The default grid of numbers of components must not be empty, otherwise the
# factory has no candidate to fit
ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumNbClusters", 0)
with ott.assert_raises(TypeError):
    otexp.MixtureFactory()
ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumNbClusters", 10)

# A user partition whose length is not the sample size is a configuration error
# of the factory, not a property of the data
sizeFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
sizeFactory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
sizeFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
sizeFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
sizeFactory.setUserPartition(ot.Indices([0, 1]))
with ott.assert_raises(TypeError):
    sizeFactory.build(twoDimensionalSample)

# The ResourceMap owns the defaults of a new factory: every key read at
# construction is overridden here and the documented default is restored in
# the finally block
try:
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterations", 37)
    ot.ResourceMap.SetAsScalar("MixtureFactory-DefaultEpsilon", 2.0e-3)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultNbTry", 3)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultNbTryInInit", 4)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInit", 7)
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-DefaultMaximumIterationsInInitSem", 15
    )
    ot.ResourceMap.SetAsScalar("MixtureFactory-DefaultEpsilonInInit", 4.0e-3)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-MaximumReinitializations", 5)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-MaximumPartitionDraws", 8)
    resourceFactory = otexp.MixtureFactory()
    assert resourceFactory.getMaximumIterations() == ot.Indices([37])
    ott.assert_almost_equal(resourceFactory.getEpsilons(), ot.Point([2.0e-3]))
    assert resourceFactory.getNbTry() == 3
    assert resourceFactory.getNbTryInInit() == 4
    assert resourceFactory.getMaximumIterationsInInit() == 7
    assert resourceFactory.getMaximumIterationsInInitSem() == 15
    ott.assert_almost_equal(resourceFactory.getEpsilonInInit(), 4.0e-3)
    assert resourceFactory.getMaximumReinitializations() == 5
    assert resourceFactory.getMaximumPartitionDraws() == 8
finally:
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterations", 200)
    ot.ResourceMap.SetAsScalar("MixtureFactory-DefaultEpsilon", 1.0e-3)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultNbTry", 1)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultNbTryInInit", 10)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInit", 5)
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-DefaultMaximumIterationsInInitSem", 100
    )
    ot.ResourceMap.SetAsScalar("MixtureFactory-DefaultEpsilonInInit", 1.0e-3)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-MaximumReinitializations", 10)
    ot.ResourceMap.SetAsUnsignedInteger("MixtureFactory-MaximumPartitionDraws", 10)

# The inner budgets of the M-step blocks and the monotonicity tolerance are
# read where they are used: a valid override is accepted by a one-component
# fit, and a zero budget or tolerance is reported as a configuration error
innerFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [1]
)
innerFactory.setMarginalOptimizationBounds(ot.Interval([-6.0, 0.05], [6.0, 6.0]))
innerFactory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
innerFactory.setMaximumIterations([5])
try:
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-TightInnerMaximumCallsNumber", 50
    )
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-TightInnerMaximumAbsoluteError", 1.0e-4
    )
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-FastInnerMaximumAbsoluteError", 1.0e-3
    )
    ot.ResourceMap.SetAsScalar("MixtureFactory-MonotonicityTolerance", 1.0e-5)
    innerFactory.setMStepMode(otexp.MixtureFactory.TIGHT)
    tightMixture, tightDiagnostics = innerFactory.buildAsMixture(twoDimensionalSample)
    assert tightMixture.getDimension() == 2
    assert tightDiagnostics.getFeasible()
    innerFactory.setMStepMode(otexp.MixtureFactory.FAST)
    fastMixture, fastDiagnostics = innerFactory.buildAsMixture(twoDimensionalSample)
    assert fastMixture.getDimension() == 2
    assert fastDiagnostics.getFeasible()

    innerFactory.setMStepMode(otexp.MixtureFactory.TIGHT)
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-TightInnerMaximumCallsNumber", 0
    )
    with ott.assert_raises(TypeError):
        innerFactory.build(twoDimensionalSample)
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-TightInnerMaximumCallsNumber", 1000
    )
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-TightInnerMaximumAbsoluteError", 0.0
    )
    with ott.assert_raises(TypeError):
        innerFactory.build(twoDimensionalSample)
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-TightInnerMaximumAbsoluteError", 1.0e-8
    )
    innerFactory.setMStepMode(otexp.MixtureFactory.FAST)
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-FastInnerMaximumAbsoluteError", 0.0
    )
    with ott.assert_raises(TypeError):
        innerFactory.build(twoDimensionalSample)
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-FastInnerMaximumAbsoluteError", 1.0e-2
    )
    innerFactory.setMStepMode(otexp.MixtureFactory.TIGHT)
    ot.ResourceMap.SetAsScalar("MixtureFactory-MonotonicityTolerance", 0.0)
    with ott.assert_raises(TypeError):
        innerFactory.build(twoDimensionalSample)
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "MixtureFactory-TightInnerMaximumCallsNumber", 1000
    )
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-TightInnerMaximumAbsoluteError", 1.0e-8
    )
    ot.ResourceMap.SetAsScalar(
        "MixtureFactory-FastInnerMaximumAbsoluteError", 1.0e-2
    )
    ot.ResourceMap.SetAsScalar("MixtureFactory-MonotonicityTolerance", 1.0e-6)

# The MaximumLikelihoodFactory fallback setup is read at construction, and a
# number of starting points of one or less is refused before any optimization
useMultiStartKey = "MaximumLikelihoodFactory-DefaultUseMultiStart"
multiStartNbPointsKey = "MaximumLikelihoodFactory-DefaultMultiStartNbPoints"
assert not ot.MaximumLikelihoodFactory().getUseMultiStart()
assert ot.MaximumLikelihoodFactory().getMultiStartNbPoints() == 10
try:
    ot.ResourceMap.SetAsBool(useMultiStartKey, True)
    ot.ResourceMap.SetAsUnsignedInteger(multiStartNbPointsKey, 7)
    resourceMLF = ot.MaximumLikelihoodFactory()
    assert resourceMLF.getUseMultiStart()
    assert resourceMLF.getMultiStartNbPoints() == 7
    distributedMLF = ot.MaximumLikelihoodFactory(ot.Normal())
    assert distributedMLF.getUseMultiStart()
    assert distributedMLF.getMultiStartNbPoints() == 7
    ot.ResourceMap.SetAsUnsignedInteger(multiStartNbPointsKey, 1)
    with ott.assert_raises(TypeError):
        ot.MaximumLikelihoodFactory()
finally:
    ot.ResourceMap.SetAsBool(useMultiStartKey, False)
    ot.ResourceMap.SetAsUnsignedInteger(multiStartNbPointsKey, 10)
