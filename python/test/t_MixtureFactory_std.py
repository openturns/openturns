#! /usr/bin/env python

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
assert factory.getInitialization() == otexp.MixtureFactory.SMALL_EM
assert factory.getNbTry() == 1
assert factory.getNbTryInInit() == 10
assert factory.getMaximumIterationsInInit() == 5
ott.assert_almost_equal(factory.getEpsilonInInit(), 1.0e-3)
assert factory.getMaximumIterationsInInitSem() == 100
assert factory.getMaximumReinitializations() == 10
assert factory.getMaximumPartitionDraws() == 10
assert factory.getMStepMode() == otexp.MixtureFactory.EXACT
assert factory.getOptimizerFailurePolicy() == otexp.MixtureFactory.THROW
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
    factory.setInitialization(5)
with ott.assert_raises(Exception):
    factory.setNbTry(0)
with ott.assert_raises(Exception):
    factory.setNbTryInInit(0)
with ott.assert_raises(Exception):
    factory.setMaximumIterationsInInit(0)
with ott.assert_raises(Exception):
    factory.setEpsilonInInit(-1.0)
# MixtureFactory-SEMMinimumIterations is 50, a SEM stage stops by iteration count
with ott.assert_raises(Exception):
    factory.setMaximumIterationsInInitSem(49)
with ott.assert_raises(Exception):
    factory.setMaximumReinitializations(0)
with ott.assert_raises(Exception):
    factory.setMaximumPartitionDraws(0)
with ott.assert_raises(Exception):
    factory.setMStepMode(2)
with ott.assert_raises(Exception):
    factory.setOptimizerFailurePolicy(2)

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

# Empty sample, too few observations, dimension smaller than 2, non finite value
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample(0, 2))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample([[0.0, 1.0]]))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample([[0.0], [1.0], [2.0]]))
with ott.assert_raises(Exception):
    factory.buildAsMixture(ot.Sample([[0.0, 1.0], [2.0, float("inf")]]))

# The USER_PARTITION initialization requires a partition
factory.setInitialization(otexp.MixtureFactory.USER_PARTITION)
factory.setUserPartition(ot.Indices())
with ott.assert_raises(Exception):
    factory.buildAsMixture(sample2d)
factory.setUserPartition(ot.Indices([0, 1, 0, 1]))
factory.setInitialization(otexp.MixtureFactory.SMALL_EM)

# The estimation is declared but not implemented in this version
with ott.assert_raises(Exception):
    factory.buildAsMixture(sample2d)
with ott.assert_raises(Exception):
    factory.build(sample2d)
with ott.assert_raises(Exception):
    factory.buildEstimator(sample2d)

assert "MixtureFactory" in str(factory)

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    factory.setNbClusters([2, 3, 4])
    factory.setCriterion(otexp.MixtureFactory.NEC)
    factory.setRandomSeed(42)
    factory.setKeepCandidates(True)
    factory.setUserPartition(ot.Indices([0, 1, 0, 1]))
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
    assert loaded.getRandomSeed() == 42
    assert loaded.getKeepCandidates()
    assert loaded.getUserPartition() == ot.Indices([0, 1, 0, 1])
    assert str(loaded.getMarginalFactory()) == "ExponentialFactory"
    assert str(loaded.getCopulaFactory()) == "NormalCopulaFactory"
    os.remove(fileName)
