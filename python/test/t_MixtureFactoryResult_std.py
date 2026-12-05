#! /usr/bin/env python

import os
import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()
ot.RandomGenerator.SetSeed(0)

# An empty result is not feasible
result = otexp.MixtureFactoryResult()
ott.assert_almost_equal(result.getLogLikelihood(), 0.0)
assert result.getBIC() == float("inf")
assert result.getICL() == float("inf")
assert result.getNEC() == float("inf")
assert result.getCriterion() == 0
assert result.getModelType() == 0
assert result.getEffectiveModelType() == 0
assert len(result.getResponsibilities()) == 0
assert result.getLabels() == ot.Indices()
assert result.getAlgorithmChain() == ot.Indices()
assert result.getIterations() == 0
assert not result.getConverged()
assert not result.getFeasible()
assert result.getDiagnostic() == ""
assert len(result.getCandidates()) == 0

# Accessors round-trip
result.setLogLikelihood(-12.5)
ott.assert_almost_equal(result.getLogLikelihood(), -12.5)
result.setBIC(3.25)
ott.assert_almost_equal(result.getBIC(), 3.25)
result.setICL(4.5)
ott.assert_almost_equal(result.getICL(), 4.5)
result.setNEC(0.75)
ott.assert_almost_equal(result.getNEC(), 0.75)
result.setCriterion(2)
assert result.getCriterion() == 2
result.setModelType(2)
assert result.getModelType() == 2
result.setEffectiveModelType(1)
assert result.getEffectiveModelType() == 1
responsibilities = ot.Sample([[0.8, 0.2], [0.3, 0.7]])
result.setResponsibilities(responsibilities)
ott.assert_almost_equal(result.getResponsibilities(), responsibilities)
result.setLabels(ot.Indices([0, 1]))
assert result.getLabels() == ot.Indices([0, 1])
result.setAlgorithmChain(ot.Indices([0, 1]))
assert result.getAlgorithmChain() == ot.Indices([0, 1])
result.setIterations(37)
assert result.getIterations() == 37
result.setConverged(True)
assert result.getConverged()
result.setFeasible(True)
assert result.getFeasible()
result.setDiagnostic("infeasible candidate")
assert result.getDiagnostic() == "infeasible candidate"

# The candidate collection is read only from Python
assert len(result.getCandidates()) == 0
assert len(otexp.MixtureFactoryResultCollection()) == 0

assert "MixtureFactoryResult" in str(result)

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    fileName = "t_MixtureFactoryResult_std.xml"
    study = ot.Study(fileName)
    study.add("diagnostics", result)
    study.save()
    study2 = ot.Study(fileName)
    study2.load()
    loaded = otexp.MixtureFactoryResult()
    study2.fillObject("diagnostics", loaded)
    ott.assert_almost_equal(loaded.getLogLikelihood(), -12.5)
    ott.assert_almost_equal(loaded.getBIC(), 3.25)
    ott.assert_almost_equal(loaded.getICL(), 4.5)
    ott.assert_almost_equal(loaded.getNEC(), 0.75)
    assert loaded.getCriterion() == 2
    assert loaded.getModelType() == 2
    assert loaded.getEffectiveModelType() == 1
    assert loaded.getLabels() == ot.Indices([0, 1])
    assert loaded.getAlgorithmChain() == ot.Indices([0, 1])
    assert loaded.getIterations() == 37
    assert loaded.getConverged()
    assert loaded.getFeasible()
    assert loaded.getDiagnostic() == "infeasible candidate"
    assert len(loaded.getCandidates()) == 0
    os.remove(fileName)
