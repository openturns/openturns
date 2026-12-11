#! /usr/bin/env python

import io
import math
import os
import pickle

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.TESTPREAMBLE()

# An empty result is not feasible
result = otexp.MixtureFactoryResult()
ott.assert_almost_equal(result.getLogLikelihood(), 0.0)
ott.assert_almost_equal(result.getCompletedLogLikelihood(), 0.0)
ott.assert_almost_equal(result.getEntropy(), 0.0)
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

# A diagnostics object is an output: every setter is hidden from Python, the
# C++ ones stay for the engine and for the serialisation mechanisms
for setterName in [
    "setLogLikelihood",
    "setCompletedLogLikelihood",
    "setEntropy",
    "setBIC",
    "setICL",
    "setNEC",
    "setCriterion",
    "setModelType",
    "setEffectiveModelType",
    "setResponsibilities",
    "setLabels",
    "setAlgorithmChain",
    "setIterations",
    "setConverged",
    "setFeasible",
    "setDiagnostic",
    "setCandidates",
]:
    assert not hasattr(result, setterName), setterName

# The candidate collection is read only from Python
assert len(result.getCandidates()) == 0
assert len(otexp.MixtureFactoryResultCollection()) == 0

assert "MixtureFactoryResult" in str(result)

# A fitted result carries non default values and round-trips through pickle
factory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory(), [2])
factory.setMarginalOptimizationBounds(ot.Interval([-5.0, 0.05], [5.0, 5.0]))
factory.setCopulaOptimizationBounds(ot.Interval([-0.95], [0.95]))
factory.setMaximumIterations([10])
_, fittedResult = factory.buildAsMixture(ot.Normal(2).getSample(100))
assert fittedResult.getFeasible()
assert fittedResult.getLogLikelihood() < 0.0
# The completed log-likelihood is never larger than the observed one, and the
# entropy of soft responsibilities is strictly positive
assert fittedResult.getCompletedLogLikelihood() <= fittedResult.getLogLikelihood()
assert fittedResult.getEntropy() > 0.0
assert math.isfinite(fittedResult.getBIC())
assert fittedResult.getIterations() > 0
buffer = io.BytesIO()
pickle.dump(fittedResult, buffer)
buffer.seek(0)
pickledResult = pickle.load(buffer)
ott.assert_almost_equal(
    pickledResult.getLogLikelihood(), fittedResult.getLogLikelihood()
)
ott.assert_almost_equal(
    pickledResult.getCompletedLogLikelihood(),
    fittedResult.getCompletedLogLikelihood(),
)
ott.assert_almost_equal(pickledResult.getEntropy(), fittedResult.getEntropy())
ott.assert_almost_equal(pickledResult.getBIC(), fittedResult.getBIC())
ott.assert_almost_equal(pickledResult.getICL(), fittedResult.getICL())
ott.assert_almost_equal(pickledResult.getNEC(), fittedResult.getNEC())
assert pickledResult.getCriterion() == fittedResult.getCriterion()
assert pickledResult.getModelType() == fittedResult.getModelType()
assert pickledResult.getEffectiveModelType() == fittedResult.getEffectiveModelType()
assert pickledResult.getResponsibilities() == fittedResult.getResponsibilities()
assert pickledResult.getLabels() == fittedResult.getLabels()
assert pickledResult.getAlgorithmChain() == fittedResult.getAlgorithmChain()
assert pickledResult.getIterations() == fittedResult.getIterations()
assert pickledResult.getConverged() == fittedResult.getConverged()
assert pickledResult.getFeasible() == fittedResult.getFeasible()
assert pickledResult.getDiagnostic() == fittedResult.getDiagnostic()

# Persistence round-trip through a Study
if HAVE_LIBXML2:
    fileName = "t_MixtureFactoryResult_std.xml"
    study = ot.Study(fileName)
    study.add("diagnostics", fittedResult)
    study.save()
    study2 = ot.Study(fileName)
    study2.load()
    loaded = otexp.MixtureFactoryResult()
    study2.fillObject("diagnostics", loaded)
    ott.assert_almost_equal(
        loaded.getLogLikelihood(), fittedResult.getLogLikelihood()
    )
    ott.assert_almost_equal(
        loaded.getCompletedLogLikelihood(),
        fittedResult.getCompletedLogLikelihood(),
    )
    ott.assert_almost_equal(loaded.getEntropy(), fittedResult.getEntropy())
    ott.assert_almost_equal(loaded.getBIC(), fittedResult.getBIC())
    ott.assert_almost_equal(loaded.getICL(), fittedResult.getICL())
    ott.assert_almost_equal(loaded.getNEC(), fittedResult.getNEC())
    assert loaded.getCriterion() == fittedResult.getCriterion()
    assert loaded.getModelType() == fittedResult.getModelType()
    assert loaded.getEffectiveModelType() == fittedResult.getEffectiveModelType()
    assert loaded.getLabels() == fittedResult.getLabels()
    assert loaded.getAlgorithmChain() == fittedResult.getAlgorithmChain()
    assert loaded.getIterations() == fittedResult.getIterations()
    assert loaded.getConverged() == fittedResult.getConverged()
    assert loaded.getFeasible() == fittedResult.getFeasible()
    assert loaded.getDiagnostic() == fittedResult.getDiagnostic()
    assert len(loaded.getCandidates()) == len(fittedResult.getCandidates())
    os.remove(fileName)
