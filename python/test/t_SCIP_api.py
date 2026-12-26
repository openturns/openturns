#!/usr/bin/env python

import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# The SCIP wrapper is exposed regardless of the linked SCIP library: the
# capability accessors are defined in both configurations.
hasSCIP = ot.PlatformInfo.HasFeature("scip")
lpSolver = otexp.SCIP.GetLPsolver()
nlpSolvers = otexp.SCIP.GetNLPsolvers()
if hasSCIP:
    assert lpSolver
else:
    assert lpSolver == ""
    assert len(nlpSolvers) == 0

# Every ResourceMap option type is forwarded in repr
options = {
    "SCIP-api/string": ("str", "value"),
    "SCIP-api/float": ("float", 1.5),
    "SCIP-api/int": ("int", 2),
    "SCIP-api/bool": ("bool", True),
}
try:
    ot.ResourceMap.AddAsString("SCIP-api/string", "value")
    ot.ResourceMap.AddAsScalar("SCIP-api/float", 1.5)
    ot.ResourceMap.AddAsUnsignedInteger("SCIP-api/int", 2)
    ot.ResourceMap.AddAsBool("SCIP-api/bool", True)
    algo = otexp.SCIP()
    text = repr(algo)
    assert "class=SCIP" in text
    for key in options:
        assert key[5:] in text
finally:
    for key in options:
        ot.ResourceMap.RemoveKey(key)

# checkProblem rejects unsupported problem families in both configurations
multi = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["x", "2*x"]))
with ott.assert_raises(Exception):
    otexp.SCIP(multi)
lsProblem = ot.LeastSquaresProblem(ot.SymbolicFunction(["x"], ["x^2"]))
with ott.assert_raises(Exception):
    otexp.SCIP(lsProblem)

# Constructor from a supported problem, clone through OptimizationAlgorithm
# and string conversion are available in both configurations
problem = ot.OptimizationProblem(ot.SymbolicFunction(["x"], ["x^2"]))
algo = otexp.SCIP(problem)
cloned = ot.OptimizationAlgorithm(algo)
assert "SCIP" in repr(cloned)
assert str(algo).startswith("class=SCIP")

# Save and load round trip
study = ot.Study()
study.setStorageManager(ot.XMLStorageManager("scip_api.xml"))
study.add("algo", algo)
study.save()
loadedStudy = ot.Study()
loadedStudy.setStorageManager(ot.XMLStorageManager("scip_api.xml"))
loadedStudy.load()
assert loadedStudy.hasObject("algo")
os.remove("scip_api.xml")

# Without SCIP the solver reports the missing support instead of failing later
if not hasSCIP:
    try:
        algo.run()
    except Exception as exc:
        assert "No SCIP support" in str(exc)
    else:
        raise AssertionError("SCIP run must fail without SCIP support")
