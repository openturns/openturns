#!/usr/bin/env python

import openturns as ot
import openturns.testing as ott
import os

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

f = ot.SymbolicFunction(
    ot.Description.BuildDefault(5, "x"),
    [
        "sin(x0) + x1 * cos(x2) / exp(x3)",
        "-2.0 * x0 + x1 * x2^2 + cos(x3)",
        "x0 / (abs(x1) * x2^2 + x3 + 1.0)",
    ],
)
pset = [3, 1]  # x3, x1
parametersSet = True
x = [1.0, 2.0, 0.0]  # x0, x2, x4

# with reference point
referencePoint = [0.85] * 2  # x3, x1
g2 = ot.ParametricFunction(f, pset, referencePoint, parametersSet)
print("g2=", g2)
print("g2(x)=", g2(x))

# check output description
outputDesc = ot.Description.BuildDefault(3, "g2_")
g2.setOutputDescription(outputDesc)
X = ot.Normal(3).getSample(10)
Y = g2(X)
assert Y.getDescription() == outputDesc, "wrong output description"

# with complementary parameter set
referencePoint = [1.0, 2.0, 0.0]  # x0, x2, x4
x = [0.85] * 2  # x3, x1
parametersSet = False
g3 = ot.ParametricFunction(f, pset, referencePoint, parametersSet)
print("g3=", g3)
print("g3(x)=", g3(x))

# From ticket #1092
modelFunc = ot.SymbolicFunction(["s", "r", "c"], ["r + c"])
s = [1.0]
r = 1e9
c = 1e8
theta = ot.Point([r, c])
calibratedIndices = [1, 2]
mycf = ot.ParametricFunction(modelFunc, calibratedIndices, theta)

print(modelFunc.gradient([s[0], r, c]).transpose())
print(mycf.parameterGradient(s).transpose())

# Check if parametric functions and memoize functions work well together

n_calls = 0


def py_f(X):
    global n_calls
    n_calls += 1
    return X


ot_f = ot.MemoizeFunction(ot.PythonFunction(3, 3, py_f))
param_f = ot.ParametricFunction(ot_f, [0, 1], [1.0, 2.0])

x = [3.0]
y = [1.5]
n_calls_0 = ot_f.getEvaluationCallsNumber()
par_grad = param_f.parameterGradient(x)
n_calls_1 = ot_f.getEvaluationCallsNumber()
assert (
    n_calls_1 - n_calls_0 == 4
), "Expected n_calls_1 - n_calls_0 == 4, here n_calls_1 - n_calls_0 == " + str(
    n_calls_1 - n_calls_0
)
assert n_calls == 4, "Expected n_calls == 4, here n_calls == " + str(n_calls)

n_calls = 0
n_calls_0 = ot_f.getEvaluationCallsNumber()
f_grad = param_f.gradient(y)
n_calls_1 = ot_f.getEvaluationCallsNumber()
assert (
    n_calls_1 - n_calls_0 == 2
), "Expected n_calls_1 - n_calls_0 == 2, here n_calls_1 - n_calls_0 == " + str(
    n_calls_1 - n_calls_0
)
assert n_calls == 2, "Expected n_calls == 2, here n_calls == " + str(n_calls)

eps = 1e-7
gr_f = ot.NonCenteredFiniteDifferenceGradient(eps, ot_f.getEvaluation())
ot_f.setGradient(gr_f)
n_calls = 0
param_f = ot.ParametricFunction(ot_f, [0, 1], [1.0, 2.0])

x = [3.5]
y = [2.5]
n_calls_0 = ot_f.getEvaluationCallsNumber()
par_grad = param_f.parameterGradient(x)
n_calls_1 = ot_f.getEvaluationCallsNumber()
assert (
    n_calls_1 - n_calls_0 == 3
), "Expected n_calls_1 - n_calls_0 == 3, here n_calls_1 - n_calls_0 == " + str(
    n_calls_1 - n_calls_0
)
assert n_calls == 3, "Expected n_calls == 3, here n_calls == " + str(n_calls)

n_calls = 0
n_calls_0 = ot_f.getEvaluationCallsNumber()
f_grad = param_f.gradient(y)
n_calls_1 = ot_f.getEvaluationCallsNumber()
assert (
    n_calls_1 - n_calls_0 == 2
), "Expected n_calls_1 - n_calls_0 == 2, here n_calls_1 - n_calls_0 == " + str(
    n_calls_1 - n_calls_0
)
assert n_calls == 2, "Expected n_calls == 2, here n_calls == " + str(n_calls)

# check parameters name are shown
html_str = g2._repr_html_()
assert "[x3 : 0.85, x1 : 0.85]" in html_str, "no params"

# check parameters order
f1 = ot.SymbolicFunction(["x1", "x2", "x3"], ["2*x1+3*x2+5*x3"])
f1.setGradient(ot.NonCenteredFiniteDifferenceGradient([1e-5] * 3, f1.getEvaluation()))
f2 = ot.ParametricFunction(f1, [1, 0], [4.0, 5.0])
pgrad = f2.parameterGradient([7.0])
ott.assert_almost_equal(pgrad[0, 0], 3.0)

# From issue #3233: gradient after setParameter should reflect the new parameter value
g_sym = ot.SymbolicFunction(["x1", "x2"], ["x1 * x2"])
g_param = ot.ParametricFunction(g_sym, [0], [0])
ott.assert_almost_equal(g_param.gradient([1])[0, 0], 0.0)
g_param.setParameter([1])
ott.assert_almost_equal(g_param.gradient([1])[0, 0], 1.0)

# ParametricFunction on a marginal function should not perform
# unnecessary evaluations
n_calls_marg = 0


def f_marg(x):
    global n_calls_marg
    n_calls_marg += 1
    a, b, x0, x1, x2 = x
    y1 = a + b + x0 + x1 + x2
    y2 = a - b + x0 + x1 - x2
    return [y1, y2]


f_py_marg = ot.PythonFunction(5, 2, f_marg)
marginal_f_marg = f_py_marg.getMarginal([0])

# Set (a,b) as parameters
g_marg = ot.ParametricFunction(marginal_f_marg, [0, 1], [1.0, 2.0])
x_marg = ot.Point([3.0, 4.0, 5.0])

# parameterGradient should only evaluate for the 2 parameter
# dimensions = 4 calls (centered FD)
n_calls_marg = 0
gradient_marg = g_marg.parameterGradient(x_marg)
assert (
    n_calls_marg == 4
), f"Expected 4 calls for marginal parameterGradient, got {n_calls_marg}"

# Verify correctness
ott.assert_almost_equal(gradient_marg[0, 0], 1.0)
ott.assert_almost_equal(gradient_marg[1, 0], 1.0)

# Symbolic freeze: substituted formulas give identical values, see #2902
symFunc = ot.SymbolicFunction(["a", "x", "b"], ["a * x + b", "a * x^2"])
frozen = ot.ParametricFunction(symFunc, [0, 2], [2.0, 1.0])
ott.assert_almost_equal(frozen([3.0]), [7.0, 18.0])
ott.assert_almost_equal(frozen([[3.0], [4.0]]), [[7.0, 18.0], [9.0, 32.0]])
assert list(frozen.getInputDescription()) == ["x"]
assert list(frozen.getOutputDescription()) == list(symFunc.getOutputDescription())
# New reference values are spliced at evaluation time, without recompiling
for a, b in [(3.0, 0.0), (0.5, -1.0), (-2.0, 4.0)]:
    frozen.setParameter([a, b])
    ott.assert_almost_equal(frozen([2.0]), [a * 2.0 + b, a * 4.0])
# No frozen parameter leaves the compiled function untouched
plain = ot.ParametricFunction(symFunc, [], [])
ott.assert_almost_equal(plain([2.0, 3.0, 1.0]), symFunc([2.0, 3.0, 1.0]))
# Non-symbolic parents keep the legacy path with identical values
linParent = ot.LinearFunction(
    [0.0, 0.0], [1.0, 2.0], ot.Matrix([[2.0, 0.0], [0.0, 1.0]])
)
linFrozen = ot.ParametricFunction(linParent, [1], [5.0])
ott.assert_almost_equal(linFrozen([3.0]), linParent([3.0, 5.0]))
# Frozen values keep their full precision
precFunc = ot.SymbolicFunction(["a", "x"], ["a * x"])
precFrozen = ot.ParametricFunction(precFunc, [0], [1.23456789])
ott.assert_almost_equal(precFrozen([3.0]), precFunc([1.23456789, 3.0]))
# Frozen negative values must be parenthesized, as -2^2 evaluates to -4
negFunc = ot.SymbolicFunction(["a", "x"], ["a^2 + x"])
negFrozen = ot.ParametricFunction(negFunc, [0], [-2.0])
ott.assert_almost_equal(negFrozen([1.0]), [5.0])
# A single formula may define several named outputs
multiFunc = ot.SymbolicFunction(["a", "x"], ["y0", "y1"], "y0 := a * x; y1 := a + x")
multiFrozen = ot.ParametricFunction(multiFunc, [0], [2.0])
assert list(multiFrozen.getOutputDescription()) == ["y0", "y1"]
ott.assert_almost_equal(multiFrozen([3.0]), [6.0, 5.0])
# A single formula may assign a declared output name
namedFunc = ot.SymbolicFunction(["a", "x"], ["result"], "result := a * x")
namedFrozen = ot.ParametricFunction(namedFunc, [0], [2.0])
assert list(namedFrozen.getOutputDescription()) == ["result"]
ott.assert_almost_equal(namedFrozen([3.0]), [6.0])
# Non-finite frozen values fall back to the generic path: the function is
# built, and evaluation reports the non-finite input as before
nonFiniteFunc = ot.SymbolicFunction(["a", "x"], ["a * x"])
for value in [float("nan"), float("inf"), float("-inf")]:
    nonFiniteFrozen = ot.ParametricFunction(nonFiniteFunc, [0], [value])
    with ott.assert_raises(RuntimeError):
        nonFiniteFrozen([2.0])

# Extra coverage: default ctor, comparison, string converters (no prints to keep expout stable)
defaultParam = ot.ParametricFunction()
assert isinstance(repr(defaultParam), str)
assert isinstance(str(defaultParam), str)
assert g2 == g2
assert not (g2 != g2)
g2bis = ot.ParametricFunction(f, [3, 1], [0.85] * 2, True)
g2bis.setOutputDescription(g2.getOutputDescription())
assert g2 == g2bis
assert g2 != ot.ParametricFunction(f, [0, 2], [0.0, 0.0])
assert isinstance(repr(g2), str)
assert isinstance(str(g2), str)
ott.assert_almost_equal(
    ot.ParametricFunction(f, [3, 1], [0.85] * 2, True)([1.0, 2.0, 0.0]),
    g2([1.0, 2.0, 0.0]),
    1e-12,
    1e-12,
)

# ParametricHessian direct coverage (no prints)

hessFunc = ot.SymbolicFunction(["x0", "x1", "a"], ["a*x0^2+x1"])
hessParam = ot.ParametricFunction(hessFunc, [2], [3.0])
hess = hessParam.getHessian()
assert hess.getInputDimension() == 2
assert hess.getOutputDimension() == 1
ott.assert_almost_equal(hess.hessian([1.0, 2.0])[0, 0, 0], 6.0)
ott.assert_almost_equal(hess.hessian([1.0, 2.0])[1, 1, 0], 0.0)
with ott.assert_raises(Exception):
    hess.hessian([1.0])
assert "ParametricHessian" in repr(hess)
assert "ParametricHessian" in str(hess)
hessImpl = hess.getImplementation()
assert hessImpl.getInputDimension() == 2
assert hessImpl.getOutputDimension() == 1
assert hessImpl.getParameterDimension() == 1
assert "ParametricEvaluation" in repr(hessImpl.getEvaluation())
defaultHess = ot.ParametricHessian()
assert defaultHess.getInputDimension() == 0
assert "ParametricHessian" in repr(defaultHess)
assert "ParametricHessian" in str(defaultHess)
evalHess = ot.ParametricHessian(hessParam.getEvaluation().getImplementation())
assert evalHess.getInputDimension() == 2
assert evalHess.getParameterDimension() == 1
ott.assert_almost_equal(evalHess.hessian([1.0, 2.0])[0, 0, 0], 6.0)
with ott.assert_raises(Exception):
    evalHess.hessian([1.0])
# Direct parametric children start with an empty base parameter and expose
# their parameter through the wrapped evaluation; comparing the effective
# parameter keeps them equal after a setParameter(getParameter()) round trip
paramEvaluation = hessParam.getEvaluation().getImplementation()
paramGradient = ot.ParametricGradient(paramEvaluation)
restoredGradient = ot.ParametricGradient(paramEvaluation)
restoredGradient.setParameter(restoredGradient.getParameter())
assert ot.Gradient(paramGradient) == ot.Gradient(restoredGradient)
paramHessian = ot.ParametricHessian(paramEvaluation)
restoredHessian = ot.ParametricHessian(paramEvaluation)
restoredHessian.setParameter(restoredHessian.getParameter())
assert ot.Hessian(paramHessian) == ot.Hessian(restoredHessian)
identityParam = ot.SymbolicFunction(["x0", "x1"], ["x0", "x1"])
composedGradient = ot.ComposedGradient(
    ot.Gradient(paramGradient),
    identityParam.getEvaluation(),
    identityParam.getGradient(),
)
restoredComposedGradient = ot.ComposedGradient(
    ot.Gradient(restoredGradient),
    identityParam.getEvaluation(),
    identityParam.getGradient(),
)
assert composedGradient == restoredComposedGradient
composedHessian = ot.ComposedHessian(
    ot.Gradient(paramGradient),
    ot.Hessian(paramHessian),
    identityParam.getEvaluation(),
    identityParam.getGradient(),
    identityParam.getHessian(),
)
restoredComposedHessian = ot.ComposedHessian(
    ot.Gradient(restoredGradient),
    ot.Hessian(restoredHessian),
    identityParam.getEvaluation(),
    identityParam.getGradient(),
    identityParam.getHessian(),
)
assert composedHessian == restoredComposedHessian
otherParamEvaluation = ot.ParametricFunction(hessFunc, [2], [4.0]).getEvaluation().getImplementation()
assert ot.Gradient(paramGradient) != ot.Gradient(
    ot.ParametricGradient(otherParamEvaluation)
)
assert ot.Hessian(paramHessian) != ot.Hessian(
    ot.ParametricHessian(otherParamEvaluation)
)
hessSame = ot.ParametricFunction(hessFunc, [2], [3.0]).getHessian()
hessOther = ot.ParametricFunction(hessFunc, [2], [4.0]).getHessian()
assert hess == hessSame
assert hess != hessOther
assert not (hess == hessOther)
if HAVE_LIBXML2:
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager("parametric_hessian.xml"))
    study.add("h", hess)
    study.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager("parametric_hessian.xml"))
    loadedStudy.load()
    loadedHess = ot.Hessian()
    loadedStudy.fillObject("h", loadedHess)
    assert loadedHess == hess
    ott.assert_almost_equal(loadedHess.hessian([1.0, 2.0])[0, 0, 0], 6.0)
    os.remove("parametric_hessian.xml")
