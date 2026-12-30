#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott
import copy
import functools
try:
    import numpy as np
except ImportError:
    np = None
import os
import pickle
import threading
import types

ot.TESTPREAMBLE()

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

# Instance creation
myFunc = ot.SymbolicFunction(
    ["x1", "x2"], ["x1*sin(x2)", "cos(x1+x2)", "(x2+1)*exp(x1-2*x2)"]
)

# Copy constructor
newFunc = ot.Function(myFunc)

print("myFunc=" + repr(myFunc))
print("myFunc input parameter(s)=")
for i in range(myFunc.getInputDimension()):
    print(myFunc.getInputDescription()[i])
print("myFunc output parameter(s) and marginal(s)=")
for i in range(myFunc.getOutputDimension()):
    print(myFunc.getOutputDescription()[i])
    print("Marginal function", i, "=", repr(myFunc.getMarginal(i)))

# FunctionCollection slicing
collection = ot.FunctionCollection()
for i in range(5):
    collection.add(ot.SymbolicFunction(["x"], [str(i) + " * x"]))
sliced = collection[1:3]
assert isinstance(sliced, ot.FunctionCollection), "slice type"
assert sliced.getSize() == 2, "slice size"
ott.assert_almost_equal(sliced[0]([2.0])[0], 2.0)
stepped = collection[0:5:2]
assert stepped.getSize() == 3, "stepped slice size"
ott.assert_almost_equal(stepped[2]([2.0])[0], 8.0)
negative = collection[-2:]
assert negative.getSize() == 2, "negative slice size"
selected = collection[[4, 0]]
assert selected.getSize() == 2, "sequence size"
ott.assert_almost_equal(selected[0]([2.0])[0], 8.0)
ott.assert_almost_equal(selected[1]([2.0])[0], 0.0)
single = collection[2]
ott.assert_almost_equal(single([2.0])[0], 4.0)
collection[1:3] = ot.FunctionCollection(
    [ot.SymbolicFunction(["x"], ["9*x"]), ot.SymbolicFunction(["x"], ["8*x"])]
)
ott.assert_almost_equal(collection[1]([2.0])[0], 18.0)
collection[[0, 4]] = ot.FunctionCollection(
    [ot.SymbolicFunction(["x"], ["7*x"]), ot.SymbolicFunction(["x"], ["6*x"])]
)
ott.assert_almost_equal(collection[0]([1.0])[0], 7.0)

# ProductEvaluation / ProductGradient coverage
left = ot.SymbolicFunction(["x1", "x2"], ["x1 + x2"])
right = ot.SymbolicFunction(["x1", "x2"], ["x1 - x2", "x1 * x2"])
x = [1.0, 2.0]
peval = ot.ProductEvaluation(left.getEvaluation(), right.getEvaluation())
prod = ot.Function(peval)
ott.assert_almost_equal(prod(x), [-3.0, 6.0], 1e-14, 1e-14)
ott.assert_almost_equal(
    prod(ot.Sample([x, x])), [[-3.0, 6.0], [-3.0, 6.0]], 1e-14, 1e-14
)
pgrad = ot.ProductGradient(
    left.getEvaluation(), left.getGradient(), right.getEvaluation(), right.getGradient()
)
g = pgrad.gradient(x)
ott.assert_almost_equal(g[0, 0], 2.0, 1e-12, 1e-12)
ott.assert_almost_equal(g[0, 1], 8.0, 1e-12, 1e-12)
ott.assert_almost_equal(g[1, 0], -4.0, 1e-12, 1e-12)
ott.assert_almost_equal(g[1, 1], 5.0, 1e-12, 1e-12)
_ = repr(peval)
_ = str(peval)
_ = repr(pgrad)
assert pgrad.getInputDimension() == 2
assert pgrad.getOutputDimension() == 2
_ = peval.getParameter()
_ = peval.getParameterDescription()
peval.setParameter(peval.getParameter())
# swapped ctor branch: right has output dim 1
peval2 = ot.ProductEvaluation(right.getEvaluation(), left.getEvaluation())
ott.assert_almost_equal(ot.Function(peval2)(x), prod(x), 1e-14, 1e-14)
with ott.assert_raises(Exception):
    prod([1.0])
with ott.assert_raises(Exception):
    pgrad.gradient([1.0])
with ott.assert_raises(Exception):
    ot.ProductEvaluation(
        ot.SymbolicFunction(["x"], ["x", "2*x"]).getEvaluation(),
        ot.SymbolicFunction(["x"], ["x", "2*x"]).getEvaluation(),
    )
with ott.assert_raises(Exception):
    ot.ProductEvaluation(
        left.getEvaluation(), ot.SymbolicFunction(["y"], ["y"]).getEvaluation()
    )
with ott.assert_raises(Exception):
    ot.ProductGradient(
        right.getEvaluation(),
        right.getGradient(),
        right.getEvaluation(),
        right.getGradient(),
    )

# A product containing a PythonFunction must not be marked parallel: the
# Python evaluation requires the GIL and cannot run on TBB worker threads
pythonFunc = ot.PythonFunction(2, 1, lambda x: [x[0] + x[1]])
pythonProduct = ot.Function(ot.Normal(2).getPDF() * pythonFunc)
pythonIntegral = ot.NestedQuadrature().integrate(
    pythonProduct, ot.Interval([-1.0] * 2, [1.0] * 2)
)
ott.assert_almost_equal(pythonIntegral, [0.0], 1e-10, 1e-10)

# MarginalEvaluation / MarginalGradient / MarginalHessian coverage
baseFunc = ot.SymbolicFunction(["x1", "x2"], ["x1+x2", "x1*x2", "x1-x2"])
marginalEval = ot.MarginalEvaluation(
    baseFunc.getEvaluation().getImplementation(), [0, 2]
)
marginalFunc = ot.Function(marginalEval)
assert list(marginalEval.getIndices()) == [0, 2]
assert marginalEval.getInputDimension() == 2
assert marginalEval.getOutputDimension() == 2
assert marginalEval.getEvaluation().getClassName() == "SymbolicEvaluation"
ott.assert_almost_equal(marginalFunc(x), [3.0, -1.0], 1e-14, 1e-14)
ott.assert_almost_equal(
    marginalFunc(ot.Sample([x, x])), [[3.0, -1.0], [3.0, -1.0]], 1e-14, 1e-14
)
ott.assert_almost_equal(
    marginalFunc.getGradient().gradient(x),
    ot.Matrix([[1.0, 1.0], [1.0, -1.0]]),
    1e-7,
    1e-7,
)
assert list(marginalEval.getParameter()) == []
marginalEval.setParameter(marginalEval.getParameter())
marginalEval.setParameterDescription(marginalEval.getParameterDescription())
assert marginalEval.parameterGradient(x).getNbRows() == 0
marginalEval.setCheckOutput(True)
assert marginalEval.getCheckOutput()
_ = repr(marginalEval)
_ = str(marginalFunc)
assert marginalEval == marginalEval
assert marginalEval != ot.MarginalEvaluation(
    baseFunc.getEvaluation().getImplementation(), [0, 1]
)
assert marginalFunc.getEvaluationCallsNumber() > 0
_ = marginalEval.getCallsNumber()
marginalGrad = ot.MarginalGradient(baseFunc.getGradient().getImplementation(), [2, 0])
assert list(marginalGrad.getIndices()) == [2, 0]
assert marginalGrad.getGradient().getClassName() == "SymbolicGradient"
assert marginalGrad.getInputDimension() == 2
assert marginalGrad.getOutputDimension() == 2
ott.assert_almost_equal(
    marginalGrad.gradient(x),
    ot.Matrix([[1.0, 1.0], [-1.0, 1.0]]),
    1e-12,
    1e-12,
)
_ = repr(marginalGrad)
assert marginalGrad == marginalGrad
assert marginalGrad != ot.MarginalGradient(
    baseFunc.getGradient().getImplementation(), [0]
)
_ = marginalGrad.getCallsNumber()
marginalHess = ot.MarginalHessian(baseFunc.getHessian().getImplementation(), [1])
assert marginalHess.getHessian().getClassName() == "SymbolicHessian"
assert marginalHess.getInputDimension() == 2
assert marginalHess.getOutputDimension() == 1
ott.assert_almost_equal(
    marginalHess.hessian(x).getSheet(0),
    ot.Matrix([[0.0, 1.0], [1.0, 0.0]]),
    1e-12,
    1e-12,
)
_ = repr(marginalHess)
assert marginalHess == marginalHess
assert marginalHess != ot.MarginalHessian(
    baseFunc.getHessian().getImplementation(), [0]
)
_ = marginalHess.getCallsNumber()
with ott.assert_raises(Exception):
    ot.MarginalEvaluation(baseFunc.getEvaluation().getImplementation(), [0, 0])
with ott.assert_raises(Exception):
    ot.MarginalEvaluation(baseFunc.getEvaluation().getImplementation(), [0, 5])
with ott.assert_raises(Exception):
    marginalEval([1.0])
with ott.assert_raises(Exception):
    marginalEval([[1.0], [2.0]])
with ott.assert_raises(Exception):
    marginalFunc([1.0])
with ott.assert_raises(Exception):
    marginalFunc([[1.0], [2.0]])
with ott.assert_raises(Exception):
    marginalFunc.getGradient().gradient([1.0])
with ott.assert_raises(Exception):
    marginalFunc.getHessian().hessian([1.0])
with ott.assert_raises(Exception):
    ot.MarginalGradient(baseFunc.getGradient().getImplementation(), [1, 1])
with ott.assert_raises(Exception):
    ot.MarginalGradient(baseFunc.getGradient().getImplementation(), [7])
with ott.assert_raises(Exception):
    ot.MarginalGradient(baseFunc.getGradient().getImplementation(), [0]).gradient([1.0])
with ott.assert_raises(Exception):
    ot.MarginalHessian(baseFunc.getHessian().getImplementation(), [2, 2])
with ott.assert_raises(Exception):
    ot.MarginalHessian(baseFunc.getHessian().getImplementation(), [0]).hessian([1.0])
with ott.assert_raises(Exception):
    baseFunc.getMarginal(5)
with ott.assert_raises(Exception):
    baseFunc.getMarginal([0, 0])
with ott.assert_raises(Exception):
    baseFunc.getMarginal([0, 7])

# ProductHessian coverage
solo = ot.SymbolicFunction(["x"], ["x"])
phess = ot.ProductHessian(
    left.getEvaluation(),
    left.getGradient(),
    left.getHessian(),
    right.getEvaluation(),
    right.getGradient(),
    right.getHessian(),
)
assert phess.getInputDimension() == 2
assert phess.getOutputDimension() == 2
ott.assert_almost_equal(
    phess.hessian(x).getSheet(0),
    ot.Matrix([[2.0, 0.0], [0.0, -2.0]]),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    phess.hessian(x).getSheet(1),
    ot.Matrix([[4.0, 6.0], [6.0, 2.0]]),
    1e-12,
    1e-12,
)
_ = repr(phess)
assert phess == phess
assert phess == ot.ProductHessian(
    left.getEvaluation(),
    left.getGradient(),
    left.getHessian(),
    right.getEvaluation(),
    right.getGradient(),
    right.getHessian(),
)
assert phess != ot.ProductHessian(
    solo.getEvaluation(),
    solo.getGradient(),
    solo.getHessian(),
    solo.getEvaluation(),
    solo.getGradient(),
    solo.getHessian(),
)
_ = phess.getCallsNumber()
prod.setGradient(pgrad)
prod.setHessian(phess)
ott.assert_almost_equal(
    prod.getHessian().hessian(x).getSheet(1),
    ot.Matrix([[4.0, 6.0], [6.0, 2.0]]),
    1e-12,
    1e-12,
)
assert prod.getHessianCallsNumber() > 0
with ott.assert_raises(Exception):
    phess.hessian([1.0])
with ott.assert_raises(Exception):
    ot.ProductHessian(
        right.getEvaluation(),
        right.getGradient(),
        right.getHessian(),
        right.getEvaluation(),
        right.getGradient(),
        right.getHessian(),
    )
with ott.assert_raises(Exception):
    ot.ProductHessian(
        left.getEvaluation(),
        left.getGradient(),
        left.getHessian(),
        solo.getEvaluation(),
        solo.getGradient(),
        solo.getHessian(),
    )
with ott.assert_raises(Exception):
    ot.ProductHessian(
        left.getEvaluation(),
        right.getGradient(),
        left.getHessian(),
        right.getEvaluation(),
        right.getGradient(),
        right.getHessian(),
    )
with ott.assert_raises(Exception):
    ot.ProductHessian(
        left.getEvaluation(),
        left.getGradient(),
        right.getHessian(),
        right.getEvaluation(),
        right.getGradient(),
        right.getHessian(),
    )

# ProductEvaluation / ProductGradient extra coverage
assert peval == peval
assert peval == peval2
assert peval.getInputDimension() == 2
assert peval.getOutputDimension() == 2
_ = peval.getCallsNumber()
assert pgrad == pgrad
_ = pgrad.getCallsNumber()
with ott.assert_raises(Exception):
    prod([[1.0], [2.0]])
with ott.assert_raises(Exception):
    ot.ProductGradient(
        left.getEvaluation(),
        left.getGradient(),
        solo.getEvaluation(),
        solo.getGradient(),
    )
with ott.assert_raises(Exception):
    ot.ProductGradient(
        left.getEvaluation(),
        solo.getGradient(),
        left.getEvaluation(),
        left.getGradient(),
    )

# ProductFunction coverage
productFunc = left * right
assert productFunc.getInputDimension() == 2
assert productFunc.getOutputDimension() == 2
ott.assert_almost_equal(productFunc(x), [-3.0, 6.0], 1e-14, 1e-14)
ott.assert_almost_equal(
    productFunc(ot.Sample([x, x])), [[-3.0, 6.0], [-3.0, 6.0]], 1e-14, 1e-14
)
ott.assert_almost_equal(
    productFunc.getGradient().gradient(x),
    ot.Matrix([[2.0, 8.0], [-4.0, 5.0]]),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    productFunc.getHessian().hessian(x).getSheet(0),
    ot.Matrix([[2.0, 0.0], [0.0, -2.0]]),
    1e-12,
    1e-12,
)
_ = str(productFunc)
_ = repr(productFunc)
assert productFunc == left * right
ott.assert_almost_equal(productFunc.getMarginal([0])(x), [-3.0], 1e-14, 1e-14)
_ = productFunc.parameterGradient(x)
assert productFunc.getCallsNumber() > 0
assert productFunc.getEvaluationCallsNumber() > 0
assert productFunc.getGradientCallsNumber() > 0
assert productFunc.getHessianCallsNumber() > 0
with ott.assert_raises(Exception):
    productFunc([1.0])
with ott.assert_raises(Exception):
    productFunc([[1.0], [2.0]])
with ott.assert_raises(Exception):
    productFunc.getGradient().gradient([1.0])
with ott.assert_raises(Exception):
    productFunc.getHessian().hessian([1.0])
if HAVE_LIBXML2:
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager("product_func.xml"))
    study.add("prod", prod)
    study.save()
    os.remove("product_func.xml")

# ProductFunction: parameterGradient error branch and persistence roundtrip

with ott.assert_raises(Exception):
    productFunc.parameterGradient([1.0])
# parameterGradient values with asymmetric parameter dims (regression:
# 2nd loop used left dim -> OOB, and left/right scalings were swapped)
pLeft = ot.ParametricFunction(
    ot.SymbolicFunction(["x0", "x1", "a", "b"], ["a*x0+b"]), [2, 3], [2.0, 3.0]
)
pRight = ot.ParametricFunction(
    ot.SymbolicFunction(["x0", "x1", "c"], ["c*x1"]), [2], [4.0]
)
pProd = pLeft * pRight
ott.assert_almost_equal(
    pProd.parameterGradient([1.0, 2.0]), ot.Matrix([[8.0], [8.0], [10.0]]), 1e-12, 1e-12
)
if HAVE_LIBXML2:
    persistenceStudy = ot.Study()
    persistenceStudy.setStorageManager(ot.XMLStorageManager("product_function.xml"))
    persistenceStudy.add("productFunc", productFunc)
    persistenceStudy.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager("product_function.xml"))
    loadedStudy.load()
    loadedFunc = ot.Function()
    loadedStudy.fillObject("productFunc", loadedFunc)
    ott.assert_almost_equal(loadedFunc(x), [-3.0, 6.0], 1e-14, 1e-14)
    os.remove("product_function.xml")

# cross-implementation comparison returns False instead of raising bad_cast
assert ot.Function() != ot.SymbolicFunction(["x"], ["x"])
assert not (ot.Function() == ot.SymbolicFunction(["x"], ["x"]))
assert ot.SymbolicFunction(["x"], ["x"]) != ot.SymbolicFunction(["x"], ["2*x"])
assert ot.DatabaseFunction() != ot.SymbolicFunction(["x"], ["x"])


# Python-backed marginal comparisons do not throw when the wrapped
# implementations provide polymorphic equality
def pythonEvalPoint(x):
    return [x[0] + x[1], x[0] - x[1]]


def pythonGradPoint(x):
    return [[1.0, 1.0], [1.0, -1.0]]


def pythonHessPoint(x):
    return [[[0.0], [0.0]], [[0.0], [0.0]]]


pythonFunc1 = ot.PythonFunction(
    2, 2, pythonEvalPoint, gradient=pythonGradPoint, hessian=pythonHessPoint
)
pythonFunc2 = ot.PythonFunction(
    2, 2, pythonEvalPoint, gradient=pythonGradPoint, hessian=pythonHessPoint
)
pythonMarginal1 = pythonFunc1.getMarginal(0)
pythonMarginal2 = pythonFunc2.getMarginal(0)
assert pythonMarginal1.getEvaluation().getImplementation().getClassName() == "MarginalEvaluation"
assert pythonMarginal1.getEvaluation() == pythonMarginal2.getEvaluation()
assert pythonMarginal1.getGradient() == pythonMarginal2.getGradient()
assert pythonMarginal1.getHessian() == pythonMarginal2.getHessian()
assert pythonMarginal1.getEvaluation() != pythonFunc1.getMarginal(1).getEvaluation()


def pythonEvalPointOther(x):
    return [x[0] + 2.0 * x[1], x[0] - x[1]]


def pythonGradPointOther(x):
    return [[2.0, 1.0], [1.0, -1.0]]


def pythonHessPointOther(x):
    return [[[0.0], [1.0]], [[1.0], [0.0]]]


pythonFuncEvalDiff = ot.PythonFunction(
    2, 2, pythonEvalPointOther, gradient=pythonGradPoint, hessian=pythonHessPoint
)
pythonFuncGradDiff = ot.PythonFunction(
    2, 2, pythonEvalPoint, gradient=pythonGradPointOther, hessian=pythonHessPoint
)
pythonFuncHessDiff = ot.PythonFunction(
    2, 2, pythonEvalPoint, gradient=pythonGradPoint, hessian=pythonHessPointOther
)
assert pythonFunc1.getMarginal(0).getEvaluation() != pythonFuncEvalDiff.getMarginal(0).getEvaluation()
assert pythonFunc1.getMarginal(0).getGradient() != pythonFuncGradDiff.getMarginal(0).getGradient()
assert pythonFunc1.getMarginal(0).getHessian() != pythonFuncHessDiff.getMarginal(0).getHessian()


# Equivalent copies with nested identity-equality callback state stay equal
class NestedState:
    def __init__(self, scale):
        self.scale = scale


class NestedEvaluation:
    def __init__(self, scale):
        self.state = NestedState(scale)

    def __call__(self, x):
        return [self.state.scale * x[0]]


class NestedGradient:
    def __init__(self, scale):
        self.state = NestedState(scale)

    def __call__(self, x):
        return [[self.state.scale]]


class NestedHessian:
    def __init__(self, scale):
        self.state = NestedState(scale)

    def __call__(self, x):
        return [[[self.state.scale]]]


nestedFunc1 = ot.PythonFunction(
    1,
    1,
    NestedEvaluation(2.0),
    gradient=NestedGradient(2.0),
    hessian=NestedHessian(2.0),
)
nestedFunc2 = pickle.loads(pickle.dumps(nestedFunc1))
nestedMarginal1 = nestedFunc1.getMarginal(0)
nestedMarginal2 = nestedFunc2.getMarginal(0)
assert nestedMarginal1.getEvaluation() == nestedMarginal2.getEvaluation()
assert nestedMarginal1.getGradient() == nestedMarginal2.getGradient()
assert nestedMarginal1.getHessian() == nestedMarginal2.getHessian()
nestedFuncOther = ot.PythonFunction(
    1,
    1,
    NestedEvaluation(3.0),
    gradient=NestedGradient(3.0),
    hessian=NestedHessian(3.0),
)
assert nestedMarginal1.getEvaluation() != nestedFuncOther.getMarginal(0).getEvaluation()
assert nestedMarginal1.getGradient() != nestedFuncOther.getMarginal(0).getGradient()
assert nestedMarginal1.getHessian() != nestedFuncOther.getMarginal(0).getHessian()


def makeGlobalScaled(scale):
    namespace = {"__name__": "callback_scope", "scale": scale}
    exec("def evaluate(x):\n    return [scale * x[0]]\n", namespace)
    return namespace["evaluate"]


globalFunc1 = ot.PythonFunction(1, 1, makeGlobalScaled(2.0))
globalFunc2 = ot.PythonFunction(1, 1, makeGlobalScaled(2.0))
globalFunc3 = ot.PythonFunction(1, 1, makeGlobalScaled(3.0))
assert globalFunc1.getMarginal(0).getEvaluation() == globalFunc2.getMarginal(0).getEvaluation()
assert globalFunc1.getMarginal(0).getEvaluation() != globalFunc3.getMarginal(0).getEvaluation()


# Function comparisons use the builtins mapping retained at function creation,
# not the current __builtins__ entry of the globals dictionary
def makeRetainedBuiltinsCallback():
    sharedBuiltins = {"measure": lambda x: 2.0}
    firstNamespace = {"__name__": "callback_scope", "__builtins__": sharedBuiltins}
    secondNamespace = {"__name__": "callback_scope", "__builtins__": sharedBuiltins}
    exec("def evaluate(x):\n    return [measure(x)]\n", firstNamespace)
    exec("def evaluate(x):\n    return [measure(x)]\n", secondNamespace)
    firstFunction = firstNamespace["evaluate"]
    secondFunction = secondNamespace["evaluate"]
    firstNamespace["__builtins__"] = {"measure": lambda x: 3.0}
    secondNamespace["__builtins__"] = {"measure": lambda x: 4.0}
    return firstFunction, secondFunction


retainedFunction1, retainedFunction2 = makeRetainedBuiltinsCallback()
retainedFunc1 = ot.PythonFunction(1, 1, retainedFunction1)
retainedFunc2 = ot.PythonFunction(1, 1, retainedFunction2)
if hasattr(retainedFunction1, "__builtins__"):
    assert (
        retainedFunc1.getMarginal(0).getEvaluation()
        == retainedFunc2.getMarginal(0).getEvaluation()
    )
    assert retainedFunc1([1.0]) == retainedFunc2([1.0])
else:
    # Python before 3.10 does not expose the builtins mapping retained by a
    # function, so the comparison falls back to its current globals.
    assert (
        retainedFunc1.getMarginal(0).getEvaluation()
        != retainedFunc2.getMarginal(0).getEvaluation()
    )
    assert retainedFunc1([1.0]) == [3.0]
    assert retainedFunc2([1.0]) == [4.0]


# Nested code objects created by a callback use the current globals
# __builtins__ mapping rather than the enclosing callback's retained mapping
def makeNestedRetainedBuiltinsCallback():
    sharedBuiltins = {"scale": 2}
    firstNamespace = {"__name__": "callback_scope", "__builtins__": sharedBuiltins}
    secondNamespace = {"__name__": "callback_scope", "__builtins__": sharedBuiltins}
    source = (
        "def evaluate(x):\n"
        "    def inner(value):\n"
        "        return [scale * value[0]]\n"
        "    return inner(x)\n"
    )
    exec(source, firstNamespace)
    exec(source, secondNamespace)
    firstFunction = firstNamespace["evaluate"]
    secondFunction = secondNamespace["evaluate"]
    firstNamespace["__builtins__"] = {"scale": 3}
    secondNamespace["__builtins__"] = {"scale": 4}
    return firstFunction, secondFunction


nestedRetainedFunction1, nestedRetainedFunction2 = makeNestedRetainedBuiltinsCallback()
nestedRetainedFunc1 = ot.PythonFunction(1, 1, nestedRetainedFunction1)
nestedRetainedFunc2 = ot.PythonFunction(1, 1, nestedRetainedFunction2)
assert nestedRetainedFunc1([1.0]) == [3.0]
assert nestedRetainedFunc2([1.0]) == [4.0]
assert (
    nestedRetainedFunc1.getMarginal(0).getEvaluation()
    != nestedRetainedFunc2.getMarginal(0).getEvaluation()
)


# A nested code object with no globals __builtins__ entry inherits the
# enclosing callback's retained builtins mapping
def makeInheritedBuiltinsCallback(scale):
    namespace = {
        "__name__": "callback_scope",
        "__builtins__": {"scale": scale},
    }
    exec(
        "def evaluate(x):\n"
        "    def inner(value):\n"
        "        return [scale * value[0]]\n"
        "    return inner(x)\n",
        namespace,
    )
    callback = namespace["evaluate"]
    del namespace["__builtins__"]
    return callback


inheritedCallback1 = makeInheritedBuiltinsCallback(2.0)
inheritedCallback2 = makeInheritedBuiltinsCallback(2.0)
inheritedCallback3 = makeInheritedBuiltinsCallback(3.0)
inheritedFunc1 = ot.PythonFunction(1, 1, inheritedCallback1)
inheritedFunc2 = ot.PythonFunction(1, 1, inheritedCallback2)
inheritedFunc3 = ot.PythonFunction(1, 1, inheritedCallback3)
if hasattr(inheritedCallback1, "__builtins__"):
    assert inheritedFunc1([1.0]) == [2.0]
    assert inheritedFunc2([1.0]) == [2.0]
    assert inheritedFunc3([1.0]) == [3.0]
    assert (
        inheritedFunc1.getMarginal(0).getEvaluation()
        == inheritedFunc2.getMarginal(0).getEvaluation()
    )
    assert (
        inheritedFunc1.getMarginal(0).getEvaluation()
        != inheritedFunc3.getMarginal(0).getEvaluation()
    )


def makePositionalOnlyCallback(source):
    namespace = {"__name__": "callback_scope"}
    exec(source, namespace)
    return ot.PythonFunction(1, 1, namespace["evaluate"])


positionalOnlyFunc1 = makePositionalOnlyCallback(
    "def evaluate(x, /, **kwargs):\n    return [x[0]]\n"
)
positionalOnlyFunc2 = makePositionalOnlyCallback(
    "def evaluate(x, /, **kwargs):\n    return [x[0]]\n"
)
keywordCapableFunc = makePositionalOnlyCallback(
    "def evaluate(x, **kwargs):\n    return [x[0]]\n"
)
assert (
    positionalOnlyFunc1.getMarginal(0).getEvaluation()
    == positionalOnlyFunc2.getMarginal(0).getEvaluation()
)
assert (
    positionalOnlyFunc1.getMarginal(0).getEvaluation()
    != keywordCapableFunc.getMarginal(0).getEvaluation()
)


def makeSharedCodeFunction(code, scale):
    namespace = {
        "__name__": "callback_scope",
        "__builtins__": {"__name__": "builtins"},
        "scale": scale,
    }
    return ot.PythonFunction(1, 1, types.FunctionType(code, namespace))


def makeCodeChain(levelCount):
    baseCode = makeGlobalScaled(2.0).__code__
    baseConstants = baseCode.co_consts
    code = baseCode
    for _ in range(levelCount):
        code = baseCode.replace(co_consts=baseConstants + (code,))
    return code


def makeCodeDag(levelCount):
    baseCode = makeGlobalScaled(2.0).__code__
    baseConstants = baseCode.co_consts
    code = baseCode
    for _ in range(levelCount):
        code = baseCode.replace(co_consts=baseConstants + (code, code))
    return code


shallowCodeChain = makeCodeChain(100)
assert (
    makeSharedCodeFunction(shallowCodeChain, 2.0).getMarginal(0).getEvaluation()
    == makeSharedCodeFunction(shallowCodeChain, 2.0).getMarginal(0).getEvaluation()
)
deepCodeChain = makeCodeChain(3000)
assert (
    makeSharedCodeFunction(deepCodeChain, 2.0).getMarginal(0).getEvaluation()
    != makeSharedCodeFunction(deepCodeChain, 2.0).getMarginal(0).getEvaluation()
)
sharedCodeDag = makeCodeDag(30)
assert (
    makeSharedCodeFunction(sharedCodeDag, 2.0).getMarginal(0).getEvaluation()
    == makeSharedCodeFunction(sharedCodeDag, 2.0).getMarginal(0).getEvaluation()
)


# A globals mutation performed by a state equality hook between two function
# comparisons must be observed instead of reusing a stale completed check
mutatingGlobalsTarget = None
mutatingGlobalsDone = False


class GlobalsMutatingMarker:
    def __eq__(self, other):
        global mutatingGlobalsDone
        if not isinstance(other, GlobalsMutatingMarker):
            return NotImplemented
        if not mutatingGlobalsDone and mutatingGlobalsTarget is not None:
            mutatingGlobalsTarget["scale"] = 3.0
            mutatingGlobalsDone = True
        return True


class MutatingGlobalsCallback:
    def __init__(self, items):
        self.items = items

    def __call__(self, x):
        return self.items[2](x)


sharedMutatingCode = makeGlobalScaled(2.0).__code__
firstMutatingNamespace = {
    "__name__": "callback_scope",
    "__builtins__": {"__name__": "builtins"},
    "scale": 2.0,
}
secondMutatingNamespace = {
    "__name__": "callback_scope",
    "__builtins__": {"__name__": "builtins"},
    "scale": 2.0,
}
mutatingGlobalsTarget = secondMutatingNamespace
firstMutatingFunctions = [
    types.FunctionType(sharedMutatingCode, firstMutatingNamespace),
    GlobalsMutatingMarker(),
    types.FunctionType(sharedMutatingCode, firstMutatingNamespace),
]
secondMutatingFunctions = [
    types.FunctionType(sharedMutatingCode, secondMutatingNamespace),
    GlobalsMutatingMarker(),
    types.FunctionType(sharedMutatingCode, secondMutatingNamespace),
]
mutatingGlobalsFunc1 = ot.PythonFunction(
    1, 1, MutatingGlobalsCallback(firstMutatingFunctions)
)
mutatingGlobalsFunc2 = ot.PythonFunction(
    1, 1, MutatingGlobalsCallback(secondMutatingFunctions)
)
assert (
    mutatingGlobalsFunc1.getMarginal(0).getEvaluation()
    != mutatingGlobalsFunc2.getMarginal(0).getEvaluation()
)
ott.assert_almost_equal(mutatingGlobalsFunc1([1.0]), [2.0])
ott.assert_almost_equal(mutatingGlobalsFunc2([1.0]), [3.0])


# A mutation of a shared mutable global and repeated function references must
# not reuse completed object-pair comparisons from the earlier occurrence
containerMutatingTarget = None
containerMutatingDone = False


class ContainerMutatingMarker:
    def __eq__(self, other):
        global containerMutatingDone
        if not isinstance(other, ContainerMutatingMarker):
            return NotImplemented
        if not containerMutatingDone and containerMutatingTarget is not None:
            containerMutatingTarget[0] = 3.0
            containerMutatingDone = True
        return True


listCallbackNamespace = {"__name__": "callback_scope"}
exec("def evaluate(x):\n    return [scale[0] * x[0]]\n", listCallbackNamespace)
sharedListCallbackCode = listCallbackNamespace["evaluate"].__code__
firstListCallbackNamespace = {
    "__name__": "callback_scope",
    "__builtins__": {"__name__": "builtins"},
    "scale": [2.0],
}
secondListCallbackNamespace = {
    "__name__": "callback_scope",
    "__builtins__": {"__name__": "builtins"},
    "scale": [2.0],
}
firstListCallbackFunction = types.FunctionType(
    sharedListCallbackCode, firstListCallbackNamespace
)
secondListCallbackFunction = types.FunctionType(
    sharedListCallbackCode, secondListCallbackNamespace
)
containerMutatingTarget = secondListCallbackNamespace["scale"]
firstListMutatingFunctions = [
    firstListCallbackFunction,
    ContainerMutatingMarker(),
    firstListCallbackFunction,
]
secondListMutatingFunctions = [
    secondListCallbackFunction,
    ContainerMutatingMarker(),
    secondListCallbackFunction,
]
listMutatingFunc1 = ot.PythonFunction(
    1, 1, MutatingGlobalsCallback(firstListMutatingFunctions)
)
listMutatingFunc2 = ot.PythonFunction(
    1, 1, MutatingGlobalsCallback(secondListMutatingFunctions)
)
assert (
    listMutatingFunc1.getMarginal(0).getEvaluation()
    != listMutatingFunc2.getMarginal(0).getEvaluation()
)
ott.assert_almost_equal(listMutatingFunc1([1.0]), [2.0])
ott.assert_almost_equal(listMutatingFunc2([1.0]), [3.0])


# An attribute probe on a later state item can run user hooks that mutate an
# already compared shared item, so previously completed pairs must be dropped.
attributeMutationTarget = None
attributeMutationArmed = False
attributeMutationDone = False


class AttributeArmingMarker:
    def __eq__(self, other):
        global attributeMutationArmed
        if not isinstance(other, AttributeArmingMarker):
            return NotImplemented
        attributeMutationArmed = True
        return True


class AttributeMutatingMarker:
    def __getattribute__(self, name):
        global attributeMutationDone
        if (
            attributeMutationArmed
            and not attributeMutationDone
            and attributeMutationTarget is not None
        ):
            attributeMutationTarget[0] = 3.0
            attributeMutationDone = True
        return object.__getattribute__(self, name)

    def __eq__(self, other):
        return isinstance(other, AttributeMutatingMarker)


class AttributeStateCallback:
    def __init__(self, items):
        self.items = items

    def __call__(self, x):
        return [self.items[1][0] * x[0]]


firstAttributeList = [2.0]
secondAttributeList = [2.0]
attributeMutationTarget = secondAttributeList
firstAttributeFunc = ot.PythonFunction(
    1,
    1,
    AttributeStateCallback(
        [
            AttributeArmingMarker(),
            firstAttributeList,
            AttributeMutatingMarker(),
            firstAttributeList,
        ]
    ),
)
secondAttributeFunc = ot.PythonFunction(
    1,
    1,
    AttributeStateCallback(
        [
            AttributeArmingMarker(),
            secondAttributeList,
            AttributeMutatingMarker(),
            secondAttributeList,
        ]
    ),
)
attributeMutationArmed = False
attributeMutationDone = False
assert (
    firstAttributeFunc.getMarginal(0).getEvaluation()
    != secondAttributeFunc.getMarginal(0).getEvaluation()
)
ott.assert_almost_equal(firstAttributeFunc([1.0]), [2.0])
ott.assert_almost_equal(secondAttributeFunc([1.0]), [3.0])


# Shared subgraphs built from hook-free built-in values must remain memoized:
# float leaves and string-key dictionary lookups must not drop completed pairs.
def makeSharedFloatStateCallback():
    state = float("1.25")
    for _ in range(30):
        state = [state, state]
    namespace = {"__name__": "shared_state_scope", "state": state}
    exec("def evaluate(x):\n    return [len(state) * x[0]]\n", namespace)
    return namespace["evaluate"]


sharedFloatFunc1 = ot.PythonFunction(1, 1, makeSharedFloatStateCallback())
sharedFloatFunc2 = ot.PythonFunction(1, 1, makeSharedFloatStateCallback())
assert (
    sharedFloatFunc1.getMarginal(0).getEvaluation()
    == sharedFloatFunc2.getMarginal(0).getEvaluation()
)


def makeSharedDictStateCallback():
    state = float("1.25")
    for _ in range(30):
        state = {"left": state, "right": state}
    namespace = {"__name__": "shared_state_scope", "state": state}
    exec("def evaluate(x):\n    return [len(state) * x[0]]\n", namespace)
    return namespace["evaluate"]


sharedDictFunc1 = ot.PythonFunction(1, 1, makeSharedDictStateCallback())
sharedDictFunc2 = ot.PythonFunction(1, 1, makeSharedDictStateCallback())
assert (
    sharedDictFunc1.getMarginal(0).getEvaluation()
    == sharedDictFunc2.getMarginal(0).getEvaluation()
)


def makeExceptionTableCode():
    namespace = {"__name__": "callback_scope"}
    exec(
        "def evaluate(x):\n"
        "    try:\n"
        "        return [1.0 / x[0]]\n"
        "    except ZeroDivisionError:\n"
        "        return [-1.0]\n",
        namespace,
    )
    return namespace["evaluate"].__code__, namespace


exceptionTableCode, exceptionTableNamespace = makeExceptionTableCode()
if hasattr(exceptionTableCode, "co_exceptiontable"):
    strippedExceptionTableCode = exceptionTableCode.replace(co_exceptiontable=b"")
    exceptionTableFunc1 = ot.PythonFunction(
        1, 1, types.FunctionType(exceptionTableCode, exceptionTableNamespace)
    )
    exceptionTableFunc2 = ot.PythonFunction(
        1, 1, types.FunctionType(strippedExceptionTableCode, exceptionTableNamespace)
    )
    assert (
        exceptionTableFunc1.getMarginal(0).getEvaluation()
        != exceptionTableFunc2.getMarginal(0).getEvaluation()
    )


# Deeply nested acyclic callback state is rejected at the recursion bound
# instead of exhausting the native stack
def makeNestedStateCallback(depth):
    payload = [1.0]
    for _ in range(depth):
        payload = [payload]
    namespace = {"__name__": "callback_scope", "payload": payload}
    exec("def evaluate(x):\n    return [x[0] if payload else x[0]]\n", namespace)
    return ot.PythonFunction(1, 1, namespace["evaluate"])


shallowNested1 = makeNestedStateCallback(1000)
shallowNested2 = makeNestedStateCallback(1000)
assert shallowNested1.getEvaluation() == shallowNested2.getEvaluation()
deepNested1 = makeNestedStateCallback(5000)
deepNested2 = makeNestedStateCallback(5000)
assert deepNested1.getEvaluation() != deepNested2.getEvaluation()
assert deepNested1([2.0]) == [2.0]


class BoundReceiver:
    def __init__(self, scale):
        self.scale = scale

    def evaluate(self, x):
        return [self.scale * x[0]]


boundFunc1 = ot.PythonFunction(1, 1, BoundReceiver(2.0).evaluate)
boundFunc2 = ot.PythonFunction(1, 1, BoundReceiver(2.0).evaluate)
boundFunc3 = ot.PythonFunction(1, 1, BoundReceiver(3.0).evaluate)
assert boundFunc1.getMarginal(0).getEvaluation() == boundFunc2.getMarginal(0).getEvaluation()
assert boundFunc1.getMarginal(0).getEvaluation() != boundFunc3.getMarginal(0).getEvaluation()


class SelfReferential:
    def __init__(self):
        self.state = self

    def __call__(self, x):
        return [x[0]]


selfRefFunc1 = ot.PythonFunction(1, 1, SelfReferential())
selfRefFunc2 = ot.PythonFunction(1, 1, SelfReferential())
assert selfRefFunc1.getMarginal(0).getEvaluation() == selfRefFunc2.getMarginal(0).getEvaluation()


def scaledPartial(scale, x):
    return [scale * x[0]]


partialFunc1 = ot.PythonFunction(1, 1, functools.partial(scaledPartial, 2.0))
partialFunc2 = ot.PythonFunction(1, 1, functools.partial(scaledPartial, 2.0))
partialFunc3 = ot.PythonFunction(1, 1, functools.partial(scaledPartial, 3.0))
assert partialFunc1.getMarginal(0).getEvaluation() == partialFunc2.getMarginal(0).getEvaluation()
assert partialFunc1.getMarginal(0).getEvaluation() != partialFunc3.getMarginal(0).getEvaluation()


class SlottedCallback:
    __slots__ = ("scale", "__dict__")

    def __init__(self, scale, offset):
        self.scale = scale
        self.offset = offset

    def __call__(self, x):
        return [self.scale * x[0] + self.offset]


slottedFunc1 = ot.PythonFunction(1, 1, SlottedCallback(2.0, 1.0))
slottedFunc2 = ot.PythonFunction(1, 1, SlottedCallback(2.0, 1.0))
slottedFunc3 = ot.PythonFunction(1, 1, SlottedCallback(3.0, 1.0))
assert slottedFunc1.getMarginal(0).getEvaluation() == slottedFunc2.getMarginal(0).getEvaluation()
assert slottedFunc1.getMarginal(0).getEvaluation() != slottedFunc3.getMarginal(0).getEvaluation()


if np is not None:
    class ArrayStateCallback:
        def __init__(self, values):
            self.values = np.array(values, dtype=float)

        def __call__(self, x):
            return [float(self.values.sum() * x[0])]

    arrayFunc1 = ot.PythonFunction(1, 1, ArrayStateCallback([1.0, 2.0]))
    arrayFunc2 = ot.PythonFunction(1, 1, ArrayStateCallback([1.0, 2.0]))
    arrayFunc3 = ot.PythonFunction(1, 1, ArrayStateCallback([1.0, 3.0]))
    arrayFunc4 = ot.PythonFunction(1, 1, ArrayStateCallback([[1.0, 2.0], [1.0, 2.0]]))
    assert arrayFunc1.getMarginal(0).getEvaluation() == arrayFunc2.getMarginal(0).getEvaluation()
    assert arrayFunc1.getMarginal(0).getEvaluation() != arrayFunc3.getMarginal(0).getEvaluation()
    assert arrayFunc1.getMarginal(0).getEvaluation() != arrayFunc4.getMarginal(0).getEvaluation()

    class MatrixStateCallback:
        def __init__(self, values):
            self.values = np.matrix(values, dtype=float)

        def __call__(self, x):
            return [float(self.values.sum() * x[0])]

    matrixStateFunc1 = ot.PythonFunction(1, 1, MatrixStateCallback([[1.0, 2.0]]))
    matrixStateFunc2 = ot.PythonFunction(1, 1, MatrixStateCallback([[1.0, 2.0]]))
    matrixStateFunc3 = ot.PythonFunction(1, 1, MatrixStateCallback([[1.0, 3.0]]))
    assert (
        matrixStateFunc1.getMarginal(0).getEvaluation()
        == matrixStateFunc2.getMarginal(0).getEvaluation()
    )
    assert (
        matrixStateFunc1.getMarginal(0).getEvaluation()
        != matrixStateFunc3.getMarginal(0).getEvaluation()
    )

    class MaskedArrayStateCallback:
        def __init__(self, values, mask):
            self.values = np.ma.array(values, mask=mask)

        def __call__(self, x):
            return [float(self.values.sum() * x[0])]

    maskedFunc1 = ot.PythonFunction(
        1, 1, MaskedArrayStateCallback([1.0, 2.0], [False, True])
    )
    maskedFunc2 = ot.PythonFunction(
        1, 1, MaskedArrayStateCallback([1.0, 2.0], [False, True])
    )
    maskedFunc3 = ot.PythonFunction(
        1, 1, MaskedArrayStateCallback([2.0, 2.0], [False, True])
    )
    assert (
        maskedFunc1.getMarginal(0).getEvaluation()
        == maskedFunc2.getMarginal(0).getEvaluation()
    )
    assert (
        maskedFunc1.getMarginal(0).getEvaluation()
        != maskedFunc3.getMarginal(0).getEvaluation()
    )

    class AllMaskedArrayStateCallback:
        def __init__(self, values):
            self.values = np.ma.array(values, mask=[True, True])

        def __call__(self, x):
            return [x[0]]

    allMaskedState = AllMaskedArrayStateCallback([1.0, 2.0])
    allMaskedFunc1 = ot.PythonFunction(1, 1, allMaskedState)
    allMaskedFunc2 = ot.PythonFunction(1, 1, copy.deepcopy(allMaskedState))
    allMaskedFunc3 = ot.PythonFunction(1, 1, AllMaskedArrayStateCallback([2.0, 2.0]))
    assert (
        allMaskedFunc1.getMarginal(0).getEvaluation()
        == allMaskedFunc2.getMarginal(0).getEvaluation()
    )
    assert (
        allMaskedFunc1.getMarginal(0).getEvaluation()
        != allMaskedFunc3.getMarginal(0).getEvaluation()
    )

    # NumPy 1.x reports numpy.ma.core as the MaskedArray module name.
    originalMaskedArrayModule = np.ma.MaskedArray.__module__
    try:
        np.ma.MaskedArray.__module__ = "numpy.ma.core"
        legacyMaskedFunc1 = ot.PythonFunction(
            1, 1, MaskedArrayStateCallback([1.0, 2.0], [False, True])
        )
        legacyMaskedFunc2 = ot.PythonFunction(
            1, 1, MaskedArrayStateCallback([1.0, 2.0], [False, True])
        )
        legacyMaskedFunc3 = ot.PythonFunction(
            1, 1, MaskedArrayStateCallback([2.0, 2.0], [False, True])
        )
        assert (
            legacyMaskedFunc1.getMarginal(0).getEvaluation()
            == legacyMaskedFunc2.getMarginal(0).getEvaluation()
        )
        assert (
            legacyMaskedFunc1.getMarginal(0).getEvaluation()
            != legacyMaskedFunc3.getMarginal(0).getEvaluation()
        )
    finally:
        np.ma.MaskedArray.__module__ = originalMaskedArrayModule


class ClearingKey:
    def __init__(self, state):
        self.state = state
        self.has_cleared = False

    def __hash__(self):
        if (not self.has_cleared) and (self.state is not None):
            self.has_cleared = True
            self.state.clear()
        return 42


class RestoringValue:
    def __init__(self, state, key):
        self.state = state
        self.key = key

    def __eq__(self, other):
        # Restore the state cleared by the key hook so that the reverse
        # comparison sees an unchanged dictionary.
        if not self.state:
            self.state[self.key] = self
        return isinstance(other, RestoringValue)

    def __hash__(self):
        return 43


class DictMutationCallback:
    def __init__(self, state):
        self.state = state

    def __call__(self, x):
        return [x[0]]


mutationKey = ClearingKey(None)
mutationState1 = {}
mutationState2 = {}
mutationState1[mutationKey] = RestoringValue(mutationState1, mutationKey)
mutationState2[mutationKey] = RestoringValue(mutationState2, mutationKey)
mutationKey.state = mutationState1
# The key hook clears its source dictionary during the lookup; the comparison
# must retain the value independently of the dictionary storage.
mutationFunc1 = ot.PythonFunction(1, 1, DictMutationCallback(mutationState1))
mutationFunc2 = ot.PythonFunction(1, 1, DictMutationCallback(mutationState2))
assert (
    mutationFunc1.getMarginal(0).getEvaluation()
    == mutationFunc2.getMarginal(0).getEvaluation()
)
assert len(mutationState1) == 1


def makeAttributeNameCallbacks(extra):
    namespace = {"__name__": "attribute_scope", **extra}
    exec("def evaluate(x):\n    return [x.count(1)]\n", namespace)
    return namespace["evaluate"]


attributeFunc1 = ot.PythonFunction(1, 1, makeAttributeNameCallbacks({}))
attributeFunc2 = ot.PythonFunction(1, 1, makeAttributeNameCallbacks({"count": 1}))
attributeFunc3 = ot.PythonFunction(1, 1, makeAttributeNameCallbacks({"count": 2}))
assert attributeFunc1.getMarginal(0).getEvaluation() == attributeFunc2.getMarginal(0).getEvaluation()
assert attributeFunc1.getMarginal(0).getEvaluation() == attributeFunc3.getMarginal(0).getEvaluation()


def makeSharedStateCallback():
    state = 0
    for _ in range(30):
        state = [state, state]
    namespace = {"__name__": "shared_state_scope", "state": state}
    exec("def evaluate(x):\n    return [len(state) * x[0]]\n", namespace)
    return namespace["evaluate"]


sharedStateFunc1 = ot.PythonFunction(1, 1, makeSharedStateCallback())
sharedStateFunc2 = ot.PythonFunction(1, 1, makeSharedStateCallback())
assert sharedStateFunc1.getMarginal(0).getEvaluation() == sharedStateFunc2.getMarginal(0).getEvaluation()


class DictSlottedBase:
    pass


class DictSlottedCallback(DictSlottedBase):
    __slots__ = {"scale": "scale documentation"}

    def __init__(self, scale, offset):
        self.scale = scale
        self.offset = offset

    def __call__(self, x):
        return [self.scale * x[0] + self.offset]


dictSlottedFunc1 = ot.PythonFunction(1, 1, DictSlottedCallback(2.0, 1.0))
dictSlottedFunc2 = ot.PythonFunction(1, 1, DictSlottedCallback(2.0, 1.0))
dictSlottedFunc3 = ot.PythonFunction(1, 1, DictSlottedCallback(3.0, 1.0))
assert (
    dictSlottedFunc1.getMarginal(0).getEvaluation()
    == dictSlottedFunc2.getMarginal(0).getEvaluation()
)
assert (
    dictSlottedFunc1.getMarginal(0).getEvaluation()
    != dictSlottedFunc3.getMarginal(0).getEvaluation()
)


if np is not None:
    matrix = np.array([[2.0, 0.0], [0.0, 2.0]])
    builtinMethodFunc1 = ot.PythonFunction(2, 2, matrix.dot, copy=True)
    builtinMethodFunc2 = ot.PythonFunction(2, 2, matrix.dot, copy=True)
    assert builtinMethodFunc1.getEvaluation() == builtinMethodFunc2.getEvaluation()


class InterruptingState:
    def __getattribute__(self, name):
        if name == "__dict__":
            raise KeyboardInterrupt("interrupted state comparison")
        return object.__getattribute__(self, name)


class InterruptingCallback:
    def __init__(self):
        self.state = InterruptingState()

    def __call__(self, x):
        return [x[0]]


interruptingFunc1 = ot.PythonFunction(1, 1, InterruptingCallback())
interruptingFunc2 = ot.PythonFunction(1, 1, InterruptingCallback())
with ott.assert_raises(KeyboardInterrupt):
    interruptingFunc1.getEvaluation() == interruptingFunc2.getEvaluation()


class InterruptingPresenceState:
    def __getattribute__(self, name):
        if name == "__self__":
            raise KeyboardInterrupt("interrupted attribute probe")
        return object.__getattribute__(self, name)


class InterruptingPresenceCallback:
    def __init__(self):
        self.state = InterruptingPresenceState()

    def __call__(self, x):
        return [x[0]]


interruptingPresenceFunc1 = ot.PythonFunction(1, 1, InterruptingPresenceCallback())
interruptingPresenceFunc2 = ot.PythonFunction(1, 1, InterruptingPresenceCallback())
with ott.assert_raises(KeyboardInterrupt):
    interruptingPresenceFunc1.getEvaluation() == interruptingPresenceFunc2.getEvaluation()


class InterruptingTypeMeta(type):
    def __getattribute__(cls, name):
        if name == "__module__":
            raise KeyboardInterrupt("interrupted type lookup")
        return super().__getattribute__(name)


class InterruptingTypeA(metaclass=InterruptingTypeMeta):
    pass


class InterruptingTypeB:
    pass


class TypeStateCallback:
    def __init__(self, value):
        self.value = value

    def __call__(self, x):
        return [x[0]]


interruptingTypeFunc1 = ot.PythonFunction(1, 1, TypeStateCallback(InterruptingTypeA()))
interruptingTypeFunc2 = ot.PythonFunction(1, 1, TypeStateCallback(InterruptingTypeB()))
with ott.assert_raises(KeyboardInterrupt):
    interruptingTypeFunc1.getEvaluation() == interruptingTypeFunc2.getEvaluation()


class InterruptingSequence(list):
    def __getitem__(self, index):
        raise KeyboardInterrupt("interrupted sequence lookup")


class InterruptingSequenceState:
    def __init__(self):
        self.items = InterruptingSequence([1.0])

    def __call__(self, x):
        return [x[0]]


interruptingSequenceFunc1 = ot.PythonFunction(1, 1, InterruptingSequenceState())
interruptingSequenceFunc2 = ot.PythonFunction(1, 1, InterruptingSequenceState())
with ott.assert_raises(KeyboardInterrupt):
    interruptingSequenceFunc1.getEvaluation() == interruptingSequenceFunc2.getEvaluation()


lengthInterruptCall = 0
lengthInterruptCallToRaise = 0


class InterruptingLengthSequence(list):
    def __len__(self):
        global lengthInterruptCall
        lengthInterruptCall += 1
        if lengthInterruptCall == lengthInterruptCallToRaise:
            raise KeyboardInterrupt("interrupted sequence length")
        return list.__len__(self)


class LengthSequenceState:
    def __init__(self):
        self.items = InterruptingLengthSequence([1.0])

    def __call__(self, x):
        return [x[0]]


lengthSequenceFunc1 = ot.PythonFunction(1, 1, LengthSequenceState())
lengthSequenceFunc2 = ot.PythonFunction(1, 1, LengthSequenceState())
lengthInterruptCall = 0
lengthInterruptCallToRaise = 1
with ott.assert_raises(KeyboardInterrupt):
    lengthSequenceFunc1.getEvaluation() == lengthSequenceFunc2.getEvaluation()
lengthInterruptCall = 0
lengthInterruptCallToRaise = 2
with ott.assert_raises(KeyboardInterrupt):
    lengthSequenceFunc1.getEvaluation() == lengthSequenceFunc2.getEvaluation()


def makeFactoryCallable(scale):
    class FactoryCallable:
        def __call__(self, x):
            return [scale * x[0]]
    return FactoryCallable()


factoryCallableFunc1 = ot.PythonFunction(1, 1, makeFactoryCallable(2.0))
factoryCallableFunc2 = ot.PythonFunction(1, 1, makeFactoryCallable(2.0))
factoryCallableFunc3 = ot.PythonFunction(1, 1, makeFactoryCallable(3.0))
assert (
    factoryCallableFunc1.getMarginal(0).getEvaluation()
    == factoryCallableFunc2.getMarginal(0).getEvaluation()
)
assert (
    factoryCallableFunc1.getMarginal(0).getEvaluation()
    != factoryCallableFunc3.getMarginal(0).getEvaluation()
)


def makeHelperFactoryCallable(scale):
    class HelperFactoryCallable:
        def helper(self, x):
            return [scale * x[0]]

        def __call__(self, x):
            return self.helper(x)
    return HelperFactoryCallable()


helperFactoryFunc1 = ot.PythonFunction(1, 1, makeHelperFactoryCallable(2.0))
helperFactoryFunc2 = ot.PythonFunction(1, 1, makeHelperFactoryCallable(2.0))
helperFactoryFunc3 = ot.PythonFunction(1, 1, makeHelperFactoryCallable(3.0))
assert (
    helperFactoryFunc1.getMarginal(0).getEvaluation()
    == helperFactoryFunc2.getMarginal(0).getEvaluation()
)
assert (
    helperFactoryFunc1.getMarginal(0).getEvaluation()
    != helperFactoryFunc3.getMarginal(0).getEvaluation()
)


def makeCellCallback(value, empty):
    state = value

    def callback(x):
        return [x[0]] if state is None else [state * x[0]]

    if empty:
        del state
    return callback


emptyCellFunc1 = ot.PythonFunction(1, 1, makeCellCallback(None, True))
emptyCellFunc2 = ot.PythonFunction(1, 1, makeCellCallback(None, True))
filledCellFunc1 = ot.PythonFunction(1, 1, makeCellCallback(2.0, False))
filledCellFunc2 = ot.PythonFunction(1, 1, makeCellCallback(2.0, False))
filledCellFunc3 = ot.PythonFunction(1, 1, makeCellCallback(3.0, False))
assert (
    emptyCellFunc1.getMarginal(0).getEvaluation()
    == emptyCellFunc2.getMarginal(0).getEvaluation()
)
assert (
    emptyCellFunc1.getMarginal(0).getEvaluation()
    != filledCellFunc1.getMarginal(0).getEvaluation()
)
assert (
    filledCellFunc1.getMarginal(0).getEvaluation()
    == filledCellFunc2.getMarginal(0).getEvaluation()
)
assert (
    filledCellFunc1.getMarginal(0).getEvaluation()
    != filledCellFunc3.getMarginal(0).getEvaluation()
)


class ListCallable(list):
    def __init__(self, scale):
        super().__init__([1.0, 2.0])
        self.scale = scale

    def __call__(self, x):
        return [self.scale * x[0]]


listCallableFunc1 = ot.PythonFunction(1, 1, ListCallable(2.0))
listCallableFunc2 = ot.PythonFunction(1, 1, ListCallable(2.0))
listCallableFunc3 = ot.PythonFunction(1, 1, ListCallable(3.0))
assert (
    listCallableFunc1.getMarginal(0).getEvaluation()
    == listCallableFunc2.getMarginal(0).getEvaluation()
)
assert (
    listCallableFunc1.getMarginal(0).getEvaluation()
    != listCallableFunc3.getMarginal(0).getEvaluation()
)


class DictCallable(dict):
    def __init__(self, scale):
        super().__init__({"key": 1.0})
        self.scale = scale

    def __call__(self, x):
        return [self.scale * x[0]]


dictCallableFunc1 = ot.PythonFunction(1, 1, DictCallable(2.0))
dictCallableFunc2 = ot.PythonFunction(1, 1, DictCallable(2.0))
dictCallableFunc3 = ot.PythonFunction(1, 1, DictCallable(3.0))
assert (
    dictCallableFunc1.getMarginal(0).getEvaluation()
    == dictCallableFunc2.getMarginal(0).getEvaluation()
)
assert (
    dictCallableFunc1.getMarginal(0).getEvaluation()
    != dictCallableFunc3.getMarginal(0).getEvaluation()
)


def makeCachedPropertyCallable(scale):
    class CachedPropertyCallable:
        @functools.cached_property
        def scale(self):
            return scale

        def __call__(self, x):
            return [self.scale * x[0]]
    return CachedPropertyCallable()


cachedPropertyFunc1 = ot.PythonFunction(1, 1, makeCachedPropertyCallable(2.0))
cachedPropertyFunc2 = ot.PythonFunction(1, 1, makeCachedPropertyCallable(2.0))
cachedPropertyFunc3 = ot.PythonFunction(1, 1, makeCachedPropertyCallable(3.0))
assert (
    cachedPropertyFunc1.getMarginal(0).getEvaluation()
    == cachedPropertyFunc2.getMarginal(0).getEvaluation()
)
assert (
    cachedPropertyFunc1.getMarginal(0).getEvaluation()
    != cachedPropertyFunc3.getMarginal(0).getEvaluation()
)


class LockedCallable:
    def __init__(self, scale):
        self.lock = threading.RLock()
        self.scale = scale

    def __call__(self, x):
        with self.lock:
            return [self.scale * x[0]]


lockedFunc1 = ot.PythonFunction(1, 1, LockedCallable(2.0))
lockedFunc2 = ot.PythonFunction(1, 1, LockedCallable(2.0))
lockedFunc3 = ot.PythonFunction(1, 1, LockedCallable(3.0))
assert (
    lockedFunc1.getMarginal(0).getEvaluation()
    == lockedFunc2.getMarginal(0).getEvaluation()
)
assert (
    lockedFunc1.getMarginal(0).getEvaluation()
    != lockedFunc3.getMarginal(0).getEvaluation()
)


class LockStateCallable:
    def __init__(self, locked):
        self.lock = threading.Lock()
        if locked:
            self.lock.acquire()

    def __call__(self, x):
        return [float(self.lock.locked()) * x[0]]


lockStateFunc1 = ot.PythonFunction(1, 1, LockStateCallable(False))
lockStateFunc2 = ot.PythonFunction(1, 1, LockStateCallable(False))
lockStateFunc3 = ot.PythonFunction(1, 1, LockStateCallable(True))
assert (
    lockStateFunc1.getMarginal(0).getEvaluation()
    == lockStateFunc2.getMarginal(0).getEvaluation()
)
assert (
    lockStateFunc1.getMarginal(0).getEvaluation()
    != lockStateFunc3.getMarginal(0).getEvaluation()
)


# An unlocked RLock and an RLock held by another thread must not compare equal,
# even when the locked() method is unavailable. Recursion depths owned by the
# current thread are compared when the primitive exposes them.


class RLockHolderCallback:
    def __init__(self, lock, scale):
        self.lock = lock
        self.scale = scale

    def __call__(self, x):
        return [self.scale * x[0]]


heldLock = threading.RLock()
heldReady = threading.Event()
heldRelease = threading.Event()


def holdRLock():
    with heldLock:
        heldReady.set()
        heldRelease.wait()


holderThread = threading.Thread(target=holdRLock)
holderThread.start()
heldReady.wait()
try:
    lockedHolderFunc = ot.PythonFunction(1, 1, RLockHolderCallback(heldLock, 2.0))
    unlockedHolderFunc = ot.PythonFunction(
        1, 1, RLockHolderCallback(threading.RLock(), 2.0)
    )
    assert (
        lockedHolderFunc.getMarginal(0).getEvaluation()
        != unlockedHolderFunc.getMarginal(0).getEvaluation()
    )
finally:
    heldRelease.set()
    holderThread.join()

if hasattr(threading.RLock(), "_recursion_count"):
    nestedRLock = threading.RLock()
    nestedRLock.acquire()
    nestedRLock.acquire()
    singleRLock = threading.RLock()
    singleRLock.acquire()
    try:
        nestedFunc = ot.PythonFunction(1, 1, RLockHolderCallback(nestedRLock, 2.0))
        singleFunc = ot.PythonFunction(1, 1, RLockHolderCallback(singleRLock, 2.0))
        assert (
            nestedFunc.getMarginal(0).getEvaluation()
            != singleFunc.getMarginal(0).getEvaluation()
        )
    finally:
        nestedRLock.release()
        nestedRLock.release()
        singleRLock.release()


class SlotBase:
    __slots__ = ("a", "b")


def makeSlotDescriptorCallable(slot):
    class SlotDescriptorCallable(SlotBase):
        attr = SlotBase.__dict__[slot]

        def __init__(self):
            self.a = 2.0
            self.b = 3.0

        def __call__(self, x):
            return [self.attr * x[0]]

    return SlotDescriptorCallable()


slotDescriptorFunc1 = ot.PythonFunction(1, 1, makeSlotDescriptorCallable("a"))
slotDescriptorFunc2 = ot.PythonFunction(1, 1, makeSlotDescriptorCallable("a"))
slotDescriptorFunc3 = ot.PythonFunction(1, 1, makeSlotDescriptorCallable("b"))
assert (
    slotDescriptorFunc1.getMarginal(0).getEvaluation()
    == slotDescriptorFunc2.getMarginal(0).getEvaluation()
)
assert (
    slotDescriptorFunc1.getMarginal(0).getEvaluation()
    != slotDescriptorFunc3.getMarginal(0).getEvaluation()
)

# Finite-difference marginal equality includes the evaluation and the step
constantStep = ot.ConstantStep(ot.Point([0.25]))
unitFunction = ot.SymbolicFunction(["x"], ["x"])
scaledFunction = ot.SymbolicFunction(["x"], ["2*x"])
centeredGradient1 = ot.CenteredFiniteDifferenceGradient(
    constantStep, unitFunction.getEvaluation()
)
centeredGradient2 = ot.CenteredFiniteDifferenceGradient(
    constantStep, scaledFunction.getEvaluation()
)
assert ot.MarginalGradient(centeredGradient1, [0]) == ot.MarginalGradient(
    ot.CenteredFiniteDifferenceGradient(constantStep, unitFunction.getEvaluation()), [0]
)
assert ot.MarginalGradient(centeredGradient1, [0]) != ot.MarginalGradient(
    centeredGradient2, [0]
)
assert ot.MarginalGradient(centeredGradient1, [0]) != ot.MarginalGradient(
    ot.NonCenteredFiniteDifferenceGradient(constantStep, unitFunction.getEvaluation()),
    [0],
)
nonCenteredGradient1 = ot.NonCenteredFiniteDifferenceGradient(
    constantStep, unitFunction.getEvaluation()
)
nonCenteredGradient2 = ot.NonCenteredFiniteDifferenceGradient(
    constantStep, scaledFunction.getEvaluation()
)
assert ot.MarginalGradient(nonCenteredGradient1, [0]) != ot.MarginalGradient(
    nonCenteredGradient2, [0]
)
squareFunction = ot.SymbolicFunction(["x"], ["x*x"])
tripleSquareFunction = ot.SymbolicFunction(["x"], ["3*x*x"])
centeredHessian1 = ot.CenteredFiniteDifferenceHessian(
    constantStep, squareFunction.getEvaluation()
)
centeredHessian2 = ot.CenteredFiniteDifferenceHessian(
    constantStep, tripleSquareFunction.getEvaluation()
)
assert ot.MarginalHessian(centeredHessian1, [0]) == ot.MarginalHessian(
    ot.CenteredFiniteDifferenceHessian(constantStep, squareFunction.getEvaluation()), [0]
)
assert ot.MarginalHessian(centeredHessian1, [0]) != ot.MarginalHessian(
    ot.CenteredFiniteDifferenceHessian(
        ot.ConstantStep(ot.Point([0.5])), squareFunction.getEvaluation()
    ),
    [0],
)
assert ot.MarginalHessian(centeredHessian1, [0]) != ot.MarginalHessian(
    centeredHessian2, [0]
)
