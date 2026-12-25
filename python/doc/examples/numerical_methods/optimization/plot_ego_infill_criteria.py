"""
Built-in enrichment criteria for efficient global optimization
==============================================================

This example compares the enrichment criteria that the
:class:`~openturns.experimental.EfficientGlobalOptimization` algorithm provides
out of the box.

The algorithm keeps the whole enrichment loop: it grows the design of
experiments, refits the Gaussian process, maximizes the objective returned by
the criterion with its inner solver, evaluates the true model at the new point
and applies its stopping rules. A criterion only answers one question at each
iteration: which scalar function must the inner solver maximize?

All criteria are written so that the algorithm always maximizes, whatever the
direction of the problem; each one takes care of the orientation through the
improvement margin between the predicted value and the best value observed so
far. The four built-in implementations are:

- :class:`~openturns.experimental.ExpectedImprovement`, the default one, the
  expected value of the improvement over the best value observed so far,
- :class:`~openturns.experimental.ProbabilityImprovement`, the probability that
  a candidate beats the best value observed so far,
- :class:`~openturns.experimental.LowerConfidenceBound`, an optimistic estimate
  of the objective, the predicted value lowered by a multiple of the predictive
  deviation,
- :class:`~openturns.experimental.WatsonBarnesCriterion`, the predicted value
  completed by the expected improvement.

A criterion defined in Python is illustrated in the companion example of the
same directory, `plot_python_ego_criterion.py`.
"""

# %%
import openturns as ot
import openturns.experimental as otexp
import openturns.viewer as otv

# Reproducible runs
ot.RandomGenerator.SetSeed(0)
ot.TBB.Disable()

# %%
# The optimization problem
# ------------------------
#
# A one-dimensional function with two wells, on a bounded domain. The same
# problem, the same initial design and the same Gaussian process are reused by
# every criterion below, so that the resulting designs are comparable.

# %%
model = ot.SymbolicFunction(["x"], ["(x - 0.3)^2 + 0.4 * sin(6 * x)"])
bounds = ot.Interval([0.0], [2.0])
problem = ot.OptimizationProblem()
problem.setObjective(model)
problem.setBounds(bounds)
dimension = problem.getDimension()

# %%
# The initial design of experiments and its Gaussian process.

# %%
experiment = ot.LHSExperiment(ot.Uniform(0.0, 2.0), 4)
inputSample = experiment.generate()
outputSample = model(inputSample)
covarianceModel = ot.SquaredExponential([0.5], [1.0])
basis = ot.ConstantBasisFactory(dimension).build()
fitter = ot.GaussianProcessFitter(
    inputSample, outputSample, covarianceModel, basis
)
fitter.run()
gpr = ot.GaussianProcessRegression(fitter.getResult())
gpr.run()

# %%
# The four built-in criteria
# --------------------------
#
# Each criterion is installed with
# :meth:`~openturns.experimental.EfficientGlobalOptimization.setCriterion`, and
# the value of the objective at the selected point is recorded at every
# iteration by
# :meth:`openturns.experimental.EfficientGlobalOptimization.getCriterionValues`.
#
# The inner optimization of the criterion objective is the expensive part of
# the loop, so its multi-start budget is reduced here to keep the example fast;
# it is not a recommendation for a real run.

# %%
criteria = [
    otexp.ExpectedImprovement(),
    otexp.ProbabilityImprovement(),
    otexp.LowerConfidenceBound(),
    otexp.WatsonBarnesCriterion(),
]

history = []
for criterion in criteria:
    algo = otexp.EfficientGlobalOptimization(problem, gpr.getResult())
    algo.setCriterion(criterion)
    algo.setMaximumCallsNumber(6)
    algo.setMultiStartExperimentSize(30)
    algo.setMultiStartNumber(5)
    algo.run()
    result = algo.getResult()
    name = criterion.getClassName()
    # The result sample holds the points added by the enrichment, the initial
    # design is not part of it
    added = result.getInputSample()
    history.append((name, added, result.getOptimalPoint()))
    print(
        "%-25s best x=%s f=%s"
        % (name, result.getOptimalPoint(), result.getOptimalValue())
    )

# %%
# The designs the criteria produce are different, because each one ranks the
# candidates differently: expected improvement and Watson-Barnes balance the
# predicted value against the uncertainty, probability improvement only looks
# at the probability of beating the best value observed so far, and the lower
# confidence bound is the most exploratory of the four.
#
# The criterion values themselves are not comparable across criteria: they are
# the maximum of a different objective at each iteration. What is comparable is
# the resulting design.

# %%
graph = model.draw([0.0], [2.0], [200])
graph.setTitle("Built-in enrichment criteria on the same initial design")
cloud = ot.Cloud(inputSample, model(inputSample), "initial design")
cloud.setPointStyle("bullet")
cloud.setColor("black")
graph.add(cloud)
colors = ["steelblue", "indianred", "seagreen", "goldenrod"]
for (name, added, optimalPoint), color in zip(history, colors):
    cloud = ot.Cloud(added, model(added), name)
    cloud.setPointStyle("diamond")
    cloud.setColor(color)
    graph.add(cloud)
view = otv.View(graph)

# %%
otv.View.ShowAll()

# %%
ot.TBB.Enable()
