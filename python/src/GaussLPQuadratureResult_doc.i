%feature("docstring") OT::GaussLPQuadratureResult
R"RAW(Detailed result of a Gauss-LP quadrature build.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

This class stores the complete intermediate state of the last successful
:meth:`~openturns.experimental.GaussLPQuadrature.build`: the target moments,
the candidate box and rejection-sampling statistics, the accepted candidates,
the retained anchors, the measure-adapted rules, every linear-programming
solve attempt (including failed attempts) and every local refinement step
along the clustering path. The full optimization results are kept without
truncation, so a caller can inspect the residual and constraint error of
each candidate rule, or select a smaller rule with a slightly larger
residual than the one returned by the builder.

Instances are produced by
:class:`~openturns.experimental.GaussLPQuadrature` and retrieved with
:meth:`~openturns.experimental.GaussLPQuadrature.getResult`. They are
read-only from Python; the default constructor creates an empty result
that can be filled by a study load.
)RAW"

%feature("docstring") OT::GaussLPQuadratureResult::getFunctionCount
"Number of functions available to the builder.

Returns
-------
count : int
    Size of the function collection passed to the builder.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRequestedFunctionCount
"Number of functions whose moments were requested.

Returns
-------
count : int
    Value of the ``n`` argument of the build.
"

%feature("docstring") OT::GaussLPQuadratureResult::getDimension
"Dimension of the integration measure.

Returns
-------
dimension : int
    Dimension of the measure and of the quadrature nodes.
"

%feature("docstring") OT::GaussLPQuadratureResult::getMoments
"Target moments reproduced by the quadrature rule.

Returns
-------
moments : :class:`~openturns.Point`
    Moments of the first ``getRequestedFunctionCount()`` functions computed
    with the measure-adapted moment rule.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateBoxLowerBound
"Lower bound of the box used to sample candidate nodes.

Returns
-------
lowerBound : :class:`~openturns.Point`
    Lower corner of the working candidate box.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateBoxUpperBound
"Upper bound of the box used to sample candidate nodes.

Returns
-------
upperBound : :class:`~openturns.Point`
    Upper corner of the working candidate box.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateRequestedCount
"Number of candidate nodes requested by the sampling step.

Returns
-------
count : int
    Requested number of candidates, that is :math:`\\max(n \\alpha_S, n + \\delta)`.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateAcceptedCount
"Number of accepted candidate nodes.

Returns
-------
count : int
    Number of nodes with a positive target log-density among the random
    draws.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateDrawCount
"Number of random candidate nodes drawn.

Returns
-------
count : int
    Total number of uniform draws, including the rejected nodes. It can
    exceed the requested count because the sampling rejects nodes outside
    the support.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidateAcceptanceRate
"Acceptance rate of the candidate rejection sampling.

Returns
-------
rate : float
    Ratio of the accepted candidate count to the draw count, or 0 when no
    draw was made.
"

%feature("docstring") OT::GaussLPQuadratureResult::getCandidates
"Accepted candidate nodes used by the linear programs.

Returns
-------
candidates : :class:`~openturns.Sample`
    Uniformly drawn nodes with a positive target density. Each row is a
    node.
"

%feature("docstring") OT::GaussLPQuadratureResult::getAnchors
"Anchors retained by the builder.

Returns
-------
anchors : :class:`~openturns.Sample`
    Anchors after duplicate removal and positive-density validation.
"

%feature("docstring") OT::GaussLPQuadratureResult::getMomentRuleSize
"Number of nodes of the rule used to compute the target moments.

Returns
-------
size : int
    Number of retained nodes in the measure-adapted moment rule.
"

%feature("docstring") OT::GaussLPQuadratureResult::getMomentRuleNodes
"Nodes of the rule used to compute the target moments.

Returns
-------
nodes : :class:`~openturns.Sample`
    Nodes of the measure-adapted moment rule, with zero-weight and
    out-of-support nodes filtered out.
"

%feature("docstring") OT::GaussLPQuadratureResult::getMomentRuleWeights
"Weights of the rule used to compute the target moments.

Returns
-------
weights : :class:`~openturns.Point`
    Weights of the measure-adapted moment rule.
"

%feature("docstring") OT::GaussLPQuadratureResult::hasFallbackRule
"Tell whether a measure-adapted fallback rule was built.

Returns
-------
hasFallback : bool
    ``True`` when the linear program on the sampled candidates failed and
    a measure-adapted tensor rule was built as a fallback candidate set.
"

%feature("docstring") OT::GaussLPQuadratureResult::getFallbackRuleNodes
"Nodes of the measure-adapted fallback rule.

Returns
-------
nodes : :class:`~openturns.Sample`
    Fallback rule nodes, or an empty sample when no fallback rule was built.
"

%feature("docstring") OT::GaussLPQuadratureResult::getFallbackRuleWeights
"Weights of the measure-adapted fallback rule.

Returns
-------
weights : :class:`~openturns.Point`
    Fallback rule weights, or an empty point when no fallback rule was built.
"

%feature("docstring") OT::GaussLPQuadratureResult::getLinearProgramNames
"Names of all the linear-programming solve attempts.

Returns
-------
names : :class:`~openturns.Description`
    One stage name per solve attempt, in chronological order. A stage name
    suffixed by ``-fallback`` is the retry with the fallback solver.
"

%feature("docstring") OT::GaussLPQuadratureResult::getLinearProgramSolvers
"Solvers used by all the linear-programming solve attempts.

Returns
-------
solvers : :class:`~openturns.Description`
    HiGHS solver name of each attempt, in the same order as
    :meth:`getLinearProgramNames`.
"

%feature("docstring") OT::GaussLPQuadratureResult::getLinearProgramResults
"Full results of all the linear-programming solve attempts.

Returns
-------
results : :class:`~openturns.OptimizationResultCollection`
    One full optimization result per solve attempt, including failed
    attempts and retries. The status, status message, optimal point,
    objective value and constraint error (recomputed from the problem bounds
    and linear constraints when a weight vector is available) are preserved.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementRuleSizes
"Sizes of the rules tested along the refinement path.

Returns
-------
sizes : :class:`~openturns.Indices`
    Rule size of each refinement step, in chronological order.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementStartingNodes
"Starting nodes of each refinement step.

Returns
-------
nodes : sequence of :class:`~openturns.Sample`
    Starting rule nodes, one sample per refinement step.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementStartingWeights
"Starting weights of each refinement step.

Returns
-------
weights : sequence of :class:`~openturns.Point`
    Starting rule weights, one point per refinement step.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementStartingResiduals
"Squared moment residual of each starting rule.

Returns
-------
residuals : :class:`~openturns.Point`
    Starting squared residual for each refinement step. A non-finite value
    marks a starting rule whose residual could not be evaluated.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementOptimizationPerformed
"Whether local optimization was performed at each refinement step.

Returns
-------
performed : :class:`~openturns.Indices`
    One entry per step: 1 when TNC was run, 0 when refinement was skipped
    because the starting rule already met the tolerance.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementCandidateAccepted
"Whether the optimized candidate was accepted at each refinement step.

Returns
-------
accepted : :class:`~openturns.Indices`
    One entry per step: 1 when the TNC candidate was feasible, supported and
    improved the residual, 0 otherwise.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementSupportViolationCounts
"Number of unsupported nodes in each optimized candidate.

Returns
-------
counts : :class:`~openturns.Indices`
    Number of nodes with a non-positive target density in the TNC candidate
    of each refinement step.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementOptimizationResults
"Full optimization results of the refinement steps.

Returns
-------
results : :class:`~openturns.OptimizationResultCollection`
    One optimization result per refinement step. Steps whose optimization
    was skipped hold an empty placeholder result.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementNodes
"Selected rule nodes after each refinement step.

Returns
-------
nodes : sequence of :class:`~openturns.Sample`
    Best rule nodes found at each step: the optimized rule when accepted,
    otherwise the starting rule. The sample is empty when the starting
    residual could not be evaluated.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementWeights
"Selected rule weights after each refinement step.

Returns
-------
weights : sequence of :class:`~openturns.Point`
    Best rule weights found at each step, consistent with
    :meth:`getRefinementNodes`.
"

%feature("docstring") OT::GaussLPQuadratureResult::getRefinementResiduals
"Squared moment residual of the selected rule at each refinement step.

Returns
-------
residuals : :class:`~openturns.Point`
    Best squared residual found at each step.
"

%feature("docstring") OT::GaussLPQuadratureResult::getNodes
"Final selected quadrature nodes.

Returns
-------
nodes : :class:`~openturns.Sample`
    Nodes returned by the build.
"

%feature("docstring") OT::GaussLPQuadratureResult::getWeights
"Final selected quadrature weights.

Returns
-------
weights : :class:`~openturns.Point`
    Weights returned by the build.
"

%feature("docstring") OT::GaussLPQuadratureResult::getResidual
"Final squared moment residual.

Returns
-------
residual : float
    Squared norm of the final moment reproduction error.
"

%feature("docstring") OT::GaussLPQuadratureResult::getTolerance
"Norm tolerance on the quadrature residual.

Returns
-------
tolerance : float
    Value of ``GaussLPQuadrature-Epsilon`` used by the build. A build is
    converged when :meth:`getResidual` is at most its square.
"

%feature("docstring") OT::GaussLPQuadratureResult::getConverged
"Tell whether the final rule meets the residual tolerance.

Returns
-------
converged : bool
    ``True`` when the final squared residual is at most the squared
    tolerance.
"
