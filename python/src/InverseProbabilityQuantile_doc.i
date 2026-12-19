%feature("docstring") OT::InverseProbabilityQuantile
R"RAW(Generic inverse-probability quantile estimator.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Available constructors:
    InverseProbabilityQuantile(*algorithm, alpha=0.95, beta=0.95*)

The algorithm estimates the quantile of a scalar output
:math:`Y=\model(\inputRV)` by inverting the probability estimate of an
event-simulation engine.  It is a fallback for engines that expose only
a scalar probability for a threshold event and no sample, weighted
sample or threshold sequence.  For a candidate threshold :math:`t`, the
wrapped engine is cloned, its event is replaced by the threshold event
and it is run; the quantile is the root of
:math:`\widehat{P}(t)=1-\alpha`, where :math:`\widehat{P}(t)` is the
upper-tail probability returned by the engine.  A lower-tail event is
handled by the same loop.

The inversion strategy and its coverage limitations are described in
:any:`quantile_theory_directional`.

A plain Monte Carlo engine configured with a
:class:`~openturns.MonteCarloExperiment` is not inverted: the adapter
delegates to :class:`~openturns.experimental.MonteCarloQuantileSimulation` and returns
the exact order-statistic interval.  Other engines are inverted by a
confidence-bound bisection: an endpoint is discarded only when its whole
confidence bound is on one side of the target.  The iteration stops
successfully when the bracket is narrow, or stalls when the bound
straddles the target; a stalled inversion returns the midpoint of the
remaining bracket as a point interval labelled ``COVERAGE_NONE``.

The adapter never saves or restores the process-wide random generator
state.  It also cannot claim common random numbers unless the wrapped
engine exposes an injectable random stream.  In this release no such
stream capability is available, so a non-delegated result is always
labelled ``COVERAGE_NONE``.  When :meth:`setReplicateCount` is greater
than one and every replicate succeeds, the reported interval is the
Student interval on the independent replicate estimates, but it remains
labelled ``COVERAGE_NONE``.  If any replicate stalls because its
confidence bound straddles the target, the interval falls back to a point
interval at the midpoint of the combined bracket and also reports
``COVERAGE_NONE``.

Only the ``EMPIRICAL_INVERSE`` estimator is implemented: selecting
``INTERPOLATED`` makes :meth:`run` raise.  Any experiment with
non-uniform weights is rejected because the wrapped engine scales the
indicators by those weights instead of averaging them.  A
:class:`~openturns.FixedExperiment` is accepted when its finite strictly
positive weights are all equal; a common positive weight scale does not
change the selected rank because the engine is not run.  For such a fixed
experiment the observed outputs are available, so the adapter returns the
exact empirical-inverse order statistic directly with no root search and
no threshold probe; the bracket and confidence interval are the point
interval at that order statistic, the standard error is zero and the root
iteration and probability evaluation counts are zero, whatever the
replicate count.  A non-finite fixed output raises.

Once :meth:`setAlgorithm` has installed a wrapped engine, its threshold
event owns the scalar output random vector, so :meth:`setOutput` rejects
an independent replacement on the composite-output path.

Parameters
----------
algorithm : :class:`~openturns.EventSimulation`
    Event-simulation engine whose probability is inverted.  Its event
    must be a threshold event on a scalar composite random vector.
alpha : float, optional
    Quantile level, in :math:`(0, 1)`.  Default is 0.95.
beta : float, optional
    Confidence level of the interval, in :math:`(0, 1)`.  Default is
    0.95.

Notes
-----
:meth:`run` performs the computation and does not return the result; call
:meth:`getResult` afterwards, as in the example below.  The result stores
the wrapped algorithm description, the final bracket, the root iteration
count, the number of probability evaluations, the replicate estimates,
the common-random-number diagnostic and the random-stream capability.  A
bracket failure raises an exception: a boundary root or a flat probability
surface is never reported as a silent point estimate.  A stalled
inversion is reported as the midpoint of the remaining bracket, with a
point confidence interval and ``COVERAGE_NONE``.

The result reports the actual number of model evaluations in
:meth:`QuantileSimulationResult.getSampleSize`, including the pilot, and
the number of root probability evaluations in
:meth:`QuantileSimulationResult.getProbabilityEvaluationCount`.  For a
uniform fixed experiment the effective sample size is the fixed design
size: threshold probes reuse the same observations and add none.  Unless
:meth:`setSampleSize` is called explicitly, the algorithm's nominal
sample size is derived from the wrapped engine's maximum outer sampling
and block size and is refreshed when :meth:`setAlgorithm` replaces the
engine.  An explicit :meth:`setSampleSize` override is preserved across
engine replacement and is not silently increased: a value of one is
accepted by the setter but the plain Monte Carlo delegation requires at
least two draws and rejects it at run time.

The following :class:`~openturns.ResourceMap` keys are used:

- ``QuantileRootSolver-DefaultTolerance`` (``Scalar``, default: ``1.0e-4``): default relative root-finding tolerance.
- ``QuantileRootSolver-DefaultMaximumIteration`` (``UnsignedInteger``, default: ``100``): default maximum number of bisection iterations.
- ``QuantileRootSolver-PilotSampleSize`` (``UnsignedInteger``, default: ``1000``): default number of pilot output values used to start and scale the bracket.
- ``QuantileRootSolver-DefaultBracketExpansion`` (``UnsignedInteger``, default: ``40``): maximum number of geometric bracket expansions.
- ``QuantileSimulation-DefaultAlpha`` (``Scalar``, default: ``0.95``): default quantile level.
- ``QuantileSimulation-DefaultConfidenceLevel`` (``Scalar``, default: ``0.95``): default nominal confidence level.
- ``QuantileSimulation-DefaultSampleSize`` (``UnsignedInteger``, default: ``0``): default sample size; ``0`` means that it is derived from the wrapped algorithm's maximum outer sampling and block size.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> inputDistribution = ot.Normal()
>>> output = ot.CompositeRandomVector(ot.SymbolicFunction(["x"], ["x"]),
...                                   ot.RandomVector(inputDistribution))
>>> event = ot.ThresholdEvent(output, ot.Greater(), 1.0)
>>> engine = ot.ProbabilitySimulationAlgorithm(event)
>>> algo = otexp.InverseProbabilityQuantile(engine, 0.95, 0.95)
>>> algo.setSampleSize(10000)
>>> algo.run()
>>> result = algo.getResult()
>>> delegated = result.getDelegatedToDirectExtraction()
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getAlgorithm
R"RAW(Accessor to the wrapped algorithm.

Returns
-------
algorithm : :class:`~openturns.EventSimulation`
    Event-simulation engine whose probability is inverted.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setAlgorithm
R"RAW(Accessor to the wrapped algorithm.

Parameters
----------
algorithm : :class:`~openturns.EventSimulation`
    Event-simulation engine whose probability is inverted.  Its event
    must be a threshold event with a ``Greater``, ``GreaterOrEqual``,
    ``Less`` or ``LessOrEqual`` operator on a scalar composite random
    vector.  :class:`~openturns.PostAnalyticalImportanceSampling` and
    :class:`~openturns.PostAnalyticalControlledImportanceSampling` are
    rejected because replacing the event does not rebuild their cached
    standard-space event.  An experiment with non-uniform weights is
    rejected; a :class:`~openturns.FixedExperiment` is accepted when its
    finite strictly positive weights are all equal.

Notes
-----
When no explicit :meth:`setSampleSize` override is set, the derived
sample size is refreshed from the new engine.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setSampleSize
R"RAW(Accessor to the sample size.

Parameters
----------
sampleSize : int
    Nominal sample size.  The value must be positive.  For a plain Monte
    Carlo engine delegated to direct extraction this is the sample size
    of the delegated algorithm and must be at least two when :meth:`run`
    is called; otherwise it is a nominal reporting value.

Notes
-----
Calling this method records an explicit override that is preserved when
:meth:`setAlgorithm` replaces the wrapped engine.  Without an override,
the nominal sample size is derived from the wrapped engine and refreshed
on engine replacement.  The result returned by :meth:`run` reports the
actual number of model evaluations separately.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::hasAlgorithm
R"RAW(Test whether the wrapped algorithm is set.

Returns
-------
hasAlgorithm : bool
    Whether :meth:`setAlgorithm` has been called.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getUseCommonRandomNumbers
R"RAW(Accessor to the common-random-number request.

Returns
-------
useCommonRandomNumbers : bool
    Requested use of common random numbers.  This is a request, not a
    capability: the result records whether the coupling was effective.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setUseCommonRandomNumbers
R"RAW(Accessor to the common-random-number request.

Parameters
----------
useCommonRandomNumbers : bool
    Requested use of common random numbers.  The adapter cannot inject
    a random stream in this release, so the result is still labelled
    ``COVERAGE_NONE``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getRootTolerance
R"RAW(Accessor to the root-finding tolerance.

Returns
-------
tolerance : float
    Relative width of the final bracket.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setRootTolerance
R"RAW(Accessor to the root-finding tolerance.

Parameters
----------
tolerance : float
    Relative width of the final bracket.  It must be finite and
    positive.  Default is ``QuantileRootSolver-DefaultTolerance``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getMaximumRootIteration
R"RAW(Accessor to the maximum number of root-finding iterations.

Returns
-------
maximumIteration : int
    Maximum number of bisection iterations.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setMaximumRootIteration
R"RAW(Accessor to the maximum number of root-finding iterations.

Parameters
----------
maximumIteration : int
    Maximum number of bisection iterations.  It must be positive.
    Default is ``QuantileRootSolver-DefaultMaximumIteration``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getPilotSampleSize
R"RAW(Accessor to the pilot sample size.

Returns
-------
pilotSampleSize : int
    Number of output values used to build the initial bracket.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setPilotSampleSize
R"RAW(Accessor to the pilot sample size.

Parameters
----------
pilotSampleSize : int
    Number of output values used to build the initial bracket.  It must
    be positive.  Default is ``QuantileRootSolver-PilotSampleSize``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::getReplicateCount
R"RAW(Accessor to the replicate count.

Returns
-------
replicateCount : int
    Number of independent complete inversions used to build the
    Student interval.  If a replicate stalls, the result reports a point
    interval at the combined bracket midpoint and ``COVERAGE_NONE``.
    For a fixed design the point interval at the exact order statistic is
    returned for every replicate count.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::InverseProbabilityQuantile::setReplicateCount
R"RAW(Accessor to the replicate count.

Parameters
----------
replicateCount : int
    Number of independent complete inversions used to build the
    Student interval.  It must be positive.  Default is 1, which
    reports a degenerate interval.  If any replicate stalls, the result
    falls back to a point interval at the combined bracket midpoint with
    ``COVERAGE_NONE``; a fixed design always returns its exact
    order-statistic point interval.
)RAW"
