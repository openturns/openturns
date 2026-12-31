%feature("docstring") OT::BatchQuantileSimulation
R"RAW(Batch quantile simulation.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Available constructors:
    BatchQuantileSimulation(*output, alpha=0.95, beta=0.95*)

    BatchQuantileSimulation(*output, experiment, alpha=0.95, beta=0.95*)

The block estimator computes a quantile without ever materializing the
full sample.  The stream of :math:`N` independent outputs is split into
:math:`B` blocks of length :math:`b`, with :math:`N = B b`.  One block
quantile is computed from each block, and the :math:`B` block quantiles
are combined into a single estimate.  Only the :math:`b` input vectors,
the :math:`b` scalar outputs and the :math:`b` weights of one block, plus
the :math:`B` block quantiles, the :math:`4B` convergence-history values
and, for the median and trimmed-mean combinations, one additional
retained value per block for the prefix statistics, are kept in memory.
The block-drawing peak storage is therefore
:math:`(d+2)b + (5+p)B` scalar values for an input dimension :math:`d`,
where :math:`p=1` for the median and trimmed-mean combinations and
:math:`p=0` for the mean.  The combination and interval phase adds the
sorted copy used by the median and trimmed-mean combinations, and, for
the trimmed mean, the winsorized copy used by its standard error: it
holds :math:`5B` values for the mean, :math:`7B` for the median and
:math:`8B` for the trimmed mean.  When a percentile bootstrap is enabled,
its workspace keeps the :math:`B` block quantiles, the convergence-history
values, the retained prefix statistics, the :math:`B` resampled block
vector, a bootstrap-estimate vector during resampling and two vectors of
:math:`n_{\mathrm{boot}}` bootstrap estimates after the final sort.  The
resampling loop peaks at :math:`6B + n_{\mathrm{boot}}` scalar values
for the mean and :math:`8B + n_{\mathrm{boot}}` for the median and
trimmed mean, including the sorted combination copy; the final sort
peaks at :math:`6B + 2n_{\mathrm{boot}}` for the mean and
:math:`7B + 2n_{\mathrm{boot}}` for the median and trimmed mean.  The
reported peak memory is the largest of all phases, and the
``MEMORY_BOUND`` budget check uses the same complete peak before any
block is drawn.

The combination rule is selected by :meth:`setCombinationType`: mean,
median or trimmed mean.  The mean is the default because it has the
smallest asymptotic variance; the median is robust when the block
quantiles are heavy-tailed; the trimmed mean is a compromise controlled
by :meth:`setTrimmingFraction`.  The default confidence interval is the
Student interval on the block quantiles, and a percentile bootstrap
interval is available through :meth:`setBootstrapSize`.  The
combination formulas, the bias-variance trade-off, the block-length
policies and the confidence intervals are presented in
:any:`quantile_theory_block`.

The statistical block length :math:`b` is selected by
:meth:`setBlockLengthPolicy`:

- ``FIXED``: the value set by :meth:`setBlockLength`;
- ``SQRT_N``: :math:`\lceil \sqrt N \rceil`, for a minimal memory
  footprint, with no confidence guarantee;
- ``ASYMPTOTIC``: :math:`\lceil N^{2/3} \rceil`, the default, which
  supports the asymptotic interval;
- ``BIAS_TARGET``: the smallest length for which the estimated bias is
  at most :meth:`setBiasTolerance` times the standard error, raised to
  at least :math:`\lceil \sqrt N \rceil` and capped at
  :math:`N` divided by :meth:`getMinimumBlockCount`;
- ``MEMORY_BOUND``: the largest length compatible with the budget set
  by :meth:`setMemoryBudget`, capped at :math:`N` divided by
  :meth:`getMinimumBlockCount`; the policy throws when the budget
  cannot host that many blocks or, when a bootstrap is enabled, its
  workspace;
- ``ADAPTIVE``: a pilot-based length with the bias-to-standard-error
  target ``BatchQuantileSimulation-DefaultAdaptiveTolerance`` (0.1 by
  default), subject to the same lower and upper clamps as
  ``BIAS_TARGET``.

The block length :math:`b` is a statistical parameter.  It is distinct
from the inherited evaluation block size: ``setBlockLength(100000)``
computes one block quantile from 100000 points, and the whole block is
evaluated in one call.  The inherited ``setBlockSize()`` does not split
the statistical block into smaller evaluation batches; it is only
reported in the result.

The estimator requires an independent experiment with uniform weights.
Stratified, quasi-Monte Carlo and importance-sampling designs are
rejected because their blocks would not be identically distributed.

The coverage label is ``COVERAGE_ASYMPTOTIC`` only when the
``ASYMPTOTIC`` policy selects the :math:`N^{2/3}` block length.  The
``FIXED``, ``SQRT_N``, ``MEMORY_BOUND``, ``BIAS_TARGET`` and
``ADAPTIVE`` rules do not guarantee that the bias vanishes faster than
the :math:`N^{-1/2}` standard error, so their interval remains a
diagnostic and the result reports ``COVERAGE_NONE``.  When a percentile
bootstrap is enabled, the label also requires at least 20 blocks and at
least 100 resamples.  The asymptotic label assumes a smooth output
distribution with a positive density at the quantile.  For a discrete
or atomic output the block quantiles need not converge to the quantile,
so the label is not a coverage guarantee.  A known discrete output
distribution is reported with ``COVERAGE_NONE``; a general atomic
output cannot be detected from a finite sample.

The convergence history has one row per block: the cumulative sample
size, the configured combination estimator on the prefix, and, when no
bootstrap is enabled, the Student lower and upper bounds of that
prefix.  With a percentile bootstrap, each prefix would require its own
resampling, so the history keeps only the two-column estimate; its last
row matches the reported point estimate, not the percentile interval.

The block sample contains :math:`Bb` evaluations, reported as the
effective sample size.  The reported sample size also counts the pilot
evaluations drawn by the ``BIAS_TARGET`` and ``ADAPTIVE`` policies, so it
is strictly larger than :math:`Bb` for those policies.  The block-sample
size can be smaller than the requested sample size when :math:`N` is not
a multiple of :math:`b`.

Parameters
----------
output : :class:`~openturns.RandomVector`
    Scalar output random vector whose quantile is estimated.
experiment : :class:`~openturns.WeightedExperiment`
    Independent design of experiments with uniform weights.  Its
    distribution must match the input distribution of ``output``.
    When omitted, a :class:`~openturns.MonteCarloExperiment` is built
    from the distribution of ``output``.
alpha : float
    Quantile level, in :math:`(0, 1)`.  Default is 0.95.
beta : float
    Nominal confidence level of the interval, in :math:`(0, 1)`.
    Default is 0.95.

See also
--------
MonteCarloQuantileSimulation, ExactCoverageQuantileSimulation, QuantileSimulationResult

Notes
-----
The following :class:`~openturns.ResourceMap` keys are used:

.. list-table::
   :widths: 30 15 15 40
   :header-rows: 1

   * - Key
     - Type
     - Default value
     - Description
   * - ``BatchQuantileSimulation-DefaultAdaptiveTolerance``
     - ``Scalar``
     - ``0.1``
     - Default bias-to-standard-error target of the ``ADAPTIVE`` policy.
   * - ``BatchQuantileSimulation-DefaultBiasTolerance``
     - ``Scalar``
     - ``0.1``
     - Default bias-to-standard-error target of the ``BIAS_TARGET`` policy.
   * - ``BatchQuantileSimulation-DefaultBlockLengthPolicy``
     - ``String``
     - ``ASYMPTOTIC``
     - Default block-length policy; the possible values are ``FIXED``, ``SQRT_N``, ``ASYMPTOTIC``, ``BIAS_TARGET``, ``MEMORY_BOUND`` and ``ADAPTIVE``.
   * - ``BatchQuantileSimulation-DefaultBootstrapSize``
     - ``UnsignedInteger``
     - ``0``
     - Default number of bootstrap replicates, where ``0`` disables the bootstrap.
   * - ``BatchQuantileSimulation-PilotMaximumSize``
     - ``UnsignedInteger``
     - ``20000``
     - Maximum pilot sample size.
   * - ``BatchQuantileSimulation-PilotMinimumSize``
     - ``UnsignedInteger``
     - ``1000``
     - Minimum pilot sample size.
   * - ``BatchQuantileSimulation-PilotSizeFraction``
     - ``Scalar``
     - ``0.05``
     - Pilot sample size as a fraction of the requested sample size.
   * - ``QuantileSimulation-DefaultAlpha``
     - ``Scalar``
     - ``0.95``
     - Default quantile level.
   * - ``QuantileSimulation-DefaultConfidenceLevel``
     - ``Scalar``
     - ``0.95``
     - Default nominal confidence level.
   * - ``QuantileSimulation-DefaultSampleSize``
     - ``UnsignedInteger``
     - ``0``
     - Default sample size, where ``0`` means that the sample size must be set before running.
   * - ``QuantileSimulation-DefaultTrimmingFraction``
     - ``Scalar``
     - ``0.1``
     - Default trimming fraction of the ``TRIMMED_MEAN`` combination rule.
   * - ``QuantileSimulation-MinimumBlockCount``
     - ``UnsignedInteger``
     - ``30``
     - Default minimum number of blocks for the ``MEMORY_BOUND``, ``BIAS_TARGET`` and ``ADAPTIVE`` policies.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> output = ot.RandomVector(ot.Normal())
>>> algo = otexp.BatchQuantileSimulation(output, 0.99, 0.95)
>>> algo.setSampleSize(100000)
>>> algo.setBlockLengthPolicy(otexp.BatchQuantileSimulation.ASYMPTOTIC)
>>> algo.run()
>>> result = algo.getResult()
>>> estimate = result.getQuantileEstimate()
>>> blockLength = result.getBlockLength()
>>> blockCount = result.getBlockCount()
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getExperiment
R"RAW(Accessor to the design of experiments.

Returns
-------
experiment : :class:`~openturns.WeightedExperiment`
    Independent design of experiments with uniform weights.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setExperiment
R"RAW(Accessor to the design of experiments.

Parameters
----------
experiment : :class:`~openturns.WeightedExperiment`
    Independent design of experiments with uniform weights.  Its
    distribution must match the input distribution of the output random
    vector.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::hasExperiment
R"RAW(Accessor to the presence of a user-provided experiment.

Returns
-------
hasExperiment : bool
    Whether an experiment was provided.  When ``False``, a Monte Carlo
    experiment is built from the output distribution at run time.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getSampleSize
R"RAW(Accessor to the sample size.

Returns
-------
sampleSize : int
    Requested block-sample size.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setSampleSize
R"RAW(Accessor to the sample size.

Parameters
----------
sampleSize : int
    Requested block-sample size.  The block sample contains the largest
    multiple of the block length that does not exceed this value.  The
    ``BIAS_TARGET`` and ``ADAPTIVE`` policies draw an additional pilot
    sample, so the total number of model evaluations reported by the
    result can exceed this value.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getBlockLength
R"RAW(Accessor to the statistical block length.

Returns
-------
blockLength : int
    Statistical block length set by :meth:`setBlockLength`, or 0 when no
    fixed length has been set.  The length actually used by a run is
    reported by :meth:`QuantileSimulationResult.getBlockLength`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setBlockLength
R"RAW(Accessor to the statistical block length.

Parameters
----------
blockLength : int
    Statistical block length.  It must be positive.  Calling this
    method selects the ``FIXED`` block-length policy.

Notes
-----
The statistical block length is not the evaluation block size.  See
the class documentation.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getBlockLengthPolicy
R"RAW(Accessor to the block-length policy.

Returns
-------
policy : int
    Policy used to select the statistical block length.  The values are
    ``FIXED``, ``SQRT_N``, ``ASYMPTOTIC``, ``BIAS_TARGET``,
    ``MEMORY_BOUND`` and ``ADAPTIVE``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setBlockLengthPolicy
R"RAW(Accessor to the block-length policy.

Parameters
----------
policy : int
    Policy used to select the statistical block length.  The values are
    ``FIXED``, ``SQRT_N``, ``ASYMPTOTIC``, ``BIAS_TARGET``,
    ``MEMORY_BOUND`` and ``ADAPTIVE``.

Notes
-----
``FIXED`` uses the value set by :meth:`setBlockLength`.  ``SQRT_N``
uses :math:`\lceil \sqrt N \rceil`.  ``ASYMPTOTIC``, the default, uses
:math:`\lceil N^{2/3} \rceil`.  ``BIAS_TARGET`` and ``ADAPTIVE`` run a
pilot and then select the block length from the estimated bias
constant.  ``MEMORY_BOUND`` uses the budget set by
:meth:`setMemoryBudget`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getCombinationType
R"RAW(Accessor to the combination rule.

Returns
-------
combination : int
    Rule used to combine the block quantiles.  The values are ``MEAN``,
    ``MEDIAN`` and ``TRIMMED_MEAN``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setCombinationType
R"RAW(Accessor to the combination rule.

Parameters
----------
combination : int
    Rule used to combine the block quantiles.  The values are ``MEAN``,
    ``MEDIAN`` and ``TRIMMED_MEAN``.  The default is ``MEAN``.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getTrimmingFraction
R"RAW(Accessor to the trimming fraction.

Returns
-------
gamma : float
    Fraction trimmed from each side by the trimmed mean, in
    :math:`[0, 0.5)`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setTrimmingFraction
R"RAW(Accessor to the trimming fraction.

Parameters
----------
gamma : float
    Fraction trimmed from each side by the trimmed mean, in
    :math:`[0, 0.5)`.  Default is 0.1.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getMinimumBlockCount
R"RAW(Accessor to the minimum block count.

Returns
-------
minimumBlockCount : int
    Minimum number of blocks used by the ``MEMORY_BOUND``,
    ``BIAS_TARGET`` and ``ADAPTIVE`` policy sizing rules.  The
    ``FIXED``, ``SQRT_N`` and ``ASYMPTOTIC`` policies ignore it.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setMinimumBlockCount
R"RAW(Accessor to the minimum block count.

Parameters
----------
minimumBlockCount : int
    Minimum number of blocks used by the ``MEMORY_BOUND``,
    ``BIAS_TARGET`` and ``ADAPTIVE`` policy sizing rules.  The
    ``FIXED``, ``SQRT_N`` and ``ASYMPTOTIC`` policies ignore it.  It
    must be at least 2.  Default is 30.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getMemoryBudget
R"RAW(Accessor to the memory budget.

Returns
-------
memoryBudget : int
    Maximum number of scalar values used by the ``MEMORY_BOUND``
    policy, including the input, output and weight block buffers, the
    block quantiles and convergence history, and the combination,
    interval and bootstrap workspaces.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setMemoryBudget
R"RAW(Accessor to the memory budget.

Parameters
----------
memoryBudget : int
    Maximum number of scalar values, including the input, output and
    weight block buffers, the block quantiles and convergence history,
    and the combination, interval and bootstrap workspaces.  It must be
    positive.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getBiasTolerance
R"RAW(Accessor to the bias tolerance.

Returns
-------
tolerance : float
    Maximum ratio of the estimated bias to the standard error used by
    the ``BIAS_TARGET`` policy.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setBiasTolerance
R"RAW(Accessor to the bias tolerance.

Parameters
----------
tolerance : float
    Maximum ratio of the estimated bias to the standard error, finite
    and positive.  Default is 0.1.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::getBootstrapSize
R"RAW(Accessor to the bootstrap size.

Returns
-------
bootstrapSize : int
    Number of bootstrap resamples.  A zero value disables the bootstrap
    interval.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::BatchQuantileSimulation::setBootstrapSize
R"RAW(Accessor to the bootstrap size.

Parameters
----------
bootstrapSize : int
    Number of bootstrap resamples.  Use 0 to disable the bootstrap
    interval, or at least 2 to enable it.
)RAW"
