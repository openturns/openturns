%feature("docstring") OT::MixtureFactory
R"RAW(Mixture of joint distributions factory.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Estimates a mixture of joint distributions and selects the model over a grid of
candidate numbers of components and dependence structures. Each component is a
joint distribution built from one continuous univariate marginal per input
dimension and one copula. All the marginals belong to the family given by
``marginalFactory``, with every parameter of every marginal of every component
fitted, and all the copulas belong to the family given by ``copulaFactory``,
with their parameters fitted and shared among the components according to the
dependence structure.

A candidate with :math:`K` components and a sample of dimension :math:`d` has
the density

.. math::

    p(\vect{x}) = \sum_{k=1}^{K} \tau_k \,
    c_k\bigl(u_{k,1}(x_1), \dots, u_{k,d}(x_d)\bigr)
    \prod_{j=1}^{d} f_{k,j}(x_j)

where :math:`f_{k,j}` is the density of the marginal of component :math:`k` at
coordinate :math:`j`, :math:`u_{k,j}` its cumulative distribution function and
:math:`c_k` the density of its copula.

The dependence structures describe how the copula parameter vector :math:`\theta_k`
of component :math:`k` is shared among the components. They are families of
models on the parameter space of the given copula family, so their parameter
count comes from the fitted copulas and not from the dimension of the sample:

- ``INDEPENDENT``: :math:`c_k = 1` for every :math:`k`, the independent copula,
  no copula parameter, the product of the marginals;
- ``COMMON``: :math:`\theta_1 = \dots = \theta_K`, one copula parameter vector
  for the whole model;
- ``FREE``: the :math:`\theta_k` are distinct, one copula parameter vector per
  component.

With :math:`q_m` the parameter dimension of the marginal family, :math:`q_{cop}`
the parameter dimension of the copula family and :math:`n_{cop}` the number of
distinct copula parameter vectors, the number of estimated parameters of a
candidate is

.. math::

    \nu = (K - 1) + K \, d \, q_m + n_{cop} \, q_{cop}

with :math:`n_{cop} = 0` for ``INDEPENDENT``, :math:`n_{cop} = 1` for ``COMMON``
and :math:`n_{cop} = K` for ``FREE``.

All the selection criteria are minimized. With :math:`\ell_1` the observed log
likelihood of the candidate, :math:`n` the sample size and :math:`\gamma_{i,k}`
the responsibility of component :math:`k` on observation :math:`i`:

.. math::

    \text{BIC} = -2 \, \ell_1 + \nu \log n

.. math::

    \text{ICL} = \text{BIC} - 2 \sum_{i=1}^{n} \sum_{k=1}^{K}
    \gamma_{i,k} \log \gamma_{i,k}

The ``NEC`` criterion is the entropy of the responsibilities divided by the log
likelihood difference with the one component model, and is equal to :math:`1`
for :math:`K = 1`.

The learning algorithms of a chain stage are ``EM``, with an ECM split of the
M-step, ``CEM`` with hard labels and ``SEM`` with simulated labels; the chain is
the sequence of stages run in order, and the same strategy is repeated
``nbTry`` times per candidate from different random starts.

In this version the estimation is declared but not implemented: :meth:`buildAsMixture`
and :meth:`build` raise a ``RuntimeError`` naming the method, after the
configuration has been checked against the sample.

Parameters
----------
marginalFactory : :class:`~openturns.DistributionFactory`
    Family of the one dimensional marginals of every component, optional. A
    ``NormalFactory`` is used by default.
copulaFactory : :class:`~openturns.DistributionFactory`
    Family of the copula of every component, optional. A ``NormalCopulaFactory``
    is used by default. The family must be able to build copulas, checked at
    build time with :meth:`~openturns.Distribution.isCopula`.
nbClusters : 1-d sequence of integer
    Candidate numbers of components, optional. The integers ``1`` to
    ``MixtureFactory-DefaultMaximumNbClusters`` are used by default.

See also
--------
openturns.experimental.MixtureFactoryResult, openturns.Mixture,
openturns.DistributionFactory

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
   * - ``MixtureFactory-DefaultCriterion``
     - ``String``
     - ``BIC``
     - Default selection criterion, one of ``BIC``, ``ICL``, ``NEC``, all of
       them minimized.
   * - ``MixtureFactory-DefaultEpsilon``
     - ``Scalar``
     - ``1.0e-3``
     - Default stopping epsilon of an EM or CEM stage.
   * - ``MixtureFactory-DefaultEpsilonInInit``
     - ``Scalar``
     - ``1.0e-3``
     - Default stopping epsilon of the initialization.
   * - ``MixtureFactory-DefaultInitialization``
     - ``String``
     - ``SMALL_EM``
     - Default initialization strategy, one of ``RANDOM``, ``SMALL_EM``,
       ``SEM_INIT``, ``CEM_INIT``, ``USER_PARTITION``.
   * - ``MixtureFactory-DefaultMaximumIterations``
     - ``UnsignedInteger``
     - ``200``
     - Default maximum number of iterations of a stage of the chain.
   * - ``MixtureFactory-DefaultMaximumIterationsInInit``
     - ``UnsignedInteger``
     - ``5``
     - Default number of iterations of the initialization refinement.
   * - ``MixtureFactory-DefaultMaximumIterationsInInitSem``
     - ``UnsignedInteger``
     - ``100``
     - Default number of iterations of the SEM initialization.
   * - ``MixtureFactory-DefaultMaximumNbClusters``
     - ``UnsignedInteger``
     - ``10``
     - Upper bound of the default candidate numbers of components, which are the
       integers ``1`` to this value.
   * - ``MixtureFactory-DefaultNbTry``
     - ``UnsignedInteger``
     - ``1``
     - Default number of repetitions of the whole strategy per candidate.
   * - ``MixtureFactory-DefaultNbTryInInit``
     - ``UnsignedInteger``
     - ``10``
     - Default number of random starts of the initialization.
   * - ``MixtureFactory-MaximumPartitionDraws``
     - ``UnsignedInteger``
     - ``10``
     - Maximum number of partition draws of the initializer before giving up.
   * - ``MixtureFactory-MaximumReinitializations``
     - ``UnsignedInteger``
     - ``10``
     - Maximum number of empty-component reinitializations per stage.
   * - ``MixtureFactory-MStepMode``
     - ``String``
     - ``EXACT``
     - Default M-step mode, one of ``EXACT``, ``FAST``.
   * - ``MixtureFactory-OptimizerFailurePolicy``
     - ``String``
     - ``THROW``
     - Default policy when an optimizer returns an empty or fully penalized
       point, one of ``THROW``, ``REVERT``.
   * - ``MixtureFactory-SEMMinimumIterations``
     - ``UnsignedInteger``
     - ``50``
     - Minimum number of iterations of a SEM stage, which stops by iteration
       count and has no epsilon rule.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> factory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory())
>>> factory.setNbClusters([3, 1, 2, 2])
>>> print(factory.getNbClusters())
[1,2,3]
>>> factory.setAlgorithms([otexp.MixtureFactory.EM, otexp.MixtureFactory.CEM])
>>> factory.setMaximumIterations([100, 10])
>>> factory.setEpsilons([1.0e-4, 1.0e-4])
>>> factory.getCriterion() == otexp.MixtureFactory.BIC
True
>>> factory.setCriterion(otexp.MixtureFactory.ICL)
>>> factory.getCriterion() == otexp.MixtureFactory.ICL
True
>>> factory.setKeepCandidates(True)
>>> factory.getKeepCandidates()
True
>>> factory.setRandomSeed(42)
>>> factory.getRandomSeed()
42
>>> print(factory.getUserPartition())
[]
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::build
"Build a mixture of joint distributions.

With no argument, returns the empty mixture: this is the registration and
persistence path of the factory, not an estimator.

With a :class:`~openturns.Sample`, selects the model over the candidate grid and
returns the estimated mixture, discarding the diagnostics; use
:meth:`buildAsMixture` to keep them.

With a :class:`~openturns.Point`, raises an exception: a mixture has no fixed
size parameter vector, its layout depends on the number of components, on the
dependence structure and on the marginal and copula parameterizations.

Parameters
----------
sample : 2-d sequence of float
    Data.
parameters : 1-d sequence of float
    Not supported.

Returns
-------
dist : :class:`~openturns.Distribution`
    The estimated mixture, or the empty mixture when called with no argument.

Raises
------
TypeError :
    If the configuration is not consistent with the sample.
ValueError :
    If the sample dimension is smaller than 2.
RuntimeError :
    If called with a parameter vector, or with a sample, the estimation not
    being implemented in this version.

See also
--------
openturns.experimental.MixtureFactory.buildAsMixture"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::buildAsMixture
"Build the mixture selected over the candidate grid, with its diagnostics.

This is the entry point of the estimation: the grid of candidate numbers of
components and dependence structures is explored, every cell is fitted, and the
best one is selected. The mixture is the return value and the diagnostics of the
selected candidate are returned with it: the binding turns the diagnostics
reference argument of the C++ method into an output value, so the argument is
not passed from Python.

The number of components :math:`K`, the weights, the marginals and the copulas
are read from the returned :class:`~openturns.Mixture`; the diagnostics carry
the criteria values, the responsibilities, the labels, the convergence state and
the outcome of the other cells of the grid.

Parameters
----------
sample : 2-d sequence of float
    Data.

Returns
-------
dist : :class:`~openturns.Mixture`
    The estimated mixture.
diagnostics : :class:`~openturns.experimental.MixtureFactoryResult`
    The diagnostics of the selected candidate.

Raises
------
TypeError :
    If the configuration is not consistent with the sample, typically an empty
    sample, a sample of less than two observations, a non finite observation, a
    number of iterations per stage whose size is neither 1 nor the size of the
    algorithm chain.
ValueError :
    If the sample dimension is smaller than 2, a case where the copula is the
    identity and the model is a univariate mixture, out of scope.
RuntimeError :
    The estimation not being implemented in this version.

See also
--------
openturns.experimental.MixtureFactoryResult,
openturns.experimental.MixtureFactory.setKeepCandidates"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::buildEstimator
"Build the distribution and the parameter distribution.

The parameter distribution of a mixture model has no simple finite dimensional
asymptotic form and is returned empty. The returned object is the base
:class:`~openturns.DistributionFactoryResult`, so the diagnostics of the mixture,
the criteria, the responsibilities and the candidate grid are lost: use
:meth:`buildAsMixture` to keep them.

Parameters
----------
sample : 2-d sequence of float
    Data.

Returns
-------
result : :class:`~openturns.DistributionFactoryResult`
    The estimated distribution, an empty parameter distribution and the observed
    log likelihood.

See also
--------
openturns.DistributionFactoryResult,
openturns.experimental.MixtureFactory.buildAsMixture"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMarginalFactory
"Marginal family accessor: the family of every one dimensional marginal of every
component.

The univariate and continuous check of the fitted marginals is done at build
time, when the factory has actually been run on the sample, because it needs an
instance of the family.

Parameters
----------
marginalFactory : :class:`~openturns.DistributionFactory`
    Family of the one dimensional marginals of every component."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMarginalFactory
"Marginal family accessor: the family of every one dimensional marginal of every
component.

Returns
-------
marginalFactory : :class:`~openturns.DistributionFactory`
    Family of the one dimensional marginals of every component."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setCopulaFactory
"Copula family accessor: the family of the copula of every component.

The copula check of the fitted copulas, :meth:`~openturns.Distribution.isCopula`
and the dimension, is done at build time for the same reason.

Parameters
----------
copulaFactory : :class:`~openturns.DistributionFactory`
    Family of the copula of every component."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getCopulaFactory
"Copula family accessor: the family of the copula of every component.

Returns
-------
copulaFactory : :class:`~openturns.DistributionFactory`
    Family of the copula of every component."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setNbClusters
"Candidate numbers of components accessor.

The setter sorts and deduplicates the collection, so the stored value is always
strictly increasing: the grid order is the last tie-break of the selection, so
the stored order is part of the result. A non positive value is rejected.

Parameters
----------
nbClusters : 1-d sequence of integer
    Candidate numbers of components."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getNbClusters
"Candidate numbers of components accessor.

Returns
-------
nbClusters : 1-d sequence of integer
    Candidate numbers of components, strictly increasing."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setModelTypes
"Candidate dependence structures accessor.

Parameters
----------
modelTypes : 1-d sequence of integer
    Values of the ``ModelType`` enum: ``0 INDEPENDENT``, ``1 COMMON``,
    ``2 FREE``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getModelTypes
"Candidate dependence structures accessor.

Returns
-------
modelTypes : 1-d sequence of integer
    Values of the ``ModelType`` enum: ``0 INDEPENDENT``, ``1 COMMON``,
    ``2 FREE``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setAlgorithms
"Algorithm chain accessor.

The size consistency of the per stage settings is checked at build time, so the
order in which the setters are called never matters.

Parameters
----------
algorithms : 1-d sequence of integer
    Values of the ``Algorithm`` enum: ``0 EM``, ``1 CEM``, ``2 SEM``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getAlgorithms
"Algorithm chain accessor.

Returns
-------
algorithms : 1-d sequence of integer
    Values of the ``Algorithm`` enum: ``0 EM``, ``1 CEM``, ``2 SEM``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumIterations
"Maximum number of iterations per stage accessor, size one broadcast to every
stage.

The size consistency with the algorithm chain is checked at build time, so the
order in which the setters are called never matters.

Parameters
----------
maximumIterations : 1-d sequence of integer
    Maximum number of iterations of every stage, strictly positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumIterations
"Maximum number of iterations per stage accessor.

Returns
-------
maximumIterations : 1-d sequence of integer
    Maximum number of iterations of every stage."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setEpsilons
"Stopping epsilon per stage accessor, size one broadcast to every stage.

The SEM stage ignores its epsilon and stops by iteration count. The size
consistency with the algorithm chain is checked at build time.

Parameters
----------
epsilons : 1-d sequence of float
    Stopping epsilon of every stage, non negative; zero means that the stage
    stops by iteration count."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getEpsilons
"Stopping epsilon per stage accessor.

Returns
-------
epsilons : :class:`~openturns.Point`
    Stopping epsilon of every stage."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setCriterion
"Selection criterion accessor, minimized over the candidate grid.

Parameters
----------
criterion : int
    Value of the ``Criterion`` enum: ``0 BIC``, ``1 ICL``, ``2 NEC``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getCriterion
"Selection criterion accessor, minimized over the candidate grid.

Returns
-------
criterion : int
    Value of the ``Criterion`` enum: ``0 BIC``, ``1 ICL``, ``2 NEC``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setInitialization
"Initialization strategy accessor.

Parameters
----------
initialization : int
    Value of the ``Initialization`` enum: ``0 RANDOM``, one random partition with
    a non empty component; ``1 SMALL_EM``, ``nbTryInInit`` random partitions
    each refined by a few EM iterations, the best log likelihood kept;
    ``2 SEM_INIT``, as ``SMALL_EM`` with SEM iterations; ``3 CEM_INIT``, as
    ``SMALL_EM`` with CEM iterations; ``4 USER_PARTITION``, the labels given by
    :meth:`setUserPartition`."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getInitialization
"Initialization strategy accessor.

Returns
-------
initialization : int
    Value of the ``Initialization`` enum: ``0 RANDOM``, ``1 SMALL_EM``,
    ``2 SEM_INIT``, ``3 CEM_INIT``, ``4 USER_PARTITION``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setNbTry
"Number of repetitions of the whole strategy per candidate accessor.

Parameters
----------
nbTry : int
    Number of repetitions of the whole strategy per candidate, strictly
    positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getNbTry
"Number of repetitions of the whole strategy per candidate accessor.

Returns
-------
nbTry : int
    Number of repetitions of the whole strategy per candidate."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setNbTryInInit
"Number of random starts of the initialization accessor.

Parameters
----------
nbTryInInit : int
    Number of random starts of the initialization, strictly positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getNbTryInInit
"Number of random starts of the initialization accessor.

Returns
-------
nbTryInInit : int
    Number of random starts of the initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumIterationsInInit
"Maximum number of iterations of the initialization accessor.

Parameters
----------
maximumIterationsInInit : int
    Maximum number of iterations of the initialization refinement, strictly
    positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumIterationsInInit
"Maximum number of iterations of the initialization accessor.

Returns
-------
maximumIterationsInInit : int
    Maximum number of iterations of the initialization refinement."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setEpsilonInInit
"Stopping epsilon of the initialization accessor.

Parameters
----------
epsilonInInit : float
    Stopping epsilon of the initialization, non negative; zero means that the
    initialization stops by iteration count."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getEpsilonInInit
"Stopping epsilon of the initialization accessor.

Returns
-------
epsilonInInit : float
    Stopping epsilon of the initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumIterationsInInitSem
"Maximum number of iterations of the SEM initialization accessor.

The value must be at least ``MixtureFactory-SEMMinimumIterations`` because a SEM
stage stops by iteration count and has no epsilon rule.

Parameters
----------
maximumIterationsInInitSem : int
    Maximum number of iterations of the SEM initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumIterationsInInitSem
"Maximum number of iterations of the SEM initialization accessor.

Returns
-------
maximumIterationsInInitSem : int
    Maximum number of iterations of the SEM initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumReinitializations
"Maximum number of empty-component reinitializations per stage accessor.

Parameters
----------
maximumReinitializations : int
    Maximum number of empty-component reinitializations per stage, strictly
    positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumReinitializations
"Maximum number of empty-component reinitializations per stage accessor.

Returns
-------
maximumReinitializations : int
    Maximum number of empty-component reinitializations per stage."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumPartitionDraws
"Maximum number of partition draws of the initializer accessor.

Parameters
----------
maximumPartitionDraws : int
    Maximum number of partition draws of the initializer before giving up,
    strictly positive."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumPartitionDraws
"Maximum number of partition draws of the initializer accessor.

Returns
-------
maximumPartitionDraws : int
    Maximum number of partition draws of the initializer before giving up."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMStepMode
"M-step mode accessor.

Parameters
----------
mStepMode : int
    Value of the ``MStepMode`` enum: ``0 EXACT``, each block of the M-step is
    maximized to convergence with the configured solver, ECM style; ``1 FAST``,
    each block is maximized with a limited inner budget, so that a stage is a
    partial block coordinate descent step, protected by the monotonicity guard."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMStepMode
"M-step mode accessor.

Returns
-------
mStepMode : int
    Value of the ``MStepMode`` enum: ``0 EXACT``, ``1 FAST``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setOptimizerFailurePolicy
"Optimizer failure policy accessor: behaviour when an optimizer returns an empty
or fully penalized point.

Parameters
----------
optimizerFailurePolicy : int
    Value of the ``OptimizerFailurePolicy`` enum: ``0 THROW``, raise an exception
    naming the candidate and the iteration; ``1 REVERT``, log a warning and keep
    the previous parameters."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getOptimizerFailurePolicy
"Optimizer failure policy accessor: behaviour when an optimizer returns an empty
or fully penalized point.

Returns
-------
optimizerFailurePolicy : int
    Value of the ``OptimizerFailurePolicy`` enum: ``0 THROW``, ``1 REVERT``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setRandomSeed
"Random seed accessor. A deterministic seed of zero is used by default, so a
default constructed factory is fully reproducible.

Parameters
----------
randomSeed : int
    Random seed."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getRandomSeed
"Random seed accessor.

Returns
-------
randomSeed : int
    Random seed."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setKeepCandidates
"Keep the candidate collection flag accessor. When true,
:meth:`~openturns.experimental.MixtureFactoryResult.getCandidates` carries the
outcome of every cell of the grid.

Parameters
----------
keepCandidates : bool
    Whether the diagnostics carry the outcome of every cell of the grid."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getKeepCandidates
"Keep the candidate collection flag accessor.

Returns
-------
keepCandidates : bool
    Whether the diagnostics carry the outcome of every cell of the grid."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setUserPartition
"User partition accessor: one label per observation, in ``0..K-1``, used by the
``USER_PARTITION`` initialization.

Parameters
----------
labels : 1-d sequence of integer
    One label per observation, in ``0..K-1``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getUserPartition
"User partition accessor: one label per observation, in ``0..K-1``, used by the
``USER_PARTITION`` initialization.

Returns
-------
labels : 1-d sequence of integer
    One label per observation, in ``0..K-1``."
