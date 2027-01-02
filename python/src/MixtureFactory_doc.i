%feature("docstring") OT::MixtureFactory
R"RAW(Mixture of joint distributions factory.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Estimates a mixture of joint distributions and selects the model over a grid of
candidate numbers of components and dependence structures. Each component is a
joint distribution built from one continuous univariate marginal per input
dimension and one copula, and a component of a one dimensional sample is its
marginal alone. All the marginals belong to the family given by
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

A sample of dimension one is supported: its copula is the identity, so every
candidate is optimized as the ``INDEPENDENT`` structure and the components are
univariate mixtures of the marginal family. The effective model type then reads
``INDEPENDENT`` whatever structure was requested.

The proportions of the components are either free (``FREE_PROPORTIONS``, the
default) or equal (``EQUAL_PROPORTIONS``). With free proportions the weights
:math:`\tau_k` are estimated from the responsibilities and sum to one; with
equal proportions they are fixed to :math:`1/K` and are not estimated, which
removes the :math:`K - 1` weight term from the parameter count.

With :math:`q_m` the parameter dimension of the marginal family, :math:`q_{cop}`
the parameter dimension of the copula family and :math:`n_{cop}` the number of
distinct copula parameter vectors, the number of estimated parameters of a
candidate is

.. math::

    \nu = (K - 1) + K \, d \, q_m + n_{cop} \, q_{cop}

with :math:`n_{cop} = 0` for ``INDEPENDENT``, :math:`n_{cop} = 1` for ``COMMON``
and :math:`n_{cop} = K` for ``FREE``. With equal proportions the :math:`K - 1`
weight term is zero.

All the selection criteria are minimized. With :math:`\ell` the observed log
likelihood of the candidate, :math:`n` the sample size and :math:`\gamma_{i,k}`
the responsibility of component :math:`k` on observation :math:`i`, the BIC
(Bayesian Information Criterion) and the ICL (Integrated Completed Likelihood)
are divided by :math:`n`, as :meth:`~openturns.FittingTest.BIC` does, so that
their values are comparable across samples:

.. math::

    \text{BIC} = \frac{-2 \, \ell + \nu \log n}{n}

.. math::

    \text{ICL} = \text{BIC} - \frac{2}{n} \sum_{i=1}^{n} \sum_{k=1}^{K}
    \gamma_{i,k} \log \gamma_{i,k}

The ``NEC`` (Normalized Entropy Criterion) is the entropy of the
responsibilities divided by the total log likelihood gain over the best one
component candidate,

.. math::

    \text{NEC} = \frac{-\sum_{i=1}^{n} \sum_{k=1}^{K}
    \gamma_{i,k} \log \gamma_{i,k}}{\ell - \ell_1},

and is infinite when the gain is not positive, which includes every one
component candidate. The gain is measured against the best feasible one
component candidate of the grid, so the ``NEC`` discriminates candidates only
when the grid contains at least one feasible one component candidate. When it
does not, every ``NEC`` is infinite and the selection falls back to the next
keys of its order: the parameter count, the number of components and the
dependence structure.

The learning algorithms of a chain stage are ``EM`` (Expectation-Maximization),
with an ``ECM`` (Expectation/Conditional Maximization) split of the M-step
(Maximization step), ``CEM`` (Classification EM), which maximizes the
classification log-likelihood of the hard labels and ends with hard
responsibilities so that its ``ICL`` equals its ``BIC``, and ``SEM`` (Stochastic
EM), which draws the labels and keeps the best state of its iterations. The
chain is the sequence of stages run in order, and the same strategy is repeated
``nbTry`` times per candidate from different random starts.

A stage stops when the relative change of its objective,
:math:`|\ell^{(t)} - \ell^{(t-1)}| / (1 + |\ell^{(t)}|)`, is at most its
epsilon, or when its iteration budget is used. The objective is the observed
log likelihood for ``EM`` and the classification log likelihood for ``CEM``.
``SEM`` has no epsilon rule and stops by iteration count only; it never reports
convergence.

The default iteration budget of 200 is a safety cap, not a convergence
assumption: on a well-conditioned sample the relative epsilon rule stops the
stage well before it, and on a pathological one the cap bounds the work. The
default ``nbTry`` of one repetition is enough because the initialization already
draws ``nbTryInInit`` starts and keeps the best one; a user who wants
independent restarts of the whole chain raises ``nbTry``.

The feasibility of a candidate is checked per component. With
:math:`N_k = \sum_i \gamma_{i,k}` the effective size of component :math:`k`,
:math:`q_m` the parameter dimension of the marginal family and :math:`q_{cop}`
the parameter dimension of the copula family, a component must satisfy
:math:`N_k \geq q_m + 2`, and :math:`N_k \geq q_{cop} + 2` when it carries its
own copula parameter vector (``FREE``). A ``COMMON`` structure checks its
single pooled mass, which is the sample size, against :math:`q_{cop} + 2`, and an
``INDEPENDENT`` structure has no copula constraint. A candidate below the bound
is infeasible and reports the reason in its diagnostics. A ``USER_PARTITION``
whose length or labels are wrong, or which leaves a component below the bound,
raises an exception as a configuration error. A partition fit which the data
makes impossible, such as a copula which its family cannot estimate on the
component pseudo-data or a projection of the initializer outside its
optimization box, makes the candidate infeasible and keeps the reason in its
diagnostics, so the other cells are still fitted.

The estimation needs the optimization boxes of the M-step,
:meth:`setMarginalOptimizationBounds` and
:meth:`setCopulaOptimizationBounds`: every block of the M-step is optimized on
the unit cube of its box, so a box which is not closed on one of its coordinates
cannot be used, and a fit without the box it needs reports the missing
configuration. A grid whose cells are all infeasible raises a ``RuntimeError``
carrying the reason of every cell.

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
   * - ``MixtureFactory-CriterionComparisonTolerance``
     - ``Scalar``
     - ``1.0e-9``
     - Grading resolution of the criteria, relative to their magnitude. The
       criterion of a candidate is graded as the integer part of the criterion
       divided by a bucket equal to this tolerance times the largest absolute
       criterion of the feasible grid, and candidates with the same grade are
       considered equal. The tie-breaking rules of the selection then decide.
       This is a bucket width shared by the whole grid, not a pairwise
       comparison tolerance.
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
   * - ``MixtureFactory-DefaultProportions``
     - ``String``
     - ``FREE``
     - Default proportions of the components, ``FREE`` to estimate one weight
       per component or ``EQUAL`` to fix every weight to :math:`1/K`.
   * - ``MixtureFactory-TightInnerMaximumAbsoluteError``
     - ``Scalar``
     - ``1.0e-8``
     - Stopping value of the solver of a block of the M-step in ``TIGHT`` mode,
       the ``rhoEnd`` of Cobyla, which is the size the simplex of the solver
       shrinks to before stopping.
   * - ``MixtureFactory-TightInnerMaximumCallsNumber``
     - ``UnsignedInteger``
     - ``1000``
     - Budget of objective evaluations of the solver of a block of the M-step in
       ``TIGHT`` mode.
   * - ``MixtureFactory-FastInnerMaximumAbsoluteError``
     - ``Scalar``
     - ``1.0e-2``
     - Stopping value of the solver of a block of the M-step in ``FAST`` mode, a
       coarse value so that the block stops early and one outer iteration is a
       partial block coordinate descent step.
   * - ``MixtureFactory-FastInnerMaximumCallsNumber``
     - ``UnsignedInteger``
     - ``50``
     - Budget of objective evaluations of the solver of a block of the M-step in
       ``FAST`` mode.
   * - ``MixtureFactory-MonotonicityTolerance``
     - ``Scalar``
     - ``1.0e-6``
     - Decrease of the stage objective (observed log-likelihood for ``EM`` and
       ``SEM``, classification log-likelihood for ``CEM``) the monotonicity
       guard of the loop still accepts: a smaller decrease is the rounding of
       the log sum exp, not the approximation of the marginal blocks.
   * - ``MixtureFactory-MaximumPartitionDraws``
     - ``UnsignedInteger``
     - ``10``
     - Maximum number of random partition draws of the ``RANDOM``
       initialization before the candidate is declared infeasible.
   * - ``MixtureFactory-MaximumReinitializations``
     - ``UnsignedInteger``
     - ``10``
     - Maximum number of empty-component reinitializations per stage.
   * - ``MixtureFactory-MStepMode``
     - ``String``
     - ``TIGHT``
     - Default M-step mode, one of ``TIGHT``, ``FAST``.
   * - ``MixtureFactory-OptimizerFailurePolicy``
     - ``String``
     - ``THROW``
     - Default policy when an optimizer returns an empty or fully penalized
       point, one of ``THROW``, ``REVERT``.
   * - ``MixtureFactory-UniformScoreClamp``
     - ``Scalar``
     - ``1.0e-12``
     - Clamp of the marginal CDF (cumulative distribution function) before
       the copula density is evaluated during the optimization, must be in the
       interval ``(0, 0.5)``: a copula density can be zero or infinite on the
       boundary of the unit cube, and a score
       which is exactly ``0`` or ``1`` makes the component log-density useless.
       The reported likelihood, responsibilities and criteria are rescored on
       the raw CDF, as the returned joint distribution evaluates them, so the
       clamp does not affect the diagnostics of the returned mixture.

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

With no argument, returns the default mixture, which contains one default
atom: this is the registration and persistence path of the factory, not an
estimator.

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
    The estimated mixture, or the default mixture, which contains one default
    atom, when called with no argument.

Raises
------
TypeError :
    If the configuration is not consistent with the sample, including a
    missing optimization box when a block of the M-step has free parameters.
ValueError :
    If the sample dimension is smaller than 1.
RuntimeError :
    If called with a parameter vector; or with a sample, if no candidate of the
    grid could be fitted, with the reason of every cell.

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
    algorithm chain, or a missing optimization box when a block of the M-step
    has free parameters.
ValueError :
    If the sample dimension is smaller than 1.
RuntimeError :
    If no candidate of the grid could be fitted, with the reason of every cell.

See also
--------
openturns.experimental.MixtureFactoryResult,
openturns.experimental.MixtureFactory.setKeepCandidates"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::buildEstimator
"Build the distribution and the parameter distribution.

The parameter distribution of a mixture model has no simple finite dimensional
asymptotic form, so no estimate of it is available: the parameter distribution
is a default constructed distribution, kept as a placeholder and not as the
sampling distribution of the estimator. The returned object is the base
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
    The estimated distribution and a placeholder parameter distribution, whose
    default distribution carries no estimate of the parameter uncertainty. The
    returned type has no log likelihood accessor: use :meth:`buildAsMixture` to
    get the log likelihood and the other diagnostics of the fit.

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
    Values of the ``Algorithm`` enum: ``0 EM`` (Expectation-Maximization),
    ``1 CEM`` (Classification EM), ``2 SEM`` (Stochastic EM). ``CEM`` maximizes
    the classification log-likelihood and ends with hard responsibilities;
    ``SEM`` stops by iteration count, keeps its best state and reports that it
    did not converge."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getAlgorithms
"Algorithm chain accessor.

Returns
-------
algorithms : 1-d sequence of integer
    Values of the ``Algorithm`` enum: ``0 EM`` (Expectation-Maximization),
    ``1 CEM`` (Classification EM), ``2 SEM`` (Stochastic EM). ``CEM`` maximizes
    the classification log-likelihood and ends with hard responsibilities;
    ``SEM`` stops by iteration count, keeps its best state and reports that it
    did not converge."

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

A stage stops when the relative change of its objective,
``abs(ell(t) - ell(t - 1)) / (1 + abs(ell(t)))``, is at most its epsilon. The
SEM stage ignores its epsilon and stops by iteration count. The size
consistency with the algorithm chain is checked at build time.

Parameters
----------
epsilons : 1-d sequence of float
    Stopping epsilon of every stage, non negative; zero means that the stage
    stops only when its objective is exactly unchanged."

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
    Value of the ``Criterion`` enum: ``0 BIC`` (Bayesian Information
    Criterion), ``1 ICL`` (Integrated Completed Likelihood), ``2 NEC``
    (Normalized Entropy Criterion)."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getCriterion
"Selection criterion accessor, minimized over the candidate grid.

Returns
-------
criterion : int
    Value of the ``Criterion`` enum: ``0 BIC`` (Bayesian Information
    Criterion), ``1 ICL`` (Integrated Completed Likelihood), ``2 NEC``
    (Normalized Entropy Criterion)."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setProportions
"Component proportions accessor.

Parameters
----------
proportions : int
    Value of the ``Proportions`` enum: ``0 FREE_PROPORTIONS`` estimates one
    weight per component, the weights summing to one; ``1 EQUAL_PROPORTIONS``
    fixes every weight to :math:`1/K`, so that no weight is estimated. The names
    are prefixed because the class already has a ``FREE`` model type."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getProportions
"Component proportions accessor.

Returns
-------
proportions : int
    Value of the ``Proportions`` enum: ``0 FREE_PROPORTIONS``, ``1
    EQUAL_PROPORTIONS``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setInitialization
"Initialization strategy accessor.

Parameters
----------
initialization : int
    Value of the ``Initialization`` enum: ``0 RANDOM``, one random partition with
    a non empty component; ``1 SMALL_EM``, ``nbTryInInit`` random partitions
    each refined by a few Expectation-Maximization (EM) iterations, the best log
    likelihood kept; ``2 SEM_INIT``, as ``SMALL_EM`` with Stochastic EM (SEM)
    iterations; ``3 CEM_INIT``, as ``SMALL_EM`` with Classification EM (CEM)
    iterations; ``4 USER_PARTITION``, the labels given by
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
    Stopping epsilon of the initialization, non negative. For ``SMALL_EM`` and
    ``CEM_INIT`` the refinement stops when the relative change of its objective,
    ``abs(ell(t) - ell(t - 1)) / (1 + abs(ell(t)))``, is at most this value, so
    zero stops it only when its objective is exactly unchanged, as
    :meth:`setEpsilons` does for the stages; it does not disable the rule.
    ``SEM_INIT`` has no epsilon rule and stops by iteration count only."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getEpsilonInInit
"Stopping epsilon of the initialization accessor.

Returns
-------
epsilonInInit : float
    Stopping epsilon of the initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMaximumIterationsInInitSem
"Maximum number of iterations of the Stochastic EM (SEM) initialization
accessor.

The value must be strictly positive. A SEM stage stops by iteration count and
has no epsilon rule, so this budget is its only stopping rule and no minimum is
imposed: a short refinement is a legitimate choice.

Parameters
----------
maximumIterationsInInitSem : int
    Maximum number of iterations of the SEM initialization."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMaximumIterationsInInitSem
"Maximum number of iterations of the Stochastic EM (SEM) initialization
accessor.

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
    Value of the ``MStepMode`` enum: ``0 TIGHT``, each block of the M-step
    (Maximization step) is given the tight solver budget, so it converges as
    much as the configured solver allows, Expectation/Conditional Maximization
    (ECM) style; ``1 FAST``, each block is maximized with a limited inner
    budget, so that a stage is a partial block coordinate descent step,
    protected by the monotonicity guard."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMStepMode
"M-step mode accessor.

Returns
-------
mStepMode : int
    Value of the ``MStepMode`` enum: ``0 TIGHT``, ``1 FAST``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setOptimizerFailurePolicy
"Optimizer failure policy accessor: behaviour when an optimizer returns an empty
or fully penalized point.

Parameters
----------
optimizerFailurePolicy : int
    Value of the ``OptimizerFailurePolicy`` enum: ``0 THROW``, the failed
    optimization makes its own cell infeasible, the reason is recorded and the
    other cells of the grid are still fitted; an exception is raised only when
    no cell of the grid could be fitted. ``1 REVERT``, log a warning and keep
    the parameters of the beginning of the stage, so that the same cell can
    continue with its next stage."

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

The seed drives every random draw of a fit: the initial partitions, the SEM
labels and the reinitializations of empty components. Each cell of the candidate
grid is reseeded with a value derived from it and from the position of the cell,
so the result does not depend on the evaluation order. The global random
generator state of the caller is saved before the fit and restored after it,
including when the fit raises.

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

The labels describe a partition in exactly ``K`` components: call
:meth:`setNbClusters` with ``[K]`` for this count, because the default
candidate counts also try values of ``K`` which the labels do not describe and
the grid stops on the first one. Several dependence structures can still be
compared for that count.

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

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::BuildClusters
"Partition a sample into clusters according to the given labels.

Static helper, with the same signature as the one of the ``otmixmod`` module.

Parameters
----------
data : 2-d sequence of float
    The sample to partition.
labels : 1-d sequence of integer
    One label per observation of ``data``, in ``0..nbClusters-1``.
nbClusters : int
    The number of clusters.

Returns
-------
clusters : sequence of :class:`~openturns.Sample`
    One sample per cluster, in the order of the data: ``clusters[k]`` holds
    every observation whose label is :math:`k`.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> data = ot.Sample([[0.0, 1.0], [2.0, 3.0], [4.0, 5.0]])
>>> clusters = otexp.MixtureFactory.BuildClusters(data, ot.Indices([0, 1, 0]), 2)
>>> print(len(clusters))
2
>>> print(clusters[0].getSize())
2"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setMarginalOptimizationBounds
"Optimization box of the marginal parameters. An interval of the parameter
dimension of the marginal family, closed on every coordinate, reused for every
marginal of every component. The M-step of the estimation normalizes the box to
the unit cube, so that the step of the derivative free solver has the same
meaning on every coordinate; an open coordinate cannot be normalized, and the
setter rejects it. When the box is not set, the estimation throws. The
initialization is an unconstrained fit, so its parameters can lie outside of the
box: they are projected on the box before the iterations, and the estimation
then returns the constrained estimate.

Parameters
----------
marginalOptimizationBounds : Interval
    The closed box of the marginal parameters, of the parameter dimension of the
    marginal family."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getMarginalOptimizationBounds
"Optimization box of the marginal parameters accessor.

Returns
-------
marginalOptimizationBounds : Interval
    The closed box of the marginal parameters, empty when it is not set."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::setCopulaOptimizationBounds
"Optimization box of the copula parameters. An interval of the parameter
dimension of the copula family, closed on every coordinate, reused for every
copula of every component. The COMMON structure fits one vector of parameters
for all the components, the FREE structure fits one vector per component, both
in this box; the INDEPENDENT structure has no copula parameter, so the box is
not used. When the structure needs a copula optimization and the box is not set,
the estimation throws. The initialization is an unconstrained fit, so its
parameters can lie outside of the box: they are projected on the box before the
iterations, and the estimation then returns the constrained estimate.

Parameters
----------
copulaOptimizationBounds : Interval
    The closed box of the copula parameters, of the parameter dimension of the
    copula family."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactory::getCopulaOptimizationBounds
"Optimization box of the copula parameters accessor.

Returns
-------
copulaOptimizationBounds : Interval
    The closed box of the copula parameters, empty when it is not set."
