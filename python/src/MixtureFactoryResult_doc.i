%feature("docstring") OT::MixtureFactoryResult
R"RAW(Diagnostics of the estimation of a mixture of joint distributions.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The diagnostics filled by :meth:`~openturns.experimental.MixtureFactory.buildAsMixture`.
The estimated mixture is the return value of that method, so nothing of the
mixture is duplicated here: the number of components, the weights, the marginals
and the copulas are read from the returned :class:`~openturns.Mixture`.

What is stored here is the data that a mixture cannot express: the
responsibilities and the labels of the observations, the criteria values, the
observed and completed log-likelihoods, the entropy of the responsibilities, the
dependence structure that was requested and the one that was optimized, the
convergence state of the algorithm chain, and the outcome of the other cells of
the candidate grid.

The model type, the criterion and the algorithm chain values are unsigned
integers matching the values of the corresponding enums of
:class:`~openturns.experimental.MixtureFactory`: model type ``0 INDEPENDENT``,
``1 COMMON``, ``2 FREE``; criterion ``0 BIC`` (Bayesian Information Criterion),
``1 ICL`` (Integrated Completed Likelihood), ``2 NEC`` (Normalized Entropy
Criterion); algorithm ``0 EM`` (Expectation-Maximization), ``1 CEM``
(Classification EM), ``2 SEM`` (Stochastic EM).

The object is read-only from Python: its setters are reserved for the
estimation engine and for the serialisation mechanisms.

See also
--------
openturns.experimental.MixtureFactory, openturns.Mixture

Examples
--------
>>> import openturns.experimental as otexp
>>> result = otexp.MixtureFactoryResult()
>>> result.getFeasible()
False
>>> result.getBIC()
inf
>>> len(result.getCandidates())
0
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getLogLikelihood
"Observed log-likelihood of the estimated mixture accessor.

Returns
-------
logLikelihood : float
    Observed log-likelihood of the estimated mixture."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getCompletedLogLikelihood
"Completed log-likelihood of the estimated mixture accessor.

The completed log-likelihood is the log-likelihood of the observations assigned
to their Maximum A Posteriori (MAP) component, the objective a ``CEM``
(Classification EM) stage maximizes. It is a total over the observations, and it
is at most the observed log-likelihood: the two are equal only when the posterior
of every observation is degenerate, since the classification commits each
observation to one component where the observed likelihood sums over all of
them.

Returns
-------
completedLogLikelihood : float
    Completed log-likelihood of the estimated mixture."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getEntropy
"Entropy of the responsibilities accessor.

With :math:`\gamma_{i,k}` the responsibility of component :math:`k` on
observation :math:`i`, :math:`n` the sample size and :math:`K` the number of
components, the entropy is

.. math::

    H = -\sum_{i=1}^{n} \sum_{k=1}^{K} \gamma_{i,k} \log \gamma_{i,k}.

It is a total over the observations, so that the ICL (Integrated Completed
Likelihood) satisfies :math:`\mathrm{ICL} = \mathrm{BIC} + 2 H / n`. It is zero
when the responsibilities are hard, which is the case of a candidate whose last
stage is ``CEM``.

Returns
-------
entropy : float
    Entropy of the responsibilities of the estimated mixture."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getBIC
"Bayesian Information Criterion accessor.

Returns
-------
bic : float
    Bayesian Information Criterion divided by the sample size, minimized by the
    selection; dividing by the sample size does not change the selection."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getICL
"Integrated Completed Likelihood accessor.

Returns
-------
icl : float
    Integrated Completed Likelihood divided by the sample size, minimized by the
    selection. It is equal to the BIC when the final responsibilities are hard,
    which is the case of a candidate whose last stage is ``CEM``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getNEC
"Normalized Entropy Criterion accessor.

Returns
-------
nec : float
    Normalized Entropy Criterion, the entropy of the responsibilities divided by
    the log-likelihood gain over the best one component candidate, minimized by
    the selection. A value of ``+inf`` means that the candidate does not have a
    positive gain, which includes every one component candidate."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getCriterion
"Selected criterion accessor.

Returns
-------
criterion : int
    Value of the ``MixtureFactory::Criterion`` enum: ``0 BIC``, ``1 ICL``,
    ``2 NEC``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getModelType
"Model type requested by the user accessor.

Returns
-------
modelType : int
    Value of the ``MixtureFactory::ModelType`` enum: ``0 INDEPENDENT``,
    ``1 COMMON``, ``2 FREE``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getEffectiveModelType
"Model type actually optimized accessor.

It differs from :meth:`getModelType` when the requested
structure was degenerate for the given copula family, for example a ``COMMON``
structure on a family whose parameter space is empty, in which case the
``INDEPENDENT`` structure is optimized instead.

Returns
-------
effectiveModelType : int
    Value of the ``MixtureFactory::ModelType`` enum: ``0 INDEPENDENT``,
    ``1 COMMON``, ``2 FREE``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getResponsibilities
"Responsibilities accessor.

Returns
-------
responsibilities : :class:`~openturns.Sample`
    One row per observation, with :math:`K` nonnegative entries summing to one,
    where :math:`K` is the number of components."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getLabels
"Maximum A Posteriori (MAP) labels accessor.

Returns
-------
labels : 1-d sequence of integer
    One label per observation, in ``0..K-1``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getAlgorithmChain
"Algorithm chain of the selected candidate accessor.

Returns
-------
algorithmChain : 1-d sequence of integer
    Values of the ``MixtureFactory::Algorithm`` enum: ``0 EM``, ``1 CEM``,
    ``2 SEM``."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getIterations
"Total number of iterations over the stages of the chain accessor.

Returns
-------
iterations : int
    Total number of iterations over the stages of the chain."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getConverged
"Convergence flag of the last stage of the chain accessor.

Returns
-------
converged : bool
    Whether the last stage of the chain met its stopping rule."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getFeasible
"Feasibility flag accessor.

Returns
-------
feasible : bool
    False when the candidate could not be fitted."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getDiagnostic
"Reason of the infeasibility accessor.

Returns
-------
diagnostic : str
    Reason of the infeasibility, empty when the candidate is feasible."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureFactoryResult::getCandidates
"Results of the cells of the candidate grid accessor.

Sorted by the selected criterion and the tie-breaking rules of the
:class:`~openturns.experimental.MixtureFactory`, the selected candidate first.
A cell carries the diagnostics of its fit but not its mixture: only the selected
mixture is returned by :meth:`~openturns.experimental.MixtureFactory.buildAsMixture`.
Empty when :meth:`~openturns.experimental.MixtureFactory.setKeepCandidates` is
false on the factory.

Returns
-------
candidates : :class:`~openturns.experimental.MixtureFactoryResultCollection`
    The diagnostics of every cell of the grid."
