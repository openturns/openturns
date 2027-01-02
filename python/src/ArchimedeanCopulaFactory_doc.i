%feature("docstring") OT::ArchimedeanCopulaFactory
R"RAW(Base class of the one-parameter Archimedean copula factories.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

This class cannot be instantiated directly. It implements the three-stage
fitting cascade shared by the Archimedean copula families:

1. Kendall's tau: the monotone relation :math:`\theta\mapsto\tau(\theta)` is
   inverted in closed form when the family provides one, or by Brent over the
   bounds of :meth:`getThetaBounds` when the derived class only supplies
   :meth:`KendallTauFromParameter`;
2. Spearman's rho, by Brent inversion of the monotone relation
   :math:`\theta\mapsto\rho_S(\theta)` over the same bounds;
3. the maximum log-likelihood, evaluated in log space on rank-based
   pseudo-observations.

A derived factory supplies the family-specific relations
:math:`\theta\mapsto\tau(\theta)` and :math:`\theta\mapsto\rho_S(\theta)`,
the mean log-likelihood, and optionally its analytical gradient, through the
hooks below. Its trial copulas are built by its
``buildAsXCopula(parameters)`` method.

See Also
--------
:class:`~openturns.DistributionFactory`, :class:`~openturns.ClaytonCopulaFactory`

Notes
-----
The following :class:`~openturns.ResourceMap` keys are used:

- ``ArchimedeanCopulaFactory-AbsolutePrecision`` (``Scalar``, default: ``1e-14``): absolute precision of the Brent solver used to invert Kendall's tau and Spearman's rho.
- ``ArchimedeanCopulaFactory-MaximumIteration`` (``UnsignedInteger``, default: ``100``): maximum number of iterations of the Brent solver used to invert Kendall's tau and Spearman's rho.
- ``ArchimedeanCopulaFactory-RelativePrecision`` (``Scalar``, default: ``1e-14``): relative precision of the Brent solver used to invert Kendall's tau and Spearman's rho.
- ``ArchimedeanCopulaFactory-ResidualPrecision`` (``Scalar``, default: ``1e-14``): residual precision of the Brent solver used to invert Kendall's tau and Spearman's rho.

These keys control only the Brent solver used for the Kendall and Spearman
rank-correlation inversions; the maximum log-likelihood stage, solved by TNC
or Cobyla, does not use them.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::build
R"RAW(Build a distribution from a sample using the fitting cascade.

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.

Returns
-------
dist : :class:`~openturns.Distribution`
    The estimated copula.

Notes
-----
The three fitting stages are tried in order: Kendall's tau, Spearman's rho
and the maximum log-likelihood. The first stage that returns a finite
parameter provides the estimate.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::getThetaBounds
R"RAW(Accessor to the bounds of the parameter.

Returns
-------
bounds : :class:`~openturns.Point`
    Lower and upper bounds of the parameter, used by the maximum
    log-likelihood stage.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::KendallTauFromParameter
R"RAW(Kendall's tau of the copula for a given parameter.

Parameters
----------
theta : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
tau : :class:`~openturns.Point`
    Kendall's tau :math:`\tau(\theta)`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::SpearmanCorrelationFromParameter
R"RAW(Spearman's rho of the copula for a given parameter.

Parameters
----------
theta : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
rho : :class:`~openturns.Point`
    Spearman's rho :math:`\rho_S(\theta)`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::MeanLogLikelihoodFromParameter
R"RAW(Mean log-likelihood of a sample for a given parameter.

Parameters
----------
theta : sequence of float of size 1
    The parameter :math:`\theta`.
sample : 2-d sequence of float
    Data of dimension 2.

Returns
-------
meanLogLikelihood : :class:`~openturns.Point`
    Mean log-likelihood, evaluated in log space.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::MeanLogLikelihoodGradientFromParameter
R"RAW(Gradient of the mean log-likelihood for a given parameter.

Parameters
----------
theta : sequence of float of size 1
    The parameter :math:`\theta`.
sample : 2-d sequence of float
    Data of dimension 2.

Returns
-------
gradient : :class:`~openturns.Point`
    Gradient with respect to :math:`\theta`.

Notes
-----
The default implementation throws. A derived factory overrides it when the
score is analytical, in which case the maximum log-likelihood stage uses the
TNC solver instead of Cobyla.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::thetaFromKendallTau
R"RAW(Invert the relation between Kendall's tau and the parameter.

Parameters
----------
tau : float
    Kendall's tau of the sample.

Returns
-------
theta : float
    Parameter solving :math:`\tau(\theta)=\tau`.

Notes
-----
The default implementation uses Brent's method on the fixed bounds returned
by :meth:`getThetaBounds` and rejects targets outside the image of these
bounds. Derived factories override it when a closed form or a wider
parameter domain is available.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::thetaFromSpearman
R"RAW(Invert the relation between Spearman's rho and the parameter.

Parameters
----------
rho : float
    Spearman's rho of the sample.

Returns
-------
theta : float
    Parameter solving :math:`\rho_S(\theta)=\rho`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ArchimedeanCopulaFactory::thetaFromMaximumLikelihood
R"RAW(Maximize the mean log-likelihood with respect to the parameter.

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.

Returns
-------
theta : float
    Parameter maximizing the mean log-likelihood over
    :meth:`getThetaBounds`.
)RAW"
