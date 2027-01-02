%feature("docstring") OT::Nelsen1CopulaFactory
R"RAW(Nelsen1 Copula factory, family (4.2.2) of Table 4.1 in Nelsen,
"An Introduction to Copulas", 2nd ed., Springer, 2006.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The parameter is estimated by the three-stage cascade implemented by the
:class:`~openturns.experimental.ArchimedeanCopulaFactory` base class:

1. Kendall's tau: :math:`\tau=1-2/\theta` is inverted in closed form,
   :math:`\Hat{\theta}_n=2/(1-\Hat{\tau}_n)`;
2. Spearman's rho, by Brent inversion of the monotone relation
   :math:`\theta\mapsto\rho_S(\theta)`;
3. the maximum log-likelihood, evaluated in log space.

See Also
--------
:class:`~openturns.DistributionFactory`, :class:`~openturns.experimental.Nelsen1Copula`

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

%feature("docstring") OT::Nelsen1CopulaFactory::build
R"RAW(Build the distribution.

**Available usages**:

    build()

    build(*sample*)

    build(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
dist : :class:`~openturns.Distribution`
    The estimated distribution.

    In the first usage, the default Nelsen1 copula is built.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1CopulaFactory::buildAsNelsen1Copula
R"RAW(Estimate the copula as native copula.

**Available usages**:

    buildAsNelsen1Copula()

    buildAsNelsen1Copula(*sample*)

    buildAsNelsen1Copula(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
copula : :class:`~openturns.experimental.Nelsen1Copula`
    The estimated copula as a Nelsen1 copula.

    In the first usage, the default Nelsen1 copula is built.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1CopulaFactory::getThetaBounds
R"RAW(Accessor to the bounds of the parameter.

Returns
-------
bounds : :class:`~openturns.Point`
    Lower and upper bounds of the parameter, used by the maximum
    log-likelihood stage.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1CopulaFactory::KendallTauFromParameter
R"RAW(Kendall's tau of the copula for a given parameter.

Parameters
----------
theta : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
tau : :class:`~openturns.Point`
    Kendall's tau :math:`\tau(\theta)=1-2/\theta`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1CopulaFactory::thetaFromKendallTau
R"RAW(Invert Kendall's tau in closed form.

Parameters
----------
tau : float
    Kendall's tau of the sample.

Returns
-------
theta : float
    Parameter :math:`\theta=2/(1-\tau)`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1CopulaFactory::SpearmanCorrelationFromParameter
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

%feature("docstring") OT::Nelsen1CopulaFactory::MeanLogLikelihoodFromParameter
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
