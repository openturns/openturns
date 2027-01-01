%feature("docstring") OT::Nelsen1CopulaFactory
R"RAW(Nelsen1 Copula factory, family (4.2.2) of Table 4.1 in Nelsen,
"An Introduction to Copulas", 2nd ed., Springer, 2006.

Notes
-----
The parameter is estimated by the three-stage cascade implemented by the
:class:`~openturns.experimental.ArchimedeanCopulaFactory` base class:

1. Kendall's tau: :math:`\tau=1-2/\theta` is inverted in closed form,
   :math:`\Hat{\theta}_n=2/(1-\Hat{\tau}_n)`;
2. Spearman's rho, by Brent inversion of the monotone relation
   :math:`\theta\mapsto\rho_S(\theta)`;
3. the maximum log-likelihood, evaluated in log space.

The following :class:`~openturns.ResourceMap` keys drive the precision of
the solvers involved in the estimation. All the keys drive the precision
of the optimization solver involved in the estimation:

- ``ArchimedeanCopulaFactory-AbsolutePrecision`` (``Scalar``, default: ``1e-14``): absolute precision of the solver.
- ``ArchimedeanCopulaFactory-MaximumIteration`` (``UnsignedInteger``, default: ``100``): maximum number of iterations of the solver.
- ``ArchimedeanCopulaFactory-RelativePrecision`` (``Scalar``, default: ``1e-14``): relative precision of the solver.
- ``ArchimedeanCopulaFactory-ResidualPrecision`` (``Scalar``, default: ``1e-14``): residual precision of the solver.

See also
--------
DistributionFactory, Nelsen1Copula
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
bounds : sequence of float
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
