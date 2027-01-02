%feature("docstring") OT::Nelsen2CopulaFactory
R"RAW(Nelsen2 Copula factory, family (4.2.7) of Table 4.1 in Nelsen,
"An Introduction to Copulas", 2nd ed., Springer, 2006.

Notes
-----
The parameter is estimated by the three-stage cascade implemented by the
:class:`~openturns.experimental.ArchimedeanCopulaFactory` base class:

1. Kendall's tau: the monotone relation :math:`\theta\mapsto\tau(\theta)` is
   inverted by Brent;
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
DistributionFactory, Nelsen2Copula
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen2CopulaFactory::buildAsNelsen2Copula
R"RAW(Estimate the copula as native copula.

**Available usages**:

    buildAsNelsen2Copula()

    buildAsNelsen2Copula(*sample*)

    buildAsNelsen2Copula(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
copula : :class:`~openturns.experimental.Nelsen2Copula`
    The estimated copula as a Nelsen2 copula.

    In the first usage, the default Nelsen2 copula is built.
)RAW"
