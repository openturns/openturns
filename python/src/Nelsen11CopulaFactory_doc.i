%feature("docstring") OT::Nelsen11CopulaFactory
R"RAW(Nelsen11 Copula factory, family (4.2.18) of Table 4.1 in Nelsen,
"An Introduction to Copulas", 2nd ed., Springer, 2006.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The parameter is estimated by the three-stage cascade implemented by the
:class:`~openturns.experimental.ArchimedeanCopulaFactory` base class:

1. Kendall's tau: :math:`\tau=1-4/(3\theta)` is inverted in closed form,
   :math:`\Hat{\theta}_n=4/(3(1-\Hat{\tau}_n))`;
2. Spearman's rho, by Brent inversion of the monotone relation
   :math:`\theta\mapsto\rho_S(\theta)`;
3. the maximum log-likelihood, evaluated in log space.

See Also
--------
:class:`~openturns.DistributionFactory`, :class:`~openturns.experimental.Nelsen11Copula`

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

%feature("docstring") OT::Nelsen11CopulaFactory::buildAsNelsen11Copula
R"RAW(Estimate the copula as native copula.

**Available usages**:

    buildAsNelsen11Copula()

    buildAsNelsen11Copula(*sample*)

    buildAsNelsen11Copula(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
copula : :class:`~openturns.experimental.Nelsen11Copula`
    The estimated copula as a Nelsen11 copula.

    In the first usage, the default Nelsen11 copula is built.
)RAW"
