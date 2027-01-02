%feature("docstring") OT::GumbelBarnettCopulaFactory
R"RAW(Gumbel-Barnett Copula factory, family (4.2.9) of Table 4.1 in Nelsen,
"An Introduction to Copulas", 2nd ed., Springer, 2006.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The parameter is estimated by the three-stage cascade implemented by the
:class:`~openturns.experimental.ArchimedeanCopulaFactory` base class:

1. Kendall's tau: the monotone relation :math:`\theta\mapsto\tau(\theta)` is
   inverted by Brent;
2. Spearman's rho, by Brent inversion of the monotone relation
   :math:`\theta\mapsto\rho_S(\theta)`;
3. the maximum log-likelihood, evaluated in log space.

See Also
--------
:class:`~openturns.DistributionFactory`, :class:`~openturns.experimental.GumbelBarnettCopula`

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

%feature("docstring") OT::GumbelBarnettCopulaFactory::buildAsGumbelBarnettCopula
R"RAW(Estimate the copula as native copula.

**Available usages**:

    buildAsGumbelBarnettCopula()

    buildAsGumbelBarnettCopula(*sample*)

    buildAsGumbelBarnettCopula(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
    The parameter :math:`\theta`.

Returns
-------
copula : :class:`~openturns.experimental.GumbelBarnettCopula`
    The estimated copula as a Gumbel-Barnett copula.

    In the first usage, the default Gumbel-Barnett copula is built.
)RAW"
