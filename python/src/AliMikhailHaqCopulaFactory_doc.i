%feature("docstring") OT::AliMikhailHaqCopulaFactory
R"RAW(AliMikhailHaq copula factory.

Notes
-----
We note :math:`\Hat{\tau}_n` the Kendall-\ :math:`\tau` of the sample.

The parameter :math:`\Hat{\theta}_n` is solution of:

.. math::

    \displaystyle \Hat{\tau}_n = \displaystyle \frac{3\theta-2}{3\theta} - \frac{2(1-\theta)^2\ln(1-\theta)}{3\theta^2}

The following :class:`~openturns.ResourceMap` key is used:

- ``AliMikhailHaqCopulaFactory-ThetaEpsilon`` (``Scalar``, default: ``1e-14``): tolerance used to solve the non linear equation defining :math:`\Hat{\theta}_n`.

See also
--------
DistributionFactory, AliMikhailHaqCopula
)RAW"


// ---------------------------------------------------------------------

%feature("docstring") OT::AliMikhailHaqCopulaFactory::buildAsAliMikhailHaqCopula
R"RAW(Estimate the copula as native copula.

**Available usages**:

    buildAsAliMikhailHaqCopula()

    buildAsAliMikhailHaqCopula(*sample*)

    buildAsAliMikhailHaqCopula(*param*)

Parameters
----------
sample : 2-d sequence of float
    Data of dimension 2.
param : sequence of float of size 1
   The parameter :math:`\theta`.

Returns
-------
copula : :class:`~openturns.AliMikhailHaqCopula`
    The estimated copula as an AliMikhailHaq copula.
    
    In the first usage, the default AliMikhailHaq copula is built.

Notes
-----
When called with a sample, this method estimates the parameter by inverting
Kendall's tau only. Use ``build(sample)`` for the full fitting cascade
(Spearman's rho and maximum likelihood fallbacks).
)RAW"
