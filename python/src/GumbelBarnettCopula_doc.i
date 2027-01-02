%feature("docstring") OT::GumbelBarnettCopula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.9) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006: the
Gumbel-Barnett family.

It is defined by:

.. math::

    C(u_1, u_2) = u_1 u_2 \exp\left(-\theta \log(u_1) \log(u_2)\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = \log\left(1 - \theta \log(t)\right)

The generator is strict, the law is absolutely continuous and both tail
dependence indices are 0.  Limiting case: :math:`\theta\to 0` gives the
product copula :math:`\Pi`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`0 < \theta \leq 1`.
    Default value is 0.5.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.GumbelBarnettCopula(0.5)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::GumbelBarnettCopula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::GumbelBarnettCopula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta \leq 1` of the copula.)RAW"