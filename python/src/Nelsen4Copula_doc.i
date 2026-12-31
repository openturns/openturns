%feature("docstring") OT::Nelsen4Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.10) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen4Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \frac{u_1 u_2}
                        {[1+(1-u_1^\theta)(1-u_2^\theta)]^{1/\theta}}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = \log\left(2t^{-\theta}-1\right)

Since :math:`\varphi(0) = +\infty`, the generator is strict: the copula is
absolutely continuous and both tail dependence indices are 0.  Limiting case:
:math:`\theta\to 0^+` gives the product copula :math:`\Pi`; the value
:math:`\theta=0` itself does not belong to the parameter range, so the family
never equals :math:`\Pi` for an admissible parameter.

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
>>> copula = otexp.Nelsen4Copula(0.5)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen4Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen4Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta \leq 1` of the copula.)RAW"