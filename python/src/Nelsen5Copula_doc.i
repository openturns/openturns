%feature("docstring") OT::Nelsen5Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.11) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen5Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \max\left(2u_1^\theta+2u_2^\theta-u_1^\theta u_2^\theta-2, 0\right)^{1/\theta}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = \log\left(2-t^\theta\right)

Since :math:`\varphi(0) = \log 2 < +\infty`, the generator is not strict:
the copula has a singular component on the clip curve
:math:`(2-u_1^\theta)(2-u_2^\theta) = 2`.  Both tail dependence indices are
0.  Limiting case: :math:`\theta\to 0^+` gives the product copula
:math:`\Pi`; the value :math:`\theta=0` itself does not belong to the
parameter range, so the family never equals :math:`\Pi` for an admissible
parameter.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`0 < \theta \leq 1/2`.
    Default value is 0.5.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen5Copula(0.5)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen5Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen5Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta \leq 1/2` of the copula.)RAW"