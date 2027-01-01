%feature("docstring") OT::Nelsen13Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.20) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen13Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \left[\log\left(e^{u_1^{-\theta}}+e^{u_2^{-\theta}}-e\right)\right]^{-1/\theta}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = e^{t^{-\theta}}-e

Since :math:`\varphi(0) = +\infty` for :math:`\theta>0`, the generator is
strict and the copula is absolutely continuous.  Limiting cases:
:math:`\theta\to 0^+` gives :math:`\Pi` and :math:`\theta\to +\infty` gives
:math:`M`.  The upper tail dependence index is :math:`\lambda_U=0` and the
lower one is :math:`\lambda_L=1`.  No admissible theta gives the product
copula :math:`\Pi`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`0 < \theta < +\infty`.
    Default value is 1.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen13Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen13Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen13Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta < +\infty` of the copula.)RAW"