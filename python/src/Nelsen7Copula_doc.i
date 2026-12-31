%feature("docstring") OT::Nelsen7Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.13) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen7Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \exp\left(1-\left[(1-\ln u_1)^\theta+(1-\ln u_2)^\theta-1\right]^{1/\theta}\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = (1-\ln t)^\theta-1

Since :math:`\varphi(0) = +\infty`, the generator is strict: the copula
is absolutely continuous.  Limiting cases: :math:`\theta=1` gives
the product copula :math:`\Pi` and :math:`\theta\to +\infty` gives
:math:`M`.  Both tail dependence indices are 0.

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
>>> copula = otexp.Nelsen7Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen7Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen7Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta < +\infty` of the copula.)RAW"