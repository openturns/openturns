%feature("docstring") OT::Nelsen10Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.17) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen10Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \left[1+\frac{\left((1+u_1)^{-\theta}-1\right)\left((1+u_2)^{-\theta}-1\right)}{2^{-\theta}-1}\right]^{-1/\theta}-1

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = -\log\left(\frac{(1+t)^{-\theta}-1}{2^{-\theta}-1}\right)

Since :math:`\varphi(0) = +\infty`, the generator is strict and the copula
is absolutely continuous.  Limiting cases: :math:`\theta=-1` gives
:math:`\Pi` and :math:`\theta\to +\infty` gives :math:`M`.  Both tail
dependence indices are :math:`0`.  :meth:`hasIndependentCopula` is true
exactly at :math:`\theta=-1`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`\theta \in ]-\infty,+\infty[\setminus\{0\}`.
    Default value is 1.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen10Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen10Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen10Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`\theta \in ]-\infty,+\infty[\setminus\{0\}` of the copula.)RAW"