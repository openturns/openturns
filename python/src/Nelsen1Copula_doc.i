%feature("docstring") OT::Nelsen1Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.2) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen1Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \max\left(1 - \left[(1-u_1)^\theta + (1-u_2)^\theta\right]^{1/\theta}, 0\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = (1-t)^\theta

Since :math:`\varphi(0) = 1 < \infty`, the generator is not strict: the copula
has a singular component on the curve :math:`\{(u,v)\in [0,1]^2, (1-u)^\theta +
(1-v)^\theta = 1\}`.  Limiting cases: :math:`\theta=1` gives the
Frechet-Hoeffding lower bound :math:`W`, and :math:`\theta\to\infty` gives the
upper bound :math:`M`.  The Kendall concordance is :math:`\tau = 1 - 2/\theta`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`\theta \geq 1`.
    Default value is 2.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen1Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen1Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`\theta \geq 1` of the copula.)RAW"