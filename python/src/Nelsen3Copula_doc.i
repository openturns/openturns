%feature("docstring") OT::Nelsen3Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.8) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen3Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \max\left(\frac{\theta^2 u_1 u_2 - (1-u_1)(1-u_2)}
                             {\theta^2 - (\theta-1)^2 (1-u_1)(1-u_2)}, 0\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = \frac{1-t}{1+(\theta-1) t}

Since :math:`\varphi(0) = 1 < \infty`, the generator is not strict: the copula
has a singular component on the clip curve
:math:`\theta^2 u_1 u_2 = (1-u_1)(1-u_2)`.  Limiting cases:
:math:`\theta=1` gives the Frechet-Hoeffding lower bound :math:`W`, and
:math:`\theta\to +\infty` gives :math:`\Pi/(\Sigma-\Pi)`.  Both tail
dependence indices are 0.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`1 \leq \theta < +\infty`.
    Default value is 2.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen3Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen3Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen3Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`1 \leq \theta < +\infty` of the copula.)RAW"