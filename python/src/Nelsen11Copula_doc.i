%feature("docstring") OT::Nelsen11Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.18) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen11Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \max\left(1+\frac{\theta}{\log(S)}, 0\right), \quad S=e^{\theta/(u_1-1)}+e^{\theta/(u_2-1)}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = e^{\theta/(t-1)}

Since :math:`\varphi(0) = e^{-\theta} < +\infty` for :math:`\theta \geq 2`,
the generator is not strict and the copula has a singular component on the
clip curve :math:`S = e^{-\theta}`.  Limiting case:
:math:`\theta \to +\infty` gives :math:`M`.  The upper tail dependence index
is :math:`\lambda_U = 1` and the lower one is :math:`\lambda_L = 0`.  Kendall's
tau is :math:`1-4/(3\theta)`.  No admissible theta gives the product copula
:math:`\Pi`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`2 \leq \theta < +\infty`.
    Default value is 2.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen11Copula(3.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen11Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen11Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`2 \leq \theta < +\infty` of the copula.
)RAW"