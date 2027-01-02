%feature("docstring") OT::Nelsen2Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.7) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen2Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \max\left(\theta u_1 u_2 + (1-\theta)(u_1+u_2-1), 0\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = -\log\left(\theta t + 1 - \theta\right)

Since :math:`\varphi(0) = -\log(1-\theta) < \infty` for :math:`\theta < 1`,
the generator is not strict: the copula has a singular component on the curve
:math:`\theta u_1 u_2 + (1-\theta)(u_1+u_2-1) = 0`.  Limiting cases:
:math:`\theta\to 0` gives the Frechet-Hoeffding lower bound :math:`W`, and
:math:`\theta=1` gives the product copula :math:`\Pi`.  Both tail dependence
indices are 0.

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
>>> copula = otexp.Nelsen2Copula(0.5)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen2Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen2Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta \leq 1` of the copula.)RAW"