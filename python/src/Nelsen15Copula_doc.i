%feature("docstring") OT::Nelsen15Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.21) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen15Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = 1-\left(1-\max\left(X+Y-1,0\right)^\theta\right)^{1/\theta}, \quad X=\left[1-(1-u_1)^\theta\right]^{1/\theta}, \quad Y=\left[1-(1-u_2)^\theta\right]^{1/\theta}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = 1-\left[1-(1-t)^\theta\right]^{1/\theta}

Since :math:`\varphi(0) = 1 < +\infty` for :math:`\theta \geq 1`, the
generator is not strict and the copula has a singular component on the clip
curve :math:`X+Y=1`.  Limiting cases: :math:`\theta=1` gives :math:`W` and
:math:`\theta\to +\infty` gives :math:`M`.  The upper tail dependence index
is :math:`2-2^{1/\theta}` and the lower one is :math:`0`.  No admissible
theta gives the product copula :math:`\Pi`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`1 \leq \theta < +\infty`.
    Default value is 1.0.

See also
--------
:class:`~openturns.ArchimedeanCopula`

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> copula = otexp.Nelsen15Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen15Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen15Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`1 \leq \theta < +\infty` of the copula.)RAW"