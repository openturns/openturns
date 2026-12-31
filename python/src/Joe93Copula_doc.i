%feature("docstring") OT::Joe93Copula
R"RAW(Joe copula, family (4.2.6) of Table 4.1 in Nelsen, "An
Introduction to Copulas", 2nd ed., Springer, 2006 (Joe 1993).

This is the Archimedean Joe copula, named ``Joe93Copula`` here to avoid
any clash with the Pickands-type ``JoeCopula``. It is defined by:

.. math::

    C(u_1, u_2) = 1 - \left[(1-u_1)^\theta + (1-u_2)^\theta -
    ((1-u_1)(1-u_2))^\theta\right]^{1/\theta}

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = -\log\left(1 - (1-t)^\theta\right)

The generator is strict (:math:`\varphi(0) = +\infty`), so the copula is
absolutely continuous on :math:`]0,1[^2`.  Limiting cases:
:math:`\theta=1` gives the product copula :math:`\Pi`, and
:math:`\theta\to\infty` gives the upper Frechet-Hoeffding bound :math:`M`.
The upper tail dependence is :math:`\lambda_U = 2 - 2^{1/\theta}` and the
lower tail dependence is 0.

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
>>> copula = otexp.Joe93Copula(2.0)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Joe93Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Joe93Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`\theta \geq 1` of the copula.)RAW"