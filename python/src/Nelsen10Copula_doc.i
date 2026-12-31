%feature("docstring") OT::Nelsen10Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.16) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen10Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \frac{1}{2}\left(S+\sqrt{S^2+4\theta}\right), \quad S=u_1+u_2-1-\theta\left(\frac{1}{u_1}+\frac{1}{u_2}-1\right)

for :math:`(u_1, u_2) \in [0, 1]^2`

And its additive generator is:

.. math::

    \varphi(t) = \left(\frac{\theta}{t}+1\right)(1-t)

Since :math:`\varphi(0) = +\infty` for :math:`\theta>0`, the generator is
strict and the copula is absolutely continuous; at :math:`\theta=0` the

generator degenerates and the copula is the Frechet-Hoeffding lower bound
:math:`W`.  Limiting cases: :math:`\theta\to +\infty` gives
:math:`\Pi/(\Sigma-\Pi)`.  Both tail dependence indices are :math:`\lambda_U=0`
and :math:`\lambda_L=1/2`.  No admissible theta gives the product copula
:math:`\Pi`.

Parameters
----------
theta : float, optional
    Parameter :math:`\theta`, :math:`0 \leq \theta < +\infty`.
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
    Parameter :math:`0 \leq \theta < +\infty` of the copula.)RAW"