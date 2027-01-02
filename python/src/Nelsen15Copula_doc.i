%feature("docstring") OT::Nelsen15Copula
R"RAW(One-parameter family of Archimedean copulas, family (4.2.22) of Table 4.1
in Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006.

This family is unnamed in the book; it is denoted ``Nelsen15Copula`` here.
It is defined by:

.. math::

    C(u_1, u_2) = \left[
      1-(1-u_1^\theta)\sqrt{1-(1-u_2^\theta)^2}
      -(1-u_2^\theta)\sqrt{1-(1-u_1^\theta)^2}
    \right]^{1/\theta}

on the support :math:`(1-u_1^\theta)^2+(1-u_2^\theta)^2\le 1` and by
:math:`0` outside of it, where :math:`a=1-u_1^\theta` and
:math:`b=1-u_2^\theta`. The expression printed in the table is defective
outside that support: it misses the pseudo-inverse cutoff
:math:`\varphi^{[-1]}(s)=0` for :math:`s\ge\varphi(0)=\pi/2` and is not a
copula (it gives :math:`\widetilde C_\theta(0,0)=1`).

And its additive generator is:

.. math::

    \varphi(t) = \arcsin(1-t^\theta)

The generator is non-strict, :math:`\varphi(0)=\pi/2<+\infty`, but the
copula is absolutely continuous because :math:`\varphi'(0+)=-\infty`; it
exhibits negative dependence on the whole range :math:`\theta\in\,]0,1]`
(:math:`\tau<0`). Limiting case: :math:`\theta\to 0^+` gives the
independence copula :math:`\Pi`.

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
>>> copula = otexp.Nelsen15Copula(0.5)

Draw a sample:

>>> sample = copula.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen15Copula::getTheta
R"RAW(Get the parameter :math:`\theta`.

Returns
-------
theta : float
    Parameter :math:`\theta` of the copula.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Nelsen15Copula::setTheta
R"RAW(Set the parameter :math:`\theta`.

Parameters
----------
theta : float
    Parameter :math:`0 < \theta \leq 1` of the copula.
)RAW"
