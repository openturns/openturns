%feature("docstring") OT::CuhreIntegration
R"RAW(Multidimensional integration algorithm.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The Cuhre algorithm approximates the definite integral:

.. math::

    \int_{I_n} f(x_1, ..., x_n) \di{x_1}...\di{x_n}


which takes values in :math:`\Rset^p`, with :math:`f: \Rset^n \mapsto \Rset^p`,
:math:`I_n=[a_1, b_1]\times\cdots\times[a_n, b_n]\subset\Rset^n`,
having :math:`a_i<b_i` for all :math:`i=1,...,n`.

Cuhre is deterministic: it combines the Genz-Malik cubature rules of degree
7, 9, 11 or 13 for subregion estimation within a globally adaptative
subdivision scheme: at each iteration, the subregion with the largest error
estimate is bisected along the axis with the largest fourth difference.
The integration domain must be at least 2-dimensional. There is no a
priori maximum dimension, but the degree-7 and degree-9 rules require
2 to the power dimension corner points, so the feasible dimension is
governed by the maximum number of integrand evaluations: a single
subregion already costs as many evaluations as the rule has points
(1060137 points for the degree-9 rule in dimension 20), and
``integrate`` raises an exception before any evaluation if this
exceeds the budget. No fixed algorithmic maximum, but on a 64-bit
build the hard integer guard stops at 63; the default budget gives
a practical maximum of 18-19; and memory/cost makes anything much
beyond the low twenties infeasible.
The result is returned as a :class:`~openturns.Point` of dimension
:math:`p`, which is the number of components of the return value of the
:class:`~openturns.Function` that one will integrate.

This class is a native reimplementation of the Cuhre routine of the Cuba
library [hahn2005]_, which follows TOMS Algorithm 698 (DCUHRE) by
J. Berntsen, T. O. Espelid and A. Genz [berntsen1991]_.

Notes
-----
The following :class:`~openturns.ResourceMap` keys are used:

.. list-table::
   :widths: 50 50
   :header-rows: 1

   * - Key
     - Description
   * - ``CuhreIntegration-DefaultMaximumAbsoluteError`` (``Scalar``, default: ``0.0001``)
     - Default absolute error.
   * - ``CuhreIntegration-DefaultMaximumRelativeError`` (``Scalar``, default: ``0.0001``)
     - Default relative error.
   * - ``CuhreIntegration-DefaultMaximumCallsNumber`` (``UnsignedInteger``, default: ``1000000``)
     - Default maximum number of integrand calls. The effective minimum
       number of evaluations is the maximum of ``CuhreIntegration-mineval``
       and the number of points of the selected rule plus one; if the rule
       points alone exceed the maximum number of calls, ``integrate``
       raises an exception before any evaluation, and exhaustion of the
       budget during the subdivision raises an exception as well.
   * - ``CuhreIntegration-mineval`` (``UnsignedInteger``, default: ``0``)
     - Minimum number of integrand evaluations.
   * - ``CuhreIntegration-key`` (``UnsignedInteger``, default: ``0``)
     - Cuhre integration key: 7, 9, 11 (3D only) or 13 (2D only) select the
       cubature rule. 0 selects the default rule (13 in 2D, 11 in 3D, 9
       otherwise), and so does any unsupported key for the dimension
       (for instance 11 outside 3D or 13 outside 2D).
   * - ``CuhreIntegration-flags`` (``UnsignedInteger``, default: ``0``)
     - Global flags, only bit 2 (value 4) is used: if set, only the last
       iteration contributes to the final result.

Examples
--------
Create a Cuhre algorithm:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> algo = otexp.CuhreIntegration()
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::integrate
R"RAW(Evaluation of the integral of :math:`f` on an interval.

Parameters
----------
f : :class:`~openturns.Function`, :math:`f: \Rset^n \mapsto \Rset^p`
    The integrand function.
interval : :class:`~openturns.Interval`, :math:`interval \subset \Rset^n`
    The integration domain.

Returns
-------
value : :class:`~openturns.Point`
    Approximation of the integral. Its dimension is :math:`p`.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> f = ot.SymbolicFunction(['x', 'y', 'z'], ['sin(x) * cos(y) * exp(z)'])
>>> interval = ot.Interval([0.0] * 3, [1.0] * 3)
>>> algoC = otexp.CuhreIntegration()
>>> value = algoC.integrate(f, interval)
>>> assert abs(value[0] - 0.6646696797813771) < 1.0e-3
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::getMaximumRelativeError
"Accessor to the relative accuracy required in the integration.

Returns
-------
maximumRelativeError : float
    The relative accuracy that the *integrate* method attempts to achieve."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::setMaximumRelativeError
"Accessor to the relative accuracy required in the integration.

Parameters
----------
maximumRelativeError : float
    The relative accuracy that the *integrate* method attempts to achieve."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::getMaximumAbsoluteError
"Accessor to the absolute accuracy required in the integration.

Returns
-------
maximumAbsoluteError : float
    The absolute accuracy that the *integrate* method attempts to achieve."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::setMaximumAbsoluteError
"Accessor to the absolute accuracy required in the integration.

Parameters
----------
maximumAbsoluteError : float
    The absolute accuracy that the *integrate* method attempts to achieve."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::getMaximumCallsNumber
"Accessor to the maximal number of integrand calls.

Returns
-------
N : int
    The maximal number of times the algorithm will attempt to call the integrand."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::setMaximumCallsNumber
"Accessor to the maximal number of integrand calls.

Parameters
----------
N : int, :math:`N>0`
    The maximal number of times the algorithm will attempt to call the integrand. It must be at least the number of points of the selected cubature rule, otherwise ``integrate`` raises an exception before any evaluation."

// ---------------------------------------------------------------------

%feature("docstring") OT::CuhreIntegration::GetMinimumCallsNumber
"Minimum maximal number of integrand calls needed by the default rule.

Parameters
----------
dimension : int, :math:`dimension > 0`
    The input dimension.

Returns
-------
N : int
    The smallest value of ``maximumCallsNumber`` allowing the default
    cubature rule to run in the given dimension: 0 for dimension < 2,
    and the largest representable integer when the required budget
    overflows. The driver evaluates the initial subregion with a full
    rule and its minimum of rule points + 1 evaluations forces at least
    one subdivision, so this value is 3 times the number of points of
    the default rule (65 points in dimension 2, 127 in dimension 3,
    otherwise the degree-9 rule)."
