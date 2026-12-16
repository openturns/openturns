%feature("docstring") OT::GoldenSectionSearch
"Golden-section search for the extremum of a scalar function.

The algorithm brackets the extremum of a function from :math:`\Rset` to
:math:`\Rset` on a bounded interval. It requires neither the derivative of the
function nor its unimodality on the interval: it is the method of choice to
refine the location of a smooth extremum already known to lie between two
abscissas.

Available constructors:
    GoldenSectionSearch(*problem*)

Parameters
----------
problem : :class:`~openturns.OptimizationProblem`
    Optimization problem to solve. Its bounds define the interval on which the
    extremum is searched, and its objective must be a function from
    :math:`\Rset` to :math:`\Rset`. The starting point and the starting sample
    are not used, and the problem must not have any constraint.

Notes
-----
At each iteration, the objective is evaluated at the two interior abscissas
:math:`c` and :math:`d` of the current interval :math:`[a, b]` which are the
images of the bounds by the golden ratio conjugate
:math:`\rho = \frac{\sqrt{5} - 1}{2} \simeq 0.618`:

.. math::

    c = b - \rho (b - a), \qquad d = a + \rho (b - a)

The interior abscissa leading to the worst objective value is discarded, so
that the interval shrinks by the factor :math:`\rho` at each iteration and
contains the extremum at every step. Because the two interior abscissas are
kept from one iteration to the other, each iteration requires a single new
evaluation of the objective.

The algorithm stops when the width of the interval :math:`b - a` is below
:math:`\epsilon_{abs} + \epsilon_{rel} (b_0 - a_0)`, where
:math:`\epsilon_{abs}` and :math:`\epsilon_{rel}` are the maximum absolute and
relative errors, set through :meth:`setMaximumAbsoluteError` and
:meth:`setMaximumRelativeError`, and :math:`[a_0, b_0]` is the initial
interval: the relative error is thus measured with respect to the width of the
bracket given by the problem, and not to the abscissa of the extremum. This
choice makes the criterion independent of the position of the interval on the
real axis, and prevents a zero relative error from suppressing the stopping
criterion. The algorithm also stops when the width can no longer be reduced,
which happens at the floating point resolution around the abscissas, and when
the two inner values differ by less than their rounding error: the comparison
of these values is the only information used to discard half of the interval,
so no reliable progress is possible any more. In this last case the width of
the final interval exceeds the requested tolerance, the status of the result
remains ``SUCCESS`` and the status message tells that the resolution of the
objective values has been reached.

The optimal point of the result is the midpoint of the final interval and the
optimal value is the value of the objective at this point: the last evaluation
of the objective is performed there. When the objective is not defined at this
abscissa, the best abscissa actually evaluated is retained instead. The calls
number is the number of evaluations of the objective, failures included.

The width of the final interval is reported as the absolute error of the
result, and as the relative error when divided by the width of the initial
interval. It measures the best resolution that could be reached on the abscissa
of the extremum, but it does not bound the distance between the optimal point
and the extremum: two abscissas whose objective values are equal at the
floating point resolution cannot be separated by a method comparing such
values, which limits this distance to the order of the square root of the
machine precision, about :math:`10^{-8}` in double precision, whatever the
requested tolerances. Requiring a tolerance below this limit only keeps the
search running for longer, without improving the optimal point.

Neither
:meth:`setMaximumResidualError` nor :meth:`setMaximumConstraintError` is used,
as there is no constraint. When the maximum calls number or the maximum
iteration number is reached before the criterion is met, the status of the
result is ``MAXIMUMCALLS`` or ``FAILURE`` and, as for any solver of this
library, an exception is raised unless :meth:`setCheckStatus` is set to
``False``, in which case only a warning is emitted. An abscissa where the
objective cannot be evaluated is ranked after every evaluated abscissa, and
the number of such failures is reported in the status message of the result:
a single-point failure therefore leads to the best abscissa on the other side
of it, without an exception raised from within the objective.

See also
--------
Cobyla, TNC, AbdoRackwitz, SQP

Examples
--------
>>> import openturns as ot
>>> f = ot.SymbolicFunction(['x'], ['-(x - 3.0)^2 + 1.0'])
>>> problem = ot.OptimizationProblem(f)
>>> problem.setMinimization(False)
>>> problem.setBounds(ot.Interval([0.0], [10.0]))
>>> algo = ot.GoldenSectionSearch(problem)
>>> algo.run()
>>> xMax = algo.getResult().getOptimalPoint()[0]
>>> abs(xMax - 3.0) < 1e-3
True"

// ---------------------------------------------------------------------

%feature("docstring") OT::GoldenSectionSearch::run
"Run the algorithm.

Notes
-----
The algorithm is run on the interval given by the bounds of the problem, in
the direction given by the objective of the problem."
