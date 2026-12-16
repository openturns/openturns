%feature("docstring") OT::GoldenSectionSearch
R"RAW(Golden-section search for the extremum of a scalar function.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The algorithm brackets the extremum of a function from :math:`\Rset` to
:math:`\Rset` on a bounded interval. It requires no derivative of the function
and is the method of choice to refine the location of a smooth extremum already
known to lie between two abscissas. Discarding one side of the interval
preserves the extremum only when the objective is unimodal on the interval; on
a non-unimodal interval the rule is a heuristic which may discard a global
extremum.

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
that the interval shrinks by the factor :math:`\rho` at each iteration. When
the objective is unimodal on the current interval, the discarded side does not
contain the extremum, so that the retained interval contains it at every step.
On a non-unimodal interval, this discard rule is only a heuristic and the
retained interval need not contain a global extremum. Because the two interior
abscissas are kept from one iteration to the other, each iteration requires a
single new evaluation of the objective.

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
the objective cannot be evaluated at either of the two inner abscissas, in which
case the interval is the best that can be obtained from the evaluations which
succeeded.

The two inner values are compared whatever their difference, a small difference
being no evidence that the extremum lies at the midpoint of the interval: the
search does not stop on a tie, and an objective scaled by an arbitrarily small
factor, or a pair of values which coincide at their rounding level by accident,
does not make it return the middle of the initial interval.

The optimal point of the result is the midpoint of the final interval and the
optimal value is the value of the objective at this point: the last evaluation
of the objective is performed there. When the objective is not defined at this
abscissa, the best abscissa actually evaluated is retained instead. The calls
number is the number of evaluations of the objective, failures included.

The width of the final interval is reported as the absolute error of the
result, and as the relative error when divided by the width of the initial
interval. It measures the best resolution that could be reached on the abscissa
of the extremum, but it does not bound the distance between the optimal point
and the extremum: two abscissas whose objective values agree at their rounding
level cannot be told apart by a method comparing such values, which limits this
distance to the order of the square root of the machine precision of the
objective, whatever the requested tolerances. Requiring a tolerance below this
limit only keeps the search running for longer, without improving the optimal
point.

When a maximum time duration is set through :meth:`setMaximumTimeDuration`, it
is measured from before the first evaluation of the objective. No evaluation is
started once the deadline is expired, the final midpoint included: the result
then keeps the best abscissa evaluated so far, its status is ``TIMEOUT`` and its
time duration includes the evaluation which crossed the deadline. A final
midpoint evaluation which finishes after the deadline replaces the best
evaluation from the history only when its value is better. An evaluation
already in progress is not interrupted.

Neither
:meth:`setMaximumResidualError` nor :meth:`setMaximumConstraintError` is used,
as there is no constraint. When the maximum calls number, the maximum
iteration number or the maximum time duration is reached before the criterion
is met, the status of the result is ``MAXIMUMCALLS``, ``FAILURE`` or
``TIMEOUT`` and, as for any solver of this
library, an exception is raised unless :meth:`setCheckStatus` is set to
``False``, in which case only a warning is emitted. An abscissa where the
objective cannot be evaluated is ranked after every evaluated abscissa, and
the number of such failures is reported in the status message of the result:
a single-point failure therefore leads to the best abscissa on the other side
of it, without an exception raised from within the objective.

See also
--------
:class:`~openturns.Cobyla`, :class:`~openturns.TNC`,
:class:`~openturns.AbdoRackwitz`, :class:`~openturns.SQP`

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> f = ot.SymbolicFunction(['x'], ['-(x - 3.0)^2 + 1.0'])
>>> problem = ot.OptimizationProblem(f)
>>> problem.setMinimization(False)
>>> problem.setBounds(ot.Interval([0.0], [10.0]))
>>> algo = otexp.GoldenSectionSearch(problem)
>>> algo.run()
>>> xMax = algo.getResult().getOptimalPoint()[0]
>>> abs(xMax - 3.0) < 1e-3
True
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::GoldenSectionSearch::run
R"RAW(Run the algorithm.

Notes
-----
The algorithm is run on the interval given by the bounds of the problem, in
the direction given by the objective of the problem.
)RAW"
