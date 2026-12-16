%feature("docstring") OT::CompositeDistribution
R"RAW(Composite distribution.

Helper class for defining the push-forward distribution of a given univariate
distribution by a given scalar function.

We note :math:`X` a scalar random variable which distribution is :math:`distX`,
which probability density function is :math:`f_X`.

Then :math:`distY` is the distribution of the scalar random variable
:math:`Y=g(X)`, which probability density function :math:`f_Y` is defined as:

.. math::

    \displaystyle f_Y(y) = \sum_{k =0}^{k=N} \frac{f_X (g^{-1}(y))}{|g'\circ g^{-1}(y)|}1_{y \in g([a_k, a_{k+1}))}

with :math:`a_0=\inf \supp{f_X}`, :math:`a_N=\sup \supp{f_X}` and
:math:`(a_1, \dots, a_N)` such that :math:`g` is monotone over
:math:`[a_k, a_{k+1})` for :math:`0 \leq k \leq N`.


Available constructors:
    CompositeDistribution(*g, distX*)

    CompositeDistribution(*g, distX, a, v*)

Parameters
----------
g : :class:`~openturns.Function`, :math:`\Rset \rightarrow \Rset`
distX : :class:`~openturns.Distribution`, univariate
a : sequence of float of dimension :math:`N+1`, :math:`a[0]=\inf \supp{distX}`, :math:`a[N]=\sup \supp{distX}`
    The bounds of the intervals on which :math:`g` is monotone, sorted in
    ascending order.
v : sequence of float of dimension :math:`N+1`,
    The values taken by :math:`g` on each bound: :math:`v[k]=g(a[k])`.

Returns
-------
distY : :class:`~openturns.Distribution`, univariate
    :math:`distY` is the push-forward distribution of :math:`distX` by :math:`g`.

Notes
-----
Its first moments are obtained by numerical integration.
The range of :math:`distY` is the interval between the minimum and the maximum
of the values :math:`\model(a_k)` taken at the bounds of the partition. It is
contained in the image of the numerical support of the antecedent: for
:math:`\model(x)=x^2` and a normal antecedent, the range is
:math:`[0, \model(x_{max})]`, not :math:`[0, +\infty)`.
Consequently, its bounds are finite.

The two-argument constructor determines the monotonicity partition
:math:`(a_0,\ldots,a_N)` automatically. The roots of :math:`\model'` are
located by the solver on a regular grid of
``CompositeDistribution-StepNumber`` subintervals of the range of
:math:`distX`, which assumes that :math:`\model` is monotone between two
consecutive zeros of :math:`\model'`. The resulting partition is then checked:
each interval is sampled at four interior abscissas of equal probability of the
antecedent, the last sample being compared with the value at the upper bound of
the interval, at which a change of direction reveals an extremum missed by the
grid and a constant value reveals a flat part; a non-differentiable extremum
such as the one of :math:`\model(x)=|x|` is detected as well. On a violation,
the extremum is located from the values of :math:`\model` by a
:class:`~openturns.experimental.GoldenSectionSearch`, the interval is refined around it and
the check is repeated. A jump is told apart from an extremum by the fact that
its values do not merge when the abscissa spread shrinks.

The two-argument constructor requires the image distribution to be continuous.
It raises an ``InvalidArgumentException`` naming the interval
when :math:`\model` is constant on an antecedent set of positive probability,
which would give an atom to the image distribution, when :math:`\model` has more
variations than the check can resolve at its resolution, and when a
discontinuity of :math:`\model` contradicts the monotonicity assumed on its
interval, as a downward jump does in an increasing function. An upward jump does
not contradict it: the CDF is then the exact one, with its plateau across the
gap of the support, but the density inside the gap is spurious, and a
discontinuous function is outside the scope of the class.

The two-argument constructor works in one of two modes, selected by the
``CompositeDistribution-Paranoid`` :class:`~openturns.ResourceMap` key. In the
default paranoid mode (``true``), the partition is checked as described above,
at the resolution ``CompositeDistribution-ParanoidDelta``, which is a
probability of the antecedent: it sets which intervals and sampled violations
the check investigates. This threshold is not a global error bound on the
resulting distribution, as a violation confined between sampled abscissas can
go undetected. The non-paranoid mode (``false``) builds the partition from the
zeros of :math:`\model'` only, without any check and at the cost of the previous
versions: it is meant for a user who knows that :math:`\model` is nice. In
paranoid mode, a function with more extrema than the partition can resolve at
the resolution of the check is rejected.

The four-argument constructor lets the user specify the partition, when the user
knows a priori the monotonicity intervals of :math:`\model`, or when
:math:`\model` is not smooth enough for its derivatives to be computed
numerically by the automatic procedure. It neither checks the monotonicity of the
intervals it is given nor the continuity of :math:`\model`. The partition is
part of the saved state of the distribution: a save and load round trip keeps
it as it was, and so does a change of solver, which is used to invert
:math:`\model` and not to locate the bounds of the partition.

The function and antecedent setters build the partition of their candidate
before committing it: a function or an antecedent which the check rejects leaves
the distribution as it was, so that the exception can be caught and the previous
distribution used further.

A protected constructor, which stores the whole partition as it is without
computing nor checking anything, is reserved for the distribution arithmetic
methods when they know the partition analytically, as
:meth:`~openturns.Distribution.sqr` does: it is the fastest way to create a
composite distribution, and it is not part of the public API.

The solver and its tolerances can be changed with :meth:`setSolver`, using as
default absolute tolerance ``CompositeDistribution-SolverEpsilon`` rescaled by
the antecedent range width, capped at ``CompositeDistribution-SolverEpsilon``.

The following :class:`~openturns.ResourceMap` keys are used:

- ``CompositeDistribution-MonotonicityEpsilon`` (``Scalar``, default: ``1.0e-12``): relative tolerance of the monotonicity check performed by the two-argument constructor on the automatic partition.
- ``CompositeDistribution-Paranoid`` (``Bool``, default: ``true``): whether the two-argument constructor checks the monotonicity of the automatic partition and rejects a function whose image distribution would not be continuous.
- ``CompositeDistribution-ParanoidDelta`` (``Scalar``, default: ``1.0e-14``): resolution of the paranoid check, as a probability of the antecedent. It sets which intervals and sampled violations the check investigates; it is not a global error bound on the resulting distribution. Two abscissas whose probabilities differ by less than this value are considered as coincident, and a region of smaller probability is not checked.
- ``CompositeDistribution-SolverEpsilon`` (``Scalar``, default: ``1.0e-14``): tolerance of the non linear solver used to compute the values of the distribution, rescaled by the antecedent range width, capped at its value.
- ``CompositeDistribution-StepNumber`` (``UnsignedInteger``, default: ``256``): number of subintervals of the range of :math:`distX` in the regular grid on which the roots of :math:`\model'` are located.

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> g = ot.SymbolicFunction(['x'], ['sin(x) + cos(x)'])
>>> distY = ot.CompositeDistribution(g, ot.Normal(1.0, 0.5))

>>> g = ot.SymbolicFunction(['x'], ['abs(x)'])
>>> a = [-1.0, 0.0, 2.0]
>>> v = [1.0, 0.0, 2.0]
>>> distZ = ot.CompositeDistribution(g, ot.Uniform(-1.0, 2.0), a, v)

>>> distX = ot.Normal(0.0, 1.0)
>>> a0 = distX.getRange().getLowerBound()
>>> aN = distX.getRange().getUpperBound()
>>> a = [a0[0], 0.0, 0.0, aN[0]]
>>> g = ot.SymbolicFunction(['x'], ['1.0/x'])
>>> v = [g(a0)[0], -ot.SpecFunc.Infinity, ot.SpecFunc.Infinity, g(aN)[0]]
>>> distT = ot.CompositeDistribution(g, distX, a, v)


Draw a sample:

>>> sample = distT.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::getFunction
R"RAW(Accessor to the function.

Returns
-------
g :  :class:`~openturns.Function`, :math:`\Rset \rightarrow \Rset`
    the function :math:`g`.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::getAntecedent
"Accessor to the antecedent distribution.

Returns
-------
distX : :class:`~openturns.Distribution`, univariate
    Antecedent distribution :math:`distX`."

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::setFunction
R"RAW(Fix the function through which the distribution is push-forwarded.

Parameters
----------
g :  :class:`~openturns.Function`, :math:`\Rset \rightarrow \Rset`
    the function :math:`g`.)RAW"
// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::setAntecedent
"Fix the antecedent distribution which is push-forwarded.

Parameters
----------
distX : :class:`~openturns.Distribution`, univariate
   Distribution of the antecedent :math:`distX`."

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::setSolver
"Solver accessor.

Parameters
----------
solver : :class:`~openturns.Solver`
    The solver used for PDF/CDF computations.
"

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::getSolver
"Solver accessor.

Returns
-------
solver : :class:`~openturns.Solver`
    The solver used for PDF/CDF computations.
"

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::computeProbability
R"RAW(Compute the interval probability.

Parameters
----------
interval : :class:`~openturns.Interval`
    An interval in :math:`\Rset`.

Returns
-------
p : float
    The probability of *interval*.

Notes
-----
This method is implemented as a segment-wise summation over the monotonicity
intervals of :math:`\model`, using the precomputed CDF values of :math:`distX` at
the bounds of these intervals. It therefore avoids the numerical integration
of the PDF over the singular points located at the images of the critical
points of :math:`g`, where the PDF is not defined, an approach that would
otherwise diverge.

Examples
--------
>>> import openturns as ot
>>> distX = ot.Normal()
>>> distY = ot.CompositeDistribution(ot.SymbolicFunction(['x'], ['x^2']), distX)
>>> distY.computeProbability(ot.Interval([0.0], [1.0]))  # doctest: +SKIP
0.6826894921370856
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::CompositeDistribution::getSingularities
R"RAW(Accessor to the PDF singularities.

Returns
-------
singularities : :class:`~openturns.Point`
    The singularities of the PDF of the distribution, sorted in ascending order.

Notes
-----
The PDF of :math:`g(distX)` is not defined at the images of the critical
points of :math:`g`, i.e. at the points :math:`g(x)` where
:math:`g'(x)=0`. These points are returned by this method. A monotonic
function :math:`g` has no such singularity, and the returned Point is empty.

Examples
--------
>>> import openturns as ot
>>> distY = ot.CompositeDistribution(ot.SymbolicFunction(['x'], ['x^2']), ot.Normal())
>>> distY.getSingularities()  # doctest: +SKIP
class=Point name=Unnamed dimension=1 values=[0]
)RAW"
