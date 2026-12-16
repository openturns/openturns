.. _student_distribution_function:

Student distribution function
-----------------------------

Introduction
~~~~~~~~~~~~

Let :math:`\inputRV` be a multivariate Student random vector with
:math:`\nu > 0` degrees of freedom, location :math:`\vect{\mu}`, scale vector
:math:`\vect{\sigma}` and correlation matrix :math:`\mat{R}`. It is the scale
mixture

.. math::
    :label: student_mixture

    \inputRV = \vect{\mu} + \sqrt{\frac{\nu}{V}}\, \mat{D}\,\standardRV,
    \qquad
    \standardRV \sim \cN(\vect{0}, \mat{R}),
    \qquad
    V \sim \chi^2_\nu,

with :math:`\mat{D} = \diag(\vect{\sigma})` and :math:`V` independent of
:math:`\standardRV`. Each marginal is a univariate Student distribution
:math:`t_\nu` with location :math:`\mu_i` and scale :math:`\sigma_i`, and the
vector tends to :math:`\cN(\vect{\mu}, \mat{D}\mat{R}\mat{D})` as
:math:`\nu \to +\infty`.

Conditionally on :math:`V = v`, the vector is normal with mean
:math:`\vect{\mu}` and covariance :math:`\frac{\nu}{v}\mat{D}\mat{R}\mat{D}`.
The probability of the box :math:`[\vect{a}, \vect{b}]` is therefore the
expectation of a normal box probability over the chi-square factor:

.. math::
    :label: student_chi_square_mixture

    P(\vect{a} \leq \inputRV \leq \vect{b})
    = \mathbb{E}\left[
      P_{\cN(\vect{0}, \mat{R})}\left(s(V)\vect{u} \leq \standardRV \leq s(V)\vect{v}\right)
      \right],
    \qquad
    s(v) = \sqrt{\frac{v}{\nu}},

where :math:`\vect{u} = \mat{D}^{-1}(\vect{a} - \vect{\mu})` and
:math:`\vect{v} = \mat{D}^{-1}(\vect{b} - \vect{\mu})` are the standardized
bounds. This identity is exact, and it is the structure every algorithm below
relies on: the Student problem is a normal problem whose bounds are scaled by a
random factor, integrated over the chi-square distribution.

Reductions
~~~~~~~~~~

The reductions of :ref:`distribution_functions` apply, with three specificities.

A coordinate of the CDF point at :math:`-\infty` makes the event empty, and the
test is made
before the merge of perfectly correlated coordinates: merging such a bound with
its representative would drop the emptiness of the event and return the
probability of the remaining coordinates.

A zero-scale coordinate is a Dirac factor at its location: the event is empty
when one of its constraints excludes the location, and the coordinate is
otherwise removed from the event before the reduction and before the estimator,
whose Cholesky factor requires a strictly positive diagonal. When the removal
leaves one continuous coordinate, its interval is evaluated directly from the
CDF or, in the upper tail, from the survival function: the generic
one-dimensional routine clips the interval at the numerical range of the
distribution, about 31.82 for one degree of freedom at the default CDF epsilon,
and would answer zero for a tail interval which still carries a mass of
:math:`1.59\times10^{-3}`.

The reduction of perfectly correlated coordinates is the same identity as for
the normal distribution: the merged event is evaluated on the standardized
marginal, with a zero location and unit scale, so that a bound keeps its
distance to a large location. The reduced marginal has its own dimension, and
the algorithm of that dimension answers.

Deterministic routines up to dimension 3
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In dimension one, the CDF is the regularized incomplete beta function

.. math::

    F(x) =
    \begin{cases}
      1 - \frac{1}{2} I_{\frac{\nu}{\nu + t^2}}\left(\frac{\nu}{2}, \frac{1}{2}\right)
      & \text{if } t = \frac{x - \mu}{\sigma} \geq 0, \\
      \frac{1}{2} I_{\frac{\nu}{\nu + t^2}}\left(\frac{\nu}{2}, \frac{1}{2}\right)
      & \text{otherwise},
    \end{cases}

evaluated by :meth:`~openturns.DistFunc.pStudent`.

In dimension two, :meth:`~openturns.DistFunc.pStudent2D` evaluates the box
probability directly; it is the translation of Genz's ``BVTL`` routine, which
reduces the bivariate probability to a one-dimensional integral and evaluates it
by adaptive quadrature. The routine takes the limits of infinite arguments before
its closed forms, which are written for finite ones: without that step the
inclusion-exclusion of a rectangular probability would add spurious corner
terms.

In dimension three, :meth:`~openturns.DistFunc.pStudent3D` is the translation of
Genz's ``TVTL`` routine, based on Plackett's reduction formula
[plackett1954]_ and Drezner's quadrature [drezner1994]_, with the special
correlation structures evaluated in closed form.

These routines are deterministic; the test suite exercises them against
numerical rectangle references in ``python/test/t_Student_std.py`` and against
exact correlation limits: a zero correlation gives one quarter at the origin by
symmetry, a correlation of :math:`+1` reduces to one marginal event, a
correlation of :math:`-1` gives the empty event, and infinite bounds reduce to
the marginal probability. A product of marginal Student probabilities is not an
exact rectangle reference, even when :math:`\mat{R}` is the identity, because
the coordinates share the chi-square factor; the product applies to the
conditional normal probabilities before averaging over that factor, as in the
conditional-normal calculation in ``python/test/t_Student_std.py`` around lines
427--448. Neither routine has a proved error bound.

Estimator from dimension 4
~~~~~~~~~~~~~~~~~~~~~~~~~~

Above dimension three, no deterministic route exists for the box probability of
a multivariate Student distribution: a product rule on the conditional normal
probability is unusable for small :math:`\nu`, because the chi-square factor
concentrates the integrand of :eq:`student_chi_square_mixture` in a region which
the rule cannot resolve, and the multivariate Student box has no closed form
there. The probability is therefore estimated by one of two algorithms selected
by ``Student-RectangularProbabilityAlgorithm``:

- ``Genz`` (:meth:`~openturns.DistFunc.pStudentND`) is the quasi-Monte Carlo
  version of :eq:`student_chi_square_mixture`. For each of the
  ``Genz-DefaultSampleSize`` points :math:`\vect{w}_k` of a Sobol' sequence, the
  first coordinate gives the chi-square factor through the inverse chi-square
  CDF, :math:`s_k = \sqrt{q_\nu(w_{k,1})/\nu}`, and the remaining
  :math:`\inputDim - 1` coordinates drive the recursive normal probability of
  the scaled box :math:`[s_k\vect{u}, s_k\vect{v}]`, whose last coordinate is
  deterministic given the others; the estimate is the average of those
  probabilities, and the sequence is :math:`\inputDim` dimensional;
- ``Ridgway`` (:meth:`~openturns.DistFunc.pStudentOrthantND`) integrates the
  chi-square factor with a Sobol' sequence of
  ``Ridgway-DefaultStudentSampleSize`` points and estimates each scaled orthant
  probability with the particle system of [ridgway2016]_, using
  ``Ridgway-DefaultParticleNumber`` particles, resampling when the effective
  sample size divided by the particle count falls below
  ``Ridgway-DefaultAlpha``, and Gibbs rejuvenation.

Both return an estimate with a sample error, not a deterministic bound: their
result depends on the sample size and on the summation order, and the same
binary can differ between two runs. The estimate is clipped to :math:`[0, 1]`.

The near-singular regime of :ref:`normal_distribution_function` has no
equivalent here: the conditioned quadrature is a normal algorithm, and the
conditional distribution of a Student vector along the weak direction is a
scaled Student, not a normal, so it cannot be integrated out with the same
recursion. The exact merge handles singularities caused by perfectly correlated
pairs, whose correlations are exactly :math:`+1` or :math:`-1`; a singular
correlation matrix without such a pair, such as a three-coordinate
equicorrelation block with all off-diagonal entries equal to :math:`-0.5`, is
not reduced. On a nearly singular correlation matrix the exact merge removes
those pairwise singular cases, and the estimator answers for the others with an
accuracy which degrades with the conditioning, as it does for the normal
distribution.

Dispatch
~~~~~~~~

The two entry points, :meth:`~openturns.Student.computeCDF` and
:meth:`~openturns.Student.computeProbability`, select the algorithm in the
following order:

#. a coordinate at :math:`-\infty` of a CDF point: the event is empty;
#. zero-scale coordinates: Dirac factors, followed by the marginal of the
   remaining coordinates when at least one of them is removed;
#. perfectly correlated coordinates: exact merge, then evaluation on the
   standardized marginal, a reduced one-dimensional event being evaluated from
   the CDF or from the survival function;
#. dimension one: the incomplete beta function, or the generic one-dimensional
   routine for a box;
#. dimensions two and three: :meth:`~openturns.DistFunc.pStudent2D` and
   :meth:`~openturns.DistFunc.pStudent3D`;
#. otherwise: the estimator selected by
   ``Student-RectangularProbabilityAlgorithm``, conditioning on the chi-square
   factor of :eq:`student_mixture`.

``Student.computeProbability`` applies its one-dimensional routine before the
reductions, which is immaterial on a single coordinate.

The sample overload :meth:`~openturns.Student.computeCDF` evaluates its rows in
parallel only when the dimension is at most ``Student-SmallDimension`` and
``Student-RectangularProbabilityAlgorithm`` is not ``Ridgway``; it falls back on
a sequential evaluation otherwise, because ``Ridgway`` draws from the global
random generator, whose index increment is not atomic. The overload also checks
the dimension of its sample, as the parallel routine does.

.. topic:: Validation:

    The measured values of this page are reproduced by the C++ and Python
    test cases ``t_Student_std``.

.. topic:: API:

    - See :class:`~openturns.Student`.
    - See :meth:`~openturns.DistFunc.pStudent`,
      :meth:`~openturns.DistFunc.pStudent2D`,
      :meth:`~openturns.DistFunc.pStudent3D`,
      :meth:`~openturns.DistFunc.pStudentND` and
      :meth:`~openturns.DistFunc.pStudentOrthantND`.

.. topic:: References:

    - [drezner1994]_
    - [plackett1954]_
    - [ridgway2016]_
