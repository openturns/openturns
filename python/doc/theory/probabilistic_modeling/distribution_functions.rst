.. _distribution_functions:

Distribution functions
----------------------

Introduction
~~~~~~~~~~~~

The cumulative distribution function (CDF) of a random vector
:math:`\inputRV` with values in :math:`\Rset^\inputDim` is defined at the point
:math:`\inputReal` by

.. math::
    :label: cdf_definition

    F(\inputReal) = \Prob{\inputRV \leq \inputReal}
    = \Prob{X_1 \leq x_1, \dots, X_\inputDim \leq x_\inputDim}.

The probability content of a box :math:`[\vect{a}, \vect{b}]` is

.. math::
    :label: box_probability

    P(\vect{a} \leq \inputRV \leq \vect{b})
    = \Prob{a_1 \leq X_1 \leq b_1, \dots, a_\inputDim \leq X_\inputDim \leq b_\inputDim}.

Both quantities are the same primitive. The CDF is the box whose lower bound is
the lower end of the numerical range of the distribution, and the probability of
any box follows from the CDF by the inclusion-exclusion formula

.. math::
    :label: inclusion_exclusion

    P(\vect{a} \leq \inputRV \leq \vect{b})
    = \sum_{\cS \subseteq \{1, \dots, \inputDim\}} (-1)^{|\cS|} F(\vect{c}_\cS),
    \qquad
    c_{\cS, i} =
    \begin{cases}
      a_i & \text{if } i \in \cS, \\
      b_i & \text{otherwise}.
    \end{cases}

The formula is exact but enumerates :math:`2^\inputDim` terms. It is an
identity, not a computation route in itself, and it does not force
:meth:`~openturns.Distribution.computeCDF` and
:meth:`~openturns.Distribution.computeProbability` to share their algorithms.
The two methods can share algorithms, and they can also use distinct routes: a
direct box method can avoid the cancellation of the alternating sum when the
box probability is small, while inclusion-exclusion of CDF values remains a
valid route. For instance, the bivariate Normal rectangle routine evaluates
four CDF corner values, whereas :class:`~openturns.Dirichlet` can fall back to
direct density integration when its CDF corner sum is unresolved.

Reductions
~~~~~~~~~~

Five reductions are applied before any algorithm, and each of them is an
identity rather than an approximation. They matter because they are the only
place where the geometry of the event is simplified: every algorithm documented
in the following pages is written for a finite box and a positive, finite scale.

Numerical range. No implementation integrates over :math:`\Rset^\inputDim`.
Each distribution defines a finite numerical range, the box beyond which the
density or the probability mass is not representable. In each coordinate, a lower
bound below the lower end of the range and an upper bound above the upper end are
vacuous: the constraint is removed from the event, which is exact. Conversely, an
upper bound below the lower end of the range makes the event empty, as does a
lower bound above the upper end. This is what allows a CDF, a one-sided box in
principle, to be evaluated on a finite domain.

Infinite bounds. An infinite bound means the corresponding end of the numerical
range. A :math:`-\infty` lower bound and a :math:`+\infty` upper bound are
vacuous and leave the event to its other coordinates; a :math:`-\infty` upper
bound and a :math:`+\infty` lower bound make the event empty.

Independent copula. When the copula of the distribution is the independent one,
the probability of the box is the product of the marginal probabilities, which is
exact. This reduction is tested first because it turns a
:math:`\inputDim`-dimensional problem into :math:`\inputDim` one-dimensional
ones. An identity correlation matrix gives the independent copula for
:class:`~openturns.Normal`, but not for the multivariate
:class:`~openturns.Student` distribution: its coordinates remain dependent
through their common chi-square scale factor, so the product shortcut does not
apply to it even when its correlation matrix is the identity. The page of the
:ref:`student_distribution_function` gives the corresponding conditional-normal
calculation.

Perfectly correlated coordinates. Two coordinates whose correlation is exactly
:math:`+1` or :math:`-1` are tied by a deterministic affine relation, so their
two constraints merge into a single one. In the standardized coordinates
:math:`\vect{z} = \mat{D}^{-1}(\inputRV - \vect{\mu})` of an elliptical
distribution, :math:`Z_k = Z_m` for a correlation of :math:`+1` and
:math:`Z_m = -Z_k` for a correlation of :math:`-1`, almost surely; the two
intervals

.. math::

    \frac{a_k - \mu_k}{\sigma_k} \leq Z_k \leq \frac{b_k - \mu_k}{\sigma_k},
    \qquad
    \frac{a_m - \mu_m}{\sigma_m} \leq \pm Z_k \leq \frac{b_m - \mu_m}{\sigma_m}

intersect into one constraint on :math:`Z_k`, and the reduced event is evaluated
on the standardized marginal distribution, whose mean is zero and whose scale is
one. Evaluating it there rather than mapping the merged bound back to the raw
scale is not a convenience: with a mean of :math:`10^{16}` the map back rounds the
bound to the mean, and the CDF of a perfectly correlated pair at
:math:`[10^{16}, -0.5]` would return :math:`0.5` instead of
:math:`\Phi(-0.5) = 0.30854`. The comparison of the correlations is exact, so a
correlation of :math:`1 - \varepsilon` describes two distinct coordinates and is
left to the algorithms; it is the conditioning of the correlation matrix, not
the rank deficiency, which governs their accuracy.

Standardization. An elliptical distribution is
:math:`\inputRV = \vect{\mu} + \mat{D}\standardRV`, where :math:`\mat{D}` is the
diagonal matrix of the scales and :math:`\standardRV` is the standard
representative with correlation matrix :math:`\mat{R}`: it is distributed as
:math:`\cN(\vect{0}, \mat{R})` for the normal distribution and as the standard
Student vector with :math:`\nu` degrees of freedom for the Student distribution.
The map is an exact change of variable, so the
event is evaluated in the standardized coordinates
:math:`\vect{u} = \mat{D}^{-1}(\vect{a} - \vect{\mu})` and
:math:`\vect{v} = \mat{D}^{-1}(\vect{b} - \vect{\mu})`, and the only structure left
is the correlation matrix :math:`\mat{R}`. This removes two pathologies of the raw
form: with a mean of :math:`10^{16}` the nodes of a two-unit box round to a
handful of distinct values, and with a scale of :math:`10^{100}` the weights
overflow while the density normalization underflows. The pages below therefore
always start from the standard representative with correlation matrix
:math:`\mat{R}`.

Acceptance and error
~~~~~~~~~~~~~~~~~~~~

The one-dimensional closed forms and the exact reductions return a probability
up to rounding.
The deterministic rules which follow have a measured accuracy, not a proved error
bound: their guards are necessary conditions which reject the cases where the
rule has been measured to fail, and their answer is checked before being
returned by the routes that enforce the acceptance rule. For those routes, a
value outside :math:`[0, 1]`, or above the smallest marginal probability of the
box (an intersection cannot carry more than any of its members), is not a
probability of the event and is not promoted to the result: the dispatch falls
back on another route and emits a warning. This guarantee is limited to the
routes which enforce it. For example, the ordinary Normal tensor route checks
the smallest marginal probability, while the last-resort tensor route reached
when the estimator returns a non-finite value checks only :math:`[0, 1]` and the
union-bound lower bound; when that check also fails, Normal returns the original
non-finite value with a warning. Passing the checks does not turn an
approximation into a bound, and each page states the measured error of its
algorithms and the test files which reproduce it.

Organisation
~~~~~~~~~~~~

.. list-table::
    :header-rows: 1
    :widths: 30 20 50

    * - Page
      - Distribution
      - Algorithms
    * - :ref:`normal_distribution_function`
      - :class:`~openturns.Normal`
      - the univariate error function and the bivariate and trivariate routines
        up to dimension 3, tensor Gauss-Kronrod quadrature in dimensions 4 to 6,
        conditioned quadrature in the near-singular regime, Genz and Ridgway
        estimators
    * - :ref:`student_distribution_function`
      - :class:`~openturns.Student`
      - the univariate incomplete beta function and the bivariate and trivariate
        routines up to dimension 3, chi-square-conditioned Genz estimator,
        Ridgway estimator
    * - :ref:`dirichlet_distribution_function`
      - :class:`~openturns.Dirichlet`
      - the finite integer-beta series, the Exton-Lauricella representation,
        tensor Gauss-Jacobi box quadrature, upper-corner inclusion-exclusion
        with self-validating Gauss-Jacobi corners, normal orthant approximation,
        recursive conditional integration

.. topic:: API:

    - See :class:`~openturns.Normal`, :class:`~openturns.Student` and
      :class:`~openturns.Dirichlet`.

.. topic:: References:

    - [genz1992]_
    - [ridgway2016]_
