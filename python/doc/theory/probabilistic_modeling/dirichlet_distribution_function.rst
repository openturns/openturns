.. _dirichlet_distribution_function:

Dirichlet distribution function
-------------------------------

Introduction
~~~~~~~~~~~~

Let :math:`\vect{\theta} = (\theta_1, \dots, \theta_{\inputDim+1})` be a vector
of strictly positive shape parameters and let
:math:`T = \norm{\vect{\theta}}_1 = \sum_{i=1}^{\inputDim+1}\theta_i`. A random
vector :math:`\inputRV = (X_1, \dots, X_{\inputDim})` follows the Dirichlet
distribution :math:`\cD(\vect{\theta})` when its density on the simplex

.. math::
    :label: dirichlet_simplex

    \cS_{\inputDim} = \left\{\inputReal \in [0,1]^{\inputDim} \mid
    \sum_{i=1}^{\inputDim} x_i \leq 1\right\}

reads

.. math::
    :label: dirichlet_density

    f(\inputReal) = \frac{1}{\mathrm{B}(\vect{\theta})}
    \left(1 - \sum_{i=1}^{\inputDim} x_i\right)^{\theta_{\inputDim+1}-1}
    \prod_{i=1}^{\inputDim} x_i^{\theta_i-1},
    \qquad
    \mathrm{B}(\vect{\theta}) =
    \frac{\prod_{i=1}^{\inputDim+1}\Gamma(\theta_i)}{\Gamma(T)}.

The last coordinate :math:`X_{\inputDim+1} = 1 - \sum_{i=1}^{\inputDim} X_i` is
determined by the others, which is why the distribution is exposed with
dimension :math:`\inputDim`; its numerical range is
:math:`[0,1]^{\inputDim}`. The marginal of :math:`X_i` is the beta distribution
:math:`\cB(\theta_i, T-\theta_i)`, whose CDF is the regularized incomplete beta
function :math:`I_{x_i}(\theta_i, T-\theta_i)`.

The distribution function at :math:`\inputReal \in [0,1]^{\inputDim}` is

.. math::
    :label: dirichlet_cdf

    F(\inputReal) = \Prob{X_1 \leq x_1, \dots, X_{\inputDim} \leq x_{\inputDim}},

the probability that the random vector stays below the point coordinate by
coordinate.

Fréchet bracket
~~~~~~~~~~~~~~~

Write :math:`F_i(x_i) = I_{x_i}(\theta_i, T-\theta_i)` and
:math:`\bar F_i(x_i) = 1 - F_i(x_i)`. The CDF is bracketed by the Fréchet
bounds of its marginals:

.. math::
    :label: dirichlet_frechet

    L(\inputReal) = \max\left(0, 1 - \sum_{i=1}^{\inputDim}\bar F_i(x_i)\right)
    \leq F(\inputReal) \leq
    U(\inputReal) = \min_{1\leq i\leq\inputDim} F_i(x_i).

The upper bound is the monotonicity of the CDF with respect to each coordinate;
the lower bound is the union bound applied to the complementary events. Both are
exact inequalities, but neither is an error bound: the bracket can be wide, and
its midpoint is not an approximation of the CDF. Every candidate of the
algorithms below is clipped to :math:`[L(\inputReal), U(\inputReal)]` and to
:math:`[0,1]`; a non-finite candidate is replaced by the midpoint of the
bracket.

Reductions
~~~~~~~~~~

A coordinate at or below zero makes the event empty and the CDF is zero. A
coordinate at or above one is vacuous: it is removed and its shape parameter is
added to the last one. This is the identity
:math:`\Prob{X_i \leq x_i} = 1` for :math:`x_i \geq 1`, applied before any
algorithm. What remains is the active dimension :math:`n`, the active point
:math:`\inputReal \in (0,1)^n` and the active last shape parameter

.. math::
    :label: dirichlet_beta

    \beta = \theta_{\inputDim+1} + \sum_{i:\, x_i \geq 1}\theta_i,

so that the total shape :math:`T = \beta + \sum_{i=1}^{n}\theta_i` is
unchanged. If every coordinate is removed, the CDF is one. In dimension one the
CDF is the beta CDF :math:`I_x(\theta_1,\beta)`, evaluated by
:meth:`~openturns.DistFunc.pBeta`; all the multidimensional algorithms are
written for :math:`n \geq 2`.

The finite integer-beta series
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When :math:`\beta` is an integer with
:math:`2 \leq \beta \leq` ``Dirichlet-CDFMaximumIntegerBeta`` (default 128),
expanding
:math:`(1 - \sum_i x_i)^{\beta-1}` and integrating term by term gives the exact
finite series

.. math::
    :label: dirichlet_integer_series

    F(\inputReal) = \frac{\Gamma(T)}{\prod_{i=1}^{n}\Gamma(\theta_i+1)}
    \left(\prod_{i=1}^{n} x_i^{\theta_i}\right)
    [t^{\beta-1}]\left(
    e^{s t} \prod_{i=1}^{n} {}_1F_1(1; \theta_i+1; x_i t)\right),
    \qquad s = 1 - \sum_{i=1}^{n} x_i,

where :math:`[t^m]` is the coefficient of :math:`t^m` and :math:`{}_1F_1` is the
confluent hypergeometric function. The coefficient is computed as the
convolution of the truncated exponential :math:`s^k/k!` and the truncated
series :math:`x_i^k/(\theta_i+1)_k`, with a log-scale normalization to avoid
underflow; all terms are positive, so the series carries no cancellation. Its
cost is :math:`O(n\beta^2)` and its result is exact up to rounding. It is the
first route of the dispatcher whenever it applies.

The Exton-Lauricella representation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For general :math:`\beta`, the CDF has the Lauricella :math:`F_A`
representation [lauricella1893]_

.. math::
    :label: dirichlet_exton

    F(\inputReal) = \frac{\Gamma(T)}{\Gamma(\beta)
    \prod_{i=1}^{n}\Gamma(\theta_i+1)}
    \left(\prod_{i=1}^{n} x_i^{\theta_i}\right)
    F_A\left(1-\beta; \theta_1,\dots,\theta_n;
    \theta_1+1,\dots,\theta_n+1; x_1,\dots,x_n\right),

due to Exton [exton1976]_. The series is alternating, so its truncation is
accepted only when the measured cancellation stays below
``Dirichlet-CDFExtonMaximumCancellation`` (default :math:`10^4`) and the value
does not exceed the Fréchet upper bound by more than :math:`10^{-8}`. For
:math:`\beta=1` the first argument vanishes and the series is used without the
cancellation guard; for :math:`\beta > 256` with :math:`\beta \neq 1` it is
skipped because the cancellation exceeds the useful range.

Tensor Gauss-Jacobi quadrature
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Inside the simplex, the change of variable :math:`u_i = y_i/x_i` turns
:eq:`dirichlet_cdf` into

.. math::
    :label: dirichlet_box_integral

    F(\inputReal) = \frac{\Gamma(T)}{\Gamma(\beta)\prod_{i=1}^{n}\Gamma(\theta_i)}
    \left(\prod_{i=1}^{n} x_i^{\theta_i}\right)
    \int_{[0,1]^n} \prod_{i=1}^{n} u_i^{\theta_i-1}
    \left(1 - \sum_{i=1}^{n} x_i u_i\right)^{\beta-1} \di{\vect{u}}.

The integral is evaluated by the tensor product of the Gauss-Jacobi rules
associated with the weights :math:`u_i^{\theta_i-1}` on :math:`[0,1]`. The order
starts at 8 (6 from dimension six) and grows by steps of 4 while it is below
16, by steps of 8 above, and by steps of 2 from dimension six, until two
successive orders agree to ``Dirichlet-CDFBoxTolerance`` (default
:math:`10^{-10}`) or ``Dirichlet-DefaultIntegrationSize`` (default 50) is
reached. The box is attempted only up to
``Dirichlet-CDFMaximumBoxDimension`` (default 7), with the order capped at 28,
16, 12 and 10 in dimensions 4, 5, 6 and 7 and above, and the tensor node count
capped at ``Dirichlet-CDFMaximumTensorNodes`` (default
:math:`2\times10^7`). For large shape parameters the prefactor is accumulated
in log scale, so the sum does not underflow.

When the adaptive rule reaches the user order without certifying convergence,
its last value is kept as a fallback candidate. If every other route is
rejected as well, the dispatcher evaluates the box once at four times that
order and returns that value; when four times the order does not fit the tensor
node budget, the largest order that does fit is used instead, so that the
available budget is not discarded by halving. On the large-shape cases measured
below this single escalation brings the relative error down to between
:math:`3\times10^{-10}` and :math:`1.1\times10^{-9}` in dimensions two and
three, while the adaptive rule at order 50 is off by :math:`7\times10^{-3}` to
:math:`8\times10^{-2}`.

Upper-corner inclusion-exclusion
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The complement of the event is a union of upper corners
:math:`\{X_i > x_i\}`, so inclusion-exclusion gives

.. math::
    :label: dirichlet_upper

    F(\inputReal) =
    \sum_{\cS \subseteq \{1,\dots,n\}} (-1)^{|\cS|}
    \Prob{X_i > x_i,\ i \in \cS},

with the empty set contributing one. A singleton is exact:
:math:`\Prob{X_i > x_i} = 1 - I_{x_i}(\theta_i, T-\theta_i)`. A corner of
dimension :math:`k \geq 2` is integrated by a Gauss-Jacobi rule whose order is
16, 12, 8, 5 and 4 for :math:`k=2,3,4,5,\geq 6` for non-singular shapes, and
40, 32, 20, 14, 10 and 8 for singular shapes, i.e. when at least one shape
parameter is below one. The order is capped by
``Dirichlet-DefaultIntegrationSize`` and floored at three. The route is
attempted up to ``Dirichlet-CDFMaximumQuadratureDimension`` (default 10); for
singular shapes it is restricted to ``Dirichlet-CDFMaximumBoxDimension``
(default 7). A candidate is accepted only when the sum of the absolute corner
terms is below ``Dirichlet-CDFUpperMaximumCancellation`` times the value: that
ratio measures the cancellation of the alternating sum.

The fixed orders above are only reliable while they resolve the integrand,
which stops being the case when the shape parameters grow: the transformed
integrand develops a boundary layer at the corner whose width shrinks as the
shapes grow, and the fixed order, chosen for small shapes, stalls there. Each
corner of dimension at least two is therefore evaluated at the base order and
at the base order plus four. The two values must agree to
``Dirichlet-CDFUpperQuadratureTolerance`` (default :math:`10^{-6}`), otherwise
the order is raised again, up to eight refinement steps and within the tensor
node budget; a corner that still disagrees rejects the whole route. When the
user order or the node budget forbids even one refinement, the base-order value
is kept, since no better estimate is available at that cost.

Near the upper boundary, i.e. when the Fréchet upper bound satisfies
:math:`1-U(\inputReal) < 10^{-3}`, the route is tried before the box quadrature,
because the complement then carries the relative accuracy. That first attempt
checks the candidate against the Fréchet upper bound but not against the
cancellation ratio.

Normal orthant approximation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For large shape parameters the standardized vector converges to a normal vector.
With :math:`p_i = \theta_i/T` and

.. math::
    :label: dirichlet_normal_correlation

    \rho_{ij} = -\sqrt{\frac{p_i p_j}{(1-p_i)(1-p_j)}},
    \qquad 1 \leq i < j \leq n,

the approximation is

.. math::
    :label: dirichlet_normal

    F(\inputReal) \approx \Phi_{\mat{R}}\left(
    \frac{x_1-p_1}{\sqrt{p_1(1-p_1)/(T+1)}}, \dots,
    \frac{x_n-p_n}{\sqrt{p_n(1-p_n)/(T+1)}}\right),

where :math:`\Phi_{\mat{R}}` is the normal orthant probability with correlation
matrix :math:`\mat{R}`, evaluated by :meth:`~openturns.DistFunc.pNormalND`. A
coordinate more than eight standard deviations above its mean is clamped at
eight, and a coordinate more than thirty-eight standard deviations below its
mean makes the probability zero. The route is eligible when the active
dimension is at most ``Dirichlet-CDFMaximumQuadratureDimension`` (default 10),
the total shape is at least ``Dirichlet-CDFNormalMinimumTotal`` (default
:math:`10^5`), the smallest shape is at least
``Dirichlet-CDFNormalMinimumShape`` (default 100), and the result is at least
``Dirichlet-CDFNormalMinimumProbability`` (default :math:`10^{-12}`).

Recursive conditional integration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Gouda's recursion [gouda2005]_ conditions on one coordinate, chosen as the one
with the largest shape parameter, and integrates its beta density analytically.
With pivot :math:`x_0`, shape :math:`\theta_0`,
:math:`s = T - \theta_0` and :math:`z_i(t) = \min(x_i/(1-t), 1)`, it reads

.. math::
    :label: dirichlet_recursive

    F(\inputReal) = \frac{1}{\mathrm{B}(\theta_0,s)}
    \int_0^{x_0} t^{\theta_0-1}(1-t)^{s-1}
    F\left(z_1(t),\dots,z_{n-1}(t)\right)\di{t},

where the recursion is on the remaining coordinates and the last shape
parameter :math:`\beta` is unchanged. The outer integral is evaluated by a
Gauss-Legendre rule of order 48 in dimension three and below, and 32 in
dimensions four and five, with an inner order reduced by 8 (12 when the order
is at most 16); the interval is split at the points :math:`t = 1 - x_i` where a
coordinate saturates. All terms are positive, so the recursion has no
cancellation; its cost grows quickly with the dimension, and it is limited to
five active coordinates. It is the last deterministic resort, not a competitor
of the quadratures at small shape parameters.

Dispatch
~~~~~~~~

Inside the simplex, the routes are tried in the following order, and the first
accepted candidate is returned:

#. integer :math:`\beta` between 2 and ``Dirichlet-CDFMaximumIntegerBeta``:
   the finite series :eq:`dirichlet_integer_series`;
#. :math:`\beta=1`: the Exton-Lauricella series :eq:`dirichlet_exton`;
#. near the upper boundary (:math:`1-U<10^{-3}`, active dimension at most 10):
   the upper-corner inclusion-exclusion;
#. active dimension at most 7: the adaptive box quadrature
   :eq:`dirichlet_box_integral`;
#. the Exton-Lauricella series with its cancellation guard;
#. active dimension at most 10: the upper-corner inclusion-exclusion with its
   cancellation guard;
#. the normal approximation :eq:`dirichlet_normal` when eligible;
#. active dimension at most 5: the recursive integration
   :eq:`dirichlet_recursive`;
#. the last box candidate, when the box was attempted and the adaptive rule
   did not certify convergence, escalated once to four times its order, or to
   the largest order that fits the tensor node budget;
#. otherwise, the midpoint of the Fréchet bracket, with a warning.

Outside the simplex, the order is: upper-corner inclusion-exclusion with its
cancellation guard (dimension at most 10), normal approximation, recursive
integration (dimension at most 5), and the Fréchet midpoint with a warning.

The early returns of the reduction are applied first: zero if a coordinate is
at most zero, and one if the Fréchet upper bound is within :math:`10^{-15}` of
one. If the bracket is empty, which can only come from roundoff, its midpoint is
returned.

Measured accuracy
~~~~~~~~~~~~~~~~~

The references below are exact where a closed form exists, and otherwise
independent one-dimensional conditional integrals of the density, evaluated
with ``scipy.integrate.quad`` at a relative tolerance of :math:`10^{-13}` and
with a 4000-node Gauss-Legendre rule built from the OpenTURNS beta functions.
The two numerical references agree to at most :math:`8.7\times10^{-11}` on the
cases of this page and share no code with the CDF dispatcher.

Route cross-check at :math:`\vect{\theta}=(2,3,2)` and
:math:`\inputReal=(0.2,0.3)`. The density is then a polynomial, so the CDF is
the exact rational :math:`2079/50000 = 0.04158`:

.. list-table::
    :header-rows: 1
    :widths: 40 35 25

    * - Route
      - Value
      - Relative error
    * - integer series (default)
      - 0.04157999999999997
      - :math:`7.0\times10^{-16}`
    * - box quadrature
      - 0.04157999999999997
      - :math:`7.0\times10^{-16}`
    * - upper corners
      - 0.04157999999999973
      - :math:`6.5\times10^{-15}`
    * - recursive integration
      - 0.04157993454044614
      - :math:`1.6\times10^{-6}`

The recursive route is the least accurate here because its fixed Gauss-Legendre
rule does not resolve the beta density of the pivot as sharply as the other
routes; it is a last resort, not a competitor at this size.

The uniform Dirichlet :math:`\vect{\theta}=(1,1,1)` has the closed-form CDF on
the triangle, :math:`F(x_1,x_2) = 2x_1x_2` when :math:`x_1+x_2 \leq 1` and
:math:`1 - (1-x_1)^2 - (1-x_2)^2 + (1-x_1-x_2)_+^2` in general. The default
route reproduces the exact values :math:`0.12` at :math:`(0.2,0.3)`, :math:`0.04`
at :math:`(0.1,0.2)`, :math:`0.4` at :math:`(0.4,0.5)` and :math:`0.68` at
:math:`(0.6,0.6)` to at most :math:`6\times10^{-17}` absolute error.

Rectangular probability
~~~~~~~~~~~~~~~~~~~~~~~

:class:`~openturns.Dirichlet` does not override
:meth:`~openturns.Distribution.computeProbability`. The generic implementation
for a continuous distribution intersects the box with the numerical range
:math:`[0,1]^{\inputDim}`, integrates the PDF on the intersection with
:class:`~openturns.NestedQuadrature`, and clips the result to :math:`[0,1]`.
With the default ``NestedQuadrature-Rule=G3K7``, the inner integrals are
adaptive Gauss-Kronrod rules with ``NestedQuadrature-MaximumError``
:math:`10^{-7}` and at most ``NestedQuadrature-MaximumSubIntervals`` 32
subintervals per level. The PDF is zero outside the simplex, so the integrand
has a kink along the boundary; the adaptive rule refines around it.

The direct values below are compared with the inclusion-exclusion of CDF values
at the :math:`2^{\inputDim}` corners, i.e. the identity of
:ref:`distribution_functions`. For the two-dimensional cases the corner CDFs
were also evaluated by independent conditional beta integrals, which confirms
the inclusion-exclusion value to :math:`6\times10^{-15}`: for those rows the
last column is the reference, and the differences measure the accuracy of the
generic nested quadrature, not that of the CDF routes. In dimensions three and
four the corner CDFs are themselves produced by the routes of this page, so the
last column is only a consistency check there:

.. list-table::
    :header-rows: 1
    :widths: 30 16 16 16 16

    * - Case
      - :math:`\vect{\theta}`
      - Box
      - Direct
      - CDF corners
    * - inside, dimension 2
      - :math:`(2,3,2)`
      - :math:`[0.1,0.2]\times[0.1,0.25]`
      - 1.709156250000e-2
      - 1.709156250000e-2
    * - crossing, dimension 2
      - :math:`(2,3,2)`
      - :math:`[0.4,0.6]^2`
      - 4.383981859444e-2
      - 4.383999999999e-2
    * - singular inside, dimension 2
      - :math:`(0.5,0.7,0.6)`
      - :math:`[0.1,0.2]\times[0.1,0.3]`
      - 2.785539470513e-2
      - 2.785539470513e-2
    * - singular crossing, dimension 2
      - :math:`(0.5,0.7,0.6)`
      - :math:`[0.4,0.6]^2`
      - 3.911296431152e-2
      - 3.919964639809e-2
    * - inside, dimension 3
      - :math:`(2,3,2,4)`
      - :math:`[0.1,0.2]\times[0.1,0.25]\times[0.1,0.15]`
      - 2.028479930859e-2
      - 2.028479930859e-2
    * - crossing, dimension 3
      - :math:`(2,3,2,4)`
      - :math:`[0.3,0.5]^3`
      - 2.459258710487e-5
      - 2.459259999998e-5
    * - crossing, dimension 4
      - :math:`(1.1,1.2,1.3,1.4,1.5)`
      - :math:`[0.2,0.35]^4`
      - 1.317967136361e-3
      - 1.318013229182e-3

The relative differences are :math:`2.0\times10^{-16}`,
:math:`4.1\times10^{-6}`, :math:`7.9\times10^{-14}`,
:math:`2.2\times10^{-3}`, :math:`5.1\times10^{-16}`,
:math:`5.2\times10^{-7}` and :math:`3.5\times10^{-5}`. On a box inside the
simplex the two routes agree at the rounding level. Crossing the simplex
boundary the PDF has a kink, or an integrable power singularity when a shape
parameter is below one, and the adaptive nested quadrature is the limiting
factor: the two-dimensional crossing cases are off by :math:`4.1\times10^{-6}`
and :math:`2.2\times10^{-3}` while the CDF inclusion-exclusion reproduces the
exact values. The uniform Dirichlet gives :math:`0.08` on
:math:`[0.2,0.4]^2` by the exact area ratio, and the direct quadrature returns
:math:`0.08000000000000002`.

Large shape parameters
~~~~~~~~~~~~~~~~~~~~~~

The fixed corner orders are only reliable while they resolve the integrand,
which stops being the case when the shape parameters grow: the transformed
integrand develops a boundary layer at the corner whose width shrinks as the
shapes grow, and a fixed order chosen for small shapes stalls there. Before the
convergence check was introduced, the route returned a corner value that could
be off by tens of percent, and the cancellation guard did not catch it because
the sum of the absolute terms is about one, far below :math:`10^{13}` times the
wrong candidate. The dispatcher now rejects such a corner and falls through to
the box fallback or to the normal approximation, as described in the dispatch
section.

For :math:`\vect{\theta}=(n,n,n)` at the mean :math:`\inputReal=(1/3,1/3)`:

.. list-table::
    :header-rows: 1
    :widths: 10 22 22 18 28

    * - :math:`n`
      - Exact
      - Default
      - Relative error
      - Route
    * - :math:`10^3`
      - 0.168383528281
      - 0.168383528282
      - :math:`4.6\times10^{-12}`
      - corner, accepted by the check
    * - :math:`10^4`
      - 0.167209561111
      - 0.167209561066
      - :math:`2.7\times10^{-10}`
      - box, escalated to order 200
    * - :math:`2\times10^4`
      - 0.167050550032
      - 0.167050550157
      - :math:`7.5\times10^{-10}`
      - box, escalated to order 200
    * - :math:`5\times10^4`
      - 0.166909455451
      - 0.166666616884
      - :math:`1.5\times10^{-3}`
      - normal approximation
    * - :math:`10^5`
      - 0.166838344174
      - 0.166666616884
      - :math:`1.0\times10^{-3}`
      - normal approximation
    * - :math:`10^6`
      - 0.166720955752
      - 0.166666616884
      - :math:`3.3\times10^{-4}`
      - normal approximation

For :math:`\vect{\theta}=(n,n,n,n)` at :math:`\inputReal=(1/4,1/4,1/4)`:

.. list-table::
    :header-rows: 1
    :widths: 10 22 22 18 28

    * - :math:`n`
      - Exact
      - Default
      - Relative error
      - Route
    * - :math:`10^3`
      - 0.045094846292
      - 0.045094846291
      - :math:`8.3\times10^{-12}`
      - corner, accepted by the check
    * - :math:`10^4`
      - 0.044254892061
      - 0.044254892044
      - :math:`3.9\times10^{-10}`
      - box, escalated to order 200
    * - :math:`2\times10^4`
      - 0.044141907465
      - 0.044141907513
      - :math:`1.1\times10^{-9}`
      - box, escalated to order 200
    * - :math:`5\times10^4`
      - 0.044041810408
      - 0.043858809090
      - :math:`4.2\times10^{-3}`
      - normal approximation
    * - :math:`10^5`
      - 0.043991417754
      - 0.043858809090
      - :math:`3.0\times10^{-3}`
      - normal approximation

Up to :math:`2\times10^4` the escalated box is accurate to between
:math:`3\times10^{-10}` and :math:`1.1\times10^{-9}`. Above the normal threshold
:math:`T=10^5` the normal approximation takes over; its error is the
:math:`O(T^{-1/2})` correction of the normal limit, a few :math:`10^{-3}` near
the threshold, decreasing as the shape grows. The one-dimensional marginals
remain exact at every size, since they are evaluated by the incomplete beta
function.

In dimension four the standard box order is capped at 28, so four times the
order exceeds the tensor node budget: the fallback then uses the largest order
that fits, 66 instead of 28. At :math:`\vect{\theta}=(10^4)^5` and
:math:`\inputReal=(0.2)^4` it returns 0.009940086989 against the reference
0.009942257683, a relative error of :math:`2.2\times10^{-4}`, while the order
that halving would have selected, 56, is off by :math:`1.9\times10^{-3}`.

Implementation and parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The active dimension, the absorbed shape parameters and the Fréchet bracket are
computed once per call. The dispatcher reads the following
:class:`~openturns.ResourceMap` keys:

.. list-table::
    :header-rows: 1
    :widths: 40 16 14 30

    * - Key
      - Type
      - Default
      - Role
    * - ``Dirichlet-DefaultIntegrationSize``
      - ``UnsignedInteger``
      - 50
      - maximum order of the deterministic quadratures.
    * - ``Dirichlet-CDFMaximumIntegerBeta``
      - ``UnsignedInteger``
      - 128
      - largest integer :math:`\beta` for the finite series.
    * - ``Dirichlet-CDFMaximumBoxDimension``
      - ``UnsignedInteger``
      - 7
      - largest active dimension for the box quadrature.
    * - ``Dirichlet-CDFMaximumQuadratureDimension``
      - ``UnsignedInteger``
      - 10
      - largest active dimension for the corner route and the recursion.
    * - ``Dirichlet-CDFMaximumTensorNodes``
      - ``UnsignedInteger``
      - :math:`2\times10^7`
      - node budget of the tensor box rule.
    * - ``Dirichlet-CDFBoxTolerance``
      - ``Scalar``
      - :math:`10^{-10}`
      - relative agreement between two box orders.
    * - ``Dirichlet-CDFExtonMaximumCancellation``
      - ``Scalar``
      - :math:`10^4`
      - largest cancellation accepted for the Exton series.
    * - ``Dirichlet-CDFUpperMaximumCancellation``
      - ``Scalar``
      - :math:`10^{13}`
      - largest cancellation accepted for the corner sum.
    * - ``Dirichlet-CDFUpperQuadratureTolerance``
      - ``Scalar``
      - :math:`10^{-6}`
      - relative agreement between two successive corner orders.
    * - ``Dirichlet-CDFNormalMinimumTotal``
      - ``Scalar``
      - :math:`10^5`
      - smallest total shape for the normal approximation.
    * - ``Dirichlet-CDFNormalMinimumShape``
      - ``Scalar``
      - 100
      - smallest shape for the normal approximation.
    * - ``Dirichlet-CDFNormalMinimumProbability``
      - ``Scalar``
      - :math:`10^{-12}`
      - smallest probability returned by the normal approximation.

.. topic:: Validation:

    ``python/test/t_Dirichlet_std.py`` asserts the uniform value at
    :math:`(0.2,0.3)`, the rectangular probabilities, and the large-shape
    values at :math:`10^3`, :math:`10^4`, :math:`2\times10^4` and
    :math:`10^5` in dimension two, at :math:`10^4`,
    :math:`2\times10^4` and :math:`5\times10^4` in dimension three and in
    dimension four; ``lib/test/t_Dirichlet_std.cxx`` asserts the
    dimension-two values at :math:`10^4` and :math:`10^5` and the
    dimension-three value at :math:`10^4`. The large-shape references are
    conditional beta integrals evaluated with ``scipy.integrate.quad`` and
    with a 4000-node Gauss-Legendre rule built from the OpenTURNS beta
    functions.

.. topic:: API:

    - See :class:`~openturns.Dirichlet`.
    - See :meth:`~openturns.Distribution.computeCDF` and
      :meth:`~openturns.Distribution.computeProbability`.
    - See :class:`~openturns.NestedQuadrature` and
      :meth:`~openturns.DistFunc.pBeta`, :meth:`~openturns.DistFunc.pNormalND`.

.. topic:: References:

    - [exton1976]_
    - [gouda2005]_
    - [kotz2000]_
    - [lauricella1893]_
