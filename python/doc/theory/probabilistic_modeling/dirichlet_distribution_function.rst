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
its midpoint is not an approximation of the CDF. Some routes use the bracket to
reject a failed estimate. The box quadratures require their candidate to lie
inside :math:`[L(\inputReal), U(\inputReal)]`, up to the roundoff of the
quadrature, and the upper-corner inclusion-exclusion and the general Exton
series reject a candidate above :math:`U(\inputReal)` up to their own tolerance.
A rejected candidate is a failed estimate, not a value to clamp: a quadrature
that saturates or fails to resolve the density returns a value above
:math:`U(\inputReal)`, and clamping it would return the marginal
:math:`F_i(x_i)`, indistinguishable from a computed value. When a route is
rejected the next one is tried. The integer-beta and :math:`\beta=1` series and
the last-resort normal approximation and recursive integration are not tested
against the bracket; their value is passed to the final clipping into
:math:`[L(\inputReal), U(\inputReal)]` and :math:`[0,1]`, so a value outside the
bracket is clipped to a bracket endpoint. A non-finite candidate is a failure as
well, and a bracket midpoint is returned, with a warning, only when every route
fails.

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
the identity requires a point inside the simplex,
:math:`\sum_i x_i \leq 1`, and the series is not tried outside it. Expanding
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

due to Exton [exton1976]_. As for the integer series, this representation
requires a point inside the simplex, :math:`\sum_i x_i \leq 1`. The series is
alternating, so its truncation is accepted only when the measured cancellation
stays below ``Dirichlet-CDFExtonMaximumCancellation`` (default :math:`10^4`) and
the value does not exceed the Fréchet upper bound by more than :math:`10^{-8}`.
The :math:`10^{-8}` bound is an acceptance tolerance, not the measured accuracy:
with the cancellation guarded at :math:`10^4`, the measured relative error on
the accepted cases is between :math:`5.5\times10^{-15}` and
:math:`6.6\times10^{-14}`. For :math:`\beta=1` the first argument vanishes and the series is used
without the cancellation guard; for :math:`\beta > 256` with
:math:`\beta \neq 1` it is skipped because the cancellation exceeds the useful
range.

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
reached. The comparison uses the raw estimates of the two orders: on the
log-scale path the exponential of the prefactor is taken without saturation at
one, so that two over-estimates lying above one cannot be reduced to the same
value, declared equal, and certified as converged. The tolerance is an
agreement criterion, not an error bound; the measured deviations are given in
Accuracy regimes below. The box is attempted only up to
``Dirichlet-CDFMaximumBoxDimension`` (default 7), with the order capped at 28,
16, 12 and 10 in dimensions 4, 5, 6 and 7 and above, and the tensor node count
capped at ``Dirichlet-CDFMaximumTensorNodes`` (default
:math:`1.6\times10^8`). For large shape parameters the prefactor is accumulated
in log scale, so the sum does not underflow.

Layer-adapted composite rule
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Gauss-Jacobi weight absorbs the endpoint behaviour of
:math:`u_i^{\theta_i-1}` exactly, but it leaves the layer of the remaining
factors unresolved. For large shape parameters the density restricted to the
simplex is a Gaussian layer around its mode :math:`m_i = \alpha_i/D`, with
:math:`\alpha_i = \theta_i-1`, :math:`D = \beta-1+\sum_i\alpha_i` and
:math:`\sigma_i^2 = \alpha_i(D-\alpha_i)/D^3`, so a tensor rule with a uniform
order needs about :math:`x_i/\sigma_i` nodes in coordinate :math:`i`: 39 at
:math:`10^3` and 388 at :math:`10^5` in dimension two, and 112 at
:math:`10^4` in dimension four, where :math:`112^4 \approx 1.6\times10^8`
tensor nodes would consume 98% of the default budget.

When every exponent is positive the density has an interior mode, and a
composite Gauss-Legendre rule is used with panel boundaries at
:math:`m_i \pm 12\sigma_i` (kept only when they fall strictly inside
:math:`(0,x_i)`), each panel receiving a number of nodes proportional to its
share of the marginal integrand :math:`u^{\theta_i-1}`, with a floor of two so
that a negligible panel still carries a rule of its own. Bracketing the layer
keeps the kink of a panel boundary away from it. The half-width was
:math:`6\sigma_i` until the tail it left inside the outer panel, where the
panel is wide and the rule does not resolve it, was identified as the dominant
error; twelve standard deviations put that tail below :math:`10^{-32}`. The
order, counting nodes per coordinate, starts at 8, is doubled until two
successive values agree to ``Dirichlet-CDFBoxTolerance``, and is capped by
``Dirichlet-DefaultIntegrationSize`` and by the node budget. Because the layer
is measured in units of :math:`\sigma_i`, the order required hardly depends on
the shape parameters: 16 to 32 nodes per coordinate certify every case of the
tables below except :math:`10^6` in dimension two, which needs the 50-node cap,
and the cost stays at a few hundredths of a second in dimension four. The
measured deviations are given in Accuracy regimes below; in dimensions four to
seven no independent reference is affordable, so the values there are regression
pins and cross-route comparisons rather than certified measurements.

The graded rule is attempted before the Gauss-Jacobi one whenever it applies,
and its value is kept as the fallback candidate when the ladder does not
certify it, provided that value lies inside the Fréchet bracket, rather than
being replaced by the normal approximation or by the
recursion: on the cases below the normal route is off by
:math:`10^{-3}` to :math:`10^{-1}` and the recursion by :math:`10^{-6}` to
:math:`10^{-1}` depending on the shapes, while the graded value stays within
:math:`4\times10^{-9}` of the reference. A graded candidate outside the bracket
is rejected like any other, and the normal and recursive routes then remain
available. The Gauss-Jacobi route remains in use
when a shape parameter is below one, when the layer is truncated by the box
boundary or when the box extends outside the simplex, where the graded panels
carry no advantage over the exact Jacobi weight.

When the Gauss-Jacobi adaptive rule reaches the user order without certifying
convergence, its last value is kept as a fallback candidate, again only when it
lies inside the Fréchet bracket. If every other
route is rejected as well, the dispatcher evaluates it once at four times that
order and returns that value if the bracket accepts it; when four times the
order does not fit the tensor
node budget, the largest order that does fit is used instead, so that the
available budget is not discarded by halving. On the large-shape cases measured
before the graded rule was introduced this single escalation brought the
relative error down to between :math:`3\times10^{-10}` and
:math:`1.1\times10^{-9}` in dimensions two and three, while the adaptive rule
at order 50 was off by :math:`7\times10^{-3}` to :math:`8\times10^{-2}`.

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
is kept only when every shape parameter of the corner is an integer and the
total degree :math:`\sum_{i\in\cS}(\theta_i-1)` does not exceed :math:`2m-1`,
so that the order-:math:`m` Gauss-Jacobi rule integrates the polynomial
integrand exactly; otherwise the corner rejects the whole route.

The relative error of the route is the cancellation ratio
:math:`\kappa`, the sum of the absolute values of the terms of the alternating
sum over the result, times the error of a corner: it stays near
:math:`10^{-10}` for :math:`\kappa` up to a few :math:`10^4`, then degrades
roughly in proportion, reaching :math:`4\times10^{-4}` at
:math:`\kappa=8.7\times10^9` (Accuracy regimes). The guard accepts up to
:math:`\kappa=10^{13}`, so a value near that limit has no useful relative
accuracy. For singular shapes the fixed corner orders leave a floor near
:math:`10^{-10}` even at small :math:`\kappa`.

Near the upper boundary, i.e. when the Fréchet upper bound satisfies
:math:`1-U(\inputReal) < 10^{-3}`, the route is tried before the box quadrature,
because the complement is then small and the alternating sum is mild. That
first attempt checks the candidate against the Fréchet upper bound but not
against the cancellation ratio. The returned CDF is a double close to one, so
the complement :math:`1-F` is limited by the representation: at
:math:`1-F=5.6\times10^{-13}` its relative accuracy is about
:math:`3.5\times10^{-4}` even when :math:`F` is correctly rounded, and below
:math:`1-F\approx10^{-15}` the dispatcher returns one.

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
``Dirichlet-CDFNormalMinimumProbability`` (default :math:`10^{-12}`). The
approximation is asymptotic: at :math:`T=10^5` it is off by
:math:`1.0\times10^{-3}` at the mean, :math:`8.4\times10^{-3}` at one standard
deviation and :math:`1.0\times10^{-1}` at three; at :math:`T=10^7` the figures
are :math:`1.0\times10^{-4}`, :math:`8.5\times10^{-4}` and
:math:`1.1\times10^{-2}`. It is a last resort, not a route with a
:math:`10^{-4}` guarantee.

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
of the quadratures at small shape parameters: its measured relative error is
:math:`3\times10^{-6}` to :math:`9\times10^{-6}` at
:math:`\vect{\theta}=(2,3,2.5)`, :math:`1.1\times10^{-4}` to
:math:`6.5\times10^{-4}` at :math:`\vect{\theta}=(10,10,10.5)`, and
:math:`1.8\times10^{-1}` at :math:`\vect{\theta}=(100,100,100.5)` near the
mean. At :math:`\vect{\theta}=(1000,1000,1000.5)`, when it is reached, it
underflows and leaves the Fréchet midpoint with a warning.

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
   :eq:`dirichlet_box_integral`, with the layer-adapted composite rule first
   when every exponent is positive, and the Gauss-Jacobi rule otherwise;
#. the Exton-Lauricella series with its cancellation guard;
#. active dimension at most 10: the upper-corner inclusion-exclusion with its
   cancellation guard;
#. the normal approximation :eq:`dirichlet_normal` when eligible;
#. active dimension at most 5: the recursive integration
   :eq:`dirichlet_recursive`;
#. the last box candidate, when the box was attempted, did not certify
   convergence and its value lies inside the Fréchet bracket: the finest
   layer-adapted value when that rule ran, otherwise
   the Gauss-Jacobi value escalated once to four times its order, or to the
   largest order that fits the tensor node budget;
#. otherwise, the midpoint of the Fréchet bracket, with a warning.

The normal approximation and the recursion are skipped when the layer-adapted
rule produced an accepted candidate without certifying convergence, because that
value is far more accurate than both; a layer-adapted candidate rejected by the
bracket does not skip them. A value returned by the normal approximation or by
the recursion is clipped to the Fréchet bracket by the final clipping step, not
rejected when it lies outside it. The box routes require their candidate to lie
inside both endpoints of the bracket and reject it otherwise, while the
upper-corner inclusion-exclusion route checks only the upper endpoint and
rejects a candidate above it; an accepted upper-corner value below the lower
endpoint is clipped by the final step.

Outside the simplex, the order is: upper-corner inclusion-exclusion with its
cancellation guard (dimension at most 10), normal approximation, recursive
integration (dimension at most 5), and the Fréchet midpoint with a warning.

The early returns of the reduction are applied first: zero if a coordinate is
at most zero, and one if the Fréchet upper bound is within :math:`10^{-15}` of
one. If the bracket is empty, which can only come from roundoff, its midpoint is
returned.

Measured accuracy
~~~~~~~~~~~~~~~~~

Every reference quoted on this page is either a closed form or an independent
quadrature that shares no code with the CDF dispatcher, and each figure states
which family it comes from. The polynomial cases use exact rational values. A
box probability with integer shape parameters uses the closed form of the
polynomial density integrated over a truncated simplex, summed at 40 digits, so
the reference carries no numerical error of its own. The singular
two-dimensional cases reduce to an incomplete beta and then to a smooth
one-dimensional integral, evaluated by tanh-sinh to 40 digits. The large shapes
use a 45-digit panel quadrature of the box integrand, which is affordable in
dimension two at every size measured here and in dimension three at
:math:`10^3`. Where it is out of reach, i.e. in dimension three at
:math:`10^4` and above and in dimensions four to seven, no independent
reference is affordable, and the text names each figure there as a regression
value rather than as a reference. Below :math:`\theta\approx0.1` the
two-dimensional beta reduction itself loses accuracy, so the small-shape
statements rest on the agreement of independent routes and on a Monte Carlo
check, not on a :math:`10^{-10}` reference.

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
      - 0.04158000000000000
      - :math:`1.4\times10^{-16}`
    * - upper corners
      - 0.04158000000000000
      - :math:`1.4\times10^{-16}`
    * - recursive integration
      - 0.04158000000000000
      - :math:`1.4\times10^{-16}`

The four routes agree to within :math:`9\times10^{-16}` relative. The
dispatcher keeps the integer series for these points because it is the cheapest
of the four, not because the others are less accurate at this size: the box
rule and the corner sum are exact on a polynomial integrand that their
respective weights absorb, and the recursion is exact once its order exceeds the
degree.

The uniform Dirichlet :math:`\vect{\theta}=(1,1,1)` has the closed-form CDF on
the triangle, :math:`F(x_1,x_2) = 2x_1x_2` when :math:`x_1+x_2 \leq 1` and
:math:`1 - (1-x_1)^2 - (1-x_2)^2 + (1-x_1-x_2)_+^2` in general. The default
route reproduces the exact values :math:`0.12` at :math:`(0.2,0.3)`, :math:`0.04`
at :math:`(0.1,0.2)`, :math:`0.4` at :math:`(0.4,0.5)` and :math:`0.68` at
:math:`(0.6,0.6)` to at most :math:`1.2\times10^{-16}` absolute error.

Rectangular probability
~~~~~~~~~~~~~~~~~~~~~~~

:class:`~openturns.Dirichlet` overrides
:meth:`~openturns.Distribution.computeProbability`. The box is first
intersected with the numerical range :math:`[0,1]^{\inputDim}`; a box that
misses the simplex, or whose width vanishes in one coordinate, carries no
probability and returns zero without entering a quadrature, and a box equal to
the whole range returns one. Otherwise the probability is that of the
intersection, computed by the route that fits it:

#. a box anchored at the origin is exactly the CDF, evaluated by the CDF
   dispatcher below and falling through to the generic fallback when no
   numerical CDF route applies;
#. while the box lies inside the simplex, the density has no kink on it, and the
   positive rule of :eq:`dirichlet_box_integral` applies, the direct box rule
   uses a tensor product of Gauss-Legendre rules: the layer-adapted composite
   rule when the density has an interior mode on the box, and the ordinary
   Gauss-Legendre rule otherwise, including when the exponents are singular and
   the layer check declines; this
   direct box path is bounded by ``Dirichlet-DefaultIntegrationSize``, the
   per-coordinate order cap and ``Dirichlet-CDFMaximumTensorNodes``, not by
   ``Dirichlet-CDFMaximumBoxDimension`` (which gates the CDF box route);
#. when the upper bounds do not clip the simplex above the lower corner and
   every active shape parameter :math:`\theta_i` is an integer, the shifted
   positive upper-corner quadrature up to
   ``Dirichlet-CDFMaximumQuadratureDimension``; the final shape parameter
   :math:`\beta` enters the Jacobi weight and need not be an integer, so for
   example :math:`(2,2,0.5)` on :math:`[0.25,0.75]^2` is eligible;
#. when the box crosses the boundary the density is not smooth on it, no weight
   absorbs a kink and a power singularity at once, and the probability is the
   alternating sum of the CDF :eq:`dirichlet_frechet` at the :math:`2^k` corners
   of the box, :math:`k` being the number of coordinates whose lower bound is
   positive, for active dimension at most
   ``Dirichlet-CDFMaximumQuadratureDimension``;
#. otherwise, in particular above ``Dirichlet-CDFMaximumQuadratureDimension``,
   when a corner CDF has no numerical route or when the alternating sum cannot
   be resolved relative to the magnitude of its terms, the generic
   :class:`~openturns.NestedQuadrature` of the PDF is used, as for any other
   distribution.

The corner sum is the only place where cancellation enters. Its terms are of
the order of the CDF values, so a small probability comes out of the difference
of large numbers, and the error of each corner is amplified by the inverse of
the probability. A corner sum whose result is at the roundoff level of the
magnitudes of its terms is rejected as unresolved rather than returned, and the
generic density integration takes over; this includes the near-certainty case
where every corner CDF rounds to one. On a box inside the simplex the positive
rule carries its own convergence check and no cancellation.

The references below are exact, as described in the previous section. For the
singular shapes the inner integral of the two-dimensional case is an incomplete
beta, :math:`\int_a^B y^{\theta_2-1}(1-x-y)^{\theta_3-1}\mathrm{d}y =
(1-x)^{\theta_2+\theta_3-1}B(\theta_2,\theta_3)\left[I_{B/(1-x)} -
I_{a/(1-x)}\right]`, so only a smooth one-dimensional integral remains.

.. list-table::
    :header-rows: 1
    :widths: 24 18 34 14

    * - Case
      - :math:`\vect{\theta}`
      - Box
      - Relative difference
    * - inside, dimension 2
      - :math:`(2,3,2)`
      - :math:`[0.1,0.2]\times[0.1,0.25]`
      - :math:`6.4\times10^{-16}`
    * - crossing, dimension 2
      - :math:`(2,3,2)`
      - :math:`[0.4,0.6]^2`
      - :math:`9.0\times10^{-16}`
    * - singular inside, dimension 2
      - :math:`(0.5,0.7,0.6)`
      - :math:`[0.1,0.2]\times[0.1,0.3]`
      - :math:`1.6\times10^{-15}`
    * - singular crossing, dimension 2
      - :math:`(0.5,0.7,0.6)`
      - :math:`[0.4,0.6]^2`
      - :math:`6.7\times10^{-15}`
    * - inside, dimension 3
      - :math:`(2,3,2,4)`
      - :math:`[0.1,0.2]\times[0.1,0.25]\times[0.1,0.15]`
      - :math:`5.4\times10^{-16}`
    * - crossing, dimension 3
      - :math:`(2,3,2,4)`
      - :math:`[0.3,0.5]^3`
      - :math:`6.5\times10^{-13}`
    * - inside, dimension 3
      - :math:`(10,10,10,10)`
      - :math:`[0.2,0.3]^3`
      - :math:`4.0\times10^{-15}`
    * - crossing, dimension 4
      - :math:`(2,3,2,4,1)`
      - :math:`[0.15,0.3]^4`
      - :math:`5.3\times10^{-14}`
    * - crossing, dimension 4
      - :math:`(2,2,2,2,2)`
      - :math:`[0.2,0.3]^4`
      - :math:`2.2\times10^{-12}`

Inside the simplex the probability is accurate at the rounding level. The
crossing rows lose three to four decades, and the loss follows the cancellation
factor of the corner sum, measured as the sum of the absolute values of its
terms over the result: :math:`5.1` over :math:`2.5\times10^{-5}`, i.e.
:math:`2\times10^{5}`, on :math:`[0.3,0.5]^3`, and :math:`1.8` over
:math:`2.4\times10^{-3}`, i.e. :math:`7.5\times10^{2}`, on
:math:`[0.2,0.3]^4`. Each corner is accurate to a few units of double
precision, and the sum multiplies that by the factor above. The uniform Dirichlet gives
:math:`0.08` on :math:`[0.2,0.4]^2` by the exact area ratio, and the override
returns :math:`0.08000000000000002`.

Large shape parameters
~~~~~~~~~~~~~~~~~~~~~~

The fixed corner orders and the uniform box order are only reliable while they
resolve the integrand, which stops being the case when the shape parameters
grow: the density develops a layer of width :math:`\sigma_i` whose ratio to the
integration interval shrinks like :math:`1/T`, and an order chosen for small
shapes stalls there. Each route concerned measures its own convergence: the
corner route compares two successive orders, and the box quadrature switches to
the layer-adapted rule described above. Before the corner check was introduced,
the route returned a corner value that could be off by tens of percent, and the
cancellation guard did not catch it because the sum of the absolute terms is
about one, far below :math:`10^{13}` times the wrong candidate.

The dimension-two references below are 45-digit panel quadratures of the box
integrand. The panels widen geometrically away from the density peak, from a
step finer than both decay scales of the integrand, so each one carries a piece
of a fixed exponential decay and a 16-node Gauss-Legendre rule is exact on it
to rounding; neither the normalisation nor any integrand value comes from the
library.

For :math:`\vect{\theta}=(n,n,n)` at the mean :math:`\inputReal=(1/3,1/3)`:

.. list-table::
    :header-rows: 1
    :widths: 10 24 24 18 24

    * - :math:`n`
      - Reference
      - Default
      - Relative difference
      - Route
    * - :math:`10^3`
      - 0.168383528281311
      - 0.168383528281311
      - :math:`1.3\times10^{-15}`
      - layer-adapted
    * - :math:`10^4`
      - 0.167209561111140
      - 0.167209561111141
      - :math:`2.2\times10^{-15}`
      - layer-adapted
    * - :math:`2\times10^4`
      - 0.167050550032418
      - 0.167050550032417
      - :math:`4.5\times10^{-15}`
      - layer-adapted
    * - :math:`10^5`
      - 0.166838344177207
      - 0.166838344177206
      - :math:`7.3\times10^{-15}`
      - layer-adapted

Both the library and the panel quadrature are called with the double-precision
bound :math:`1/3 = 0.33333333333333331` and not with the real :math:`1/3`: at
these shapes the CDF moves by :math:`1.6\times10^{-14}` between the two, so a
reference taken on the exact bound would charge that difference to the library.

A uniform Clenshaw-Curtis ladder, which the earlier version of this page used as
the reference at these sizes, does not certify them. At :math:`10^4` its 129-
and 257-node values are :math:`0.167209561100519` and
:math:`0.167209561100496`: they agree with each other to
:math:`2.2\times10^{-14}` and both sit :math:`1.1\times10^{-11}` below the
panel value, a relative difference of :math:`6.4\times10^{-11}`. Two successive orders agreeing is not a validation once the rule
has stopped sampling the layer, and that is what happened here: the uniform
node spacing is five times the layer width at 129 nodes. The panel quadrature,
whose nodes follow the peak, does not have that failure mode, and its panels are
narrow enough that a 16-node rule is exact on each of them.

Dimension three is the second anchor. At :math:`10^3` the panel quadrature is
still affordable and returns :math:`0.04509484629186475`, the same double as
the default. At :math:`10^4` it needs about :math:`10^7`
45-digit integrand evaluations, some twenty minutes of one core: it returns
:math:`0.044254892061029991` against :math:`0.044254892061030338` for the
default, a relative difference of :math:`7.8\times10^{-15}`. A multiprecision
Clenshaw-Curtis grid, which shares neither the rule nor the panel construction,
agrees with the panel value to :math:`1.7\times10^{-14}`, so the two oracles
support each other and the difference above is the error of the default.

In dimensions four and five no independent reference is affordable at these
sizes: the panel quadrature of the previous paragraph would need about
:math:`10^9` integrand evaluations in dimension four. The best available
substitute is a multiprecision Clenshaw-Curtis grid, which does not converge
there either: on :math:`\vect{\theta}=(10^4)^5` at
:math:`\inputReal=(0.2,0.2,0.2,0.2)` its order-eight and order-twelve values are
:math:`0.009942376290` and :math:`0.009942257678`, i.e. they differ by
:math:`1.2\times10^{-5}` relative. The default returns
:math:`0.009942257683`, within :math:`4.9\times10^{-10}` relative of the finest
grid value and consistent with the improvement the grid shows between those two
orders. That is a consistency check, not a validation: no accuracy figure is
quoted here for dimension four and above at :math:`\theta_i\geq10^4`. What
supports the rule there is that its per-coordinate construction, the panel
bracketing of the layer and the order it assigns to each panel, does not depend
on the dimension, and that its dimension-two and dimension-three instances are
certified by the exact references above.

What limits the accuracy of the rule is neither the accumulation of the terms
nor the normalising prefactor, both of which are carried in double-double, but
the rounding of the double-precision node coordinates. The integrand carries
:math:`(\theta_i-1)\log(u_i)`, so a node off by one ulp moves its logarithm by
:math:`\theta_i\times10^{-17}`, and the panels carry that node into the sum
diluted by :math:`\sqrt{N}`. The measured difference therefore grows with the
shape parameters, :math:`2.2\times10^{-16}` at :math:`10^3` and
:math:`1.2\times10^{-15}` at :math:`10^5`, which is the signature of that
mechanism rather than of a fixed floor.

The slack :math:`1-\sum_iu_i` is the other amplified quantity: it enters the
integrand as :math:`(\beta-1)\log(1-\sum_iu_i)`, so summing the node
coordinates in double would round the slack and move the log integrand by
:math:`3\times10^{-12}` at :math:`\theta_i=10^5`. The sum of the node doubles is
exact in double-double; with that sum, and with the dimension-two table above as
the witness, the deviation measured :math:`4.5\times10^{-15}` at
:math:`2\times10^4` instead of :math:`1.8\times10^{-13}`, and
:math:`7.3\times10^{-15}` at :math:`10^5` instead of :math:`1.8\times10^{-12}`.
It is the sum, not the accumulation of the terms, that set the floor measured
before this change.

The log-domain prefactor :math:`\log\Gamma(T)-\log\Gamma(\beta)-\sum_i
\log\Gamma(\theta_i)` is a different matter. It reaches :math:`10^5` for these
shapes, so a double-precision evaluation of that combination would already carry
:math:`10^{-11}` of relative error before any exponentiation. It is accumulated
in double-double, with a self-contained log-Gamma built from the Stirling series
and the recurrence, and the result is exponentiated by reduction modulo
:math:`\log 2` followed by an exact scaling, so no library gamma enters the
value and the result no longer depends on the platform's ``lgamma``. The floor
of :math:`10^{-11}` to :math:`10^{-9}` that the earlier version of this page
attributed to that prefactor, and that made the value depend on the libm, is
gone.

The tensor node budget matters when the ladder could not have certified at the
rung it is allowed. In dimension five the 32-node rung needs
:math:`32^5=3.4\times10^7` nodes and fits the :math:`1.6\times10^8` budget; the
64-node rung needs :math:`10^9` and never fits, so a tolerance met only at 64
nodes cannot be certified and the warning names the budget. In dimension four
the Gauss-Jacobi escalation can reach 112 nodes per coordinate, which is 98% of
the budget, where the previous budget stopped it at 66. When the layer is not
bracketed by the box, i.e. when a shape parameter is below one, when a
coordinate bound truncates the layer or when the box leaves the simplex, the
graded rule does not apply and the Gauss-Jacobi route is used instead; its order
is capped at 28 in dimension four and 16 in dimension five, and the escalation
described above takes it to four times that order, or to the largest order that
fits the budget when four times does not.

Accuracy regimes
~~~~~~~~~~~~~~~~

The CDF is computed by a dispatcher rather than by a single method, so its
accuracy is not uniform.  The tables below separate the configurations whose
relative error is at most about :math:`10^{-10}`, those where it degrades to
:math:`10^{-4}` or worse, and those where no accuracy claim is possible.  Two
kinds of evidence are distinguished.  A *proved* statement follows from the
algorithm: the positive series of :eq:`dirichlet_integer_series`, the closed
form at :math:`\beta=1`, and the Fréchet bracket, up to the rounding of the
marginal beta values, are of this kind.  A *measured*
statement is the deviation observed against a reference that shares no code with
the dispatcher: it is not a proof, and it holds only over the shapes, dimensions
and positions actually tested.  When a route is not the first one the dispatcher
would take, it was forced with the :class:`~openturns.ResourceMap` keys, so a
figure measures that route and not the value the default call would return.
Finally, the box and corner routes stop on agreement between two successive
orders, and the Exton series on a cancellation budget; these are heuristics, not
proved error bounds.  Agreement of two orders does not exclude a common error,
and a small cancellation ratio bounds the amplification of the rounding, not the
truncation error.

.. list-table:: Relative error around :math:`10^{-10}` or better
    :header-rows: 1
    :widths: 20 30 26 24

    * - Route
      - Domain
      - Measured relative error
      - Basis
    * - Integer series
      - :math:`\beta` integer, :math:`2\leq\beta\leq128`, :math:`\sum_i x_i\leq1`; any :math:`n`
      - :math:`6.6\times10^{-16}` to :math:`2.9\times10^{-15}`
      - positive finite series, rounding only; exact rational reference
    * - :math:`\beta=1`
      - :math:`\beta=1`, :math:`\sum_i x_i\leq1`; any :math:`n`
      - :math:`0` to :math:`3.9\times10^{-16}`
      - positive closed form
    * - Layer-adapted box
      - :math:`n=2,3`; every exponent positive and the mode bracketed; the
        ladder agrees and the value is inside the bracket
      - at most :math:`10^{-12}` at the mean for :math:`T=10^3` to
        :math:`10^9`
      - 45-digit panel quadrature
    * - Gauss-Jacobi box
      - :math:`n=2,3`; singular or moderate shapes; the ladder agrees
      - :math:`10^{-15}` at :math:`\theta=0.5`; :math:`1.2\times10^{-11}` to
        :math:`1.4\times10^{-10}` at fractional shapes in dimension three
      - 45-digit panel quadrature, orders 24 to 40; its own relative drift
        between 32 and 40 nodes is :math:`2.4\times10^{-10}` there
    * - Exton series
      - non-integer :math:`\beta\neq1`, :math:`\beta\leq256`,
        :math:`\sum_i x_i\leq1`; cancellation
        ratio below :math:`10^4`
      - :math:`5.5\times10^{-15}` to :math:`6.6\times10^{-14}`
      - alternating series with guarded cancellation; 40-digit beta reduction
    * - Corner sum, mild cancellation
      - :math:`n\leq10`; :math:`\kappa\lesssim10^4`
      - :math:`4\times10^{-16}` to :math:`1.1\times10^{-10}`
      - 40-digit beta reduction; singular shapes have a floor near
        :math:`10^{-10}`

The box rule extends to :math:`n=4` to :math:`7`, but no independent reference
is affordable there.  Its construction and its order logic do not depend on the
dimension, and its :math:`n=2` and :math:`n=3` instances are the ones validated
above; the :math:`n=4` to :math:`7` values are regression pins and cross-route
comparisons, not certified measurements.  The same caveat applies to the
large-shape values in dimensions four and five quoted above.

.. list-table:: Relative error between :math:`10^{-10}` and :math:`10^{-1}`
    :header-rows: 1
    :widths: 20 26 36 18

    * - Route
      - Domain
      - Measured relative error
      - Basis
    * - Corner sum, moderate cancellation
      - :math:`10^4\lesssim\kappa\lesssim10^{10}`
      - :math:`7.2\times10^{-8}` at :math:`\kappa=1.2\times10^5`;
        :math:`2.1\times10^{-9}` at :math:`8.4\times10^5`;
        :math:`5.5\times10^{-6}` at :math:`2.1\times10^8`;
        :math:`4.0\times10^{-4}` at :math:`8.7\times10^9`
      - 40-digit beta reduction and panel quadrature
    * - Layer-adapted box, ladder capped
      - the ladder reaches the 50-node cap and warns
      - :math:`9.7\times10^{-10}` in the :math:`6\sigma` tail at
        :math:`T=10^{13}`, :math:`3.4\times10^{-10}` at the mean at
        :math:`T=10^{14}`
      - 45-digit panel quadrature
    * - Normal approximation
      - :math:`n\leq10`, :math:`T\geq10^5`,
        :math:`\min_i\theta_i\geq100`, result :math:`\geq10^{-12}`
      - :math:`1.0\times10^{-3}` at the mean,
        :math:`8.4\times10^{-3}` at :math:`1\sigma`,
        :math:`1.0\times10^{-1}` at :math:`3\sigma` for :math:`T=10^5`;
        :math:`1.0\times10^{-4}`, :math:`8.5\times10^{-4}`,
        :math:`1.1\times10^{-2}` at :math:`T=10^7`
      - asymptotic approximation; panel quadrature in dimension two
    * - Recursive integration
      - :math:`n\leq5`; reached only when the earlier routes decline
      - :math:`2.7\times10^{-6}` at :math:`\vect{\theta}=(2,3,2.5)`,
        :math:`\vect{x}=(0.2,0.3)`; :math:`9.5\times10^{-6}` at
        :math:`(0.4,0.5)`; :math:`1.1\times10^{-4}` at
        :math:`\vect{\theta}=(10,10,10.5)`, :math:`(0.2,0.2)`;
        :math:`6.5\times10^{-4}` at :math:`(0.3,0.3)`;
        :math:`1.8\times10^{-1}` at :math:`\vect{\theta}=(100,100,100.5)`,
        at the mean
      - 40-digit beta reduction and panel quadrature

Rectangular probabilities inside the simplex follow the box rule and are at the
rounding level.  A box that crosses the boundary uses the corner sum, so its
relative error follows the cancellation ratio :math:`\kappa` of that box: the
measured crossing cases above go from the rounding level to
:math:`2.2\times10^{-12}`, and a smaller box, whose probability is a smaller
difference of larger corner terms, can lose more.  Near the upper boundary the
CDF is close to one, and the returned double limits the complement: at
:math:`1-F=5.6\times10^{-13}` the complement has about
:math:`3.5\times10^{-4}` relative accuracy even when :math:`F` is correctly
rounded, and below :math:`1-F\approx10^{-15}` the dispatcher returns one.

.. list-table:: Configurations with no useful accuracy claim
    :header-rows: 1
    :widths: 28 30 26 16

    * - Configuration
      - Behaviour
      - Example
      - Basis
    * - No route accepted: :math:`n\geq11`, or :math:`n=8` to :math:`10` when
        Exton is rejected and the corner sum does not apply or is rejected
      - returns the Fréchet midpoint with a warning
      - :math:`n=12`, :math:`\vect{\theta}=(2,\dots,2,300)`,
        :math:`\vect{x}=(0.003,\dots,0.003)`: bracket
        :math:`[0,0.2528]`, value :math:`0.1264`
      - bracket check and warning
    * - Corner sum, :math:`\kappa\gtrsim10^{10}`
      - the guard still accepts up to :math:`10^{13}`, but the value is not
        reliable
      - measured :math:`4.0\times10^{-4}` at
        :math:`\kappa=8.7\times10^9`
      - cancellation amplification
    * - Recursion at :math:`T\gtrsim10^3`
      - when it is reached, the recursion underflows and the dispatcher returns
        the midpoint with a warning
      - :math:`\vect{\theta}=(1000,1000,1000.5)` at the mean, with the other
        routes disabled: bracket :math:`[0.0086,0.5043]`
      - forced-route measurement
    * - :math:`1-F\lesssim10^{-15}`
      - the CDF is returned as one; the complement is not representable
      - :math:`\vect{\theta}=(2,3,2.5)`,
        :math:`\vect{x}=(0.9999,0.9999)`
      - double precision

The high-accuracy box is limited to :math:`n\leq7`; the corner sum and the
normal approximation to :math:`n\leq10`; the recursion to :math:`n\leq5`.
Above :math:`n=10`, apart from the early returns at zero and one, a value other
than the midpoint is returned only by the integer series, by :math:`\beta=1`,
or by the Exton series when its cancellation guard accepts it.  For singular
shapes the corner sum is further restricted to :math:`n\leq7`, so dimensions
eight to ten have only the Exton series; otherwise the midpoint warning is the
only answer.

At large shapes the layer-adapted rule is the route the dispatcher keeps: its
measured deviations, and the point where the ladder reaches the 50-node cap and
warns, are in the tables.  Beyond the tested range the warning is the only
guarantee.  At the other end, the Gauss-Jacobi weight absorbs small shape
parameters: the
route is at the rounding level at :math:`\theta=0.5`, and for
:math:`\theta=0.01` the dispatcher agrees with the forced corner sum to
:math:`1.3\times10^{-12}` and with a two-million-sample Monte Carlo within its
standard error.  The offline beta reduction used for the exact references is
itself under-converged below :math:`\theta\approx0.1`, so there is no
:math:`10^{-10}` reference at that end; this is a limitation of the validation,
not a detected failure of the library.

The dispatcher warns when it returns the Fréchet midpoint, when the
layer-adapted ladder stops without agreement, and when the uniform box order is
below the layer diagnostic.  It does not warn when it returns the Exton, corner,
normal or recursive value.  In those regimes the table is the only guide, and
the caller can compute the Fréchet bracket from the marginals with
:meth:`~openturns.DistFunc.pBeta`: a value outside the bracket is a failure, but
a value inside is not a proof.  The positive exact routes, the integer series
and the :math:`\beta=1` closed form, are the only ones with a proved
rounding-level bound.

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
      - largest active dimension for the CDF box quadrature and the singular
        corner route; direct box probability integration is not limited by it.
    * - ``Dirichlet-CDFMaximumQuadratureDimension``
      - ``UnsignedInteger``
      - 10
      - largest active dimension for the corner route and the recursion.
    * - ``Dirichlet-CDFMaximumTensorNodes``
      - ``UnsignedInteger``
      - :math:`1.6\times10^8`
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
    :math:`2\times10^4` and :math:`5\times10^4` in dimension three, and at
    :math:`10^4` and :math:`2\times10^4` in dimension four;
    ``lib/test/t_Dirichlet_std.cxx`` asserts the dimension-two values at
    :math:`10^4` and :math:`10^5`, the dimension-three value at :math:`10^4`,
    the dimension-four value at :math:`2\times10^4` and a fractional-shape
    case. The oracles share no code with the CDF: a nested Clenshaw-Curtis
    ladder of the box integral for the large shapes, a product Gauss-Legendre
    rule that integrates the polynomial density of the small integer shapes
    exactly, and the integration of the box intersected with the simplex by
    :class:`~openturns.SimplicialCubature`.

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
