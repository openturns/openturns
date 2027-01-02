.. _pushforward_distribution_function:

Push-forward distribution function
----------------------------------

Introduction
~~~~~~~~~~~~

Let :math:`\inputRV` be an absolutely continuous random vector with values in
:math:`\Rset^\inputDim`, let :math:`\mu` be its probability measure and let
:math:`f : \Rset^\inputDim \rightarrow \Rset^\outputDim` be a deterministic
function. The push-forward distribution of :math:`\outputRV = f(\inputRV)` is
the distribution of :math:`f(\inputRV)`. This page documents the cumulative
distribution function and the interval probability of the scalar case
:math:`\outputDim = 1` implemented by
:class:`~openturns.experimental.PushForwardDistribution`.

For a threshold :math:`y \in \Rset`, the CDF is the probability of the sublevel
set of :math:`f`:

.. math::
    :label: pushforward_cdf

    F_{\outputRV}(y) = \Prob{f(\inputRV) \leq y}
    = \int_{\{\inputReal \in \Rset^\inputDim : f(\inputReal) \leq y\}} \di{\mu(\inputReal)}.

The probability content of an interval :math:`[a, b]` is

.. math::
    :label: pushforward_interval

    \Prob{a \leq \outputRV \leq b} = F_{\outputRV}(b) - F_{\outputRV}(a^-),

where :math:`F_{\outputRV}(a^-)` is the left limit of the CDF at :math:`a`.
An absolutely continuous antecedent does not exclude an atom in the push-forward,
for instance when :math:`f` is constant. The two-dimensional adaptive path
evaluates the finite-bound probability as the CDF difference
:math:`F_{\outputRV}(b) - F_{\outputRV}(a)`, which assumes that there is no
atom at :math:`a`.

The algorithms treat :math:`f` as a black box: they call it pointwise, use its
gradient and Hessian only when the :class:`~openturns.Function` actually
exposes them, and use only checkable structural properties of the antecedent
such as the independence of its copula. No symbolic expression is inspected and
no finite-difference derivative is called by the generic path.

Clipped antecedent box
~~~~~~~~~~~~~~~~~~~~~~

In the two-dimensional case :math:`\inputDim = 2, \outputDim = 1`, the
integration domain is restricted to the axis-aligned box whose bounds in each
coordinate are the marginal quantiles at probability
``PushForwardDistribution-CDFTailQuantileEpsilon`` (default :math:`10^{-12}`)
on the lower side and :math:`1 - \varepsilon` on the upper side. A quantile
that is not finite is replaced by geometric expansion from the median followed
by bisection of the marginal CDF. The construction fails explicitly when no
finite ordered box can be built.

Let :math:`F_i` be the marginal CDF of coordinate :math:`i` and let
:math:`[\ell_i, u_i]` be its clipped interval. The probability mass outside the
box is bounded, for any dependence structure, by the union bound

.. math::
    :label: pushforward_tail_bound

    \Prob{\inputRV \notin [\vect{\ell}, \vect{u}]}
    \leq \sum_{i=1}^{\inputDim} \left(F_i(\ell_i) + 1 - F_i(u_i)\right).

This bound is clipped to :math:`[0, 1]` and enters the uncertainty indicator
of the adaptive integration. The clipped measure is not renormalized: the
returned probabilities are those of the original measure restricted to the
clipped box, so the neglected tails are not redistributed over the box.

Box masses
~~~~~~~~~~

The adaptive partition is made of axis-aligned boxes
:math:`B = \prod_{i=1}^{\inputDim} [\ell_i, u_i]`. When the antecedent has an
independent copula, the mass of a box is the exact product of its marginal
interval probabilities:

.. math::
    :label: pushforward_independent_mass

    \mu(B) = \prod_{i=1}^{\inputDim} \left(F_i(u_i) - F_i(\ell_i)\right).

For a general joint antecedent, the code computes the Fréchet bracket

.. math::
    :label: pushforward_frechet_mass

    L(B) = \max\left(0, \sum_{i=1}^{\inputDim} \mu_i(B) - (\inputDim - 1)\right)
    \leq \mu(B) \leq
    U(B) = \min_{1 \leq i \leq \inputDim} \mu_i(B),

where :math:`\mu_i(B) = F_i(u_i) - F_i(\ell_i)`, and uses the midpoint of the
bracket as its initial box mass estimate. When
:meth:`~openturns.Distribution.computeProbability` returns a finite value for
the box, that value replaces the midpoint and is clipped into
:math:`[L(B), U(B)]`. The bracket is also the box mass information retained for
a future certified mode; the present mode uses its estimate heuristically.

Local model and box classification
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Each box is assessed at its centre :math:`\vect{c}` and at :math:`2\inputDim + 4`
interior probes, i.e. eight probes in two dimensions. For each coordinate, two
probes lie at one percent of the box width from its faces; four additional
diagonal probes cover the opposite corners and the alternating corners while
remaining strictly inside the box. Probes therefore never evaluate the map at a
support endpoint or at a corner where it may be singular. When the centre or
any probe returns a non-finite value or raises an exception, the whole box mass
is left unresolved.

The local model is built from the value :math:`f(\vect{c})` and from the
derivatives that the function actually exposes:

.. math::
    :label: pushforward_local_model

    m(\inputReal) = f(\vect{c})
    + \nabla f(\vect{c})^\top (\inputReal - \vect{c})
    + \frac{1}{2} (\inputReal - \vect{c})^\top \nabla^2 f(\vect{c}) (\inputReal - \vect{c}).

A missing gradient keeps the constant model; a gradient without a Hessian
keeps the affine model. The Hessian is used only when a gradient is available
and exposed as well. A default gradient or Hessian implementation, and more
generally a finite-difference wrapper, is treated as absent so that hidden
point evaluations stay inside the evaluation budget. The class docstring of
:class:`~openturns.experimental.PushForwardDistribution` documents the
consequence for a value-only map: the constant model needs a looser tolerance
or a larger evaluation budget to resolve a curved interface.

For a box with half-widths :math:`h_i = (u_i - \ell_i) / 2`, the linear and
quadratic terms are bounded coordinate-wise:

.. math::
    :label: pushforward_model_range

    M_{\pm} = f(\vect{c}) \pm \left(
    \sum_{i=1}^{\inputDim} |g_i| h_i
    + \frac{1}{2} \sum_{i=1}^{\inputDim} |H_{ii}| h_i^2
    + \sum_{1 \leq i < j \leq \inputDim} |H_{ij}| h_i h_j
    \right),

where :math:`g = \nabla f(\vect{c})` and :math:`H = \nabla^2 f(\vect{c})`.
This bound avoids enumerating the :math:`2^\inputDim` corners and is exact for
an affine map. The measured discrepancy of the model is the largest deviation
at the probes,

.. math::
    :label: pushforward_model_residual

    r = \max_{p \in \mathcal{P}(B)} |f(p) - m(p)|,

where :math:`\mathcal{P}(B)` is the set of interior probes. The box is
classified as

- entirely inside the sublevel set when :math:`M_+ + r \leq y`; it contributes
  its full mass and has zero uncertainty;
- entirely outside when :math:`M_- - r > y`; it contributes zero and has zero
  uncertainty;
- a boundary box otherwise.

Affine boundary contribution
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For a boundary box with an available gradient, the contribution is estimated
from the affine part of the model, and the model discrepancy is converted into
an uncertainty fraction. With the box widths :math:`w_i = u_i - \ell_i`, the
local variation is :math:`V = \sum_i |g_i| w_i` and the affine residual is
:math:`r_a = \max_{p \in \mathcal{P}(B)} |f(p) - f(\vect{c}) - g^\top (p - \vect{c})|`.
The fraction of the box mass left unresolved by the model discrepancy is

.. math::
    :label: pushforward_residual_fraction

    \rho = \min\left(1, \frac{2 r_a}{V}\right),

with :math:`\rho = 1` when :math:`V = 0`, and the uncertainty of the box is at
least :math:`\rho \mu(B)`.

In two dimensions, the mass of the affine sublevel set inside the box is
computed by integrating out the second coordinate. For a fixed first
coordinate :math:`x_1`, the affine inequality defines an interval in
:math:`x_2`, bounded by the height function

.. math::
    :label: pushforward_height_function

    t(x_1) = c_2 + \frac{y - f(\vect{c}) - g_1 (x_1 - c_1)}{g_2}
    \quad \text{when } g_2 \neq 0.

When :math:`g_2 = 0`, the event depends only on the first coordinate and is
either empty, full, or a half-line in :math:`x_1`. The first-coordinate range
is split at the abscissas where the affine boundary enters or leaves the box
and, when the event depends only on the first coordinate, at the root of the
affine expression in :math:`x_1`. On each segment, the integration variable is
changed to the marginal probability :math:`u = F_1(x_1)` and the conditional
probability of the second-coordinate interval is integrated with a
Gauss-Legendre rule on :math:`u \in [0, 1]`. For an independent antecedent this
conditional probability is a difference of marginal CDF values of the second
coordinate; for a correlated antecedent it is a difference of conditional CDF
values of the antecedent given the first coordinate. The quantile transform
removes the marginal density from the integrand and keeps the integrand
bounded by one.

Two rules are evaluated: the coarse rule with
``PushForwardDistribution-CDFBoundaryQuadratureNodes`` nodes (default 16) and
the fine rule with twice as many nodes. The fine value, clipped to the box
mass, is the contribution estimate; the quadrature error indicator is twice the
absolute difference between the two clipped values, capped at the box mass. The
box uncertainty is the larger of the residual fraction contribution and that
quadrature error, capped at the box mass. When the conditional CDF or the
marginal quantile is unavailable, or when a gradient is unavailable, the affine
mass is not used: the contribution is zero and the whole box mass remains
unresolved.

Adaptive subdivision and budgets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The partition starts from the clipped box. Boundary boxes are ordered by
decreasing uncertainty; the box with the largest uncertainty is bisected along
the coordinate with the largest local-model variation, computed from the
gradient and Hessian terms, or from the relative width when the local model has
no variation. The two children are reassessed and inserted back in the queue.
The total estimate is the sum of the box contributions, initialized with the
root contribution, and the total uncertainty is the sum of the box
uncertainties, initialized with the clipped tail bound of
:eq:`pushforward_tail_bound`. Refinement stops when the total uncertainty
reaches ``PushForwardDistribution-CDFTolerance`` (default :math:`10^{-5}`).

The algorithm fails explicitly, with a message carrying the current estimate,
uncertainty, tail bound and evaluation counters, when

- the number of created boxes would exceed
  ``PushForwardDistribution-CDFMaximumCells`` (default 100000);
- the sum of point, gradient and Hessian evaluations reaches
  ``PushForwardDistribution-CDFMaximumEvaluations`` (default 200000); the
  budget is shared by all three kinds of evaluation;
- the subdivision depth exceeds ``PushForwardDistribution-CDFMaximumDepth``
  (default 50), or a box can no longer be split at machine precision while its
  uncertainty still keeps the total above tolerance;
- the uncertainty remains above tolerance with no active box left.

Invalid ResourceMap values (non-positive tolerance, tail probability outside
:math:`(0, 1)`, non-positive budgets or node count) raise an explicit
argument exception. In two dimensions, each box costs nine point evaluations
(one centre and eight probes) plus one gradient and one Hessian evaluation when
exposed. The affine boundary quadrature uses at most three first-coordinate
segments, each evaluated with 16 and 32 nodes, i.e. 48 conditional evaluations
per segment. Because bisection must resolve the level set to the tolerance, the
number of boundary boxes grows like :math:`O(1/\varepsilon)` in two dimensions,
up to constants and the local model order.

Univariate scalar case
~~~~~~~~~~~~~~~~~~~~~~

For :math:`\inputDim = \outputDim = 1`, the CDF and the interval probability
are evaluated in the antecedent space from the monotone partition of
:math:`f`, reusing the monotone partition of
:class:`~openturns.CompositeDistribution`. On each monotone branch, the
preimage of the integration domain is an antecedent interval or the complement
of one, so its probability is a difference of antecedent CDF values. This
avoids evaluating :math:`f` at the singular corners of its domain and gives
the exact tail behaviour on every monotone branch.

Each unbounded side of the antecedent support is clipped at its quantile of
probability ``Distribution-DefaultQuantileEpsilon`` on the lower side or
:math:`1 -` ``Distribution-DefaultQuantileEpsilon`` on the upper side; when the
function or its derivative is not finite at a closed support endpoint, the
closed support endpoints are clipped at the same quantiles. The probability
mass outside the clipped support is at most twice that epsilon and is
neglected; the clipped antecedent is not renormalized, so the returned
probabilities are those of the original measure restricted to the clipped
support. The branch solver is a Brent solver whose absolute tolerance is
capped by ``CompositeDistribution-SolverEpsilon`` and whose call budget covers
bisection down to adjacent double precision numbers.

Other dimensions and interval probabilities
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In dimensions other than the two scalar routes above,
``computeCDF()`` and ``computeProbability()`` integrate the pushed density over
the numerical range. In the two-dimensional scalar case,
``computeProbability()`` requires a one-dimensional interval: if both bounds
are infinite it returns one; if one bound is infinite it uses the complementary
CDF; if both are finite it returns the difference of the two adaptive CDF
values clipped to :math:`[0, 1]`. The difference therefore inherits the
heuristic status and uncertainty of both CDF calls and can lose relative
accuracy in a far-tail interval.

Accuracy and limits
~~~~~~~~~~~~~~~~~~~

The generic adaptive mode is a deterministic heuristic estimate, not a
certified bracket. The internal uncertainty indicator is not returned to the
caller; reaching the tolerance is a stopping rule on that indicator, not a
proved error bound. The clipped tail mass enters the indicator and is not
redistributed, and in the correlated case the box mass used as the estimate is
not an exact probability. A value-only map uses the constant model and needs a
looser tolerance or a larger evaluation budget to resolve a curved interface.
The first activation of the generic algorithm is
:math:`\inputDim = 2, \outputDim = 1`; the box interface is dimension-generic,
but vector outputs, higher antecedent dimensions and a certified enclosure layer
are not implemented. A future certified layer can supply interval enclosures
and reliable box mass bounds in the same branch-and-bound framework
[jaulin2001]_, and high-order cut-cell quadrature [saye2015]_ is a possible
later acceleration; neither changes the present contract.

The measured absolute deviations reported by the test suite are collected in
the table below. The reference values are closed forms or independent
one-dimensional references, and each row reproduces a case of
``python/test/t_PushForwardDistribution_cdf2d.py``. The tolerance column is the
value of ``PushForwardDistribution-CDFTolerance`` used for that row; the
deviation is the maximum over the thresholds tested in the file.

.. list-table::
    :header-rows: 1
    :widths: 34 24 16 26

    * - Case
      - Derivative information
      - Tolerance
      - Measured maximum absolute deviation
    * - Uniform sum, exact triangular CDF
      - value, gradient, Hessian
      - :math:`10^{-5}`
      - :math:`4.0\times10^{-12}`
    * - Gaussian sum, exact Gaussian reference
      - value, gradient, Hessian
      - :math:`10^{-5}`
      - :math:`1.5\times10^{-7}`
    * - Correlated Gaussian sum, :math:`\rho = 0.5`
      - value, gradient, Hessian
      - :math:`10^{-7}`
      - :math:`5.4\times10^{-10}`
    * - Non-injective quadratic, :math:`\chi^2_2` reference
      - value, gradient, Hessian
      - :math:`10^{-4}`
      - :math:`1.7\times10^{-5}`
    * - Flood map, opaque value-only function
      - value only
      - :math:`5.0\times10^{-3}`
      - :math:`2.5\times10^{-3}`
    * - Flood map, symbolic function
      - value, gradient, Hessian
      - :math:`10^{-5}`
      - :math:`9.1\times10^{-7}`
    * - Product :math:`X_0 X_1` on independent uniforms
      - value only
      - :math:`2.0\times10^{-3}`
      - :math:`1.0\times10^{-3}`
    * - Product :math:`X_0 X_1` on independent uniforms
      - value and gradient
      - :math:`10^{-4}`
      - :math:`6.6\times10^{-6}`
    * - Product :math:`X_0 X_1` on independent uniforms
      - value, gradient, Hessian
      - :math:`10^{-4}`
      - :math:`6.6\times10^{-6}`

The flood reference is :math:`F_H(2.5) = 0.5371888745300836`, obtained from the
independent one-dimensional conditional formula; the opaque map raises an
exception if evaluated at its singular corner, so the row also checks that the
probes stay away from that corner. The value-only product map illustrates the
constant-model caveat: its tolerance was raised to :math:`2\times10^{-3}`,
whereas exposing the gradient allows :math:`10^{-4}` at a smaller measured
deviation.

.. topic:: Validation:

    The measured values of this page are reproduced by
    ``python/test/t_PushForwardDistribution_cdf2d.py`` and by the two-dimensional
    coverage in ``python/test/t_PushForwardDistribution_cdf.py``. The
    derivative-availability and budget-exhaustion checks are in the same file.

.. topic:: API:

    - See :class:`~openturns.experimental.PushForwardDistribution`.
    - See :meth:`~openturns.Distribution.computeCDF` and
      :meth:`~openturns.Distribution.computeProbability`.

.. topic:: References:

    - [jaulin2001]_
    - [rosenblatt1952]_
    - [saye2015]_
