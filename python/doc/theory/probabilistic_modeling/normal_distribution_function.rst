.. _normal_distribution_function:

Normal distribution function
----------------------------

Introduction
~~~~~~~~~~~~

Let :math:`\inputRV \sim \cN(\vect{\mu}, \mat{\Sigma})` with
:math:`\mat{\Sigma} = \mat{D}\mat{R}\mat{D}`, where :math:`\mat{D}` is the
diagonal matrix of the standard deviations and :math:`\mat{R}` the correlation
matrix. The standardized vector
:math:`\standardRV = \mat{D}^{-1}(\inputRV - \vect{\mu})` is distributed as
:math:`\cN(\vect{0}, \mat{R})`, and its probability density function is

.. math::
    :label: normal_density_standard

    \varphi_{\mat{R}}(\vect{z})
    = (2\pi)^{-\frac{\inputDim}{2}} (\det \mat{R})^{-\frac{1}{2}}
      \exp\left(-\frac{1}{2}\Tr{\vect{z}}\mat{R}^{-1}\vect{z}\right).

The probability of the box :math:`[\vect{a}, \vect{b}]` is evaluated in the
standardized coordinates :math:`\vect{u} = \mat{D}^{-1}(\vect{a} - \vect{\mu})`
and :math:`\vect{v} = \mat{D}^{-1}(\vect{b} - \vect{\mu})`, see
:ref:`distribution_functions`: this change of variable is exact and leaves the
correlation matrix as the only structure of the problem. The algorithms below
therefore all compute

.. math::
    :label: normal_standard_box

    P(\vect{u} \leq \standardRV \leq \vect{v})
    = \int_{u_1}^{v_1} \cdots \int_{u_\inputDim}^{v_\inputDim}
      \varphi_{\mat{R}}(\vect{z}) \di{\vect{z}},

and the CDF is the one-sided case :math:`\vect{u} = (-\infty, \dots, -\infty)`.

Dimensions 1 to 3
~~~~~~~~~~~~~~~~~

In dimension one the CDF is the error function,

.. math::

    F(x) = \Phi\left(\frac{x - \mu}{\sigma}\right)
    = \frac{1}{2}\operatorname{erfc}\left(-\frac{x - \mu}{\sigma\sqrt{2}}\right),

evaluated to rounding by :meth:`~openturns.DistFunc.pNormal`.

In dimension two, :meth:`~openturns.DistFunc.pNormal2D` reduces the double
integral to a one-dimensional one by conditioning on a coordinate, and evaluates
it with a fixed Gauss-Legendre rule whose number of nodes grows with the
correlation, with a separate asymptotic branch beyond a correlation of
:math:`0.925`; it is the translation of Genz's ``bvnl`` routine [genz1992]_. In
dimension three, :meth:`~openturns.DistFunc.pNormal3D` applies Plackett's
reduction formula [plackett1954]_, which expresses the trivariate integral as a
one-dimensional integral of bivariate terms, integrated by an adaptive bisection
with a fixed Kronrod rule [drezner1994]_; the routine is the translation of
Genz's ``tvnl``. Both routines are deterministic, they handle the special
correlation structures (independent coordinates, a correlation of :math:`\pm 1`)
in closed form, and the test suite exercises them; neither has a proved error
bound, and their answer is used only up to dimension three, where their cost is
negligible.

Tensor Gauss-Kronrod quadrature
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

From dimension four to dimension six, the probability is integrated on the
tensor product of one-dimensional Gauss-Kronrod rules:

.. math::
    :label: normal_tensor_quadrature

    P(\vect{u} \leq \standardRV \leq \vect{v})
    \approx
    \sum_{k \in \{1, \dots, N\}^\inputDim}
    \left(\prod_{j=1}^\inputDim \frac{v_j - u_j}{2} w_{k_j}\right)
    \varphi_{\mat{R}}(\vect{t}_k),

with

.. math::

    t_{k,j} = \frac{u_j + v_j}{2} + \frac{v_j - u_j}{2}\xi_{k_j},

where :math:`\xi_k` and :math:`w_k` are the nodes and weights of a
Gauss-Kronrod rule on :math:`[-1, 1]` [kronrod1965]_. The marginal rule is
``G15K31`` in dimension four, ``G11K23`` in dimension five and ``G7K15`` in dimension six,
i.e. :math:`N = 31, 23, 15` nodes per coordinate, and the rule has
:math:`N^\inputDim` nodes: 923521, 6436343 and 11390625 respectively.

The density is evaluated from the Cholesky factor :math:`\mat{L}` of
:math:`\mat{R}`, with :math:`\mat{R} = \mat{L}\Tr{\mat{L}}`,

.. math::

    \varphi_{\mat{R}}(\vect{z})
    = (2\pi)^{-\frac{\inputDim}{2}}
      \left(\prod_{i=1}^\inputDim L_{ii}\right)^{-1}
      \exp\left(-\frac{1}{2}\|\mat{L}^{-1}\vect{z}\|^2\right),

and the forward substitution :math:`\mat{L}\vect{y} = \vect{z}` is inlined in the
node loop rather than delegated to LAPACK. Its components satisfy
:math:`y_i = (z_i - \sum_{j<i} L_{ij}y_j)/L_{ii}`, so :math:`y_1, \dots,
y_{\inputDim-1}` and their partial squared norm depend only on the first
:math:`\inputDim-1` coordinates. The nodes are visited with the last coordinate
varying fastest, so only :math:`y_\inputDim`, one division and one product, is
computed per node: the evaluation of the density is the remaining cost, and it
is the exponential of :eq:`normal_density_standard` which dominates it.

The rule is applied to the box restricted to six marginal standard deviations,
beyond which the standard normal tail carries less than :math:`10^{-9}` per
coordinate, and to the numerical range of the distribution. The restriction
discards at most :math:`\inputDim\Phi(-6)`, about :math:`6\times10^{-9}` in
dimension six, and its
mass is compared with the computed probability: when it exceeds
:math:`10^{-5}` of that probability, the event owes a non-negligible part of its
mass to the discarded slab and the estimator answers instead.

The rule is selected only where the following necessary conditions hold, none of
them an error bound:

- the correlation matrix is positive definite and its smallest eigenvalue is at
  least ``Normal-QuadratureMinimumEigenvalue``, with the separate key
  ``Normal-QuadratureMinimumEigenvalueDimension6`` in dimension six. These
  thresholds are the measured transitions on one-factor matrices: above them the
  rule is at rounding level, below them its error reaches
  :math:`10^{-4}`;
- the widest marginal interval of the restricted box is at most
  ``Normal-QuadratureMaximumWidth`` marginal standard deviations: a fixed rule
  with 15 nodes cannot resolve the density over a wide box even on a
  well-conditioned matrix;
- the node count, i.e. the marginal node count raised to the power of the
  dimension, is at most ``Normal-QuadratureMaximumNodeNumber``, and the dimension
  does not exceed the
  largest dimension where the accuracy is measured, six. ``Normal-SmallDimension``
  can lower that limit but not raise it: above dimension six the guards are
  necessary conditions without any measurement behind them;
- the answer lies in :math:`[0, 1]` and below the smallest marginal probability
  of the box, to a rounding allowance. At the width threshold the rule returns a
  value above one, which an intersection cannot carry.

The accuracy of the rule is measured against independent references (a
one-factor quadrature cross-checked with the Genz estimator at
:math:`4\times10^{6}` samples), not assumed, and it is not uniform on the
matrices which pass the guards:

.. list-table::
    :header-rows: 1
    :widths: 60 40

    * - Configuration
      - Measured relative error
    * - independent coordinates
      - :math:`10^{-13}` (rounding)
    * - equicorrelated box, smallest eigenvalue just above the threshold,
        width 6 marginal standard deviations
      - below :math:`10^{-9}`
    * - same, width 7
      - :math:`2\times10^{-7}`
    * - dimension 5, same conditioning, width 8
      - :math:`9\times10^{-6}`
    * - dimension 6, same conditioning, width 8
      - :math:`3\times10^{-6}`
    * - dimension 6, same conditioning, width 8.8
      - :math:`3\times10^{-5}`
    * - width 9 (the width threshold)
      - above 1, rejected

The error has no fixed sign: it is negative in dimension 4 at a width of six and
positive at eight. A slightly larger box routed to the estimator can
therefore receive a smaller probability than a slightly smaller box routed to
the rule, by at most that accuracy, :math:`3.2\times10^{-5}` on the measured
nested pair: the dispatch is a choice between two approximations, and only an
error bound would make it monotone. A one-sided
CDF, the widest box the rule integrates, is the least accurate case, with an
absolute error of about :math:`4\times10^{-9}` on the measured matrices, and
:math:`1.1\times10^{-6}` at the width guard for a matrix whose only correlation
is :math:`0.01`.

Estimators
~~~~~~~~~~

Beyond the deterministic routes, the probability is estimated by one of two
algorithms selected by ``Normal-RectangularProbabilityAlgorithm``:

- ``Genz`` (:meth:`~openturns.DistFunc.pNormalND`) is a quasi-Monte Carlo
  integration on a Sobol' sequence of ``Genz-DefaultSampleSize`` points, which
  evaluates the conditional normal probabilities along a recursive
  factorization of the correlation matrix [genz1992]_;
- ``Ridgway`` (:meth:`~openturns.DistFunc.pNormalOrthantND`) is a sequential
  Monte Carlo estimate of the orthant probability, with
  ``Ridgway-DefaultParticleNumber`` particles, resampling when the effective
  sample size falls below ``Ridgway-DefaultAlpha``, and Gibbs rejuvenation
  [ridgway2016]_.

Both return an estimate with a sample error, not a deterministic bound: their
result depends on the sample size and on the summation order. They are the only
route above ``Normal-SmallDimension``, and the route of last resort below it
when the deterministic rules are rejected.

The conditional recursion of the estimators multiplies an entry of the Cholesky
factor by a normal quantile which saturates when two coordinates are nearly
tied, and can then return a non-finite value on a nearly singular correlation
matrix. Rather than returning it, :class:`~openturns.Normal` evaluates the tensor
quadrature on the event, when its nodes are affordable, the correlation matrix is
positive definite and the rule returns a value in :math:`[0, 1]` which is not
below the union-bound lower bound
:math:`\sum_j \mathbb{P}(a_j < X_j < b_j) - (d - 1)` of the event, and emits a
warning. The fallback bypasses the width and conditioning thresholds: it is used
because it is finite where the estimator is not, it is not an accuracy claim, and
a finite value which the union bound proves impossible is rejected rather than
returned.

The sample overload
:meth:`~openturns.Normal.computeCDF` evaluates its rows in parallel only when the
dimension is at most ``Normal-SmallDimension`` and
``Normal-RectangularProbabilityAlgorithm`` is not ``Ridgway``; it falls back on a
sequential evaluation otherwise. ``Ridgway`` draws from the global random
generator, whose index increment is not atomic.

Conditioned quadrature in the near-singular regime
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A fixed product rule cannot follow the direction carried by the eigenvector of
the smallest eigenvalue of a nearly singular correlation matrix: its relative
error stops decreasing at :math:`2\times10^{-2}` as soon as a correlation
reaches :math:`0.99`, whatever the order, and the estimators answer there with
an accuracy of :math:`10^{-5}` to :math:`10^{-4}` which depends on the sample.
The conditioned quadrature removes the ill conditioning instead of working
around it, by integrating out the weak direction.

It peels the coordinate :math:`k` which the eigenspace of the smallest
eigenvalue couples most, and uses the identity

.. math::
    :label: normal_peel_identity

    P(\vect{a} \leq \standardRV \leq \vect{b})
    = \int_{a_k}^{b_k} \varphi(t)\,
      P(\vect{a}' \leq \standardRV' \leq \vect{b}' \mid Z_k = t)\, \di{t},

where :math:`\varphi` is the standard normal density,
:math:`\standardRV'` is the vector of the other coordinates,
:math:`\vect{a}'` and :math:`\vect{b}'` their bounds, and the conditional
distribution is normal with mean :math:`\vect{c}t` and covariance
:math:`\mat{\Sigma} = \mat{R}' - \vect{c}\Tr{\vect{c}}`, where :math:`\vect{c}` is
the column :math:`k` of :math:`\mat{R}` without its :math:`k`-th entry and
:math:`\mat{R}'` the matrix :math:`\mat{R}` without its :math:`k`-th row and
column. The coupling of a coordinate is the diagonal entry of the orthogonal
projector onto the weak eigenspace, which does not depend on the eigenvector
basis the eigensolver returns; when the smallest eigenvalue is simple, it is the
square of the coordinate's component in the eigenvector, so the coordinate
carrying the largest component is peeled. Among coordinates coupled equally, as
for an equicorrelated matrix whose weakest eigenspace is multiple, the narrowest
box is peeled first: a narrow coordinate kept at the leaf is conditioned on
bounds which round to the same value when the shift is much larger than its
width. Conditioning is what makes the problem regular: for an equicorrelated
matrix the conditional smallest eigenvalue is :math:`1/(1+\rho)`, between
:math:`1/2` and :math:`1` whatever :math:`\rho`, whereas the matrix itself has
:math:`1-\rho`. The conditional problem is standardized again with its own
diagonal and peeled in turn, down to dimension three, where the deterministic
trivariate rule answers; a lower-dimensional leaf uses the univariate and
bivariate routines.

The integrand of :eq:`normal_peel_identity` saturates in a layer of width
:math:`\sigma_j/|c_j|` around the abscissae :math:`t = a_j/c_j` and
:math:`t = b_j/c_j` where the conditional mean of a remaining coordinate reaches
a bound. The outer integral is split at those abscissae and at
:math:`t \pm \sigma_j/|c_j|`, and the endpoints of the outer interval are
geometrically clustered down to the smallest layer width when a layer reaches
them. Each panel is integrated by an adaptive
``G7K15`` rule, with an absolute tolerance of :math:`10^{-11}` per panel and a
budget of 200 sub-intervals.

The outer integral is truncated at eight standard deviations of the peeled
coordinate, which discards at most :math:`2\Phi(-8) = 1.24\times10^{-15}` of
probability: an event which lies entirely beyond the eight standard deviations
of that coordinate returns zero. Unlike the tensor rule, the kernel performs no
relative mass check: the discarded mass, at most
:math:`1.24\times10^{-15}`, is not compared with the result.

The dispatch selects the kernel from dimension four to
``Normal-ConditionedQuadratureMaximumDimension``, and never above
``Normal-SmallDimension`` or six; the kernel itself handles dimensions four to
six. Its cost is one trivariate probability per
outer node, and the number of outer nodes grows with the dimension and with the
number of layers, by about two orders of magnitude per dimension on the
measured boxes: the default limit is dimension four, and a larger value is an
explicit opt-in.

The accuracy is measured against references which share no code with the
recursion: a one-factor integral evaluated with ``mpmath`` at 40 significant
digits for an equicorrelated matrix, and an independent quadrature conditioned on
the near-singular pair of the reference case.

.. list-table::
    :header-rows: 1
    :widths: 30 20 25 25

    * - Box
      - :math:`1 - \rho`
      - Measured relative error
      - Inner calls
    * - :math:`[-1, 1]^4`
      - :math:`10^{-3}`
      - :math:`5\times10^{-16}`
      - 294
    * -
      - :math:`10^{-4}`
      - :math:`7\times10^{-16}`
      - 294
    * -
      - :math:`10^{-6}`
      - :math:`1.2\times10^{-5}`
      - 462
    * - :math:`[-1, 1]^5`
      - :math:`10^{-3}`
      - :math:`10^{-15}`
      - :math:`3.6\times10^{4}`
    * -
      - :math:`10^{-6}`
      - :math:`4.8\times10^{-6}`
      - :math:`6.5\times10^{4}`
    * - :math:`[-0.8, 0.8]^6`
      - :math:`10^{-3}`
      - :math:`2\times10^{-15}`
      - :math:`5.2\times10^{6}`
    * -
      - :math:`10^{-6}`
      - :math:`10^{-14}`
      - :math:`9.9\times10^{6}`

The rows at :math:`1-\rho = 10^{-6}` are limited by the reference, a
one-dimensional integral with the same layer structure, not by the rule. The
kernel returns the residual of the adaptive rule on each panel, not a guaranteed
bound on the probability; its accuracy is measured, not proved.

Two gates protect the recursion, which divides by the conditional scale of the
remaining coordinates and therefore needs the Cholesky factor of the raw
correlation matrix:

- the matrix must be positive definite, which :class:`~openturns.Normal` checks
  on the raw matrix because it keeps the factor of the regularized matrix the
  estimators use. A matrix whose smallest eigenvalue is positive but below the
  rounding level of the largest one therefore stays with the estimator, as it
  does for the tensor rule;
- that gate is necessary but not sufficient. Of 268286 four-dimensional
  near-singular matrices accepted by LAPACK, 2042 (0.8%) are positive definite
  and still have a leaf whose conditional triple leaves the feasible set: the
  dimension-three leaf returns a ``nan``, and
  :meth:`~openturns.DistFunc.pNormalNDConditioned` raises an exception stating
  that the matrix is numerically singular, while :class:`~openturns.Normal`
  falls back on the estimator. The decision is taken at the rounding level, so it
  is left to the
  platform: the smallest eigenvalue of the four-dimensional test matrix is
  :math:`+3.2\times10^{-16}` with the reference LAPACK and
  :math:`-4.1\times10^{-16}` with the Accelerate framework of macOS, so the
  positive-definiteness gate rejects the matrix on the second and the leaf
  degeneracy stops the kernel on the first. Both outcomes are safe.

Dispatch
~~~~~~~~

The two entry points, :meth:`~openturns.Normal.computeCDF` and
:meth:`~openturns.Normal.computeProbability`, select the algorithm in the
following order:

#. dimension one: the error function;
#. independent copula: product of the marginal probabilities;
#. perfectly correlated coordinates: exact merge, then evaluation on the
   standardized marginal;
#. dimensions two and three: :meth:`~openturns.DistFunc.pNormal2D` and
   :meth:`~openturns.DistFunc.pNormal3D`;
#. dimensions four to ``Normal-SmallDimension``, and at most six, with the
   conditioning, width and
   node-budget guards satisfied: tensor Gauss-Kronrod quadrature, with the
   acceptance checks of :eq:`normal_tensor_quadrature`;
#. dimensions four to ``Normal-ConditionedQuadratureMaximumDimension``, and at
   most six, when the
   tensor rule was rejected for the conditioning of the correlation matrix and
   the width and support guards still hold: conditioned quadrature, with the same
   acceptance checks;
#. otherwise: the estimator selected by
   ``Normal-RectangularProbabilityAlgorithm``, and the tensor rule as a fallback
   only when the estimator returns a non-finite value and the rule passes the
   acceptance checks of :eq:`normal_tensor_quadrature`.

A non-finite ``Normal-QuadratureMinimumEigenvalue`` rejects both deterministic
rules, so the estimator remains reachable through that key.

.. topic:: Validation:

    The measured values of this page are reproduced by the C++ test cases
    ``t_NormalNDQuadrature_std`` and ``t_NormalNDConditionedQuadrature_std``,
    and by the Python test cases ``t_Normal_std`` and
    ``t_Normal_conditioned_std``.

.. topic:: API:

    - See :class:`~openturns.Normal`.
    - See :meth:`~openturns.DistFunc.pNormal`,
      :meth:`~openturns.DistFunc.pNormal2D`,
      :meth:`~openturns.DistFunc.pNormal3D`,
      :meth:`~openturns.DistFunc.pNormalND`,
      :meth:`~openturns.DistFunc.pNormalNDQuadrature` and
      :meth:`~openturns.DistFunc.pNormalNDConditioned`.

.. topic:: References:

    - [drezner1994]_
    - [genz1992]_
    - [kronrod1965]_
    - [plackett1954]_
    - [ridgway2016]_
