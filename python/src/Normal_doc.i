%feature("docstring") OT::Normal
R"RAW(Normal distribution.

Its probability density function is defined as:

.. math::

    f_{\vect{X}}(\vect{x}) = \frac{1}
             {\displaystyle (2\pi)^{\frac{n}{2}}
                            (\mathrm{det}\mat{\Sigma})^{\frac{1}{2}}}
             \displaystyle exp \left(-\frac{1}{2}\Tr{(\vect{x} - \vect{\mu})}
                                     \mat{\Sigma}^{-1}(\vect{x} - \vect{\mu})\right)

with :math:`\mat{\Sigma} = \diag(\vect{\sigma}) \mat{R} \diag(\vect{\sigma})`.
Both :math:`\mat{R}` and :math:`\mat{\Sigma}` are symmetric positive definite.

The first moments of the distribution are:

.. math::
    :nowrap:

    \begin{eqnarray*}
        \Expect{\vect{X}} & = & \vect{\mu} \\
        \Var{\vect{X}} & = & \mat{\Sigma}
    \end{eqnarray*}

Available constructors:
    Normal(*d*)

    Normal(*mu, sigma*)

    Normal(*mu, sigma, R*)

    Normal(*mu, Sigma*)

Parameters
----------
d : int, :math:`d \geq 1`
    Dimension.
    
    Default value is 1.

mu : float :math:`\mu`, sequence of float, :math:`\vect{\mu} \in \Rset^d`
    Mean.

    Default value is 0.0.

sigma : float :math:`\sigma`, sequence of float, :math:`\vect{\sigma} \in \Rset^{*d}_+`
    Scale parameter.

    Default value is 1.0.

R : :class:`~openturns.CorrelationMatrix` :math:`\mat{R} \in  \cM_{d \times d}(\Rset)`
    Correlation matrix.

    Default value is the identity matrix.

Sigma : :class:`~openturns.CovarianceMatrix` :math:`\mat{\Sigma} \in  \cM_{d \times d}(\Rset)`
    Covariance matrix.

Notes
-----
In the first usage, a scalar centered and unit-variance normal distribution is built.

The following :class:`~openturns.ResourceMap` keys are used:

.. list-table::
   :widths: 32 12 12 44
   :header-rows: 1

   * - Key
     - Type
     - Default value
     - Description
   * - ``Normal-ConditionedQuadratureMaximumDimension``
     - ``UnsignedInteger``
     - ``4``
     - largest dimension for which the conditioned quadrature replaces the estimator when the tensor-product quadrature is rejected for the conditioning of the correlation matrix; a call costs about ``10`` ms in dimension 4 and ``0.5`` s in dimension 5, so a larger value is an opt-in.
   * - ``Normal-MarginalIntegrationNodesNumber``
     - ``UnsignedInteger``
     - ``16``
     - number of points of the numerical integration used to compute the CDF in each direction.
   * - ``Normal-MaximumNumberOfPoints``
     - ``UnsignedInteger``
     - ``10000000``
     - maximum number of points of the grid used to compute the CDF.
   * - ``Normal-MinimumCDFEpsilon``
     - ``Scalar``
     - ``0.05``
     - relative precision of the Monte Carlo estimation of the CDF.
   * - ``Normal-MinimumNumberOfPoints``
     - ``UnsignedInteger``
     - ``100000``
     - minimum number of points of the grid used to compute the CDF.
   * - ``Normal-QuadratureMaximumNodeNumber``
     - ``UnsignedInteger``
     - ``20000000``
     - largest number of nodes of the tensor-product quadrature, so that a large ``Normal-SmallDimension`` cannot select a rule whose node count overflows the index type; a dimension that needs more nodes is left to the estimator.
   * - ``Normal-QuadratureMaximumWidth``
     - ``Scalar``
     - ``9``
     - largest width, in marginal standard deviations, of the part of the integration domain that carries a non-negligible density, for which the tensor-product quadrature is used.
   * - ``Normal-QuadratureMinimumEigenvalue``
     - ``Scalar``
     - ``0.1``
     - smallest eigenvalue of the correlation matrix above which the tensor-product quadrature is used in dimension 4 and 5.
   * - ``Normal-QuadratureMinimumEigenvalueDimension6``
     - ``Scalar``
     - ``0.3``
     - same threshold in dimension 6.
   * - ``Normal-RectangularProbabilityAlgorithm``
     - ``String``
     - ``Genz``
     - algorithm used to compute rectangular probabilities in large dimension, either ``Genz`` (quasi-Monte Carlo) or ``Ridgway`` (sequential Monte Carlo, more robust for tail probabilities [fasano2025]_).
   * - ``Normal-SmallDimension``
     - ``UnsignedInteger``
     - ``6``
     - largest dimension for which the CDF and the rectangular probability are computed by tensor-product quadrature when the correlation matrix is well conditioned and the box narrow enough. The quadrature is never used above dimension 6, the largest dimension where its accuracy is measured, so a larger value does not enable it: the key can only lower the limit.

Note that the correlation matrix :math:`\mat{R}` can be accessed through the method
:meth:`getShapeMatrix`. The shape matrix is the correlation matix of any normal
distribution (ie defined by normal marginals and a normal copula).

Examples
--------
Create a distribution:

>>> import openturns as ot
>>> distribution = ot.Normal(0.0, 1.0)

Draw a sample:

>>> sample = distribution.getSample(5)

Create a multivariate normal distribution with constant :math:`\sigma` and identity correlation matrix:

>>> dimension = 5
>>> mu = [0.0]*dimension
>>> sigma = [0.1]*dimension
>>> R = ot.CorrelationMatrix(dimension)
>>> distribution = ot.Normal(mu, sigma, R)
>>> print('distribution=', distribution)
distribution= Normal(mu = [0,0,0,0,0], sigma = [0.1,0.1,0.1,0.1,0.1], R = 5x5
[[ 1 0 0 0 0 ]
 [ 0 1 0 0 0 ]
 [ 0 0 1 0 0 ]
 [ 0 0 0 1 0 ]
 [ 0 0 0 0 1 ]])

Create a multivariate normal distribution from a covariance matrix:

>>> Sigma = ot.CovarianceMatrix(dimension)
>>> Sigma[1, 1] = 3.0
>>> Sigma[0, 2] = -0.5
>>> Sigma[3, 4] = -0.2
>>> distribution = ot.Normal(mu, Sigma)
>>> print('distribution=', distribution)
distribution= Normal(mu = [0,0,0,0,0], sigma = [1,1.73205,1,1,1], R = 5x5
[[  1    0   -0.5  0    0   ]
 [  0    1    0    0    0   ]
 [ -0.5  0    1    0    0   ]
 [  0    0    0    1   -0.2 ]
 [  0    0    0   -0.2  1   ]])
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Normal::computeCDF
R"RAW(Compute the cumulative distribution function.

See the class notes for the algorithm selection strategy.

Parameters
----------
x : sequence of float
    Point in :math:`\Rset^d`.

Returns
-------
F : float
    CDF value at *x*.

Notes
-----
The algorithm depends on the dimension and on the conditioning of the correlation
matrix, and is the same as the one used by :meth:`computeProbability`:

- dim 1: direct evaluation via the complementary error function;
- any dim, independent copula: product of the marginal CDFs;
- any dim, coordinates with a correlation of exactly :math:`\pm 1`: these
  coordinates are merged and the event is evaluated on the corresponding
  standardized marginal, whose location is zero and whose scale is one, so that
  a bound keeps its distance to a large mean. This is an identity: the reduction
  removes the perfectly correlated coordinates exactly, and the probability of
  the reduced marginal is then computed with the algorithm of its own
  dimension;
- dim 2: specialized 2D routine (:meth:`~openturns.DistFunc.pNormal2D`);
- dim 3: specialized 3D routine (:meth:`~openturns.DistFunc.pNormal3D`);
- dim 4-``Normal-SmallDimension`` (default 6) with a smallest eigenvalue of the
  correlation matrix above ``Normal-QuadratureMinimumEigenvalue`` (default
  ``0.1`` in dimension 4 and 5, and ``Normal-QuadratureMinimumEigenvalueDimension6``,
  default ``0.3``, in dimension 6), a node count below
  ``Normal-QuadratureMaximumNodeNumber`` (default ``20000000``), a box narrower
  than ``Normal-QuadratureMaximumWidth`` (default ``9``) marginal standard
  deviations once restricted to the numerical range of the distribution, a
  mass discarded by the restriction to the six standard deviations where the
  density is not negligible below ``1e-5`` of the probability of the event (an
  event which lives in the far tail, and whose mass is of the order of the
  discarded one, is left to the estimator), and a value within
  :math:`[0, 1]` below the smallest marginal probability of the box (an
  intersection cannot carry more than any of its members, so a rule larger than
  this bound is not promoted to the result):
  tensor-product Gauss-Kronrod quadrature on :math:`N^\inputDim` nodes over the
  box restricted to its infinite directions, evaluated in the standardized
  coordinates of the standard representative
  :math:`\cN(\vect{0}, \mat{R})`;
- dim 4-``Normal-ConditionedQuadratureMaximumDimension`` (default ``4``) with a
  smallest eigenvalue of the correlation matrix below the tensor-quadrature
  threshold, a box narrower than ``Normal-QuadratureMaximumWidth``, a mass
  discarded by the restriction to the six standard deviations where the density
  is not negligible below ``1e-5`` of the probability of the event, and a value
  within :math:`[0, 1]` below the smallest marginal probability of the box:
  conditioned quadrature. It peels the coordinate which carries the largest
  component of the eigenvector of the smallest eigenvalue, integrates it out
  with an adaptive rule split at the width of the correlation layer and
  geometrically clustered at both ends of that layer, and evaluates the
  conditional probability of the remaining coordinates recursively, down to the
  exact three-dimensional routine. This is the direction a product rule cannot
  follow, so the answer is deterministic where the estimator is noisy: on the
  equicorrelated boxes above, its relative error is at the rounding level for a
  smallest eigenvalue down to ``1e-4``, at ``1e-6`` it returns the probability
  where the estimator is wrong by a factor (``0.0924809`` against ``0.0099665``
  for ``Genz`` on a four-dimensional box whose smallest eigenvalue is ``1e-6``,
  the former confirmed by a ``4e6``-sample Monte Carlo to ``1.5e-4``), and
  nested boxes of that regime are monotone instead of differing by the sampling
  error. Beyond the dimension limit the estimator answers;
- otherwise: rectangular probability with the algorithm selected by
  ``Normal-RectangularProbabilityAlgorithm`` (``Genz`` quasi-Monte Carlo with
  ``Genz-DefaultSampleSize`` Sobol' realizations by default, or ``Ridgway``
  sequential Monte Carlo). A fixed product rule cannot follow the direction of
  the smallest eigenvector of an ill-conditioned correlation matrix, nor resolve
  the marginal densities over a wide box, which is why the two thresholds exist;
  a matrix below the first is left to the conditioned quadrature when its
  dimension allows it, and the estimator answers for the rest. The rule is never used above dimension 6,
  the largest dimension where its accuracy is measured: a larger
  ``Normal-SmallDimension`` does not enable it. Neither algorithm has a
  deterministic error bound: the quadrature is exact to rounding for independent
  coordinates, with a relative error of ``1e-13``; on an equicorrelated box
  whose smallest eigenvalue is just above the conditioning threshold, its
  relative error is below ``1e-9`` at a width of six marginal standard
  deviations, reaches ``2e-7`` at seven, ``9e-6`` in dimension 5 and ``3e-6`` in
  dimension 6 at eight, and ``3e-5`` in dimension 6 at ``8.8``, while at the
  width threshold of nine it returns a value above one in dimensions 5 and 6,
  which the acceptance check rejects. The error has no fixed sign, and the
  estimator is at least as accurate on those boxes: a slightly larger box
  routed to the estimator can then receive a smaller probability than a smaller
  box routed to the rule, by at most that accuracy. A non-finite value returned
  by the estimator, which its
  conditional recursion can produce on a nearly singular correlation matrix, is
  replaced by the tensor-product quadrature and a warning is emitted when the
  node budget allows the rule and the rule returns a probability in
  :math:`[0, 1]`. That fallback is an approximation without a guaranteed error
  bound: the rule bypasses the width and conditioning thresholds and integrates
  the event restricted to the six standard deviations where the density is not
  negligible, so that the mass of the discarded marginal tails adds to the
  error of the rule. Otherwise the non-finite value is returned with a warning
  rather than paying :math:`15^\inputDim` evaluations.

)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Normal::computeProbability
R"RAW(Compute the probability content of an interval.

See the class notes for the algorithm selection strategy.

Parameters
----------
interval : :class:`~openturns.Interval`
    Interval over which the probability is computed.

Returns
-------
P : float
    Probability of the interval.

Notes
-----
The algorithm depends on the dimension and on the conditioning of the correlation
matrix, and is the same as the one used by :meth:`computeCDF`:

- dim 1: generic 1D algorithm;
- any dim, independent copula: product of the marginal probabilities;
- any dim, coordinates with a correlation of exactly :math:`\pm 1`: these
  coordinates are merged and the event is evaluated on the corresponding
  standardized marginal, whose location is zero and whose scale is one, so that
  a bound keeps its distance to a large mean. This is an identity: the reduction
  removes the perfectly correlated coordinates exactly, and the probability of
  the reduced marginal is then computed with the algorithm of its own
  dimension;
- dim 2: specialized 2D routine (:meth:`~openturns.DistFunc.pNormal2D`);
- dim 3: specialized 3D routine (:meth:`~openturns.DistFunc.pNormal3D`);
- dim 4-``Normal-SmallDimension`` (default 6) with a smallest eigenvalue of the
  correlation matrix above ``Normal-QuadratureMinimumEigenvalue`` (default
  ``0.1`` in dimension 4 and 5, and ``Normal-QuadratureMinimumEigenvalueDimension6``,
  default ``0.3``, in dimension 6), a node count below
  ``Normal-QuadratureMaximumNodeNumber`` (default ``20000000``), a box narrower
  than ``Normal-QuadratureMaximumWidth`` (default ``9``) marginal standard
  deviations once restricted to the numerical range of the distribution, a
  mass discarded by the restriction to the six standard deviations where the
  density is not negligible below ``1e-5`` of the probability of the event (an
  event which lives in the far tail, and whose mass is of the order of the
  discarded one, is left to the estimator), and a value within
  :math:`[0, 1]` below the smallest marginal probability of the box (an
  intersection cannot carry more than any of its members, so a rule larger than
  this bound is not promoted to the result):
  tensor-product Gauss-Kronrod quadrature on :math:`N^\inputDim` nodes over the
  box restricted to its infinite directions, evaluated in the standardized
  coordinates of the standard representative
  :math:`\cN(\vect{0}, \mat{R})`;
- dim 4-``Normal-ConditionedQuadratureMaximumDimension`` (default ``4``) with a
  smallest eigenvalue of the correlation matrix below the tensor-quadrature
  threshold, a box narrower than ``Normal-QuadratureMaximumWidth``, a mass
  discarded by the restriction to the six standard deviations where the density
  is not negligible below ``1e-5`` of the probability of the event, and a value
  within :math:`[0, 1]` below the smallest marginal probability of the box:
  conditioned quadrature. It peels the coordinate which carries the largest
  component of the eigenvector of the smallest eigenvalue, integrates it out
  with an adaptive rule split at the width of the correlation layer and
  geometrically clustered at both ends of that layer, and evaluates the
  conditional probability of the remaining coordinates recursively, down to the
  exact three-dimensional routine. This is the direction a product rule cannot
  follow, so the answer is deterministic where the estimator is noisy: on the
  equicorrelated boxes above, its relative error is at the rounding level for a
  smallest eigenvalue down to ``1e-4``, at ``1e-6`` it returns the probability
  where the estimator is wrong by a factor (``0.0924809`` against ``0.0099665``
  for ``Genz`` on a four-dimensional box whose smallest eigenvalue is ``1e-6``,
  the former confirmed by a ``4e6``-sample Monte Carlo to ``1.5e-4``), and
  nested boxes of that regime are monotone instead of differing by the sampling
  error. Beyond the dimension limit the estimator answers;
- otherwise: rectangular probability with the algorithm selected by
  ``Normal-RectangularProbabilityAlgorithm`` (``Genz`` quasi-Monte Carlo with
  ``Genz-DefaultSampleSize`` Sobol' realizations by default, or ``Ridgway``
  sequential Monte Carlo). A fixed product rule cannot follow the direction of
  the smallest eigenvector of an ill-conditioned correlation matrix, nor resolve
  the marginal densities over a wide box, which is why the two thresholds exist;
  a matrix below the first is left to the conditioned quadrature when its
  dimension allows it, and the estimator answers for the rest. The rule is never used above dimension 6,
  the largest dimension where its accuracy is measured: a larger
  ``Normal-SmallDimension`` does not enable it. Neither algorithm has a
  deterministic error bound: the quadrature is exact to rounding for independent
  coordinates, with a relative error of ``1e-13``; on an equicorrelated box
  whose smallest eigenvalue is just above the conditioning threshold, its
  relative error is below ``1e-9`` at a width of six marginal standard
  deviations, reaches ``2e-7`` at seven, ``9e-6`` in dimension 5 and ``3e-6`` in
  dimension 6 at eight, and ``3e-5`` in dimension 6 at ``8.8``, while at the
  width threshold of nine it returns a value above one in dimensions 5 and 6,
  which the acceptance check rejects. The error has no fixed sign, and the
  estimator is at least as accurate on those boxes: a slightly larger box
  routed to the estimator can then receive a smaller probability than a smaller
  box routed to the rule, by at most that accuracy. A non-finite value returned
  by the estimator, which its
  conditional recursion can produce on a nearly singular correlation matrix, is
  replaced by the tensor-product quadrature and a warning is emitted when the
  node budget allows the rule and the rule returns a probability in
  :math:`[0, 1]`. That fallback is an approximation without a guaranteed error
  bound: the rule bypasses the width and conditioning thresholds and integrates
  the event restricted to the six standard deviations where the density is not
  negligible, so that the mass of the discarded marginal tails adds to the
  error of the rule. Otherwise the non-finite value is returned with a warning
  rather than paying :math:`15^\inputDim` evaluations.

)RAW"
