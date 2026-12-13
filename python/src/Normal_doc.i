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

Refer to :any:`normal_distribution_function` for the algorithm selection strategy.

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
The algorithm depends on the dimension and on the conditioning of the
correlation matrix, and is the same as the one used by
:meth:`computeProbability`:

- dimensions 1 to 3: the specialized routines
  (:meth:`~openturns.DistFunc.pNormal`,
  :meth:`~openturns.DistFunc.pNormal2D`,
  :meth:`~openturns.DistFunc.pNormal3D`);
- dimensions 4 to 6: tensor-product Gauss-Kronrod quadrature where
  ``Normal-SmallDimension``, ``Normal-QuadratureMinimumEigenvalue``,
  ``Normal-QuadratureMinimumEigenvalueDimension6``,
  ``Normal-QuadratureMaximumWidth`` and ``Normal-QuadratureMaximumNodeNumber``
  admit it, with its acceptance checks;
- dimensions 4 to ``Normal-ConditionedQuadratureMaximumDimension``: conditioned
  quadrature where the correlation matrix is too ill-conditioned for the tensor
  rule;
- otherwise: the Genz or Ridgway estimator selected by
  ``Normal-RectangularProbabilityAlgorithm``, with the tensor rule as a fallback
  when the estimator returns a non-finite value.

Independent coordinates and perfectly correlated coordinates are reduced
exactly before any of these algorithms.

)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Normal::computeProbability
R"RAW(Compute the probability content of an interval.

Refer to :any:`normal_distribution_function` for the algorithm selection strategy.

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
The algorithm depends on the dimension and on the conditioning of the
correlation matrix, and is the same as the one used by
:meth:`computeCDF`:

- dimensions 1 to 3: the specialized routines
  (:meth:`~openturns.DistFunc.pNormal`,
  :meth:`~openturns.DistFunc.pNormal2D`,
  :meth:`~openturns.DistFunc.pNormal3D`);
- dimensions 4 to 6: tensor-product Gauss-Kronrod quadrature where
  ``Normal-SmallDimension``, ``Normal-QuadratureMinimumEigenvalue``,
  ``Normal-QuadratureMinimumEigenvalueDimension6``,
  ``Normal-QuadratureMaximumWidth`` and ``Normal-QuadratureMaximumNodeNumber``
  admit it, with its acceptance checks;
- dimensions 4 to ``Normal-ConditionedQuadratureMaximumDimension``: conditioned
  quadrature where the correlation matrix is too ill-conditioned for the tensor
  rule;
- otherwise: the Genz or Ridgway estimator selected by
  ``Normal-RectangularProbabilityAlgorithm``, with the tensor rule as a fallback
  when the estimator returns a non-finite value.

Independent coordinates and perfectly correlated coordinates are reduced
exactly before any of these algorithms.

)RAW"
