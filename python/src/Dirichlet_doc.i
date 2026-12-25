%feature("docstring") OT::Dirichlet
R"RAW(Dirichlet distribution.

The Dirichlet distribution [kotz2000]_ is used to model a random vector
:math:`\inputRV = (X_1, \dots, X_{\inputDim+1})` in the unit simplex:

.. math::

    & \sum_{i=1}^{\inputDim+1} X_i = 1 \\
    & X_i \in [0,1] \quad \forall 1 \leq i \leq \inputDim + 1.

This relation implies that :math:`X_{\inputDim +1} = 1 - \sum_{i=1}^{\inputDim} X_i`.
Then, the last component is fully determined by the other components. The
random vector is actually of dimension :math:`\inputDim`.

The Dirichlet distribution implemented in the library models the random
vector :math:`\inputRV = (X_1, \dots, X_{\inputDim})` of dimension
:math:`\inputDim` and such that:

.. math::

    & \sum_{i=1}^{\inputDim} X_i \leq 1 \\
    & X_i \in [0,1] \quad \forall 1 \leq i \leq \inputDim.

Let :math:`\vect{\theta} = (\theta_1, \dots, \theta_{\inputDim+1})` be a
vector with strictly positive components. Let
:math:`\norm{\vect{\theta}}_1 = \sum_{i=1}^{\inputDim+1} \theta_i` be the
1-norm of :math:`\vect{\theta}` and let the multivariate Beta function be
defined in terms of the Gamma function:

.. math::

    B(\vect{\theta}) = \frac{\prod_{i=1}^{\inputDim+1}\Gamma(\theta_i)}
                            {\Gamma(\norm{\vect{\theta}}_1)}.

The Dirichlet probability density function is defined as:

.. math::

    \pdf = \frac{1}{B(\vect{\theta})}
            \left( 1  - \sum_{i=1}^{\inputDim} x_i \right)^{\theta_{\inputDim+1}-1}
            \prod_{i=1}^{\inputDim} x_i^{\theta_i - 1},
    \quad \inputReal \in \supp{\inputRV}

where:

.. math::

    \supp{\inputRV} = \left\{ \inputReal \in [0,1]^{\inputDim} \mid
    \norm{\inputReal}_1 \leq 1 \right\}.

Its first moments are:

.. math::

    & \Expect{\inputRV} = \frac{1}{\norm{\vect{\theta}}_1} \vect{\theta}, \\
    & \Cov{\inputRV} = \frac{1}{\norm{\vect{\theta}}_1^2(\norm{\vect{\theta}}_1+1)}
      \left( \delta_{ij}\theta_i\norm{\vect{\theta}}_1
      - \theta_i\theta_j \right)_{1 \leq i,j \leq \inputDim},

where :math:`\delta_{ij} = 1` if :math:`i = j` and :math:`\delta_{ij} = 0`
otherwise.

The cumulative distribution function
:math:`F(\inputReal) = \Prob{\inputRV \leq \inputReal}` is evaluated
deterministically. Inside the simplex, the CDF is evaluated from the Lauricella
hypergeometric function :math:`F_A` [lauricella1893]_, through the Exton
representation [exton1976]_:

.. math::

    F(\inputReal) = \frac{\Gamma(\norm{\vect{\theta}}_1)}
    {\Gamma(\theta_{\inputDim+1})\prod_{i=1}^{\inputDim}\Gamma(\theta_i+1)}
    \left(\prod_{i=1}^{\inputDim}x_i^{\theta_i}\right)
    F_A\left(1-\theta_{\inputDim+1};
    \theta_1,\dots,\theta_{\inputDim};
    \theta_1+1,\dots,\theta_{\inputDim}+1;
    x_1,\dots,x_{\inputDim}\right).

When :math:`\theta_{\inputDim+1}` is an integer, expanding
:math:`\left(1-\sum_{i=1}^{\inputDim} x_i\right)^{\theta_{\inputDim+1}-1}`
gives an exact finite series of incomplete beta functions. Inside the simplex,
when neither series applies, the CDF is written as an integral on the box
:math:`\prod_i[0,x_i]` and evaluated by a tensor quadrature; for large shape
parameters the density concentrates in a layer narrower than the spacing of a
uniform rule, and a composite Gauss-Legendre rule whose panels bracket that
layer resolves it at a cost that does not grow with the shape parameters.
Outside the simplex, the primary route is inclusion-exclusion over the upper
corners :math:`\{X_i > x_i, i \in S\}`, each term being integrated by
Gauss-Jacobi quadrature; when that sum is rejected as inaccurate, the CDF falls
back to the normal orthant approximation or to the recursive conditional
integration. The dispatcher accepts a candidate only when the corresponding
convergence or cancellation check passes and the value lies inside the Fréchet
bracket of the marginals; an estimate outside that bracket is rejected and the
next route is tried, instead of being clamped to the bracket.

Accuracy is not uniform. The positive integer series and the
:math:`\theta_{\inputDim+1}=1` closed form are exact up to rounding. The box
quadrature is the high-accuracy route when it certifies at dimension at most
seven; in dimensions two and three it is measured to about :math:`10^{-10}`,
while the dimension four to seven values are regression pins rather than
independent references. The Exton series is accurate to about
:math:`10^{-12}` when its cancellation guard accepts it. The upper-corner sum
is accurate to about :math:`10^{-10}` only while its cancellation ratio is at
most a few :math:`10^4`; above that it degrades, and the guard still accepts
values up to :math:`10^{13}`. The normal approximation is only
:math:`10^{-3}` at the mean and :math:`10^{-1}` in a three-sigma tail at
:math:`T=10^5`, and the recursion degrades from :math:`10^{-6}` at small shapes
to nearly :math:`2\times10^{-1}` at larger ones, before it underflows above
:math:`T\approx10^3`. Above dimension ten, a value comes only from the integer
series, from the :math:`\beta=1` closed form or from the Exton series when its
guard accepts; otherwise, and for singular shapes in dimensions eight to ten
when Exton is rejected, the Fréchet midpoint is returned with a warning. The
routes, their validity domains and the measured figures are described in
:any:`dirichlet_distribution_function`.

The probability of a rectangular box is computed by the same rules while the
box lies inside the simplex, and otherwise by the alternating sum of the CDF at
the corners of the box, after intersection with :math:`[0,1]^{\inputDim}`. A box
of zero content returns zero, a box anchored at the origin returns the CDF, and
a box whose lower corner already lies beyond the simplex returns zero. The
corner sum amplifies the error of each CDF by the cancellation of its terms, so
a small probability in a high dimension is the least accurate configuration of
the class: the measured relative difference against exact references is
:math:`10^{-15}` for the boxes inside the simplex, and between
:math:`10^{-13}` and :math:`10^{-12}` for those that cross its boundary in
dimensions three and four.

The density is evaluated on the closed simplex whenever its limit is finite.
A zero component :math:`x_i` contributes a zero factor if :math:`\theta_i>1`
and a unit factor if :math:`\theta_i=1`; the same convention applies to the
slack :math:`1-\sum_{i=1}^{\inputDim} x_i` with
:math:`\theta_{\inputDim+1}`. Singular exponents :math:`\theta_i<1` keep the
zero convention of the Beta distribution at the boundary.

Parameters
----------
theta : sequence of float, optional
    The :math:`(\theta_1, \dots, \theta_{\inputDim+1})` parameter
    with :math:`\theta_i > 0` for all :math:`i` and :math:`\inputDim \geq 1`.

    Default value is [1.0, 1.0].

See Also
--------
Multinomial

Notes
-----
The following :class:`~openturns.ResourceMap` keys are used:

.. list-table::
   :widths: 30 15 15 40
   :header-rows: 1

   * - Key
     - Type
     - Default value
     - Description
   * - ``Dirichlet-CDFBoxTolerance``
     - ``Scalar``
     - ``1.0e-10``
     - Relative tolerance of the adaptive box quadrature.
   * - ``Dirichlet-CDFExtonMaximumCancellation``
     - ``Scalar``
     - ``1.0e4``
     - Maximum cancellation level accepted for the Exton series.
   * - ``Dirichlet-CDFMaximumBoxDimension``
     - ``UnsignedInteger``
     - ``7``
     - Maximum dimension for which the box quadrature is attempted.
   * - ``Dirichlet-CDFMaximumIntegerBeta``
     - ``UnsignedInteger``
     - ``128``
     - Maximum integer exponent for the finite incomplete-beta series.
   * - ``Dirichlet-CDFMaximumQuadratureDimension``
     - ``UnsignedInteger``
     - ``10``
     - Maximum dimension for the upper-corner inclusion-exclusion and the recursive integration.
   * - ``Dirichlet-CDFMaximumTensorNodes``
     - ``UnsignedInteger``
     - ``160000000``
     - Maximum number of tensor-product nodes in the box quadrature.
   * - ``Dirichlet-CDFNormalMinimumProbability``
     - ``Scalar``
     - ``1.0e-12``
     - Minimum probability for which the normal approximation is accepted.
   * - ``Dirichlet-CDFNormalMinimumShape``
     - ``Scalar``
     - ``100.0``
     - Minimum shape parameter for the normal approximation.
   * - ``Dirichlet-CDFNormalMinimumTotal``
     - ``Scalar``
     - ``1.0e5``
     - Minimum total shape parameter for the normal approximation.
   * - ``Dirichlet-CDFUpperMaximumCancellation``
     - ``Scalar``
     - ``1.0e13``
     - Maximum cancellation level accepted for the upper-corner inclusion-exclusion.
   * - ``Dirichlet-CDFUpperQuadratureTolerance``
     - ``Scalar``
     - ``1.0e-6``
     - Relative agreement required between two successive orders of the upper-corner quadrature.
   * - ``Dirichlet-DefaultIntegrationSize``
     - ``UnsignedInteger``
     - ``50``
     - Maximum order of the deterministic numerical integration used by the CDF.

Examples
--------
Create a distribution of dimension :math:`\inputDim = 2`:

>>> import openturns as ot
>>> distribution = ot.Dirichlet([1.0, 1.0, 1.0])

Draw a sample:

>>> sample = distribution.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Dirichlet::getTheta
R"RAW(Accessor to the distribution's vector parameter.

Returns
-------
theta : sequence of float, :class:`~openturns.Point`,
        The :math:`(\theta_1, \dots, \theta_{\inputDim+1})` parameter.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::Dirichlet::setTheta
R"RAW(Accessor to the distribution's vector parameter.

Parameters
----------
theta : sequence of float, 
        The :math:`(\theta_1, \dots, \theta_{\inputDim+1})` parameter
        with :math:`\theta_i > 0` for all :math:`i` and :math:`\inputDim \geq 1`.
)RAW"
