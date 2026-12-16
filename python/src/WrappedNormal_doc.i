%feature("docstring") OT::WrappedNormal
R"RAW(Wrapped Normal distribution on the circle :math:`S^1` and the torus
:math:`T^n`.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

The Wrapped Normal distribution is the distribution of
:math:`\vect{X} = \vect{Z} \mod p`, where
:math:`\vect{Z}\sim\mathcal{N}(\boldsymbol{\mu},\boldsymbol{\Sigma})` is a
multivariate normal random vector and :math:`p` is the common period of all
coordinates. Its probability density function is:

.. math::

    f(\vect{x}) = \sum_{\vect{k}\in\mathbb{Z}^n}
    \varphi_{\boldsymbol{\mu},\boldsymbol{\Sigma}}(\vect{x} +
    p\vect{k})

where :math:`\varphi_{\boldsymbol{\mu},\boldsymbol{\Sigma}}` is the PDF of
the normal distribution.

The **mean** and **covariance** are those of the fundamental-domain
representative :math:`\vect{X}\in[-p/2,p/2]^n` of the wrapped variable,
integrated against the density on that domain. For a weak wrapping they are
close to the wrapped :math:`\boldsymbol{\mu}` and to
:math:`\boldsymbol{\Sigma}`; for a strong wrapping the mean tends to the
centre :math:`\vect{0}` of the domain and the covariance to :math:`p^2/12`
times the identity matrix. The **CDF** is implemented for dimension 1:

.. math::

    F(x) = \sum_{k\in\mathbb{Z}}
    \left[\Phi\left(\frac{x-\mu+pk}{\sigma}\right)
    - \Phi\left(\frac{-p/2-\mu+pk}{\sigma}\right)\right]

Parameters
----------
mu : sequence of float
    Mean vector, mapped onto the fundamental domain :math:`[-p/2,p/2]^n`.
sigma : :class:`~openturns.CovarianceMatrix`
    Covariance matrix of the underlying normal distribution.
period : float, optional
    Common period of the wrapped coordinates, by default :math:`2\pi`.

Notes
-----
The moments and the entropy are evaluated by a tensor Gauss-Legendre
quadrature, refined until the result no longer depends on the number of nodes.
Each coordinate is integrated over the whole period, or over the peak of its
marginal density when this peak is narrower than the period: the density of a
weakly wrapped coordinate is below the precision outside of this peak, so
that refining the whole period would sample it where it is negligible. The
tensor grid grows exponentially with the dimension: when the grid needed for
two successive orders exceeds ``WrappedNormal-QuadratureMaximumPoints``, the
corresponding method raises a ``NotYetImplementedException`` instead of
returning an inaccurate value. The mean of a distribution whose wrapped mean is
at the centre or on a bound of every coordinate is returned as exact zero
without quadrature or a lattice-budget check, in any dimension, including
dimension 4. For the standard wrapped normal (zero mean, identity covariance
and period :math:`2\pi`), the default budget of :math:`2^{20}` nodes makes the
covariance and the entropy available up to dimension 3, whose moments converge
at 64 nodes per coordinate; for the same standard wrapped normal, the
covariance and the entropy of dimension 4 need 64 nodes per coordinate as
well, i.e. 16.8 million nodes, and are refused. The order actually required
depends on the covariance and on the location of the peak, which may split a
coordinate window in two.

The following :class:`~openturns.ResourceMap` keys are used:

- ``WrappedNormal-MaxLatticeTerms`` (``UnsignedInteger``, default: ``100000``): maximum number of lattice terms
  for exact sum in PDF computation.
- ``WrappedNormal-QuadratureMaximumPoints`` (``UnsignedInteger``, default: ``1048576``): maximum
  number of points in the tensor Gauss-Legendre grid used for the mean,
  covariance and entropy of the wrapped variable. A
  ``NotYetImplementedException`` is raised when the grid needed by the
  requested accuracy exceeds this budget.
- ``WrappedNormal-GaussHermiteMaximumPoints`` (``UnsignedInteger``, default: ``4096``): deprecated name
  of the former key, kept for compatibility. The ``ResourceMap`` does not
  record whether a key was set explicitly, so precedence is decided by value:
  the deprecated key applies only when ``WrappedNormal-QuadratureMaximumPoints``
  has its default value ``1048576`` and the deprecated key differs from its own
  default ``4096``; otherwise the new key wins.

The moments and the entropy are not computed when the density itself can only
be evaluated under its uniform limit, i.e. when
``WrappedNormal-MaxLatticeTerms`` is too small for the ellipsoidal lattice sums:
the moments of this uniform limit are not those of the wrapped variable, so a
``NotYetImplementedException`` is raised instead of a wrong value.

Examples
--------
Create a distribution on the circle:

>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> distribution = otexp.WrappedNormal([0.0], ot.CovarianceMatrix([[0.5]]))

Draw a sample:

>>> sample = distribution.getSample(5)
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::setMu
R"RAW(Accessor to the mean vector.

Parameters
----------
mu : sequence of float
    Mean vector, mapped onto the fundamental domain :math:`[-p/2,p/2]^n`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::getMu
R"RAW(Accessor to the mean vector.

Returns
-------
mu : :class:`~openturns.Point`
    Mean vector.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::setSigma
R"RAW(Accessor to the covariance matrix.

Parameters
----------
sigma : :class:`~openturns.CovarianceMatrix`
    Covariance matrix of the underlying normal distribution.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::getSigma
R"RAW(Accessor to the covariance matrix.

Returns
-------
sigma : :class:`~openturns.CovarianceMatrix`
    Covariance matrix of the underlying normal distribution.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::setMaxLatticeTerms
R"RAW(Accessor to the maximum number of lattice terms for exact sum.

Parameters
----------
maxTerms : int
    Maximum number of lattice terms for exact PDF sum (default: ``100000``).
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::getMaxLatticeTerms
R"RAW(Accessor to the maximum number of lattice terms for exact sum.

Returns
-------
maxTerms : int
    Maximum number of lattice terms for exact PDF sum.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::setPeriod
R"RAW(Accessor to the period.

Parameters
----------
period : float
    Common period of the wrapped coordinates, :math:`p > 0`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::WrappedNormal::getPeriod
R"RAW(Accessor to the period.

Returns
-------
period : float
    Common period of the wrapped coordinates.
)RAW"
