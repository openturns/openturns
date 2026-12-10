%feature("docstring") OT::Mixture
R"RAW(Build a linear combination of cumulative distribution functions.

A Mixture distribution is defined by the collection of :math:`N` distributions of dimension
:math:`\inputDim` and
:math:`N` weights :math:`(w_1, \dots, w_N)` such that :math:`w_i \geq 0` and :math:`\sum_{i=1}^N w_i = 1`.


The cumulative distribution function of the Mixture distribution is defined from the cumulative distribution
functions :math:`F_i` of the atoms which can be continuous or discrete:

.. math::
    :label: cdf_mixture

    F(\vect{x}) =  \sum_{i=1}^N w_i F_i(\vect{x}), \quad \vect{x} \in \Rset^{\inputDim}.


If all the atoms are continuous, then the mixture distribution
is continuous and its probability density function is defined by:

.. math::
    :label: pdf_mixture_continuous

    p(\vect{x}) =  \sum_{i=1}^N w_i p_i(\vect{x}).

If all the atoms :math:`\vect{X}_i` are  discrete, then the mixture distribution :math:`\vect{X}` is discrete and
its probability distribution function is defined by:

.. math::
    :label: pdf_mixture_discrete

    \Prob{\vect{X} = \vect{x}} =  \sum_{i=1}^N w_i \Prob{\vect{X}_i =\vect{x}}.

IF some atoms are continuous while others are discrete, only the  cumulative distribution function :eq:`cdf_mixture` is defined.

Parameters
----------
collDist : sequence of :class:`~openturns.Distribution`,
    A collection of :math:`N` distributions.
weights : sequence of float, optional
    A weight collection :math:`(w_1, l\dots, w_N)`, with :math:`w_i \geq 0`.
    
    Default walue is :math:`w_i = 1` for all :math:`i`.

Notes
-----
If :math:`\sum_{i=1}^N w_i \not = 1`, then the weights are automatically normalized by :math:`\sum_{i=1}^N w_i`.

The following :class:`~openturns.ResourceMap` keys are used:

- ``Mixture-LargeSize`` (``UnsignedInteger``, default: ``20``): the PDF and the CDF are computed by interpolation if the number of atoms is smaller than this threshold.
- ``Mixture-PDFCDFDiscretization`` (``UnsignedInteger``, default: ``1000``): number of points of the discretization used by the interpolation.
- ``Mixture-SmallSize`` (``UnsignedInteger``, default: ``50``): the PDF and the CDF are computed by interpolation if the number of atoms is greater than this threshold.
- ``Mixture-SmallWeight`` (``Scalar``, default: ``1e-12``): an atom with relative weight smaller than this threshold is neglected.

Examples
--------
Create a *Mixture*:

>>> import openturns as ot
>>> collDist = [ot.Triangular(1.0, 2.0, 4.0), ot.Normal(-1.0, 1.0), ot.Uniform(5.0, 6.0)]
>>> weight = [0.4, 1.0, 0.2]
>>> myMixture = ot.Mixture(collDist, weight)
)RAW"

// ---------------------------------------------------------------------
%feature("docstring") OT::Mixture::getDistributionCollection
"Accessor to the distribution collection.

Returns
-------
collDist : :class:`~openturns.Distribution`,
    The :math:`N` atoms."

// ---------------------------------------------------------------------
%feature("docstring") OT::Mixture::setDistributionCollection
"Set the distribution collection.

Parameters
----------
collDist : :class:`~openturns.Distribution`,
    The  :math:`N` atoms."

// ---------------------------------------------------------------------
%feature("docstring") OT::Mixture::getWeights
R"RAW(Get the weights.

Returns
-------
weights : :class:`~openturns.Point`
    The weights :math:`(w_1, l\dots, w_N)`.

Notes
-----
If the Mixture has been built from non normalized weights, the method returns the normalized weights.)RAW"



// ---------------------------------------------------------------------
%feature("docstring") OT::Mixture::setWeights
R"RAW(Set the weights.

Parameters
----------
weights : sequence of float,
    The weights :math:`(w_1, l\dots, w_N)`.

Notes
-----
The weights can be non normalized.)RAW"

// ---------------------------------------------------------------------
%feature("docstring") OT::Mixture::computeLogPDF
R"RAW(Compute the logarithm of the probability density function.

Parameters
----------
x : sequence of float
    Point at which the log-PDF is evaluated.

Returns
-------
logPDF : float
    Logarithm of the mixture density.
    The atoms are accumulated with a log-sum-exp, so the result remains
    finite when every individual density has underflowed.

Notes
-----
The method can be used only if the mixture is continuous and then relation :eq:`pdf_mixture_continuous` or
if the mixture is discrete and then relation :eq:`pdf_mixture_discrete`.
)RAW"
