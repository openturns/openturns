%feature("docstring") OT::ExpertMixture
R"RAW(Expert mixture defining a piecewise function according to a classifier.

An expert mixture is a piecewise function :math:`\model: \Rset^{\inputDim}
\rightarrow  \Rset^{\outputDim}` defined by:

- a collection of functions :math:`f_i: \Rset^{\inputDim} \rightarrow \Rset^{\outputDim}` with :math:`0 \leq i < n_c`,
- a :class:`~openturns.Classifier` that classifies points within :math:`n_c` classes.

The piecewise function is defined by:

.. math::

    \model(\vect{x}) = f_{k(\vect{x})}(\vect{x})

where :math:`k(\vect{x})` is the class assigned to :math:`\vect{x}` by the classifier.

In the **supervised mode**, the assigned class :math:`k(\vect{x})` is defined by:

.. math::

   k(\vect{x}) = \argmax_k \text{grade}(\vect{z}_k(\vect{x}), k)

where the method :meth:`~openturns.Classifier.grade()` is defined by the classifier
and :math:`\vect{z}_k(\vect{x}) = (\vect{x}, f_k(\vect{x})) \in \Rset^{\inputDim + \outputDim}`.
Then the classifier must be able to classify points of dimension
:math:`d_z = \inputDim + \outputDim`.

In the **non-supervised mode**, the assigned class :math:`k(\vect{x})` is
given by the method :meth:`~openturns.Classifier.classify` of the classifier:

.. math::

   k(\vect{x}) = \textrm{classify}(\vect{x}).

Then the classifier must be able to classify points of dimension
:math:`d_z = \inputDim`.

Parameters
----------
experts : sequence of :class:`~openturns.Function`
    A collection of functions :math:`(f_i)_{0 \leq i < n_c}`.
classifier : :class:`~openturns.Classifier`
    A classifier.
supervised : bool
    Flag for the supervised mode.

    Default value is *True*.

Notes
-----
The number of experts must match the number of classes of the classifier.

When the classifier assigns the point to no class (i.e. returns the no-class
index :math:`n_c`), or when all the grades returned by the classifier are equal
to :math:`-\infty` (for example when the point lies outside the support of the
classifier distribution), evaluation raises an ``InvalidArgumentException``.
In particular, when the classifier is a
:class:`~openturns.MinimumVolumeClassifier`, the expert mixture is defined on
the positive-density region of its distribution: evaluating it at a zero-density
point raises an ``InvalidArgumentException``.

See also
--------
Classifier, MixtureClassifier

Examples
--------
>>> import openturns as ot
>>> R = ot.CorrelationMatrix(2)
>>> R[0, 1] = -0.99
>>> d1 = ot.Normal([-1.0, 1.0], [1.0, 1.0], R)
>>> R[0, 1] = 0.99
>>> d2 = ot.Normal([1.0, 1.0], [1.0, 1.0], R)
>>> distribution = ot.Mixture([d1, d2], [1.0]*2)
>>> classifier = ot.MixtureClassifier(distribution)
>>> f1 = ot.SymbolicFunction(['x'], ['-x'])
>>> f2 = ot.SymbolicFunction(['x'], ['x'])
>>> experts = [f1, f2]
>>> mixtureOfExperts = ot.ExpertMixture(experts, classifier)
>>> print(mixtureOfExperts([-0.3]))
[0.3]
>>> print(mixtureOfExperts([0.1]))
[0.1]
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ExpertMixture::getExperts
R"RAW(Accessor to the experts.

Returns
-------
experts : collection of :class:`~openturns.Function`
    The collection of functions :math:`(f_i)_{0 \leq i < n_c}`.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ExpertMixture::setExperts
R"RAW(Set the experts.

Parameters
----------
experts : sequence of :class:`~openturns.Function`
    The collection of functions :math:`(f_i)_{0 \leq i < n_c}`.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::ExpertMixture::getClassifier
"Accessor to the classifier.

Returns
-------
classifier : :class:`~openturns.Classifier`
    The classifier."

// ---------------------------------------------------------------------

%feature("docstring") OT::ExpertMixture::setClassifier
"Accessor to the classifier.

Parameters
----------
classifier : :class:`~openturns.Classifier`
    The classifier."
