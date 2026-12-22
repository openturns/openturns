%feature("docstring") OT::MixtureClassifier
R"RAW(Particular classifier based on a mixture distribution.

A mixture classifier is a particular :class:`~openturns.Classifier` based on
a :class:`~openturns.Mixture` distribution :math:`\vect{Z}` of dimension :math:`d_z` which is continuous or discrete.

Thus:

- either all the atoms :math:`\vect{Z}_k` are continuous: if we denote by :math:`(p_k, w_k)` the probability density
   function and the weight of the atom :math:`k`, then the probability density function of the mixture is defined by:

.. math::

    p(\vect{z} ) = \sum_{k=0}^{n_c-1} w_k p_k (\vect{z})

- or all the atoms :math:`\vect{Z}_k` are discrete, then the probability mass function of the mixture is defined
  by:

.. math::

    \Prob{\vect{Z} = \vect{z}} = \sum_{k=0}^{n_c-1} w_k \Prob{\vect{Z}_k = \vect{z}}

Such a classifier classifies a point :math:`\vect{z} \in \Rset^{d_z}` within
:math:`n_c` classes. The grade of :math:`\vect{z}` in the class :math:`k` is computed
by the method :meth:`grade` as follows:

.. math::
   :label: gradeFormula

    \text{grade}(\vect{z}, k) =
    \begin{cases}
      \log w_k p_k (\vect{z}) & \textrm{if the mixture is continuous},\\
      \log w_k \Prob{\vect{Z}_k = \vect{z}} & \textrm{if the mixture is discrete}.
    \end{cases}

Then the method :meth:`classify` assigns the point :math:`\vect{z}` to the class
:math:`k(\vect{z})` defined by:

.. math::
    :label: choiceClassMixture

    k(\vect{z}) = \argmax_{k = 0, \ldots, n_c-1} \text{grade}(\vect{z},k).

In case of a tie, the lowest class index is kept. If the point :math:`\vect{z}`
belongs to no class (i.e. all its grades are equal to :math:`-\infty`),
:meth:`classify` returns the no-class index :math:`n_c`.

Parameters
----------
mixtDist : :class:`~openturns.Mixture`
    A mixture distribution of dimension :math:`d_z` which is continuous or discrete.

See also
--------
Classifier, ExpertMixture

)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureClassifier::classify
R"RAW(Classify points according to the classifier.

**Available usages**:

    classify(*inputPoint*)

    classify(*inputSample*)

Parameters
----------
inputPoint : sequence of float
    A point to classify.
inputSample : 2-d a sequence of float
    A set of points to classify.

Returns
-------
cls : int or :class:`~openturns.Indices`
    The class index of the input point, or indices of the classes of each point.
    The class index lies between :math:`0` and :math:`n_c - 1`, or is equal to
    :math:`n_c` if the point belongs to no class.

Notes
-----
The class is chosen according to :eq:`choiceClassMixture`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureClassifier::grade
R"RAW(Grade points according to the classifier.

**Available usages**:

    grade(*inputPoint, k*)

    grade(*inputSample, classList*)

Parameters
----------
inputPoint : sequence of float
    A point to grade.
inputSample : 2-d a sequence of float
    A set of points to grade.
k : int
    The class number.
classList : sequence of integer
    The list of class numbers.

Returns
-------
grade : float or :class:`~openturns.Point`
    The grade of the input point, or the list of grades of each input point
    with respect to its associated class.

Notes
-----
The grade of the point :math:`\vect{z}` with respect to the class :math:`k` is
defined in :eq:`gradeFormula`.

In the first usage, it returns a real value that grades *inputPoint* with respect to
the class *k*.

In the second usage, it returns a :class:`~openturns.Point` that collects the
grades of the :math:`i^{th}` element of *inputSample* with respect to the
:math:`i^{th}` class of *classList*.)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureClassifier::getMixture
"Accessor to the mixture distribution.

Returns
-------
mixtDist : :class:`~openturns.Mixture`
    The mixture distribution."

// ---------------------------------------------------------------------

%feature("docstring") OT::MixtureClassifier::setMixture
"Accessor to the mixture distribution.

Parameters
----------
mixtDist : :class:`~openturns.Mixture`
    A mixture distribution of dimension :math:`d_z` which is continuous or discrete."
