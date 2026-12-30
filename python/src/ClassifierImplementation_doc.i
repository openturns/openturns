%define OT_Classifier_doc
R"RAW(Base class for classification algorithms.

A classifier assigns a point :math:`\vect{z} \in \Rset^{d_z}` to a particular
class within :math:`n_c` classes as follows:

- it calculates the grade of :math:`\vect{z}` in the class :math:`k` for :math:`0 \leq k < n_c` with the
  method :meth:`grade`,
- then it assigns :math:`\vect{z}` to the class :math:`k(\vect{z})` defined by:

.. math::
    :label: choiceClass

    k(\vect{z}) = \argmax_{k} \text{grade}(\vect{z},k),

where the maximum is assumed to be unique. If :math:`\vect{z}` belongs to no
class, then :math:`k(\vect{z}) = n_c`. Derived classifiers document their
tie-breaking rule and degenerate cases: for example,
:class:`~openturns.MixtureClassifier` keeps the lowest class index in case of
tie, whereas :class:`~openturns.MinimumVolumeClassifier` returns the no-class
index :math:`n_c` when :math:`\vect{z}` has zero density.


See also
--------
MixtureClassifier, MinimumVolumeClassifier, ExpertMixture

Notes
-----
The following :class:`~openturns.ResourceMap` key is used:

- ``Classifier-Parallel`` (``Bool``, default: ``true``)

)RAW"

%enddef
%feature("docstring") OT::ClassifierImplementation
OT_Classifier_doc

// ---------------------------------------------------------------------

%define OT_Classifier_getNumberOfClasses_doc
"Accessor to the number of classes.

Returns
-------
n_classes : int
    The number of classes :math:`n_c`."
%enddef
%feature("docstring") OT::ClassifierImplementation::getNumberOfClasses
OT_Classifier_getNumberOfClasses_doc


// ---------------------------------------------------------------------

%define OT_Classifier_classify_doc
"Classify points according to the classifier.

Parameters
----------
input : sequence of float or 2-d a sequence of float
    A point or set of points of dimension :math:`d_z` to classify.

Returns
-------
cls : int or :class:`~openturns.Indices`
    The class index of the input point, or indices of the classes of each point.
    The class index lies between :math:`0` and :math:`n_c - 1`, or is equal to
    :math:`n_c` if the point belongs to no class.

Notes
-----
The class is chosen according to a rule inherent to the classifier being used."
%enddef
%feature("docstring") OT::ClassifierImplementation::classify
OT_Classifier_classify_doc

// ---------------------------------------------------------------------

%define OT_Classifier_grade_doc
"Grade points according to the classifier.

Parameters
----------
inputPoint : sequence of float or 2-d a sequence of float
    A point or set of points to grade.
k : int or sequence of int
    The class index, or class indices, between :math:`0` and :math:`n_c - 1`.

Returns
-------
grade : float or :class:`~openturns.Point`
    Grade or list of grades of each input point with respect to each class index."
%enddef
%feature("docstring") OT::ClassifierImplementation::grade
OT_Classifier_grade_doc

// ---------------------------------------------------------------------

%define OT_Classifier_getDimension_doc
"Accessor to the dimension.

Returns
-------
dim : int
    The dimension :math:`d_z` of the data to be classified."
%enddef
%feature("docstring") OT::ClassifierImplementation::getDimension
OT_Classifier_getDimension_doc

// ---------------------------------------------------------------------

%define OT_Classifier_setParallel_doc
"Accessor to the parallel flag.

Parameters
----------
flag : bool
    Logical value telling if the classification and grading are done in parallel. 
"
%enddef
%feature("docstring") OT::ClassifierImplementation::setParallel
OT_Classifier_setParallel_doc

// ---------------------------------------------------------------------

%define OT_Classifier_isParallel_doc
"Accessor to the parallel flag.

Returns
-------
flag : bool
    Logical value telling if the parallel mode has been activated.
"
%enddef
%feature("docstring") OT::ClassifierImplementation::isParallel
OT_Classifier_isParallel_doc
