%define OT_Classifier_doc
R"RAW(Base class for classification algorithms.

A classifier assigns a point :math:`\vect{z} \in \Rset^{d_z}` to a particular
class within :math:`n_c` classes thanks to its method :math:`~openturns.Classifier.classify()`: 

.. math::
    :label: choiceClass

    k(\vect{z}) = \text{classify}(\vect{z}).

It also calculates the grade of :math:`\vect{z}` in the class :math:`k` for :math:`0 \leq k < n_c` with the method :meth:`grade()`.

The rules to define  :math:`k(\vect{z})` and to compute the grade are inherent to the classifier being used.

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
    A point  or set of points of dimension :math:`d_z` to classify.

Returns
-------
cls : int or :class:`~openturns.Indices`
    The class index of the input points, or indices of the classes of each points.

Notes
-----
The class is chosen according to a rule inherent ot the classifier being used."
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
    The class index, or class indices.

Returns
-------
grade : float or :class:`~openturns.Point`
    Grade or list of grades of each input point with respect to each class index"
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
