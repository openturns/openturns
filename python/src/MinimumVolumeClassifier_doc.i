%feature("docstring") OT::MinimumVolumeClassifier
R"RAW(Classifier defined by a minimum volume level set.

A minimum volume classifier is a particular :class:`~openturns.Classifier` based on
the computation of the minimum volume level set of a distribution :math:`\vect{Z}` of dimension
:math:`d_z` which is continuous.

See :meth:`~openturns.Distribution.computeMinimumVolumeLevelSetWithThreshold` to define the minimum volume
confidence domain :math:`A^*_{\alpha}` as the set of minimum volume and which measure is at least
:math:`\alpha` with respect to the probability density function of :math:`\vect{Z}`, denoted by
:math:`p`. Under some general conditions on :math:`p` (for example, no flat regions), it is defined by:

.. math::

    A^*_{\alpha} = \{ \vect{z} \in \Rset^{d_z} \, | \, p(\vect{z}) \geq p_{\alpha} \}

where :math:`p_{\alpha}` is a certain constant, computed from :math:`p` and :math:`\alpha`.

The classifier considers :math:`n_\ell` confidence levels :math:`(\alpha_i)_{0 \leq i < n_\ell}` in :math:`[0,1]`, with:

.. math::
   :label: increasing_alphai

   \alpha_0 < \alpha_1 < \ldots < \alpha_{n_\ell-1}

Note that :eq:`increasing_alphai` implies that:

.. math::
   :label: decreasing_palphai

   p_{\alpha_0} \geq p_{\alpha_1} \geq \ldots \geq p_{\alpha_{n_\ell-1}}

Under the same conditions on :math:`p`, :eq:`decreasing_palphai` is strict.

Such a classifier defines :math:`n_c = n_\ell + 1` classes, numbered from
:math:`0` to :math:`n_\ell`. Method :meth:`classify` assigns the point :math:`\vect{z}` to the class
:math:`k(\vect{z})` defined by:

.. math::
   :label: choiceClassMVC

   k(\vect{z}) =
   \begin{cases}
       \min \{ k \in \{0, \ldots, n_\ell-1\} \, | \, \log p(\vect{z}) > \log p_{\alpha_k} \} &  \textrm{if } \log p(\vect{z}) > \log p_{\alpha_{n_\ell-1}}, \\
       n_\ell & \textrm{if } 0 < p(\vect{z}) \leq p_{\alpha_{n_\ell-1}}, \\
       n_c & \textrm{if } p(\vect{z}) = 0.
   \end{cases}

The grade of :math:`\vect{z}` in the class :math:`k`, for :math:`0 \leq k < n_c`, is computed
by the method :meth:`grade` as follows:

.. math::
   :label: gradeFormulaMVC

    \textrm{grade}(\vect{z}, k) =
    \begin{cases}
      \log p(\vect{z}) & \textrm{if } p(\vect{z}) > 0 \textrm{ and } k = k(\vect{z}),\\
      -\infty & \textrm{otherwise}.
    \end{cases}

The :math:`-\infty` value is the actual value ``SpecFunc.LowestScalar``.
When :math:`p(\vect{z}) = 0`, :math:`\log p(\vect{z}) = -\infty` and all the grades are
equal to :math:`-\infty`; the maximum-grade rule is then degenerate and :meth:`classify`
returns the no-class index :math:`n_c`. For a point with positive density, only the
selected class receives the finite grade :math:`\log p(\vect{z})` while the other classes
receive :math:`-\infty`, so the maximum is unique and :eq:`gradeFormulaMVC` leads to:

.. math::

    k(\vect{z}) = \argmax_{k = 0,\ldots, n_c-1} \textrm{grade}(\vect{z},k).

Consequently, when this classifier is used by an
:class:`~openturns.ExpertMixture`:

- in non-supervised mode, the expert mixture is defined on the positive-density region of
  :math:`\vect{Z}`: all the grades of a zero-density point are equal to :math:`-\infty`
  (and :meth:`classify` returns the no-class index :math:`n_c`), so evaluating the expert
  mixture at such a point raises an ``InvalidArgumentException``;
- in supervised mode, each expert :math:`k` is evaluated on the augmented point
  :math:`(\vect{x}, f_k(\vect{x}))` and graded with respect to class :math:`k`;
  candidates with zero density receive the lowest grade and are skipped, and evaluation
  raises an ``InvalidArgumentException`` only when no candidate can be selected.

Parameters
----------
distribution : :class:`~openturns.Distribution`
    A distribution.
alpha : sequence of float, unique and sorted
    Confidence levels :math:`(\alpha_i)_{0 \leq i < n_\ell}`.

See also
--------
Classifier

Notes
-----

Examples
--------
>>> import openturns as ot
>>> R2 = ot.CorrelationMatrix(2)
>>> dists = [ot.Normal([-1.0, 2.0], [1.0]*2, R2), ot.Normal([1.0, -2.0], [1.5]*2, R2)]
>>> mixture = ot.Mixture(dists)
>>> sample = mixture.getSample(1000)
>>> distribution = ot.KernelSmoothing().build(sample)
>>> algo = ot.MinimumVolumeClassifier(distribution, [0.8])
>>> algo.classify(distribution.getMean())
0
>>> algo.classify([100.0]*2)
1
>>> sample = distribution.getSample(100)
>>> graph = algo.drawSample(sample, [0, 1])
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::getDistribution
R"RAW(Accessor to the distribution.

Returns
-------
dist : :class:`~openturns.Distribution`
    The distribution of :math:`\vect{Z}`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::getThreshold
R"RAW(Accessor to the threshold.

Returns
-------
threshold : :class:`~openturns.Point`
    The values :math:`(p_{\alpha_i})_{0 \leq i < n_\ell}`.

Notes
-----
The thresholds :math:`(p_{\alpha_i})_{0 \leq i < n_\ell}` are computed as detailed in
:meth:`~openturns.Distribution.computeMinimumVolumeLevelSetWithThreshold`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::classify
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
    :math:`n_c` if the point has zero density and thus belongs to no class.

Notes
-----
The class is chosen according to :eq:`choiceClassMVC`.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::grade
R"RAW(Grade points according to the classifier.

**Available usages**:

    grade(*inputPoint, k*)

    grade(*inputSample, classList*)

Parameters
----------
inputPoint : sequence of float
    A point to grade.
inputSample : 2-d sequence of float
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
defined in :eq:`gradeFormulaMVC`: at positive density, only the selected class has a
finite grade and all the other classes get ``SpecFunc.LowestScalar``; at zero
density, all the classes get ``SpecFunc.LowestScalar``.

In the first usage, it returns a real value that grades *inputPoint* with respect to
the class *k*.

In the second usage, it returns a :class:`~openturns.Point` that collects the
grades of the :math:`i^{th}` element of *inputSample* with respect to the
:math:`i^{th}` class of *classList*.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::drawContour
"Draw distribution contours.

Parameters
----------
alpha : sequence of float
    Confidence levels

Returns
-------
graph : :class:`~openturns.GridLayout`
    Grid layout with density contours."

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::drawSample
"Draw classified sample.

Parameters
----------
sample : :class:`~openturns.Sample`
    A sample to classify.
classes : sequence of int
    Classes to select

Returns
-------
graph : :class:`~openturns.GridLayout`
    Grid layout with classified sample."

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::drawContourAndSample
R"RAW(Draw distribution contour and classified sample.

Parameters
----------
alpha : sequence of float
    Confidence levels :math:`(\beta_j)_{0 \leq j < N}` with :math:`\beta_j \in [0,1]`.
sample : :class:`~openturns.Sample`
    A sample to classify.
classes : sequence of int
    Classes that are plotted.

Returns
-------
graph : :class:`~openturns.GridLayout`
    Grid layout with density contours and classified sample.

Notes
-----
The graph draws the density contours associated to the levels
:math:`(\beta_j)_{0 \leq j < N}`. It also includes all the points
of the sample that are assigned to one of the classes which index
has been selected in *classes*. The points that
are classified in other classes are not plotted.

It is advised to use :math:`\beta_j = \alpha_j` where the levels :math:`\alpha_j` are
those defining the Minimum Volume Classifier.
)RAW"

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::getLevelSet
R"RAW(LevelSet accessor.

Parameters
----------
i : int
    Index

Returns
-------
levelset : :class:`~openturns.LevelSet`
    The levelset defining the domain.

Notes
-----
The level sets are computed as detailed in
:meth:`~openturns.Distribution.computeMinimumVolumeLevelSetWithThreshold`.
)RAW"
