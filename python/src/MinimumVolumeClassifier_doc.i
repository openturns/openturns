%feature("docstring") OT::MinimumVolumeClassifier
R"RAW(Classifier defined by a minimum volume level set.

A minimum volume classifier is a particular :class:`~openturns.Classifier` based on
the computation of the minimum volume level set of a distribution :math:`\vect{Z}` of dimension
:math:`d_z` which is continuous.

See :meth:`~openturns.Distribution.computeMinimumVolumeLevelSet()` to define the minimum volume
confidence domain :math:`A^*_{\alpha}` as the set of minimum volume and which measure is at least
:math:`\alpha` with respect to the probability distribution function of :math:`\vect{Z}`, denoted by
:math:`p`. Under some general conditions on :math:`p` (for example, no flat regions), it is defined by:

.. math::

    A^*_{\alpha} = \{ \vect{z} \in \Rset^{d_Z} \, | \, p(\vect{z}) \geq p_{\alpha} \}

where :math:`p_{\alpha}` is a certain constant, computed from :math:`p` and :math:`\alpha`.

The classifier considers :math:`n_c` confidence levels :math:`(\alpha_i)_{0 \leq i < n_c}` in :math:`[0,1]`, with:

.. math::
   :label: increasing_alphai

   \alpha_0 < \alpha_1 < \ldots < \alpha_{n_c-1}

Note that :eq:`increasing_alphai` implies that:

.. math::
   :label: decreasing_palphai

   p_{\alpha_0} \geq p_{\alpha_1} \geq \ldots \geq p_{\alpha_{n_c-1}}

Under the same conditions on :math:`p`, :eq:`decreasing_palphai` is strict.

Such a classifier classifies a point :math:`\vect{z} \in \Rset^{d_z}` within
:math:`(n_c+1)` classes. Method :meth:`classify` assigns the point :math:`\vect{z}` to the class
:math:`k(\vect{z})` defined by:

.. math::
   :label: choiceClassMVC

   k(\vect{z}) =
   \begin{cases}
       \argmin_{k =0, \ldots, n_c-1} \left \{ k, \log p(\vect{z}) > \log p_{\alpha_k} \right \} &  \textrm{if } \log p(\vect{z}) > \log p_{\alpha_{n_c-1}}, \\
        n_c & \textrm{otherwise.}
   \end{cases}

The grade of :math:`\vect{z}` in the class :math:`k` is computed
by the method :meth:`grade` as follows:

.. math::
   :label: gradeFormulaMVC

    \textrm{grade}(\vect{z}, k) =
    \begin{cases}
      \log p(\vect{z}) & \textrm{if} k = k(\vect{z}),\\
      -\infty & \textrm{otherwise}.
    \end{cases}

The :math:`-\infty` of the second branch is implemented as the opposite of the maximum real number
that can be represented by a computer. When :math:`p(\vect{z}) = 0`, :math:`\log p(\vect{z}) = -\infty`
and all the grades are equal to :math:`-\infty`: the maximum-grade rule is then degenerate and
:meth:`classify` returns the exterior class :math:`n_c`.
For a point with positive density, :eq:`gradeFormulaMVC` leads to:

.. math::

    k(\vect{z}) = \argmax_{k = 0,\ldots, n_c} \textrm{grade}(\vect{z},k).


Parameters
----------
mixtDist : :class:`~openturns.Distribution`
    A distribution.
alpha : sequence of float, unique and sorted
    Confidence levels :math:`(\alpha_i)_{0 \leq i < n_c}`.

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
    The values :math:`(p_{\alpha_i})_{0 \leq i < n_c}`.

Notes
-----
The thresholds :math:`(p_{\alpha_i})_{0 \leq i < n_c}` are computed as detailed in
:meth:`~openturns.Distribution.computeMinimumVolumeLevelSet`.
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
    A set of point to classify.

Returns
-------
cls : int or :class:`~openturns.Indices`
    The class index of the input point, or indices of the classes of each point.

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
inputSample : 2-d a sequence of float
    A set of point to grade.
k : int
    The class number.
classList : sequence of integer
    The list of class number.

Notes
-----
The grade of the point :math:`\vect{z}` with respect to the class :math:`k` is
defined in :eq:`gradeFormulaMVC`.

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
graph : :class:`~openturns.Graph`
    The value of the density function defining the frontier of the domain."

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
graph : :class:`~openturns.Graph`
    The value of the density function defining the frontier of the domain."

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::drawContourAndSample
R"RAW(Draw distribution contour and classified sample.

Parameters
----------
alpha : sequence of float
    Confidence levels :math:`(\beta_j)_{0 \leq j \leq N}` with :math:`\beta_j \in [0,1]`.
sample : :class:`~openturns.Sample`
    A sample to classify.
classes : sequence of int
    Classes that are plotted.

Returns
-------
graph : :class:`~openturns.Graph`
    Graph with density contours and classified sample.

Notes
-----
The graph draws the density contours associated to the levels
:math:`(\beta_j)_{0 \leq i < N}`. It also includes all the points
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
:meth:`~openturns.Distribution.computeMinimumVolumeLevelSet`.
)RAW"
