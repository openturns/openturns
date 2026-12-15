%feature("docstring") OT::MinimumVolumeClassifier
R"RAW(Classifier defined by a minimum volume level set.

A minimum volume classifier is a particular :class:`~openturns.Classifier` based on
the computation of the minimum volume level set of a distribution :math:`\vect{Z}` of dimension
:math:`d_z` which is continuous.

See :meth:`openturns.Distribution.computeMinimumVolumeLevelSet()` to define the minimum volume
confidence domain :math:`A^*_{\alpha}` as the set of minimum volume and which measure is at least
:math:`\alpha` with respect to the probability distribution function of :math:`\vect{Z}`, denoted by
:math:`p`. We show that it is defined by:

.. math::

    A^*_{\alpha} = \{ \vect{z} \in \Rset^{d_Z} \, | \, p(\vect{z}) \geq p_{\alpha} \}

where :math:`p_{\alpha}` is a certain constant, computed from :math:`p` and :math:`\alpha`.

The classifier considers :math:`n_c` confidence levels :math:`(\alpha_i)_{0 \leq i < n_c}` in :math:`[0,1]`, with:

.. math::
   :label: increasing_alphai

   \alpha_0 < \alpha_1 < \ldtos < \alpha_{n_c-1}

Note that :eq:`increasing_alphai` implies that:

.. math::
   :label: decreasing_palphai

   p_{\alpha_0} > \p_{\alpha_1} > \ldtos < \p_{\alpha_{n_c-1}}


Such a classifier classifies a point :math:`\vect{z} \in \Rset^{d_z}` within
:math:`n_c` classes. It assigns the class :math:`k(\vect{z})`
to :math:`\vect{z}` as follows:

.. math::
   :label: classifiy_MVC

   k(\vect{z}) = \argmin_{k} \left \{ k, \log p(\vect{z}) \geq p_\alpha \right \}


The grade of :math:`\vect{z}` in the class :math:`k` is computed
by the method :meth:`grade` as follows:

.. math::
   :label: gradeFormulaMVClassifier

   \text{grade}(\vect{z}, k) & \log p(\vect{z}) \quad \text{if } k = k(\vect{z}),\\
                             &  -\log p(\vect{z}) if not.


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
    The values :math:`p_{\alpha_i}`.

Notes
-----
The thresolds :math:`p_{\alpha_i}` are computed as detailed in
:meth:`openturns.Distribution.computeMinimumVolumeLevelSet()`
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
The class is chosen according to :eq:`classifiy_MVC`.)RAW"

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
defined in :eq:`gradeFormulaMVClassifier`.

In the first usage, it returns a real value that grades *inputPoint* with respect to
the class *k*.

In the second usage, it returns a :class:`~openturns.Point` that collects the
grades of the :math:`i^{th}` element of *inputSample* with respect to the
:math:`i^{th}` class of *classList*.)RAW"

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
"Draw distribution contour and classified sample.

Parameters
----------
alpha : sequence of float
    Confidence levels
sample : :class:`~openturns.Sample`
    A sample to classify.
classes : sequence of int
    Classes to select

Returns
-------
graph : :class:`~openturns.Graph`
    The value of the density function defining the frontier of the domain."

// ---------------------------------------------------------------------

%feature("docstring") OT::MinimumVolumeClassifier::getLevelSet
"LevelSet accessor.

Parameters
----------
i : int
    Index

Returns
-------
levelset : :class:`~openturns.LevelSet`
    The levelset defining the domain."
