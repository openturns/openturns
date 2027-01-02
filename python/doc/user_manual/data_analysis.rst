=============
Data analysis
=============

.. currentmodule:: openturns

Sample
======

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    Sample
    SamplePartition

.. _parametric_distribution_factories:

Building distributions from samples
===================================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    DistributionFactory
    DistributionFactoryResult
    DistributionFactoryLikelihoodResult
    ProfileLikelihoodResult
    CovariatesResult
    TimeVaryingResult
    experimental.MixtureFactoryResult

    :template: DistributionFactory.rst_t

    ArcsineFactory
    BernoulliFactory
    BetaFactory
    BinomialFactory

    :template: DistributionFactory.rst_t
    experimental.BinghamFactory

    :template: DistributionFactory.rst_t
    BurrFactory
    ChiFactory
    ChiSquareFactory
    experimental.CumulativeDistributionNetworkFactory
    DiracFactory
    DirichletFactory
    ExponentialFactory
    FiniteDiscreteDistributionFactory
    FisherSnedecorFactory
    FrechetFactory
    GammaFactory
    GeneralizedExtremeValueFactory
    GeneralizedParetoFactory
    GeometricFactory
    GumbelFactory
    HistogramFactory

    :template: class.rst_t

    experimental.InverseGammaFactory

    :template: DistributionFactory.rst_t

    InverseNormalFactory
    experimental.KentFactory

    :template: classWithPlot.rst_t

    KernelSmoothing

    :template: DistributionFactory.rst_t

    LaplaceFactory

    :template: class.rst_t

    LeastSquaresDistributionFactory

    :template: DistributionFactory.rst_t

    LogisticFactory
    LogNormalFactory
    LogUniformFactory

    :template: class.rst_t

    MaximumLikelihoodFactory

    :template: DistributionFactory.rst_t

    MeixnerDistributionFactory

    :template: DistributionFactory.rst_t
    experimental.MatrixFisherFactory

    :template: classWithPlot.rst_t
    experimental.UniformOverMeshFactory

    :template: class.rst_t

    MethodOfMomentsFactory

    :template: class.rst_t
    experimental.MixtureFactory

    :template: DistributionFactory.rst_t

    MultinomialFactory

    :template: DistributionFactory.rst_t

    experimental.MultivariateHypergeometricFactory
    experimental.MultivariatePolyaFactory

    :template: DistributionFactory.rst_t

    PolyaFactory
    NormalFactory
    ParetoFactory
    PoissonFactory

    :template: class.rst_t

    QuantileMatchingFactory

    :template: DistributionFactory.rst_t

    RayleighFactory

    :template: DistributionFactory.rst_t
    experimental.RiemannianGaussianFactory

    :template: class.rst_t

    RiceFactory

    :template: DistributionFactory.rst_t

    SkellamFactory
    SmoothedUniformFactory
    StudentFactory
    TrapezoidalFactory
    TriangularFactory
    TruncatedNormalFactory

    :template: class.rst_t

    experimental.SquaredNormalFactory
    experimental.TruncatedDistributionFactory

    :template: DistributionFactory.rst_t

    UniformFactory
    VonMisesFactory
    experimental.VonMisesFisherFactory
    experimental.MultivariateUniformFactory
    experimental.WrappedNormalFactory
    WeibullMinFactory
    WeibullMaxFactory

Mixture estimation and the ``otmixmod`` module
----------------------------------------------

The :class:`~openturns.experimental.MixtureFactory` class estimates a mixture of
joint distributions from a sample, selects the number of components over a grid
and returns the diagnostics of the fit. The objective is to replace the
``MixtureFactory`` class of the ``otmixmod`` module, which relies on the MIXMOD
external library. The two classes do not share their API, so a script which uses
``otmixmod`` has to be adapted:

- ``otmixmod.MixtureFactory.build`` becomes
  :meth:`~openturns.experimental.MixtureFactory.buildAsMixture`, which returns
  the mixture and a :class:`~openturns.experimental.MixtureFactoryResult`
  holding the labels, the responsibilities, the criteria and the convergence
  state, instead of returning the labels and a three value vector;
- the number of components, the initialization and the model type are set on the
  factory (:meth:`~openturns.experimental.MixtureFactory.setNbClusters`,
  :meth:`~openturns.experimental.MixtureFactory.setInitialization`,
  :meth:`~openturns.experimental.MixtureFactory.setModelTypes`) instead of being
  read from an ``otmixmod`` strategy object;
- :meth:`~openturns.experimental.MixtureFactory.BuildClusters` keeps the
  signature of the ``otmixmod`` static helper of the same name, so the partition
  of a labelled sample does not need to be rewritten.

Two of the MIXMOD Gaussian models have a counterpart here: the diagonal
covariance, which the ``INDEPENDENT`` structure gives with the normal marginal
family, and the full covariance, which the ``FREE`` structure gives with the
normal marginal and copula families, since a normal copula with normal marginals
is a multivariate normal. The component proportions are estimated, or fixed to
:math:`1/K` with ``EQUAL_PROPORTIONS``. The volume, shape and orientation
constraints of the MIXMOD models are not covered: they are the subject of a
``GaussianMixtureFactory`` class, which will cover the MIXMOD Gaussian models.
The ``otmixmod`` module stays available until then, and is deprecated once that
class is released.

Building copulas from samples
=============================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    AliMikhailHaqCopulaFactory
    BernsteinCopulaFactory

    :template: DistributionFactory.rst_t

    ClaytonCopulaFactory

    :template: class.rst_t

    FarlieGumbelMorgensternCopulaFactory

    :template: DistributionFactory.rst_t

    FrankCopulaFactory
    GumbelCopulaFactory
    IndependentCopulaFactory
    NormalCopulaFactory
    PlackettCopulaFactory
    StudentCopulaFactory

Statistical tests
=================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    TestResult

Goodness-of-fit metrics & tests
-------------------------------

.. autosummary::
    :toctree: _generated/
    :template: function.rst_t

    FittingTest.AIC
    FittingTest.AICC
    FittingTest.AndersonDarling
    FittingTest.BIC
    FittingTest.ChiSquared
    FittingTest.ComputeKolmogorovStatistics
    FittingTest.CopulaCramerVonMises
    FittingTest.CopulaKolmogorov
    FittingTest.Kolmogorov
    FittingTest.Lilliefors
    NormalityTest.AndersonDarlingNormal
    NormalityTest.CramerVonMisesNormal

Graphical tests
---------------

.. autosummary::
    :toctree: _generated/
    :template: functionWithPlot.rst_t

    VisualTest.DrawCDFplot
    VisualTest.DrawPairsWithGrid
    VisualTest.DrawHenryLine
    VisualTest.DrawInsideOutside
    VisualTest.DrawKendallPlot
    VisualTest.DrawLinearModel
    VisualTest.DrawLinearModelResidual
    VisualTest.DrawLowerTailDependenceFunction
    VisualTest.DrawLowerExtremalDependenceFunction
    VisualTest.DrawPairs
    VisualTest.DrawPairsMarginals
    VisualTest.DrawPairsXY
    VisualTest.DrawParallelCoordinates
    VisualTest.DrawPPplot
    VisualTest.DrawQQplot
    VisualTest.DrawUpperTailDependenceFunction
    VisualTest.DrawUpperExtremalDependenceFunction

    :template: class.rst_t
    GeneralizedExtremeValueValidation
    GeneralizedParetoValidation

Hypothesis tests
----------------

.. autosummary::
    :toctree: _generated/
    :template: function.rst_t

    HypothesisTest.ChiSquared
    HypothesisTest.LikelihoodRatioTest
    HypothesisTest.FullPearson
    HypothesisTest.FullSpearman
    HypothesisTest.PartialPearson
    HypothesisTest.PartialSpearman
    HypothesisTest.Pearson
    HypothesisTest.Spearman
    HypothesisTest.TwoSamplesKolmogorov

Linear model tests
------------------

.. autosummary::
    :toctree: _generated/
    :template: function.rst_t

    LinearModelTest.LinearModelFisher
    LinearModelTest.LinearModelResidualMean
    LinearModelTest.LinearModelHarrisonMcCabe
    LinearModelTest.LinearModelBreuschPagan
    LinearModelTest.LinearModelDurbinWatson
    LinearModelTest.FullRegression
    LinearModelTest.PartialRegression

Model selection
---------------

.. autosummary::
    :toctree: _generated/
    :template: function.rst_t

    FittingTest.BestModelAIC
    FittingTest.BestModelAICC
    FittingTest.BestModelBIC
    FittingTest.BestModelChiSquared
    FittingTest.BestModelKolmogorov
    FittingTest.BestModelLilliefors

Iterative statistics
====================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    IterativeAlgorithm
    IterativeExtrema
    IterativeMoments
    IterativeThresholdExceedance

Quantile confidence
===================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    QuantileConfidence
