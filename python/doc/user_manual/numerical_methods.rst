=================
Numerical methods
=================

.. currentmodule:: openturns

Optimization
============

.. _optimization_algorithms:

Refer to :ref:`optimization_algorithm`.

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    OptimizationProblem
    NearestPointProblem
    LeastSquaresProblem
    experimental.LinearProgrammingProblem
    experimental.QuadraticProgrammingProblem
    experimental.ExceptionPenalizedProblem
    OptimizationAlgorithm
    OptimizationResult
    AbdoRackwitz
    Bonmin
    Ceres
    CMinpack
    Cobyla
    Dlib
    experimental.EfficientGlobalOptimization
    experimental.EfficientGlobalOptimizationCriterion
    experimental.EfficientGlobalOptimizationCriterionImplementation
    experimental.ExpectedImprovement
    HiGHS
    Ipopt
    experimental.LowerConfidenceBound
    MultiStart
    NLopt
    Pagmo
    experimental.ProbabilityImprovement
    experimental.PythonEfficientGlobalOptimizationCriterion
    experimental.SCIP
    SQP
    TNC
    experimental.WatsonBarnesCriterion

Non linear solvers
==================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    Solver
    LeastSquaresEquationsSolver

    :template: Solver.rst_t
    Bisection
    Brent
    Secant


Integration
===========

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    IntegrationAlgorithm
    FilonQuadrature
    experimental.CuhreIntegration
    SimplicialCubature
    ExperimentIntegration

.. autosummary::
    :toctree: _generated/
    :template: classWithPlot.rst_t

    GaussKronrod
    GaussLegendre
    FejerAlgorithm

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    GaussKronrodRule

.. autosummary::
    :toctree: _generated/
    :template: classWithPlot.rst_t

    NestedQuadrature

Transformations
===============

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    FFT
    KissFFT

    :template: classWithPlot.rst_t

    BoxCoxFactory
    BoxCoxTransform
    InverseBoxCoxTransform
    TrendFactory

    :template: class.rst_t

    TrendTransform
    InverseTrendTransform
    experimental.SlicedInverseRegression
    experimental.SlicedInverseRegressionResult

Spatial lookup
==============

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    NearestNeighbourAlgorithm
    KDTree
    NaiveNearestNeighbour
    NearestNeighbour1D
    RegularGridNearestNeighbour
    EnclosingSimplexAlgorithm
    NaiveEnclosingSimplex
    RegularGridEnclosingSimplex
    EnclosingSimplexMonotonic1D
    BoundingVolumeHierarchy

Classification
==============

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    Classifier

    :template: classWithPlot.rst_t

    MixtureClassifier
    MinimumVolumeClassifier

    :template: class.rst_t

    ExpertMixture

Combinatorial generators
========================

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    CombinatorialGenerator
    Combinations
    KPermutations
    Tuples

.. _least_squares_methods:

Least Squares problem resolution
================================

Refer to :ref:`least_squares`.

.. autosummary::
    :toctree: _generated/
    :template: class.rst_t

    LeastSquaresMethod
    CholeskyMethod
    SVDMethod
    QRMethod
    SparseMethod
    DesignProxy
