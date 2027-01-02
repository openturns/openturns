// SWIG file experimental_module.i

%module(package="openturns", docstring="Experimental features.") experimental


%{
#include "openturns/OTconfig.hxx"
#include "openturns/OTAlgorithm.hxx"
#include "openturns/OTBase.hxx"
#include "openturns/OTModel.hxx"
#include "openturns/OTDistribution.hxx"
#include "openturns/OTProcess.hxx"
#include "openturns/OTWeightedExperiments.hxx"
#include "openturns/OTOrthogonalBasis.hxx"
#include "openturns/OTMetaModel.hxx"
#include "openturns/OTSimulation.hxx"
#include "openturns/OTSolver.hxx"
#include "openturns/OTStat.hxx"
%}

%include typemaps.i
%include OTtypes.i
%include OTexceptions.i
%include std_vector.i

/* Base/Type */
%include BaseTypCollection.i
%import typ_module.i
%include SparseMatrix.i

/* Base/Func */
%include BaseFuncCollection.i
%import base_module.i

/* Base/Stat */
%import statistics_module.i

/* Base/Optim */
%import optim_module.i
%import optim_module.i
%include LinearProgrammingProblem.i
%include QuadraticProgrammingProblem.i
%include SCIP.i

/* Base/Algo */
%import algo_module.i
%include SlicedInverseRegressionResult.i
%include SlicedInverseRegression.i
%include CuhreIntegration.i

/* Uncertainty/Distribution */
%include UncertaintyModelCopulaCollection.i
%import model_copula_module.i
%import dist_bundle2_module.i
%import dist_bundle3_module.i

/* Uncertainty/Algorithm/OrthogonalBasis */
/* GaussLPQuadratureRule derives from WeightedExperimentImplementation, so the
   weighted experiment module must be imported before the orthonormal basis
   classes. */
%import weightedexperiment_module.i
%import orthogonalbasis_module.i
%import UncertaintyOrthogonalBasisTemplateDefs.i
%include BasisOrthonormalizationAlgorithm.i
%include GaussLPQuadratureRule.i
%include GaussLPQuadrature.i
%include BasisOrthonormalizationFactory.i

/* Uncertainty/Algorithm/WeightedExperiment */
%include UncertaintyWeightedExperimentTemplateDefs.i
%include FejerExperiment.i
%include ChristoffelSubsampleExperiment.i

/* Uncertainty */
%import metamodel_module.i

/* Base/Func (Basis, Function, Sample) */
%import func_module.i

/* Uncertainty/Algorithm/Simulation (EventSimulation, ProbabilitySimulationResultImplementation) */
%import simulation_module.i

/* Uncertainty/Process */
%import model_process_module.i
%include CirculantEmbeddingGaussianProcess.i
%include P1InterpolatedProcess.i

/* Base/Stat */
%include CurlFreeModel.i
%include DivFreeModel.i

/* Uncertainty/Distribution */
// ArchimedeanCopulaFactory is wrapped in the model_copula module so that the
// historical copula factories deriving from it keep their base class; re-export
// it here to keep the openturns.experimental API.
%pythoncode %{
from openturns.model_copula import ArchimedeanCopulaFactory
%}
%include ChristoffelDistribution.i
%include CumulativeDistributionNetworkFactory.i
%include Kent.i
%include KentFactory.i
%include MarginalUniformOrderStatistics.i
%include MultivariateUniform.i
%include MultivariateUniformFactory.i
%include MultivariateHypergeometric.i
%include MultivariateHypergeometricFactory.i
%include MultivariatePolya.i
%include MultivariatePolyaFactory.i
%include Nelsen1Copula.i
%include Nelsen1CopulaFactory.i
%include Joe93Copula.i
%include Joe93CopulaFactory.i
%include Nelsen2Copula.i
%include Nelsen2CopulaFactory.i
%include Nelsen3Copula.i
%include Nelsen3CopulaFactory.i
%include Nelsen4Copula.i
%include Nelsen5Copula.i
%include Nelsen6Copula.i
%include Nelsen7Copula.i
%include Nelsen8Copula.i
%include GenestGhoudiCopula.i
%include GenestGhoudiCopulaFactory.i
%include Nelsen9Copula.i
%include Nelsen10Copula.i
%include Nelsen11Copula.i
%include Nelsen12Copula.i
%include Nelsen13Copula.i
%include Nelsen14Copula.i
%include Nelsen15Copula.i
%include GumbelBarnettCopula.i
%include Nelsen15CopulaFactory.i
%include Nelsen10CopulaFactory.i
%include Nelsen14CopulaFactory.i
%include Nelsen13CopulaFactory.i
%include Nelsen12CopulaFactory.i
%include Nelsen11CopulaFactory.i
%include Nelsen9CopulaFactory.i
%include Nelsen8CopulaFactory.i
%include Nelsen7CopulaFactory.i
%include Nelsen6CopulaFactory.i
%include Nelsen5CopulaFactory.i
%include Nelsen4CopulaFactory.i
%include GumbelBarnettCopulaFactory.i
%include PiecewiseLinearDistribution.i
%include TruncatedDistributionFactory.i
%include SquaredNormalFactory.i
%include InverseGammaFactory.i
%include VonMisesFisher.i
%include VonMisesFisherFactory.i
%include Bingham.i
%include BinghamFactory.i
%include ManifoldImplementation.i
%include Manifold.i
%include ManifoldMappedDistribution.i
%include SphereManifold.i
%include SO3Manifold.i
%include MatrixFisher.i
%include MatrixFisherFactory.i
%include PushForwardDistribution.i
%include PushForwardOverMesh.i
%include RatioDistribution.i
%include UniformOverMeshFactory.i
%include RiemannianGaussian.i
%include RiemannianGaussianFactory.i
%include WrappedNormal.i
%include WrappedNormalFactory.i

/* Base/Stat */
// HODLR wrappers live in the statistics module (like HMatrix) so that
// CovarianceModel/GaussianProcessFitter methods using HODLR types compile;
// re-export them here to keep the openturns.experimental API.
%pythoncode %{
from openturns.statistics import HODLRMatrix, HODLRMatrixFactory, HODLRMatrixImplementation, HODLRMatrixParameters
%}

/* Uncertainty/Algorithm/Metamodel */
%include LinearModelValidation.i
%include EfficientGlobalOptimization.i
%include GaussianProcessRegressionCrossValidation.i
%include SparseExpansion.i

/* Uncertainty/Algorithm/Simulation (experimental active-learning reliability) */
%include ActiveLearningReliabilityFunctionImplementation.i
%include ActiveLearningReliabilityFunction.i
%include ActiveLearningUFunction.i
%include ActiveLearningEFFFunction.i
%include ActiveLearningGMMFunction.i
%include ActiveLearningReliabilityResult.i
%include ActiveLearningReliabilityAlgorithm.i

/* Base/Func */
%include ExceptionPenalizedEvaluation.i
%include MemoizePointToFieldFunction.i

/* Base/Optim */
%include ExceptionPenalizedProblem.i
