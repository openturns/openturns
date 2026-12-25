//                                               -*- C++ -*-
/**
 *  @brief Factory for a mixture of joint distributions built from a marginal
 *  family and a copula family
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */
#include "openturns/Collection.hxx"
#include "openturns/Cobyla.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/DistributionFactory.hxx"
#include "openturns/DistributionFactoryLikelihoodResult.hxx"
#include "openturns/Exception.hxx"
#include "openturns/IndependentCopula.hxx"
#include "openturns/Indices.hxx"
#include "openturns/Interval.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/MaximumLikelihoodFactory.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/MixtureFactory.hxx"
#include "openturns/MixtureFactoryResult.hxx"
#include "openturns/NormalCopulaFactory.hxx"
#include "openturns/NormalFactory.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Point.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"

#include <algorithm>
#include <cmath>


BEGIN_NAMESPACE_OPENTURNS

namespace
{
/*
 * Table of contents
 *
 * - constants and small helpers
 * - structures: Parameters, State, Workspace, Candidate, Context
 * - forward declarations
 * - the public methods of MixtureFactory
 * - the E-step
 * - the M-step
 * - the stages and the initialization
 * - the criteria and the selection
 * - the construction
 *
 * The machinery below the public methods is made of free functions taking an
 * explicit Context: no class carries the behaviour of the estimation, and no
 * internal declaration leaves this file.
 */

/* Save the ambient random generator state, seed the stream with the seed of the
 * factory for the duration of a fit, and restore the saved state on
 * destruction, including on exception: a fit is reproducible with the seed of
 * the factory and leaves the process-wide stream of the caller unchanged. The
 * grid reseeds the stream for every cell with a value derived from the factory
 * seed, so the result of a cell does not depend on the evaluation order. */
class RandomGeneratorSeedGuard
{
public:
  explicit RandomGeneratorSeedGuard(const UnsignedInteger seed)
    : savedState_(RandomGenerator::GetState())
  {
    RandomGenerator::SetSeed(seed);
  }
  ~RandomGeneratorSeedGuard()
  {
    try
    {
      RandomGenerator::SetState(savedState_);
    }
    catch (...)
    {
      // Nothing to do: never throw in a destructor
    }
  }
private:
  RandomGeneratorState savedState_;
};

/** The parameter part of a fitted candidate, without the responsibilities.
 *
 * The monotonicity guard of the EM loop saves and restores this subset only:
 * the responsibilities and the labels are recomputed from the parameters by
 * a final E-step, so copying them back would be both useless and wrong.
 *
 * The dependence structure is carried by the copulas themselves, one fitted
 * copula instance per component: the INDEPENDENT structure is an instance of
 * the independent copula of the right dimension per component, the COMMON
 * structure is the same parameter vector copied into K instances of the
 * family, the FREE structure is K distinct parameter vectors. Nothing here
 * is a correlation matrix: a copula family is not required to be parameterized
 * by one.
 */
struct Parameters
{
  /** Mixture weights, size K, positive, summing to one */
  Point weights;
  /** Marginal of component k at coordinate j, index k * d + j */
  Collection<Distribution> marginals;
  /** Copula of each component */
  Collection<Distribution> copulas;
};

/** One fitted candidate: the parameters, the E-step output and the diagnostics. */
struct State
{
  /** The parameter part of the state, the only part the monotonicity guard
   * saves and restores */
  Parameters parameters;
  /** Responsibilities, n rows of K nonnegative entries summing to one */
  Sample responsibilities;
  /** MAP label of each observation, in 0..K-1 */
  Indices labels;
  /** Observed log-likelihood of the mixture */
  Scalar logLikelihood = SpecFunc::LowestScalar;
  /** Classification log-likelihood, the CEM objective: the sum over the
   * observations of the component log-density of their MAP label. Every
   * E-step computes it; EM and SEM do not use it, but the criteria report it. */
  Scalar completedLogLikelihood = SpecFunc::LowestScalar;
  /** Iterations actually performed, summed over the stages of the chain */
  UnsignedInteger iterations = 0;
  /** Whether the last stage of the chain met its stopping rule */
  Bool converged = false;
};

/** Scratch arrays of one cell, allocated once with the sample size, the
 * dimension and the number of components, and reused across the iterations and
 * the stages of the chain of that cell. The workspace belongs to the cell and
 * dies at the end of the cell loop, before the next cell: peak memory is one
 * workspace, plus the states of the grid. */
struct Workspace
{
  /** Component log-densities a_ik, n x K */
  Sample componentLogDensities;
  /** Log of the mixture density, n entries */
  Point logMixtureDensity;
  /** Log of the mixture weights, K entries */
  Point logWeights;
  /** Uniform scores of every component, one n x d sample per component; filled
   * by the E-step and used by the copula M-step, which optimizes the components
   * jointly and therefore needs all the scores at once */
  Collection<Sample> componentUniformScores;
  /** Soft responsibilities of the last E-step, n x K; the CEM and the SEM
   * stages overwrite state.responsibilities with hard labels before the M-step,
   * so the empty-component rule of the guard needs this copy, which is never
   * overwritten by the hard labels */
  Sample softResponsibilities;
};

/** The sample, the configuration of the factory and the diagnostic of the last
 * failed size check. It is an aggregate with no behaviour: the free functions
 * of the machinery take it as their explicit first argument, so that nothing
 * of the fit is hidden in a member variable. The diagnostic is reused by the
 * caller which turns a failed check into the reason of an infeasible cell. */
struct Context
{
  /** The sample of the fit, owned by the caller for the whole fit */
  const Sample & sample;
  /** The factory whose configuration every stage reads */
  const MixtureFactory & factory;
  /** The reason of the last failed component size check, empty when the last
   * check passed */
  String feasibilityDiagnostic;
};

/** A cell of the model selection grid: one number of components, one copula
 * structure, one algorithm chain. The requested and effective models can
 * differ when a requested structure is degenerate for the given copula family,
 * for example a COMMON structure on a family whose parameter space is empty. */
struct Candidate
{
  /** Number of components */
  UnsignedInteger nbClusters = 0;
  /** Model as requested by the user */
  MixtureFactory::ModelType requestedModel = MixtureFactory::INDEPENDENT;
  /** Model actually optimized, after the degenerate structure rule */
  MixtureFactory::ModelType effectiveModel = MixtureFactory::INDEPENDENT;
  /** Fitted state */
  State state;
  /** Bayesian Information Criterion, divided by the sample size so that it is
   * comparable across samples and consistent with FittingTest */
  Scalar bic = SpecFunc::Infinity;
  /** Integrated Completed Likelihood, divided by the sample size; equal to the
   * BIC when the final responsibilities are hard */
  Scalar icl = SpecFunc::Infinity;
  /** Normalized Entropy Criterion, the entropy divided by the log-likelihood
   * gain over the best one component model, infinite without a positive gain */
  Scalar nec = SpecFunc::Infinity;
  /** Entropy of the responsibilities, the total over the observations, the
   * quantity the ICL penalty and the NEC numerator are built from */
  Scalar entropy = 0.0;
  /** Number of estimated parameters */
  UnsignedInteger parameterCount = 0;
  /** False when the candidate could not be fitted */
  Bool feasible = false;
  /** Reason of the infeasibility, empty when feasible */
  String diagnostic;
};

/** The key of the candidate order. The criterion is graded against a scale
 * common to the whole grid, then the complexity breaks the ties. Computing the
 * key once makes the order transitive, so the selection of the best candidate
 * and the order of the diagnostics are the same total order. Comparing two
 * candidates with a tolerance is not transitive, and std::sort requires a
 * strict weak ordering. */
struct CandidateOrderKey
{
  /** False for an infinite or undefined criterion, which is ranked after the
   * finite ones */
  Bool finite = true;
  /** Grade of the criterion value, lower is better */
  Scalar grade = 0.0;
  UnsignedInteger parameterCount = 0;
  UnsignedInteger nbClusters = 0;
  UnsignedInteger effectiveModel = 0;
};

/** The common order of the selection and of the diagnostics. */
Bool orderKeyLess(const CandidateOrderKey & first, const CandidateOrderKey & second)
{
  if (first.finite != second.finite)
    return first.finite;
  if (first.grade != second.grade)
    return first.grade < second.grade;
  if (first.parameterCount != second.parameterCount)
    return first.parameterCount < second.parameterCount;
  if (first.nbClusters != second.nbClusters)
    return first.nbClusters < second.nbClusters;
  return first.effectiveModel < second.effectiveModel;
}

/** Outcome of the fit of the parameters on a partition. A partition which
 * leaves a component below its derived size bound is a configuration error
 * when the partition comes from the user, while a fit which the data makes
 * impossible, such as a copula its family cannot estimate on the pseudo-data
 * or a projection of the initializer outside its optimization box, makes the
 * candidate infeasible whatever the origin of the partition. */
enum class PartitionFitStatus
{
  SUCCESS,
  SIZE_FAILURE,
  DATA_FAILURE
};

/** Raised when an attempt leaves a component below its derived size bound. It
 * ends the attempt which produced it, not the cell: a random initialization can
 * still give a feasible fit with a later start, and the best state of the
 * earlier starts is kept. */
class ComponentSizeException
  : public NotDefinedException
{
public:
  explicit ComponentSizeException(const String & message)
    : NotDefinedException(HERE)
  {
    *this << message;
  }
};

/* Forward declarations of the machinery, so that the public
 * methods above and the definitions below see the same functions. */
Scalar sanitizeLogDensity(const Scalar value);

Scalar uniformScoreClamp();

void emInnerBlockBudget(const MixtureFactory::MStepMode mode,
                        UnsignedInteger & innerBudgetOut,
                        Scalar & innerRhoEndOut);

void emCheckOptimizationBox(const Interval & box, const String & familyName,
                            const String & boxName, const UnsignedInteger expectedDimension);

Point emFitBlock(const Distribution & family, const Sample & sample,
                 const Point & weights, const Interval & box,
                 const String & familyName, const String & boxName,
                 const UnsignedInteger innerBudget, const Scalar innerRhoEnd);

Scalar emComponentMass(const State & state, const UnsignedInteger k);

Point emResponsibilityColumn(const State & state, const UnsignedInteger k);

void checkFittedFamilies(const Context & context, const State & state);

String marginalFamilyName(const Context & context);

String copulaFamilyName(const Context & context);

void allocateBuffers(const Context & context, State & state, Workspace & workspace);

void computeUniformScores(const Context & context, const State & state, Workspace & workspace,
                          const Bool clampScores);

void computeComponentLogDensities(const Context & context, const State & state,
                                                           Workspace & workspace);

void eStep(const Context & context, State & state, Workspace & workspace,
           const Bool clampScores = true);

void updateLabels(const Context & context, State & state);

void innerBlockBudget(const Context & context, UnsignedInteger & innerBudgetOut,
                                               Scalar & innerRhoEndOut);

void updateWeights(const Context & context, State & state);

void updateMarginals(const Context & context, State & state, const UnsignedInteger innerBudget,
                                              const Scalar innerRhoEnd);

void updateCopula(const Context & context, State & state, Workspace & workspace,
                                           const MixtureFactory::ModelType model,
                                           const UnsignedInteger innerBudget,
                                           const Scalar innerRhoEnd);

void mStep(const Context & context, State & state, Workspace & workspace,
                                    const MixtureFactory::ModelType model);

Scalar monotonicityTolerance();

UnsignedInteger componentSizeBound(const Context & context, const State & state,
                                                            const UnsignedInteger k,
                                                            const MixtureFactory::ModelType model,
                                                            const UnsignedInteger copulaParameterDimension);

Bool checkPartitionSizes(Context & context, const State & state,
                                            const MixtureFactory::ModelType model,
                                            const Indices & partition,
                                            const UnsignedInteger copulaParameterDimension);

void checkStateSizes(Context & context, const State & state,
                                              const MixtureFactory::ModelType model);

void setHardLabels(const Context & context, State & state);

void drawHardLabels(const Context & context, State & state, Workspace & workspace);

void runStage(Context & context, State & state, Workspace & workspace,
                                       const MixtureFactory::ModelType model,
                                       const MixtureFactory::Algorithm algorithm,
                                       const UnsignedInteger maximumIterations,
                                       const Scalar epsilon,
                                       Bool & convergedOut);

void resizeWorkspace(Workspace & workspace,
                     const UnsignedInteger size,
                     const UnsignedInteger dimension,
                     const UnsignedInteger nbClusters);

Parameters saveParameters(const State & state);

void restoreParameters(State & state, const Parameters & saved);

Scalar engineCriterionValue(const Candidate & candidate,
                            const MixtureFactory::Criterion criterion);

Mixture fit(Context & context, MixtureFactoryResult & diagnosticsOut);

void fitCell(Context & context, Candidate & candidate, Workspace & workspace);

Bool drawPartition(const Context & context, Indices & partitionOut, const UnsignedInteger nbClusters);

PartitionFitStatus fitParametersFromPartition(Context & context, State & state, Workspace & workspace,
                                              const MixtureFactory::ModelType model,
                                              const Indices & partition);

void checkUserPartition(const Context & context, const UnsignedInteger nbClusters);

Bool initializeState(Context & context, State & state, Workspace & workspace,
                                        const Candidate & candidate,
                                        const MixtureFactory::Initialization initialization);

Bool reassignEmptyComponents(Context & context, State & state, Workspace & workspace,
                                                const MixtureFactory::ModelType model);

UnsignedInteger parameterCount(const State & state,
                               const MixtureFactory::ModelType model,
                               const MixtureFactory::Proportions proportions);

void computeCriteria(const Context & context, Candidate & candidate, const Scalar logLikelihoodOne);

Distribution buildAtom(const Context & context, const State & state, const UnsignedInteger k);

} /* anonymous namespace */
CLASSNAMEINIT(MixtureFactory)

static const Factory<MixtureFactory> Factory_MixtureFactory;

/* Map a criterion name read from the ResourceMap to the Criterion enum */
MixtureFactory::Criterion MixtureFactory::CriterionFromName(const String & name)
{
  if (name == "BIC") return BIC;
  if (name == "ICL") return ICL;
  if (name == "NEC") return NEC;
  throw InvalidArgumentException(HERE) << "Error: unknown criterion name " << name
       << " in MixtureFactory-DefaultCriterion";
}

/* Map an initialization name read from the ResourceMap to the Initialization enum */
MixtureFactory::Initialization MixtureFactory::InitializationFromName(const String & name)
{
  if (name == "RANDOM") return RANDOM;
  if (name == "SMALL_EM") return SMALL_EM;
  if (name == "SEM_INIT") return SEM_INIT;
  if (name == "CEM_INIT") return CEM_INIT;
  if (name == "USER_PARTITION") return USER_PARTITION;
  throw InvalidArgumentException(HERE) << "Error: unknown initialization name " << name
       << " in MixtureFactory-DefaultInitialization";
}

/* Map a M-step mode name read from the ResourceMap to the MStepMode enum */
MixtureFactory::MStepMode MixtureFactory::MStepModeFromName(const String & name)
{
  if (name == "TIGHT") return TIGHT;
  if (name == "FAST") return FAST;
  throw InvalidArgumentException(HERE) << "Error: unknown M-step mode " << name
       << " in MixtureFactory-MStepMode";
}

/* Map a proportions name read from the ResourceMap to the Proportions enum */
MixtureFactory::Proportions MixtureFactory::ProportionsFromName(const String & name)
{
  if (name == "FREE") return FREE_PROPORTIONS;
  if (name == "EQUAL") return EQUAL_PROPORTIONS;
  throw InvalidArgumentException(HERE) << "Error: unknown proportions name " << name
       << " in MixtureFactory-DefaultProportions";
}

/* Map an optimizer failure policy name read from the ResourceMap to the
 * OptimizerFailurePolicy enum */
MixtureFactory::OptimizerFailurePolicy MixtureFactory::OptimizerFailurePolicyFromName(const String & name)
{
  if (name == "THROW") return THROW;
  if (name == "REVERT") return REVERT;
  throw InvalidArgumentException(HERE) << "Error: unknown optimizer failure policy " << name
       << " in MixtureFactory-OptimizerFailurePolicy";
}

/* Default constructor: the configuration defaults come from the ResourceMap */
MixtureFactory::MixtureFactory()
  : DistributionFactoryImplementation()
  , marginalFactory_(NormalFactory())
  , copulaFactory_(NormalCopulaFactory())
  , criterion_(CriterionFromName(ResourceMap::GetAsString("MixtureFactory-DefaultCriterion")))
  , proportions_(ProportionsFromName(ResourceMap::GetAsString("MixtureFactory-DefaultProportions")))
  , initialization_(InitializationFromName(ResourceMap::GetAsString("MixtureFactory-DefaultInitialization")))
  , nbTry_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultNbTry"))
  , nbTryInInit_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultNbTryInInit"))
  , maximumIterationsInInit_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInit"))
  , epsilonInInit_(ResourceMap::GetAsScalar("MixtureFactory-DefaultEpsilonInInit"))
  , mStepMode_(MStepModeFromName(ResourceMap::GetAsString("MixtureFactory-MStepMode")))
  , optimizerFailurePolicy_(OptimizerFailurePolicyFromName(
      ResourceMap::GetAsString("MixtureFactory-OptimizerFailurePolicy")))
  , maximumIterationsInInitSem_(ResourceMap::GetAsUnsignedInteger(
      "MixtureFactory-DefaultMaximumIterationsInInitSem"))
  , maximumReinitializations_(ResourceMap::GetAsUnsignedInteger(
      "MixtureFactory-MaximumReinitializations"))
  , maximumPartitionDraws_(ResourceMap::GetAsUnsignedInteger(
      "MixtureFactory-MaximumPartitionDraws"))
  , randomSeed_(0)
  , keepCandidates_(false)
{
  const UnsignedInteger maximumNbClusters =
    ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultMaximumNbClusters");
  if (!(maximumNbClusters > 0))
    throw InvalidArgumentException(HERE) << "Error: MixtureFactory-DefaultMaximumNbClusters"
         << " must be strictly positive";
  nbClusters_ = Indices(maximumNbClusters);
  nbClusters_.iota(1);
  modelTypes_ = Indices(3);
  modelTypes_.iota(INDEPENDENT);
  algorithms_ = Indices(1, EM);
  maximumIterations_ = Indices(1,
    ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterations"));
  epsilons_ = Point(1, ResourceMap::GetAsScalar("MixtureFactory-DefaultEpsilon"));
}

/* Parameters constructor with one marginal family and one copula family */
MixtureFactory::MixtureFactory(const DistributionFactory & marginalFactory,
                               const DistributionFactory & copulaFactory)
  : MixtureFactory()
{
  setMarginalFactory(marginalFactory);
  setCopulaFactory(copulaFactory);
}

/* Parameters constructor with one marginal family, one copula family and a
 * candidate list of numbers of components */
MixtureFactory::MixtureFactory(const DistributionFactory & marginalFactory,
                               const DistributionFactory & copulaFactory,
                               const Indices & nbClusters)
  : MixtureFactory()
{
  setMarginalFactory(marginalFactory);
  setCopulaFactory(copulaFactory);
  setNbClusters(nbClusters);
}

/* Virtual constructor */
MixtureFactory * MixtureFactory::clone() const
{
  return new MixtureFactory(*this);
}

/* String converter */
String MixtureFactory::__repr__() const
{
  OSS oss(true);
  oss << "class=" << this->getClassName()
      << " marginalFactory=" << marginalFactory_
      << " copulaFactory=" << copulaFactory_
      << " nbClusters=" << nbClusters_
      << " modelTypes=" << modelTypes_
      << " algorithms=" << algorithms_
      << " maximumIterations=" << maximumIterations_
      << " epsilons=" << epsilons_
      << " criterion=" << criterion_
      << " proportions=" << proportions_
      << " initialization=" << initialization_
      << " nbTry=" << nbTry_
      << " nbTryInInit=" << nbTryInInit_
      << " maximumIterationsInInit=" << maximumIterationsInInit_
      << " epsilonInInit=" << epsilonInInit_
      << " mStepMode=" << mStepMode_
      << " optimizerFailurePolicy=" << optimizerFailurePolicy_
      << " maximumIterationsInInitSem=" << maximumIterationsInInitSem_
      << " maximumReinitializations=" << maximumReinitializations_
      << " maximumPartitionDraws=" << maximumPartitionDraws_
      << " randomSeed=" << randomSeed_
      << " keepCandidates=" << keepCandidates_;
  return oss;
}

/* Check that a collection of enum values is non empty and in range */
void MixtureFactory::CheckEnumCollection(const Indices & values,
                                         const UnsignedInteger lastValue,
                                         const String & name)
{
  if (values.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the " << name << " collection is empty";
  for (UnsignedInteger i = 0; i < values.getSize(); ++i)
    if (values[i] > lastValue)
      throw InvalidArgumentException(HERE) << "Error: the " << name << " value " << values[i]
           << " is not in the range 0.." << lastValue;
}

/* Check that an optimization box is usable by the M-step: non empty, closed on
 * every coordinate, i.e. every coordinate has a finite lower bound and a finite
 * upper bound strictly greater than it, and of representable width. The
 * finiteness of a bound of an Interval is given by its flags, never by
 * std::isfinite, so the flags are what is checked here. A finite width is what
 * the unit-cube map and its inverse divide or multiply by: the interval
 * [-1e308, 1e308] has finite bounds but an infinite width, so no affine map of
 * its unit cube can be evaluated and the decoded parameter would be nan. An
 * empty interval means unset: the M-step reports it as a missing configuration,
 * not as an unbounded problem, because a derivative free solver on an open box
 * has no meaningful step. */
void MixtureFactory::CheckOptimizationBox(const Interval & box, const String & name)
{
  const UnsignedInteger dimension = box.getDimension();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "Error: the " << name
         << " is not set; the M-step needs a closed box to normalize";
  const Interval::BoolCollection finiteLowerBound(box.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(box.getFiniteUpperBound());
  const Point lowerBound(box.getLowerBound());
  const Point upperBound(box.getUpperBound());
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    if (! finiteLowerBound[j] || ! finiteUpperBound[j] || ! (lowerBound[j] < upperBound[j]))
      throw InvalidArgumentException(HERE) << "Error: the " << name
           << " must be closed on every coordinate, the coordinate " << j
           << " has lower bound " << lowerBound[j] << " (finite " << finiteLowerBound[j]
           << ") and upper bound " << upperBound[j] << " (finite " << finiteUpperBound[j]
           << ")";
    if (! std::isfinite(upperBound[j] - lowerBound[j]))
      throw InvalidArgumentException(HERE) << "Error: the width of the " << name
           << " on the coordinate " << j << " is not representable, the lower"
           << " bound is " << lowerBound[j] << " and the upper bound is "
           << upperBound[j];
  }
}

/* Check that an unsigned integer setting is strictly positive */
void MixtureFactory::CheckPositiveUnsignedInteger(const UnsignedInteger value,
                                                  const String & name)
{
  if (!(value > 0))
    throw InvalidArgumentException(HERE) << "Error: " << name << " " << value
         << " must be strictly positive";
}

/* Marginal family accessor: the family of every one dimensional marginal of
 * every component. The univariate and continuous checks of the fitted marginal
 * are done at build time, when the factory has actually been run on the sample,
 * because they need an instance of the family */
void MixtureFactory::setMarginalFactory(const DistributionFactory & marginalFactory)
{
  if (!marginalFactory.getImplementation())
    throw InvalidArgumentException(HERE) << "Error: the marginal factory is undefined";
  marginalFactory_ = marginalFactory;
}

DistributionFactory MixtureFactory::getMarginalFactory() const
{
  return marginalFactory_;
}

/* Copula family accessor: the family of the copula of every component. The
 * copula check of the fitted copula, isCopula() and the dimension, is done at
 * build time for the same reason */
void MixtureFactory::setCopulaFactory(const DistributionFactory & copulaFactory)
{
  if (!copulaFactory.getImplementation())
    throw InvalidArgumentException(HERE) << "Error: the copula factory is undefined";
  copulaFactory_ = copulaFactory;
}

DistributionFactory MixtureFactory::getCopulaFactory() const
{
  return copulaFactory_;
}

/* Candidate numbers of components accessor; the collection is sorted and
 * deduplicated so that the stored value is always strictly increasing: the
 * grid order is the last tie-break of the selection, so the stored order is
 * part of the result */
void MixtureFactory::setNbClusters(const Indices & nbClusters)
{
  if (nbClusters.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the list of candidate numbers of components is empty";
  Indices sorted(nbClusters);
  std::sort(sorted.begin(), sorted.end());
  Indices unique;
  for (UnsignedInteger i = 0; i < sorted.getSize(); ++i)
    {
      if (!(sorted[i] > 0))
        throw InvalidArgumentException(HERE) << "Error: the number of components " << sorted[i]
             << " must be strictly positive";
      if (unique.getSize() == 0 || unique[unique.getSize() - 1] != sorted[i])
        unique.add(sorted[i]);
    }
  nbClusters_ = unique;
}

Indices MixtureFactory::getNbClusters() const
{
  return nbClusters_;
}

/* Candidate dependence structures accessor */
void MixtureFactory::setModelTypes(const Indices & modelTypes)
{
  CheckEnumCollection(modelTypes, FREE, "model type");
  modelTypes_ = modelTypes;
}

Indices MixtureFactory::getModelTypes() const
{
  return modelTypes_;
}

/* Algorithm chain accessor; the size consistency of the per stage settings is
 * checked at build time, so the order in which the setters are called never
 * matters */
void MixtureFactory::setAlgorithms(const Indices & algorithms)
{
  CheckEnumCollection(algorithms, SEM, "algorithm");
  algorithms_ = algorithms;
}

Indices MixtureFactory::getAlgorithms() const
{
  return algorithms_;
}

/* Maximum number of iterations per stage accessor; only the values are
 * checked here, the size consistency with the algorithm chain is checked at
 * build time */
void MixtureFactory::setMaximumIterations(const Indices & maximumIterations)
{
  if (maximumIterations.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the maximum number of iterations per stage is empty";
  for (UnsignedInteger stage = 0; stage < maximumIterations.getSize(); ++stage)
    if (!(maximumIterations[stage] > 0))
      throw InvalidArgumentException(HERE) << "Error: the maximum number of iterations of stage "
           << stage << " is " << maximumIterations[stage] << " and must be strictly positive";
  maximumIterations_ = maximumIterations;
}

Indices MixtureFactory::getMaximumIterations() const
{
  return maximumIterations_;
}

/* Stopping epsilon per stage accessor; only the values are checked here, the
 * size consistency with the algorithm chain is checked at build time */
void MixtureFactory::setEpsilons(const Point & epsilons)
{
  if (epsilons.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the stopping epsilon per stage is empty";
  // Negated form to reject nan as well; zero is accepted, the stage then
  // stops by iteration count
  for (UnsignedInteger stage = 0; stage < epsilons.getSize(); ++stage)
    if (!(epsilons[stage] >= 0.0))
      throw InvalidArgumentException(HERE) << "Error: the stopping epsilon of stage " << stage
         << " is " << epsilons[stage] << " and must be non negative";
  epsilons_ = epsilons;
}

Point MixtureFactory::getEpsilons() const
{
  return epsilons_;
}

/* Selection criterion accessor */
void MixtureFactory::setCriterion(const Criterion criterion)
{
  if (criterion > NEC)
    throw InvalidArgumentException(HERE) << "Error: the criterion value " << criterion
         << " is not in the range 0.." << NEC;
  criterion_ = criterion;
}

MixtureFactory::Criterion MixtureFactory::getCriterion() const
{
  return criterion_;
}

/* Component proportions accessor */
void MixtureFactory::setProportions(const Proportions proportions)
{
  if (proportions > EQUAL_PROPORTIONS)
    throw InvalidArgumentException(HERE) << "Error: the proportions value "
         << proportions << " is not in the range 0.." << EQUAL_PROPORTIONS;
  proportions_ = proportions;
}

MixtureFactory::Proportions MixtureFactory::getProportions() const
{
  return proportions_;
}

/* Initialization strategy accessor */
void MixtureFactory::setInitialization(const Initialization initialization)
{
  if (initialization > USER_PARTITION)
    throw InvalidArgumentException(HERE) << "Error: the initialization value " << initialization
         << " is not in the range 0.." << USER_PARTITION;
  initialization_ = initialization;
}

MixtureFactory::Initialization MixtureFactory::getInitialization() const
{
  return initialization_;
}

/* Number of repetitions of the whole strategy accessor */
void MixtureFactory::setNbTry(const UnsignedInteger nbTry)
{
  CheckPositiveUnsignedInteger(nbTry, "nbTry");
  nbTry_ = nbTry;
}

UnsignedInteger MixtureFactory::getNbTry() const
{
  return nbTry_;
}

/* Number of random starts of the initialization accessor */
void MixtureFactory::setNbTryInInit(const UnsignedInteger nbTryInInit)
{
  CheckPositiveUnsignedInteger(nbTryInInit, "nbTryInInit");
  nbTryInInit_ = nbTryInInit;
}

UnsignedInteger MixtureFactory::getNbTryInInit() const
{
  return nbTryInInit_;
}

/* Maximum number of iterations of the initialization accessor */
void MixtureFactory::setMaximumIterationsInInit(const UnsignedInteger maximumIterationsInInit)
{
  CheckPositiveUnsignedInteger(maximumIterationsInInit, "maximumIterationsInInit");
  maximumIterationsInInit_ = maximumIterationsInInit;
}

UnsignedInteger MixtureFactory::getMaximumIterationsInInit() const
{
  return maximumIterationsInInit_;
}

/* Stopping epsilon of the initialization accessor */
void MixtureFactory::setEpsilonInInit(const Scalar epsilonInInit)
{
  // Negated form to reject nan as well; zero is accepted and keeps the
  // relative stopping rule, which then stops the refinement only on an exactly
  // unchanged objective, as the stage epsilons do
  if (!(epsilonInInit >= 0.0))
    throw InvalidArgumentException(HERE) << "Error: the initialization epsilon " << epsilonInInit
         << " must be non negative";
  epsilonInInit_ = epsilonInInit;
}

Scalar MixtureFactory::getEpsilonInInit() const
{
  return epsilonInInit_;
}

/* Maximum number of iterations of the SEM initialization accessor; the value
 * must be strictly positive. A SEM stage stops by iteration count and has no
 * epsilon rule, so this budget is its only stopping rule and no minimum is
 * imposed: a short refinement is a legitimate choice. */
void MixtureFactory::setMaximumIterationsInInitSem(const UnsignedInteger maximumIterationsInInitSem)
{
  CheckPositiveUnsignedInteger(maximumIterationsInInitSem,
                               "maximumIterationsInInitSem");
  maximumIterationsInInitSem_ = maximumIterationsInInitSem;
}

UnsignedInteger MixtureFactory::getMaximumIterationsInInitSem() const
{
  return maximumIterationsInInitSem_;
}

/* Maximum number of empty-component reinitializations per stage accessor */
void MixtureFactory::setMaximumReinitializations(const UnsignedInteger maximumReinitializations)
{
  CheckPositiveUnsignedInteger(maximumReinitializations, "maximumReinitializations");
  maximumReinitializations_ = maximumReinitializations;
}

UnsignedInteger MixtureFactory::getMaximumReinitializations() const
{
  return maximumReinitializations_;
}

/* Maximum number of partition draws of the initializer accessor */
void MixtureFactory::setMaximumPartitionDraws(const UnsignedInteger maximumPartitionDraws)
{
  CheckPositiveUnsignedInteger(maximumPartitionDraws, "maximumPartitionDraws");
  maximumPartitionDraws_ = maximumPartitionDraws;
}

UnsignedInteger MixtureFactory::getMaximumPartitionDraws() const
{
  return maximumPartitionDraws_;
}

/* M-step mode accessor */
void MixtureFactory::setMStepMode(const MStepMode mStepMode)
{
  if (mStepMode > FAST)
    throw InvalidArgumentException(HERE) << "Error: the M-step mode value " << mStepMode
         << " is not in the range 0.." << FAST;
  mStepMode_ = mStepMode;
}

MixtureFactory::MStepMode MixtureFactory::getMStepMode() const
{
  return mStepMode_;
}

/* Optimization box of the marginal parameters accessor. The dimension is not
 * checked against the marginal family here: the parameter dimension of a family
 * is only known from a fitted instance, and a fit needs the sample, so the
 * dimension is checked by the estimation, with a message naming the family. */
void MixtureFactory::setMarginalOptimizationBounds(const Interval & marginalOptimizationBounds)
{
  if (marginalOptimizationBounds.getDimension() != 0)
    CheckOptimizationBox(marginalOptimizationBounds, "marginal optimization box");
  marginalOptimizationBounds_ = marginalOptimizationBounds;
}

Interval MixtureFactory::getMarginalOptimizationBounds() const
{
  return marginalOptimizationBounds_;
}

/* Optimization box of the copula parameters accessor, with the same remark on
 * the dimension as the marginal box. */
void MixtureFactory::setCopulaOptimizationBounds(const Interval & copulaOptimizationBounds)
{
  if (copulaOptimizationBounds.getDimension() != 0)
    CheckOptimizationBox(copulaOptimizationBounds, "copula optimization box");
  copulaOptimizationBounds_ = copulaOptimizationBounds;
}

Interval MixtureFactory::getCopulaOptimizationBounds() const
{
  return copulaOptimizationBounds_;
}

/* Optimizer failure policy accessor */
void MixtureFactory::setOptimizerFailurePolicy(const OptimizerFailurePolicy optimizerFailurePolicy)
{
  if (optimizerFailurePolicy > REVERT)
    throw InvalidArgumentException(HERE) << "Error: the optimizer failure policy value "
         << optimizerFailurePolicy << " is not in the range 0.." << REVERT;
  optimizerFailurePolicy_ = optimizerFailurePolicy;
}

MixtureFactory::OptimizerFailurePolicy MixtureFactory::getOptimizerFailurePolicy() const
{
  return optimizerFailurePolicy_;
}

/* Random seed accessor */
void MixtureFactory::setRandomSeed(const UnsignedInteger randomSeed)
{
  randomSeed_ = randomSeed;
}

UnsignedInteger MixtureFactory::getRandomSeed() const
{
  return randomSeed_;
}

/* Keep the candidate collection flag accessor */
void MixtureFactory::setKeepCandidates(const Bool keepCandidates)
{
  keepCandidates_ = keepCandidates;
}

Bool MixtureFactory::getKeepCandidates() const
{
  return keepCandidates_;
}

/* User partition accessor */
void MixtureFactory::setUserPartition(const Indices & labels)
{
  userPartition_ = labels;
}

Indices MixtureFactory::getUserPartition() const
{
  return userPartition_;
}

/* Partition a sample into nbClusters samples according to the given labels */
Collection<Sample> MixtureFactory::BuildClusters(const Sample & data,
                                                 const Indices & labels,
                                                 const UnsignedInteger nbClusters)
{
  const UnsignedInteger size = data.getSize();
  if (labels.getSize() != size)
    throw InvalidArgumentException(HERE) << "Error: the data size=" << size
         << " must be equal to the labels size=" << labels.getSize();
  if (! (nbClusters > 0))
    throw InvalidArgumentException(HERE) << "Error: the number of clusters must"
         << " be strictly positive";
  Collection<Sample> clusters(nbClusters, Sample(0, data.getDimension()));
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    // The label is checked before it indexes the collection: an out of range
    // label is a caller error, not an undefined behaviour of the helper.
    if (! (labels[i] < nbClusters))
      throw InvalidArgumentException(HERE) << "Error: the label " << labels[i]
           << " of the observation " << i << " is out of the range of the "
           << nbClusters << " clusters";
    clusters[labels[i]].add(data[i]);
  }
  return clusters;
}

/* Check the configuration against the sample, at the start of
 * buildAsMixture(const Sample &, MixtureFactoryResult &), so that the order in
 * which the setters were called never matters. The feasibility of a candidate,
 * which depends on the parameter dimensions of the fitted families, is not
 * checked here: an infeasible K is a per candidate condition, not a
 * configuration error. The checks that need an instance of the marginal family
 * or of the copula family, the univariate and continuous check of the marginal
 * and the isCopula() and dimension check of the copula, are done at build time
 * by the engine, because they need a fit and a fit needs the sample: they are
 * not configuration errors of the factory. */
void MixtureFactory::checkConfiguration(const Sample & sample) const
{
  const UnsignedInteger size = sample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "Error: the sample is empty";
  if (size < 2)
    throw InvalidArgumentException(HERE) << "Error: the sample has " << size
         << " observation and must have at least 2";
  const UnsignedInteger dimension = sample.getDimension();
  // A mixture of joint distributions built from one dimensional marginals and a
  // copula is a copula model only for d >= 2; for d = 1 the copula is the
  // identity and the model is a univariate mixture, which is supported: every
  // candidate is then optimized as the INDEPENDENT structure, see fit().
  if (dimension < 1)
    throw InvalidDimensionException(HERE) << "Error: the sample dimension " << dimension
         << " must be at least 1";
  for (UnsignedInteger i = 0; i < size; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
      if (!std::isfinite(sample(i, j)))
        throw InvalidArgumentException(HERE) << "Error: the observation " << i
             << " coordinate " << j << " is not finite";
  if (!marginalFactory_.getImplementation())
    throw InvalidArgumentException(HERE) << "Error: the marginal factory is undefined";
  if (!copulaFactory_.getImplementation())
    throw InvalidArgumentException(HERE) << "Error: the copula factory is undefined";
  // The setter sorts and deduplicates, so a non strictly increasing stored
  // collection is a corruption, typically coming from load()
  if (nbClusters_.getSize() == 0 || !(nbClusters_.isStrictlyIncreasing()))
    throw InvalidArgumentException(HERE) << "Error: the candidate numbers of components"
         << " " << nbClusters_ << " must be non empty and strictly increasing";
  for (UnsignedInteger i = 0; i < nbClusters_.getSize(); ++i)
    if (!(nbClusters_[i] > 0))
      throw InvalidArgumentException(HERE) << "Error: the number of components "
           << nbClusters_[i] << " must be strictly positive";
  CheckEnumCollection(modelTypes_, FREE, "model type");
  CheckEnumCollection(algorithms_, SEM, "algorithm");
  if (maximumIterations_.getSize() == 0
      || (maximumIterations_.getSize() != 1 && maximumIterations_.getSize() != algorithms_.getSize()))
    throw InvalidArgumentException(HERE) << "Error: the maximum number of iterations per"
         << " stage has size " << maximumIterations_.getSize() << " and must have size 1"
         << " or the size of the algorithm chain " << algorithms_.getSize();
  for (UnsignedInteger stage = 0; stage < maximumIterations_.getSize(); ++stage)
    if (!(maximumIterations_[stage] > 0))
      throw InvalidArgumentException(HERE) << "Error: the maximum number of iterations of"
         << " stage " << stage << " is " << maximumIterations_[stage]
         << " and must be strictly positive";
  if (epsilons_.getSize() == 0
      || (epsilons_.getSize() != 1 && epsilons_.getSize() != algorithms_.getSize()))
    throw InvalidArgumentException(HERE) << "Error: the stopping epsilon per stage has size"
         << " " << epsilons_.getSize() << " and must have size 1 or the size of the"
         << " algorithm chain " << algorithms_.getSize();
  // Negated form to reject nan as well
  for (UnsignedInteger stage = 0; stage < epsilons_.getSize(); ++stage)
    if (!(epsilons_[stage] >= 0.0))
      throw InvalidArgumentException(HERE) << "Error: the stopping epsilon of stage "
           << stage << " is " << epsilons_[stage] << " and must be non negative";
  CheckPositiveUnsignedInteger(nbTry_, "nbTry");
  CheckPositiveUnsignedInteger(nbTryInInit_, "nbTryInInit");
  CheckPositiveUnsignedInteger(maximumIterationsInInit_, "maximumIterationsInInit");
  CheckPositiveUnsignedInteger(maximumIterationsInInitSem_, "maximumIterationsInInitSem");
  CheckPositiveUnsignedInteger(maximumReinitializations_, "maximumReinitializations");
  CheckPositiveUnsignedInteger(maximumPartitionDraws_, "maximumPartitionDraws");
  if (!(epsilonInInit_ >= 0.0))
    throw InvalidArgumentException(HERE) << "Error: epsilonInInit " << epsilonInInit_
         << " must be non negative";
  if (criterion_ > NEC)
    throw InvalidArgumentException(HERE) << "Error: the criterion value " << criterion_
         << " is not in the range 0.." << NEC;
  if (proportions_ > EQUAL_PROPORTIONS)
    throw InvalidArgumentException(HERE) << "Error: the proportions value "
         << proportions_ << " is not in the range 0.." << EQUAL_PROPORTIONS;
  if (initialization_ > USER_PARTITION)
    throw InvalidArgumentException(HERE) << "Error: the initialization value"
         << " " << initialization_ << " is not in the range 0.." << USER_PARTITION;
  if (mStepMode_ > FAST)
    throw InvalidArgumentException(HERE) << "Error: the M-step mode value " << mStepMode_
         << " is not in the range 0.." << FAST;
  if (optimizerFailurePolicy_ > REVERT)
    throw InvalidArgumentException(HERE) << "Error: the optimizer failure policy value"
         << " " << optimizerFailurePolicy_ << " is not in the range 0.." << REVERT;
  if (initialization_ == USER_PARTITION && userPartition_.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the USER_PARTITION initialization"
         << " requires a user partition set with setUserPartition";
}

/* Build the default mixture: the registration and persistence path, not an
 * estimator, as NormalFactory::build() returns Normal() */
Distribution MixtureFactory::build() const
{
  return Mixture();
}

/* Build a distribution from a parameter vector: a mixture has no fixed size
 * parameter vector, its layout depends on the number of components, on the
 * dependence structure and on the marginal and copula parameterizations */
Distribution MixtureFactory::build(const Point & ) const
{
  throw NotDefinedException(HERE)
    << "Error: MixtureFactory cannot build a distribution from a parameter"
    << " vector; use build(sample)";
}

/* Build the mixture and fill the diagnostics: the entry point of the
 * estimation. The candidate grid, the initialization of every cell, the chain
 * of stages, the criteria and the selection are the machinery of this file,
 * free functions of its anonymous namespace listed in the table of contents at
 * the top. */
Mixture MixtureFactory::buildAsMixture(const Sample & sample,
                                       MixtureFactoryResult & diagnosticsOut) const
{
  checkConfiguration(sample);
  diagnosticsOut = MixtureFactoryResult();
  // The initialization strategies and the SEM stages draw from the global
  // random stream. Seeding it with the seed of the factory makes a fit
  // reproducible, and the guard restores the stream of the caller on exit,
  // including on exception; the grid reseeds it per cell so that the result of
  // a cell does not depend on the evaluation order.
  const RandomGeneratorSeedGuard seedGuard(randomSeed_);
  Context context = {sample, *this, String()};
  return fit(context, diagnosticsOut);
}

/* Build the selected mixture, discarding the diagnostics */
Distribution MixtureFactory::build(const Sample & sample) const
{
  MixtureFactoryResult diagnostics;
  return buildAsMixture(sample, diagnostics);
}

/* Build the distribution and the parameter distribution. The parameter
 * distribution of a mixture model has no simple finite dimensional asymptotic
 * form, so the result carries a default constructed placeholder distribution,
 * not an estimate of the parameter uncertainty. The returned object is the base
 * DistributionFactoryResult type, so the diagnostics of the mixture, the
 * criteria, the responsibilities and the candidate grid are lost: use
 * buildAsMixture(sample, result) to keep them. */
DistributionFactoryResult MixtureFactory::buildEstimator(const Sample & sample) const
{
  MixtureFactoryResult diagnostics;
  const Mixture mixture(buildAsMixture(sample, diagnostics));
  // The parameter distribution of a mixture model has no simple finite
  // dimensional asymptotic form, so the result carries a default constructed
  // placeholder distribution, not an estimate of the parameter uncertainty.
  // The two argument constructor of DistributionFactoryResult checks that the
  // dimension of the parameter of the distribution matches the dimension of the
  // parameter distribution, and a default constructed distribution is one
  // dimensional while a mixture has as many parameters as its atoms, so the
  // fields are set one by one instead of through the constructor.
  DistributionFactoryLikelihoodResult result;
  result.setDistribution(mixture);
  result.setParameterDistribution(Distribution());
  result.setLogLikelihood(diagnostics.getLogLikelihood());
  return result;
}

/* Method save() stores the object through the StorageManager */
void MixtureFactory::save(Advocate & adv) const
{
  DistributionFactoryImplementation::save(adv);
  adv.saveAttribute("marginalFactory_", marginalFactory_);
  adv.saveAttribute("copulaFactory_", copulaFactory_);
  adv.saveAttribute("nbClusters_", nbClusters_);
  adv.saveAttribute("modelTypes_", modelTypes_);
  adv.saveAttribute("algorithms_", algorithms_);
  adv.saveAttribute("maximumIterations_", maximumIterations_);
  adv.saveAttribute("epsilons_", epsilons_);
  const UnsignedInteger storedCriterion = criterion_;
  adv.saveAttribute("criterion_", storedCriterion);
  const UnsignedInteger storedProportions = proportions_;
  adv.saveAttribute("proportions_", storedProportions);
  const UnsignedInteger storedInitialization = initialization_;
  adv.saveAttribute("initialization_", storedInitialization);
  adv.saveAttribute("nbTry_", nbTry_);
  adv.saveAttribute("nbTryInInit_", nbTryInInit_);
  adv.saveAttribute("maximumIterationsInInit_", maximumIterationsInInit_);
  adv.saveAttribute("epsilonInInit_", epsilonInInit_);
  const UnsignedInteger storedMStepMode = mStepMode_;
  adv.saveAttribute("mStepMode_", storedMStepMode);
  adv.saveAttribute("marginalOptimizationBounds_", marginalOptimizationBounds_);
  adv.saveAttribute("copulaOptimizationBounds_", copulaOptimizationBounds_);
  const UnsignedInteger storedOptimizerFailurePolicy = optimizerFailurePolicy_;
  adv.saveAttribute("optimizerFailurePolicy_", storedOptimizerFailurePolicy);
  adv.saveAttribute("maximumIterationsInInitSem_", maximumIterationsInInitSem_);
  adv.saveAttribute("maximumReinitializations_", maximumReinitializations_);
  adv.saveAttribute("maximumPartitionDraws_", maximumPartitionDraws_);
  adv.saveAttribute("randomSeed_", randomSeed_);
  adv.saveAttribute("keepCandidates_", keepCandidates_);
  adv.saveAttribute("userPartition_", userPartition_);
}

/* Method load() reloads the object from the StorageManager */
void MixtureFactory::load(Advocate & adv)
{
  DistributionFactoryImplementation::load(adv);
  adv.loadAttribute("marginalFactory_", marginalFactory_);
  adv.loadAttribute("copulaFactory_", copulaFactory_);
  adv.loadAttribute("nbClusters_", nbClusters_);
  adv.loadAttribute("modelTypes_", modelTypes_);
  adv.loadAttribute("algorithms_", algorithms_);
  adv.loadAttribute("maximumIterations_", maximumIterations_);
  adv.loadAttribute("epsilons_", epsilons_);
  UnsignedInteger storedCriterion = 0;
  adv.loadAttribute("criterion_", storedCriterion);
  if (storedCriterion > NEC)
    throw InvalidArgumentException(HERE) << "Error: stored criterion " << storedCriterion
         << " is not in the range 0.." << NEC;
  criterion_ = static_cast<Criterion>(storedCriterion);
  // The proportions were not persisted in the previous versions, so the
  // attribute is optional and the default is kept when it is absent
  if (adv.hasAttribute("proportions_"))
  {
    UnsignedInteger storedProportions = 0;
    adv.loadAttribute("proportions_", storedProportions);
    if (storedProportions > EQUAL_PROPORTIONS)
      throw InvalidArgumentException(HERE) << "Error: stored proportions "
           << storedProportions << " is not in the range 0.." << EQUAL_PROPORTIONS;
    proportions_ = static_cast<Proportions>(storedProportions);
  }
  UnsignedInteger storedInitialization = 0;
  adv.loadAttribute("initialization_", storedInitialization);
  if (storedInitialization > USER_PARTITION)
    throw InvalidArgumentException(HERE) << "Error: stored initialization"
         << " " << storedInitialization << " is not in the range 0.." << USER_PARTITION;
  initialization_ = static_cast<Initialization>(storedInitialization);
  adv.loadAttribute("nbTry_", nbTry_);
  adv.loadAttribute("nbTryInInit_", nbTryInInit_);
  adv.loadAttribute("maximumIterationsInInit_", maximumIterationsInInit_);
  adv.loadAttribute("epsilonInInit_", epsilonInInit_);
  UnsignedInteger storedMStepMode = 0;
  adv.loadAttribute("mStepMode_", storedMStepMode);
  if (storedMStepMode > FAST)
    throw InvalidArgumentException(HERE) << "Error: stored M-step mode " << storedMStepMode
         << " is not in the range 0.." << FAST;
  mStepMode_ = static_cast<MStepMode>(storedMStepMode);
  // The optimization boxes were not persisted in the previous versions, so
  // their attributes are optional, and the empty interval, meaning unset, is
  // kept when they are absent.
  if (adv.hasAttribute("marginalOptimizationBounds_"))
    adv.loadAttribute("marginalOptimizationBounds_", marginalOptimizationBounds_);
  if (adv.hasAttribute("copulaOptimizationBounds_"))
    adv.loadAttribute("copulaOptimizationBounds_", copulaOptimizationBounds_);
  UnsignedInteger storedOptimizerFailurePolicy = 0;
  adv.loadAttribute("optimizerFailurePolicy_", storedOptimizerFailurePolicy);
  if (storedOptimizerFailurePolicy > REVERT)
    throw InvalidArgumentException(HERE) << "Error: stored optimizer failure policy"
         << " " << storedOptimizerFailurePolicy << " is not in the range 0.." << REVERT;
  optimizerFailurePolicy_ = static_cast<OptimizerFailurePolicy>(storedOptimizerFailurePolicy);
  adv.loadAttribute("maximumIterationsInInitSem_", maximumIterationsInInitSem_);
  adv.loadAttribute("maximumReinitializations_", maximumReinitializations_);
  adv.loadAttribute("maximumPartitionDraws_", maximumPartitionDraws_);
  adv.loadAttribute("randomSeed_", randomSeed_);
  adv.loadAttribute("keepCandidates_", keepCandidates_);
  adv.loadAttribute("userPartition_", userPartition_);
}

namespace
{
/* Sanitize a component log-density.
 *
 * A copula density which is not defined at the clamped score returns nan, and a
 * nan propagates through the log sum exp as a nan: a nan log-density is a zero
 * density, so it is written as minus infinity and contributes nothing. An
 * infinite density, which a family whose support has a boundary can give on the
 * clamped score, is written as the largest value the log sum exp can use
 * without overflowing, so that a component which puts an infinite mass on one
 * observation does not destroy the responsibilities of the others. */
Scalar sanitizeLogDensity(const Scalar value)
{
  if (std::isnan(value))
    return SpecFunc::LowestScalar;
  if (value > SpecFunc::LogMaxScalar)
    return SpecFunc::LogMaxScalar;
  return value;
}

/* The clamp of the marginal CDF before the copula density is evaluated, read
 * from the ResourceMap and validated here: a clamp of 0 disables the
 * protection, and a clamp of 0.5 or more collapses the unit cube onto a point. */
Scalar uniformScoreClamp()
{
  const Scalar delta = ResourceMap::GetAsScalar("MixtureFactory-UniformScoreClamp");
  if (! (delta > 0.0) || ! (delta < 0.5))
    throw InvalidArgumentException(HERE)
      << "Error: MixtureFactory-UniformScoreClamp must be in the interval (0, 0.5),"
      << " got " << delta;
  return delta;
}

/* The inner budget of one block of the M-step: the number of objective
 * evaluations the solver is given, and the value it stops on, which is the
 * rhoEnd of Cobyla. The TIGHT mode lets the block converge as much as the
 * solver allows, the FAST mode stops it early, so that one outer iteration is a
 * partial block coordinate descent step, protected by the monotonicity guard of
 * the loop. */
void emInnerBlockBudget(const MixtureFactory::MStepMode mode,
                        UnsignedInteger & innerBudgetOut,
                        Scalar & innerRhoEndOut)
{
  if (mode == MixtureFactory::TIGHT)
  {
    innerBudgetOut = ResourceMap::GetAsUnsignedInteger("MixtureFactory-TightInnerMaximumCallsNumber");
    innerRhoEndOut = ResourceMap::GetAsScalar("MixtureFactory-TightInnerMaximumAbsoluteError");
  }
  else
  {
    innerBudgetOut = ResourceMap::GetAsUnsignedInteger("MixtureFactory-FastInnerMaximumCallsNumber");
    innerRhoEndOut = ResourceMap::GetAsScalar("MixtureFactory-FastInnerMaximumAbsoluteError");
  }
  if (! (innerBudgetOut > 0))
    throw InvalidArgumentException(HERE)
      << "Error: the inner budget of the M-step blocks must be strictly positive"
      << ", got " << innerBudgetOut << " for mode " << (mode == MixtureFactory::TIGHT ? "TIGHT" : "FAST");
  if (! (innerRhoEndOut > 0.0))
    throw InvalidArgumentException(HERE)
      << "Error: the inner stopping value of the M-step blocks must be strictly positive"
      << ", got " << innerRhoEndOut;
}

/* The optimization box of a block: the box of the family, validated by the
 * caller, and the message which names the family when its parameter dimension
 * does not match the box. A missing box is a configuration error of the
 * factory, reported as an InvalidArgumentException and not as a
 * NotDefinedException: the latter is the failure of an optimization which the
 * REVERT policy is allowed to absorb, while no policy can fit a block without
 * its box. */
void emCheckOptimizationBox(const Interval & box, const String & familyName,
                            const String & boxName, const UnsignedInteger expectedDimension)
{
  if (box.getDimension() == 0)
    throw InvalidArgumentException(HERE)
      << "Error: the " << boxName << " of the family " << familyName
      << " is not set: the M-step needs a closed box to normalize, set it with"
      << " the accessor of the factory";
  if (box.getDimension() != expectedDimension)
    throw InvalidArgumentException(HERE)
      << "Error: the " << boxName << " has dimension " << box.getDimension()
      << ", the family " << familyName << " has " << expectedDimension
      << " parameter(s); the box must be of the parameter dimension of the family"
      << ", in the order of getParameter()";
}

/* Fit the parameters of a family on a weighted sample, on the unit cube of the
 * given box, with the given inner budget. The family instance is the template of
 * the estimation and carries the current parameter, so the optimization starts
 * where the last update of this block left off. */
Point emFitBlock(const Distribution & family, const Sample & sample,
                 const Point & weights, const Interval & box,
                 const String & familyName, const String & boxName,
                 const UnsignedInteger innerBudget, const Scalar innerRhoEnd)
{
  const UnsignedInteger parameterDimension = family.getParameterDimension();
  if (parameterDimension == 0)
  {
    // A family without free parameter cannot be updated; keeping the initial
    // fit is the only correct answer, and the caller is warned because it
    // usually means a family which was built with a fixed parameter. The
    // optimization box is then not needed, and its absence is not an error.
    LOGWARN(OSS() << "The family " << familyName << " has no"
      << " free parameter, its block of the M-step is kept as it is");
    return family.getParameter();
  }
  emCheckOptimizationBox(box, familyName, boxName, parameterDimension);
  Cobyla cobyla;
  // The box is normalized to the unit cube by the optimization, so rhoBeg is
  // a fraction of a coordinate of the cube, and has the same meaning on every
  // coordinate of every block.
  cobyla.setRhoBeg(ResourceMap::GetAsScalar("Cobyla-DefaultRhoBeg"));
  cobyla.setMaximumCallsNumber(innerBudget);
  cobyla.setMaximumAbsoluteError(innerRhoEnd);
  // The inner budget bounds the work of the block, it does not define a success
  // condition: Cobyla leaves the loop on the budget with a maximum number of
  // calls status, and keeps the best point of its history. The starting point
  // of the block, the warm start, is always evaluated, so the point which comes
  // back is at least as good as the warm start in the sense of the problem.
  // The core still rejects an empty or a fully penalized optimum, so a genuine
  // failure of the block is still reported.
  cobyla.setCheckStatus(false);
  MaximumLikelihoodFactory likelihood(family);
  likelihood.setOptimizationAlgorithm(cobyla);
  // The fallback of the optimization is the Cobyla retry of the core, from the
  // current parameter; the MultiStart fallback of the core needs a closed box
  // of its own, and here the box is the unit cube, so it is closed, but its
  // starting points are low discrepancy points of the cube which ignore the
  // current parameter, which is the warm start the mixture relies on.
  likelihood.setUseMultiStart(false);
  return likelihood.buildParameter(sample, weights, box);
}

/* The total weight of a column of the responsibilities: the mass of the
 * component, which decides whether its blocks have anything to fit. */
Scalar emComponentMass(const State & state, const UnsignedInteger k)
{
  const UnsignedInteger size = state.responsibilities.getSize();
  Scalar total = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
    total += state.responsibilities(i, k);
  return total;
}

/* A column of the responsibilities of the state, as a Point of the size of the
 * sample. The responsibilities of the state are the input of the blocks of the
 * M-step: a CEM or a SEM stage which overwrote them with hard labels gives the
 * weights of the hard assignment. */
Point emResponsibilityColumn(const State & state, const UnsignedInteger k)
{
  const UnsignedInteger size = state.responsibilities.getSize();
  Point column(size);
  for (UnsignedInteger i = 0; i < size; ++i)
    column[i] = state.responsibilities(i, k);
  return column;
}

// ---- E-step ----

/* Acceptance check of the fitted families. */
void checkFittedFamilies(const Context & context, const State & state)
{
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  if (! (nbClusters > 0))
    throw InternalException(HERE) << "Error: the state has no component";
  const String marginalFamily(marginalFamilyName(context));
  const String copulaFamily(copulaFamilyName(context));
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    const Distribution copula = state.parameters.copulas[k];
    if (! copula.isCopula())
      throw InvalidArgumentException(HERE)
        << "Error: the copula family " << copulaFamily
        << " gave a distribution which is not a copula, for component " << k << ": " << copula;
    if (copula.getDimension() != dimension)
      throw InvalidArgumentException(HERE)
        << "Error: the copula family " << copulaFamily
        << " gave a copula of dimension " << copula.getDimension()
        << ", the sample dimension is " << dimension << ", for component " << k << ": " << copula;
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const Distribution marginal = state.parameters.marginals[k * dimension + j];
      if (marginal.getDimension() != 1)
        throw InvalidArgumentException(HERE)
          << "Error: the marginal family " << marginalFamily
          << " gave a marginal of dimension " << marginal.getDimension()
          << ", a mixture of joint distributions built from one dimensional marginals"
          << " needs univariate marginals, for component " << k << " of coordinate " << j << ": "
          << marginal;
      if (! marginal.isContinuous())
        throw InvalidArgumentException(HERE)
          << "Error: the marginal family " << marginalFamily
          << " gave a discrete marginal, the uniform scores of a discrete marginal"
          << " are not usable as copula arguments, for component " << k
          << " of coordinate " << j << ": " << marginal;
    }
  }
}

/* The name of the marginal family, for the messages which need it.
 *
 * getClassName() on a DistributionFactory handle reports the handle type, not
 * the implementation, so the implementation pointer is what names the family
 * the user gave. */
String marginalFamilyName(const Context & context)
{
  const DistributionFactory marginalFactory(context.factory.getMarginalFactory());
  if (! marginalFactory.getImplementation())
    return String("<undefined>");
  return marginalFactory.getImplementation()->getClassName();
}

/* The name of the copula family, for the messages which need it. */
String copulaFamilyName(const Context & context)
{
  const DistributionFactory copulaFactory(context.factory.getCopulaFactory());
  if (! copulaFactory.getImplementation())
    return String("<undefined>");
  return copulaFactory.getImplementation()->getClassName();
}

/* Allocate the arrays the E-step writes, when their shape does not match the
 * state. The workspace buffers come from resizeWorkspace, called once per cell
 * by the engine; the state arrays belong to the state, so the E-step owns
 * them. */
void allocateBuffers(const Context & context, State & state, Workspace & workspace)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();

  if (! (nbClusters > 0))
    throw InternalException(HERE) << "Error: the state has no component";
  if (state.parameters.marginals.getSize() != nbClusters * dimension)
    throw InternalException(HERE)
      << "Error: the state has " << state.parameters.marginals.getSize() << " marginals,"
      << " expected " << nbClusters << " components of " << dimension << " coordinates";
  if (state.parameters.copulas.getSize() != nbClusters)
    throw InternalException(HERE)
      << "Error: the state has " << state.parameters.copulas.getSize() << " copulas,"
      << " expected one per component, " << nbClusters;
  if (workspace.componentUniformScores.getSize() != nbClusters)
    throw InternalException(HERE)
      << "Error: the workspace was not resized for " << nbClusters
      << " components, it has " << workspace.componentUniformScores.getSize()
      << " uniform score samples";
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    if (workspace.componentUniformScores[k].getSize() != size
        || workspace.componentUniformScores[k].getDimension() != dimension)
      throw InternalException(HERE)
        << "Error: the uniform score sample " << k << " of the workspace has shape "
        << workspace.componentUniformScores[k].getSize() << " x "
        << workspace.componentUniformScores[k].getDimension()
        << ", expected " << size << " x " << dimension;
  }

  if (state.responsibilities.getSize() != size
      || state.responsibilities.getDimension() != nbClusters)
    state.responsibilities = Sample(size, nbClusters);
  if (workspace.softResponsibilities.getSize() != size
      || workspace.softResponsibilities.getDimension() != nbClusters)
    workspace.softResponsibilities = Sample(size, nbClusters);
  if (workspace.componentLogDensities.getSize() != size
      || workspace.componentLogDensities.getDimension() != nbClusters)
    workspace.componentLogDensities = Sample(size, nbClusters);
  if (workspace.logMixtureDensity.getDimension() != size)
    workspace.logMixtureDensity = Point(size);
  if (workspace.logWeights.getDimension() != nbClusters)
    workspace.logWeights = Point(nbClusters);
  if (state.labels.getSize() != size)
    state.labels = Indices(size);
}

/* u_{kij} = clamp(F_{kj}(x_{ij}), delta, 1 - delta) when clampScores is true.
 *
 * The clamp is the objective of the optimization: a copula density can be zero
 * or infinite on the boundary of the unit cube. The density which the factory
 * returns is the JointDistribution of the marginals and of the copula, and it
 * evaluates the raw CDF, so the reported likelihood, responsibilities and
 * selection criteria are rescored with clampScores = false: the clamp must not
 * leak into the diagnostics of the returned mixture.
 *
 * The CDF and the log PDF of a marginal are evaluated in batch on the
 * univariate sample of the coordinate, so the loop over the observations does
 * not build a Point per point. */
void computeUniformScores(const Context & context, const State & state, Workspace & workspace,
                          const Bool clampScores)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  const Scalar delta = clampScores ? uniformScoreClamp() : 0.0;

  // One univariate sample per coordinate, built once for all the components.
  Collection<Sample> columns(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    columns[j] = context.sample.getMarginal(j);

  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    Sample & scores = workspace.componentUniformScores[k];
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const Distribution marginal = state.parameters.marginals[k * dimension + j];
      const Sample probabilities(marginal.computeCDF(columns[j]));
      for (UnsignedInteger i = 0; i < size; ++i)
      {
        Scalar probability = probabilities[i][0];
        if (clampScores)
        {
          // Negated comparisons reject nan as well, so a nan CDF value is
          // clamped instead of propagating into the copula density.
          if (! (probability > delta))
          {
            probability = delta;
          }
          else if (! (probability < 1.0 - delta))
          {
            probability = 1.0 - delta;
          }
        }
        scores(i, j) = probability;
      }
    }
  }
}

/* a_ik = log p_k + sum_j log f_{kj}(x_{ij}) + log c_k(u_i^{(k)}).
 *
 * The marginal part and the copula part are both evaluated in batch: the
 * marginal log PDF of coordinate j on the univariate sample of that coordinate,
 * the copula log density on the uniform score sample of the component. An
 * independent copula is not evaluated: the returned JointDistribution skips it
 * as the product of its marginals, and its density is not defined on the
 * boundary of the unit cube, where the raw CDF of a bounded marginal lands. */
void computeComponentLogDensities(const Context & context, const State & state,
                                                           Workspace & workspace)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();

  Collection<Sample> columns(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    columns[j] = context.sample.getMarginal(j);

  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    for (UnsignedInteger i = 0; i < size; ++i)
      workspace.componentLogDensities(i, k) = workspace.logWeights[k];

    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const Distribution marginal = state.parameters.marginals[k * dimension + j];
      const Sample logPdf(marginal.computeLogPDF(columns[j]));
      for (UnsignedInteger i = 0; i < size; ++i)
        workspace.componentLogDensities(i, k) += logPdf[i][0];
    }

    const Distribution copula = state.parameters.copulas[k];
    if (copula.hasIndependentCopula())
    {
      for (UnsignedInteger i = 0; i < size; ++i)
        workspace.componentLogDensities(i, k)
          = sanitizeLogDensity(workspace.componentLogDensities(i, k));
    }
    else
    {
      const Sample copulaLogPdf(copula.computeLogPDF(workspace.componentUniformScores[k]));
      for (UnsignedInteger i = 0; i < size; ++i)
        workspace.componentLogDensities(i, k)
          = sanitizeLogDensity(workspace.componentLogDensities(i, k) + copulaLogPdf[i][0]);
    }
  }
}

/* The expectation step: the posterior responsibilities of every observation
 * over the components, their MAP labels, and the observed log-likelihood of the
 * mixture.
 *
 * With clampScores = false, the component densities are evaluated on the raw
 * marginal CDFs, exactly as the returned JointDistribution does, and the step
 * scores the density the factory returns. The clamp is the objective of the
 * optimization only; fitCell rescoring the final state with clampScores =
 * false, so the reported likelihood, responsibilities and criteria describe
 * the returned mixture.
 *
 * The log sum exp is computed per observation over the components. An
 * observation whose density is zero under every component has nothing to
 * explain: the model does not fit the data, and the index is reported so the
 * engine can mark the candidate infeasible. */
void eStep(const Context & context, State & state, Workspace & workspace,
           const Bool clampScores)
{
  allocateBuffers(context, state, workspace);
  checkFittedFamilies(context, state);

  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();

  // log p_k, with the zero weight case handled explicitly: std::log(0.0) is not
  // a value a log sum exp can use, and a zero weight means the component
  // contributes nothing, which is exactly what minus infinity says.
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    workspace.logWeights[k] = (state.parameters.weights[k] > 0.0)
      ? std::log(state.parameters.weights[k])
      : SpecFunc::LowestScalar;

  computeUniformScores(context, state, workspace, clampScores);
  computeComponentLogDensities(context, state, workspace);

  Scalar totalLogLikelihood = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    Scalar maximum = workspace.componentLogDensities(i, 0);
    for (UnsignedInteger k = 1; k < nbClusters; ++k)
      if (workspace.componentLogDensities(i, k) > maximum)
        maximum = workspace.componentLogDensities(i, k);

    // maximum cannot be +infinity here: computeComponentLogDensities clamps
    // every infinite density at the largest value the log sum exp can use, so
    // an infinite maximum is by construction minus infinity, which means every
    // component has zero density on this observation.
    if (std::isinf(maximum))
      throw NotDefinedException(HERE)
        << "Error: the observation " << i << " has zero density under every component"
        << " of the mixture";

    // The term of the maximum is exp(0) = 1, so the sum is at least one and its
    // logarithm is never -infinity.
    Scalar sum = 0.0;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
    {
      const Scalar value = workspace.componentLogDensities(i, k);
      // A term which is not finite is a zero density, and contributes nothing.
      const Scalar term = std::isfinite(value) ? std::exp(value - maximum) : 0.0;
      state.responsibilities(i, k) = term;
      sum += term;
    }

    const Scalar logDensity = maximum + std::log(sum);
    workspace.logMixtureDensity[i] = logDensity;
    totalLogLikelihood += logDensity;

    for (UnsignedInteger k = 0; k < nbClusters; ++k)
    {
      state.responsibilities(i, k) /= sum;
      // The soft matrix is the input of the empty-component rule, which reads
      // it after CEM or SEM have overwritten the responsibilities with hard
      // labels.
      workspace.softResponsibilities(i, k) = state.responsibilities(i, k);
    }
  }
  state.logLikelihood = totalLogLikelihood;

  updateLabels(context, state);

  // The classification log-likelihood of the MAP labels: the CEM objective.
  // Every E-step computes it from the component log-densities it has just
  // written, so the value is always the one of the parameters the E-step ran
  // with, which is what the guard and the stopping rule of a CEM stage read.
  Scalar completedLogLikelihood = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
    completedLogLikelihood += workspace.componentLogDensities(i, state.labels[i]);
  state.completedLogLikelihood = completedLogLikelihood;
}

/* The MAP component of every observation, ties going to the smallest component
 * index because the comparison is strict. */
void updateLabels(const Context & context, State & state)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    UnsignedInteger best = 0;
    Scalar bestValue = state.responsibilities(i, 0);
    for (UnsignedInteger k = 1; k < nbClusters; ++k)
      if (state.responsibilities(i, k) > bestValue)
      {
        bestValue = state.responsibilities(i, k);
        best = k;
      }
    state.labels[i] = best;
  }
}

/* The inner budget of the blocks of the M-step, from the M-step mode of the
 * factory. */
void innerBlockBudget(const Context & context, UnsignedInteger & innerBudgetOut,
                                               Scalar & innerRhoEndOut)
{
  emInnerBlockBudget(context.factory.getMStepMode(), innerBudgetOut, innerRhoEndOut);
}

// ---- M-step ----

/* The closed form of the weight block.
 *
 * The responsibilities of the state are the input, so the weights of a CEM or a
 * SEM stage which overwrote them with hard labels are the fractions of the
 * observations assigned to the components, which is the weight update of those
 * algorithms. A component with no mass gets a zero weight, which the E-step of
 * the next iteration reads as a component contributing nothing; the empty
 * component rule of the engine is what gives it a partition back. */
void updateWeights(const Context & context, State & state)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  if (! (size > 0))
    throw InternalException(HERE) << "Error: the sample of the fit is empty";
  // With equal proportions the weights are not estimated: every component has
  // the fixed weight 1/K, whatever the responsibilities are. The empty
  // component rule reads the responsibility masses, not the weights, so it
  // still sees a component which the data left without any responsibility.
  if (context.factory.getProportions() == MixtureFactory::EQUAL_PROPORTIONS)
  {
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
      state.parameters.weights[k] = 1.0 / (1.0 * nbClusters);
    return;
  }
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    Scalar total = 0.0;
    for (UnsignedInteger i = 0; i < size; ++i)
      total += state.responsibilities(i, k);
    state.parameters.weights[k] = total / (1.0 * size);
  }
}

/* The marginal blocks.
 *
 * For every component and every coordinate, a weighted maximum likelihood
 * estimation of the marginal family on the column of the sample, with the
 * responsibilities of the component as weights, on the unit cube of the marginal
 * optimization box of the factory. The estimation carries the current marginal
 * as its template, so the warm starting point of the solver is the parameter the
 * last update of this block left, which is what makes a cycle of blocks a
 * coordinate ascent instead of a restart.
 *
 * The copula term of Q is left out of the block, because it couples every
 * coordinate of the component: including it would make the block an
 * optimization over the whole marginal parameter vector of the component. So
 * the block maximizes an approximation of its own part of Q, and the monotonicity
 * guard of the loop is what keeps the observed log-likelihood increasing. */
void updateMarginals(const Context & context, State & state, const UnsignedInteger innerBudget,
                                              const Scalar innerRhoEnd)
{
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  const String marginalFamily(marginalFamilyName(context));
  const Interval box(context.factory.getMarginalOptimizationBounds());

  // One univariate sample per coordinate, built once for all the components:
  // the weighted estimation of a marginal is done on the whole column, so the
  // same column is the input of every component.
  Collection<Sample> columns(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    columns[j] = context.sample.getMarginal(j);

  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    // A component with no mass has nothing to fit: the weighted likelihood
    // estimation rejects a zero total weight, and its marginal does not
    // contribute to the mixture density anyway.
    if (! (emComponentMass(state, k) > 0.0))
      continue;
    const Point weights = emResponsibilityColumn(state, k);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const UnsignedInteger index = k * dimension + j;
      const Distribution marginal = state.parameters.marginals[index];
      const Point parameter = emFitBlock(marginal, columns[j], weights, box,
                                         marginalFamily, "marginal optimization box",
                                         innerBudget, innerRhoEnd);
      // The handle of the collection is the owner of the marginal, so the
      // parameter is written in place, with the copy on write of the handle
      // protecting a saved copy of the parameters.
      state.parameters.marginals[index].setParameter(parameter);
    }
  }
}

/* The copula block.
 *
 * The uniform scores of the last E-step, of the component which is being
 * optimized, are the input: a copula density is evaluated on the scores of its
 * own marginals, so the block maximizes the copula part of Q with the marginals
 * held fixed, which is the exact block of Q for the copula coordinates.
 *
 * The scores are recomputed from the marginals of the state before the block is
 * solved, because the marginal blocks above changed them: the copula block must
 * be exact with respect to the Q of the current parameters, and the scores of
 * the E-step belong to the parameters of the previous iteration. */
void updateCopula(const Context & context, State & state, Workspace & workspace,
                                           const MixtureFactory::ModelType model,
                                           const UnsignedInteger innerBudget,
                                           const Scalar innerRhoEnd)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  const String copulaFamily(copulaFamilyName(context));
  const Interval box(context.factory.getCopulaOptimizationBounds());

  computeUniformScores(context, state, workspace, true);

  switch (model)
  {
    case MixtureFactory::INDEPENDENT:
    {
      // No copula parameter: every component carries the independent copula of
      // the dimension of the sample, so the product of its marginals, and the
      // optimization box is not needed.
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        state.parameters.copulas[k] = IndependentCopula(dimension);
      return;
    }
    case MixtureFactory::COMMON:
    {
      // One parameter vector for all the components: the copula part of Q is
      // the sum over the components and over the observations of the
      // responsibilities times the log density of the copula at the scores of
      // the component, which is the weighted mean of the log density on the
      // concatenation of the score samples of the components, weighted by the
      // responsibilities.
      Sample concatenated(0, dimension);
      Point weights(size * nbClusters);
      UnsignedInteger index = 0;
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
      {
        concatenated.add(workspace.componentUniformScores[k]);
        for (UnsignedInteger i = 0; i < size; ++i)
          weights[index++] = state.responsibilities(i, k);
      }
      // The template of the estimation is the copula of the first component:
      // all the components of a COMMON structure carry the same parameter
      // vector, so they are instances of the same family, and the warm starting
      // point of the solver is the current common parameter.
      const Distribution copulaTemplate = state.parameters.copulas[0];
      const Point parameter = emFitBlock(copulaTemplate, concatenated, weights, box,
                                         copulaFamily, "copula optimization box",
                                         innerBudget, innerRhoEnd);
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        state.parameters.copulas[k].setParameter(parameter);
      return;
    }
    case MixtureFactory::FREE:
    {
      // One parameter vector per component: one weighted estimation on the
      // score sample of the component, weighted by the responsibilities of the
      // component.
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
      {
        if (! (emComponentMass(state, k) > 0.0))
          continue;
        const Point weights = emResponsibilityColumn(state, k);
        const Distribution copulaTemplate = state.parameters.copulas[k];
        const Point parameter = emFitBlock(copulaTemplate,
                                           workspace.componentUniformScores[k],
                                           weights, box, copulaFamily,
                                           "copula optimization box",
                                           innerBudget, innerRhoEnd);
        state.parameters.copulas[k].setParameter(parameter);
      }
      return;
    }
    default:
      throw InternalException(HERE) << "Error: the model type " << model
           << " is not a valid dependence structure";
  }
}

/* One cycle of the cyclic block coordinate ascent of Q: the weights, then the
 * marginal blocks, then the copula block.
 *
 * The input is the state of the last E-step: the responsibilities of the state
 * and the uniform scores of the workspace. The parameters of the state are
 * written in place; the responsibilities, the labels, the log-likelihoods, the
 * iteration count and the convergence flag are left untouched, because they
 * belong to the E-step and the monotonicity guard of the loop recomputes them
 * from the new parameters. */
void mStep(const Context & context, State & state, Workspace & workspace,
                                    const MixtureFactory::ModelType model)
{
  if (! (state.parameters.weights.getSize() > 0))
    throw InternalException(HERE) << "Error: the state has no component";
  UnsignedInteger innerBudget = 0;
  Scalar innerRhoEnd = 0.0;
  innerBlockBudget(context, innerBudget, innerRhoEnd);

  updateWeights(context, state);
  updateMarginals(context, state, innerBudget, innerRhoEnd);
  updateCopula(context, state, workspace, model, innerBudget, innerRhoEnd);
}

/* The observed log-likelihood decrease which the guard of the loop still
 * accepts, read from the ResourceMap and validated here: a tolerance of 0 or
 * less rejects every iteration which does not increase the objective strictly,
 * which is not a tolerance, it is a rule against any progress at all. */
Scalar monotonicityTolerance()
{
  const Scalar tolerance = ResourceMap::GetAsScalar("MixtureFactory-MonotonicityTolerance");
  if (! (tolerance > 0.0))
    throw InvalidArgumentException(HERE)
      << "Error: MixtureFactory-MonotonicityTolerance must be strictly positive"
      << ", got " << tolerance;
  return tolerance;
}

/* The largest parameter dimension of the marginals of a component: every
 * coordinate is a univariate instance of the same family, so the largest one is
 * the number of parameters the component has to estimate per coordinate. */
UnsignedInteger componentSizeBound(const Context & context, const State & state,
                                                            const UnsignedInteger k,
                                                            const MixtureFactory::ModelType model,
                                                            const UnsignedInteger copulaParameterDimension)
{
  const UnsignedInteger dimension = context.sample.getDimension();
  UnsignedInteger marginalDimension = 0;
  for (UnsignedInteger j = 0; j < dimension; ++j)
    marginalDimension = std::max(marginalDimension,
      state.parameters.marginals[k * dimension + j].getParameterDimension());
  UnsignedInteger bound = marginalDimension + 2;
  if (model == MixtureFactory::FREE)
    bound = std::max(bound, copulaParameterDimension + 2);
  return bound;
}

/* The sizes of a partition, before the component copulas are fitted: the
 * marginal parameter dimensions are known from the fitted marginals, even when
 * a marginal was built on the whole column as a fallback, and the copula
 * parameter dimension is the one of the family, measured on the pooled
 * pseudo-data. Checking before the copula fits is what prevents a component too
 * small for its copula from silently falling back to the independent copula,
 * which would change the model instead of rejecting the partition. */
Bool checkPartitionSizes(Context & context, const State & state,
                                            const MixtureFactory::ModelType model,
                                            const Indices & partition,
                                            const UnsignedInteger copulaParameterDimension)
{
  context.feasibilityDiagnostic = String();
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  Point counts(nbClusters);
  for (UnsignedInteger i = 0; i < size; ++i)
    ++counts[partition[i]];

  // The COMMON structure has one copula parameter vector for every component,
  // so the relevant mass is the pooled one: the sum of the component masses,
  // which is the sample size.
  if (model == MixtureFactory::COMMON
      && ! (1.0 * size >= copulaParameterDimension + 2.0))
  {
    context.feasibilityDiagnostic = OSS() << "the pooled mass " << size
      << " of the COMMON structure is below its derived minimum "
      << copulaParameterDimension + 2 << " = q_cop + 2 with q_cop = "
      << copulaParameterDimension;
    return false;
  }

  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    const UnsignedInteger bound = componentSizeBound(context, state, k, model,
                                                     copulaParameterDimension);
    if (! (counts[k] >= 1.0 * bound))
    {
      context.feasibilityDiagnostic = OSS() << "the component " << k << " has a"
        << " size of " << counts[k] << ", below its derived minimum " << bound
        << " = max(q_m + 2, q_cop + 2), where q_m is the largest parameter"
        << " dimension of its marginals and q_cop is the parameter dimension"
        << " of its copula when the structure gives it one";
      return false;
    }
  }
  return true;
}

/* The effective masses of a fitted state: a component which the iterations
 * have reduced below its derived bound is not over determined any more, so the
 * cell is infeasible rather than a plausible but under determined fit.
 *
 * The failure is recorded in the context before the exception is thrown: the
 * caller of a stage must tell a size failure of the state, which no failure
 * policy can repair, from an optimizer failure, which the REVERT policy is
 * allowed to roll back. A successful check clears the record, so the field is
 * a property of the last check only. */
void checkStateSizes(Context & context, const State & state,
                                          const MixtureFactory::ModelType model)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  context.feasibilityDiagnostic = String();
  if (model == MixtureFactory::COMMON)
  {
    const UnsignedInteger copulaDimension = state.parameters.copulas[0].getParameterDimension();
    if (! (1.0 * size >= copulaDimension + 2.0))
    {
      context.feasibilityDiagnostic = OSS() << "the pooled mass " << size
        << " of the COMMON structure is below its derived minimum "
        << copulaDimension + 2 << " = q_cop + 2 with q_cop = " << copulaDimension;
      throw ComponentSizeException(context.feasibilityDiagnostic);
    }
  }
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    const Scalar mass = emComponentMass(state, k);
    const UnsignedInteger copulaDimension = (model == MixtureFactory::FREE)
      ? state.parameters.copulas[k].getParameterDimension() : 0;
    const UnsignedInteger bound = componentSizeBound(context, state, k, model,
                                                     copulaDimension);
    if (! (mass >= 1.0 * bound))
    {
      context.feasibilityDiagnostic = OSS() << "the component " << k
        << " has an effective size of " << mass << ", below its derived"
        << " minimum " << bound << " = max(q_m + 2, q_cop + 2), where q_m is"
        << " the largest parameter dimension of its marginals and q_cop is the"
        << " parameter dimension of its copula when the structure gives it one";
      throw ComponentSizeException(context.feasibilityDiagnostic);
    }
  }
}

/* Overwrite the responsibilities of the state with the hard rows of its MAP
 * labels, the input of the M-step of a CEM stage. */
void setHardLabels(const Context & context, State & state)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const UnsignedInteger label = state.labels[i];
    if (! (label < nbClusters))
      throw InternalException(HERE) << "Error: the label " << label << " of the"
        << " observation " << i << " is out of the range of the " << nbClusters
        << " components";
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
      state.responsibilities(i, k) = (k == label) ? 1.0 : 0.0;
  }
}

/* Draw one label per observation from the posterior of the last E-step, and
 * overwrite the responsibilities of the state with the hard rows of the drawn
 * labels, the input of the M-step of a SEM stage.
 *
 * The posterior is read from the soft responsibilities of the workspace, which
 * the E-step writes before any hard overwrite, so the draw is made on the
 * posterior even when the responsibilities of the state are already the hard
 * rows of a previous stage. The uniform number is scaled by the row sum, which
 * is one up to the rounding of the log sum exp, so the draw does not depend on
 * the row being exactly normalized. */
void drawHardLabels(const Context & context, State & state, Workspace & workspace)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    Scalar total = 0.0;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
      total += workspace.softResponsibilities(i, k);
    if (! (total > 0.0))
      throw InternalException(HERE) << "Error: the observation " << i
        << " has a row of soft responsibilities which sums to " << total
        << ", nothing to draw from";
    const Scalar target = RandomGenerator::Generate() * total;
    Scalar cumulative = 0.0;
    UnsignedInteger label = nbClusters - 1;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
    {
      cumulative += workspace.softResponsibilities(i, k);
      if (target <= cumulative)
      {
        label = k;
        break;
      }
    }
    state.labels[i] = label;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
      state.responsibilities(i, k) = (k == label) ? 1.0 : 0.0;
  }
}

// ---- stages ----

/* One stage of the chain: the E-step and the M-step of the given algorithm,
 * iterated until the stopping rule of the stage is met or its iteration budget
 * is used. */
void runStage(Context & context, State & state, Workspace & workspace,
                                       const MixtureFactory::ModelType model,
                                       const MixtureFactory::Algorithm algorithm,
                                       const UnsignedInteger maximumIterations,
                                       const Scalar epsilon,
                                       Bool & convergedOut)
{
  if (! (maximumIterations > 0))
    throw InvalidArgumentException(HERE) << "Error: the maximum number of iterations"
      << " of a stage must be strictly positive, got " << maximumIterations;
  if (! (epsilon >= 0.0))
    throw InvalidArgumentException(HERE) << "Error: the stopping epsilon of a stage"
      << " must be non negative, got " << epsilon;
  if (algorithm > MixtureFactory::SEM)
    throw InvalidArgumentException(HERE) << "Error: the algorithm value " << algorithm
      << " is not in the range 0.." << MixtureFactory::SEM;

  const Scalar tolerance = monotonicityTolerance();
  const Bool isStochastic = (algorithm == MixtureFactory::SEM);
  const Bool isClassification = (algorithm == MixtureFactory::CEM);

  // The stage starts from the parameters of the state, whatever the caller did
  // before, so it does its own E-step: the responsibilities, the labels and the
  // likelihoods the stage works with are then the ones of those parameters.
  eStep(context, state, workspace);
  Scalar previousObjective = isClassification
    ? state.completedLogLikelihood : state.logLikelihood;
  convergedOut = false;

  // A SEM stage keeps the best state of its iterations, the initial state
  // included: its draws make the observed log-likelihood oscillate, so the
  // state it ends on is not necessarily the best one it visited.
  Parameters bestParameters;
  Scalar bestObjective = SpecFunc::LowestScalar;
  Bool haveBest = false;
  if (isStochastic)
  {
    bestParameters = saveParameters(state);
    bestObjective = state.logLikelihood;
    haveBest = true;
  }

  for (UnsignedInteger iteration = 0; iteration < maximumIterations; ++iteration)
  {
    const Parameters saved = saveParameters(state);
    const Scalar savedObjective = isClassification
      ? state.completedLogLikelihood : state.logLikelihood;

    switch (algorithm)
    {
      case MixtureFactory::EM:
        // The posterior responsibilities of the E-step are the input of the
        // M-step, which is the classical EM.
        break;
      case MixtureFactory::CEM:
        setHardLabels(context, state);
        // The hard partition is the input of this M-step: a component with
        // fewer hard labels than its derived bound would be fitted with fewer
        // points than parameters, so the stage stops before that M-step and
        // the cell is infeasible with the reason.
        checkStateSizes(context, state, model);
        break;
      case MixtureFactory::SEM:
        drawHardLabels(context, state, workspace);
        break;
      default:
        throw InternalException(HERE) << "Error: the algorithm " << algorithm
          << " is not a stage of the chain";
    }

    mStep(context, state, workspace, model);
    eStep(context, state, workspace);
    state.iterations++;

    // The objective of the stage: the observed log-likelihood for EM and SEM,
    // the classification log-likelihood for CEM, which is what a CEM stage
    // maximizes.
    const Scalar objective = isClassification
      ? state.completedLogLikelihood : state.logLikelihood;

    // The guard: the marginal blocks maximize an approximation of their own
    // part of Q, so the objective can decrease. The parameters are restored,
    // and the E-step puts the responsibilities, the labels and the likelihoods
    // back in agreement with them. The E-step of the restore gives exactly the
    // likelihood of the saved parameters, because it is deterministic, so the
    // objective of the stage does not move.
    if (! (objective >= savedObjective - tolerance))
    {
      LOGINFO(OSS() << "The M-step of stage " << algorithm << " decreased the "
        << (isClassification ? "classification" : "observed")
        << " log-likelihood from " << savedObjective << " to " << objective
        << ", the parameters of the iteration are restored");
      restoreParameters(state, saved);
      eStep(context, state, workspace);
      convergedOut = false;
      // EM and CEM are deterministic given the parameters they hold, so an
      // iteration the guard undoes would give the same result if it were
      // repeated: the stage has nothing left to do and stops. SEM draws new
      // labels at each iteration, so a new draw is tried until the budget.
      if (!isStochastic)
      {
        // The final responsibilities of a CEM stage are the hard rows of its
        // MAP labels, so its entropy is zero and its ICL equals its BIC.
        if (isClassification)
          setHardLabels(context, state);
        return;
      }
      continue;
    }

    if (isStochastic && objective > bestObjective)
    {
      bestObjective = objective;
      bestParameters = saveParameters(state);
      haveBest = true;
    }

    // The increment rule: the relative change of the objective, which does not
    // depend on the scale of the likelihood. SEM has no increment rule, because
    // its labels are random and its increment oscillates, so it stops by
    // iteration count only.
    if (!isStochastic)
    {
      const Scalar change = std::abs(objective - previousObjective)
        / (1.0 + std::abs(objective));
      if (change <= epsilon)
      {
        convergedOut = true;
        if (isClassification)
          setHardLabels(context, state);
        return;
      }
      previousObjective = objective;
    }
  }

  if (isStochastic)
  {
    // The budget is the only stopping rule of a SEM stage. Restoring the best
    // parameters and running the E-step gives exactly the soft state the best
    // iteration ended on, because the E-step is deterministic given the
    // parameters.
    if (haveBest)
    {
      restoreParameters(state, bestParameters);
      eStep(context, state, workspace);
    }
    // A SEM stage never reports convergence: its budget is not a stopping rule
    // in the sense of the other stages, and its random increments cannot prove
    // that the parameters have settled.
    convergedOut = false;
    return;
  }

  // The budget is exhausted without meeting the increment rule.
  convergedOut = false;
  if (isClassification)
    setHardLabels(context, state);
}

// ---- engine: grid, initialization, criteria and construction ----

/* Allocate every buffer of a workspace for the given sample size, dimension
 * and number of components. The cell allocates it once, after n, d and K are
 * known; the stages of the chain reuse it. */
void resizeWorkspace(Workspace & workspace,
                     const UnsignedInteger size,
                     const UnsignedInteger dimension,
                     const UnsignedInteger nbClusters)
{
  workspace.componentLogDensities = Sample(size, nbClusters);
  workspace.logMixtureDensity = Point(size);
  workspace.logWeights = Point(nbClusters);
  // Grow the collection in place instead of assigning it from a temporary:
  // GCC 16 on mingw warns about the destruction of the temporary vector of
  // Sample with -Wfree-nonheap-object, a false positive which the CI promotes
  // to an error.
  workspace.componentUniformScores.clear();
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    workspace.componentUniformScores.add(Sample(size, dimension));
  workspace.softResponsibilities = Sample(size, nbClusters);
}

/* Save the parameter part of a state.
 *
 * The distribution handles are copied by the collection assignment, and the
 * distribution handle is copy-on-write, so a later modification of the state
 * through a non const method clones the implementation and cannot corrupt the
 * saved value. */
Parameters saveParameters(const State & state)
{
  return state.parameters;
}

/* Write a saved parameter part back into a state.
 *
 * The responsibilities, the labels, the log-likelihoods, the iteration count and
 * the convergence flag are left untouched: they are the output of the E-step, and
 * the monotonicity guard recomputes them from the restored parameters instead of
 * copying back values which would then describe the parameters of before the
 * rejected M-step. */
void restoreParameters(State & state, const Parameters & saved)
{
  state.parameters = saved;
}

/* The engine of the estimation: the candidate grid, the initialization, the
 * chain of stages, the criteria and the selection. These are free functions of
 * this anonymous namespace taking the Context, so that the sample and the
 * configuration are explicit arguments for the whole fit; the grid is more
 * work on the same context, not a second class carrying the same references.
 *
 * References:
 * - A. P. Dempster, S. L. Laird, D. B. Rubin, "Maximum likelihood from
 *   incomplete data via the EM algorithm", Journal of the Royal Statistical
 *   Society, Series B, vol. 39, no. 1, 1977,
 *   DOI 10.1111/j.2517-6161.1977.tb01600.x: the E-step and the M-step as the
 *   maximization of the expected complete data log-likelihood Q, and the
 *   monotonicity of the observed log-likelihood which the guard of runStage
 *   protects.
 * - P. Tseng, "Convergence of a block coordinate descent method for
 *   nondifferentiable minimization", Journal of Optimization Theory and
 *   Applications, vol. 109, no. 3, pp. 475-494, 2001,
 *   DOI 10.1023/a:1017501703105: the cyclic block coordinate descent structure
 *   which motivates the block organization of the M-step. Its convergence
 *   theorem needs a unique maximizer of every block and exact block
 *   maximization; this implementation does not establish either hypothesis. The
 *   marginal block omits the copula term of Q, the blocks stop on their solver
 *   budget, and the monotonicity guard only ensures that the accepted
 *   iterations do not decrease the observed log-likelihood, so the reference
 *   explains the design, not a convergence result for this code.
 * - S. J. Wright, "Coordinate descent algorithms", Mathematical Programming,
 *   vol. 151, no. 1, pp. 3-34, 2015, DOI 10.1007/s10105-015-0892-3: the
 *   coordinate-wise stationarity argument, and the behaviour of a derivative
 *   free solver on blocks of small dimension.
 * - G. Schwarz, "Estimating the dimension of a model", The Annals of
 *   Statistics, vol. 6, no. 3, pp. 461-464, 1978, DOI 10.1214/aos/1176344136:
 *   the Bayesian Information Criterion, penalized by the parameter count times
 *   log n.
 * - G. Celeux, G. Govaert, "A classification EM algorithm for clustering and
 *   two stochastic versions", Computational Statistics & Data Analysis,
 *   vol. 14, no. 3, pp. 315-332, 1992, DOI 10.1016/0167-9473(92)90042-E: the
 *   CEM stage, which maximizes the classification likelihood of the MAP labels
 *   instead of the observed log likelihood, and the stochastic versions of the
 *   E-step. The hard responsibilities left by a CEM stage, and the fact that
 *   the size bound is checked on the hard masses the cell returns, are
 *   implementation choices of this class.
 * - G. Celeux, G. Diebolt, "The SEM algorithm: a probabilistic teacher
 *   algorithm derived from the EM algorithm for the mixture problem",
 *   Computational Statistics Quarterly, vol. 2, pp. 73-82, 1985: the SEM stage,
 *   which draws the labels instead of taking their expectation. Keeping the
 *   best state visited rather than the last one, and reporting converged false
 *   since there is no monotone objective to stop on, are implementation
 *   choices of this class.
 * - C. Biernacki, G. Celeux, G. Govaert, "Assessing a mixture model for
 *   clustering with the integrated completed likelihood", IEEE Transactions on
 *   Pattern Analysis and Machine Intelligence, vol. 22, no. 7, pp. 719-725,
 *   2000, DOI 10.1109/34.865189: the ICL criterion, the completed likelihood
 *   penalized by the parameter count. Its entropy form, the BIC plus twice the
 *   entropy of the responsibilities, is the usual approximation of the
 *   completed likelihood and is the one implemented here.
 * - G. Celeux, G. Soromenho, "An entropy criterion for assessing the number of
 *   clusters in a mixture model", Journal of Classification, vol. 13,
 *   pp. 195-212, 1996, DOI 10.1007/BF01246098: the NEC criterion, the entropy
 *   of the responsibilities normalized by the gain of log likelihood over the
 *   best one component model. Dividing by that gain, and returning +inf when
 *   the gain is not positive, fix the convention of this class; the sample
 *   entropy is computed without its irrelevant additive constant. */

/* The value of the criterion which drives the selection of a candidate. */
Scalar engineCriterionValue(const Candidate & candidate,
                            const MixtureFactory::Criterion criterion)
{
  switch (criterion)
  {
    case MixtureFactory::BIC:
      return candidate.bic;
    case MixtureFactory::ICL:
      return candidate.icl;
    case MixtureFactory::NEC:
      return candidate.nec;
    default:
      return SpecFunc::Infinity;
  }
}

/* The diagnostics of a fitted cell. */
MixtureFactoryResult engineToResult(const Candidate & candidate,
                                    const MixtureFactory::Criterion criterion,
                                    const Indices & algorithms)
{
  MixtureFactoryResult result;
  result.setLogLikelihood(candidate.state.logLikelihood);
  result.setCompletedLogLikelihood(candidate.state.completedLogLikelihood);
  result.setEntropy(candidate.entropy);
  result.setBIC(candidate.bic);
  result.setICL(candidate.icl);
  result.setNEC(candidate.nec);
  result.setCriterion(criterion);
  result.setModelType(candidate.requestedModel);
  result.setEffectiveModelType(candidate.effectiveModel);
  result.setResponsibilities(candidate.state.responsibilities);
  result.setLabels(candidate.state.labels);
  result.setAlgorithmChain(algorithms);
  result.setIterations(candidate.state.iterations);
  result.setConverged(candidate.state.converged);
  result.setFeasible(candidate.feasible);
  result.setDiagnostic(candidate.diagnostic);
  return result;
}

Mixture fit(Context & context, MixtureFactoryResult & diagnosticsOut)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const Indices nbClusters(context.factory.getNbClusters());
  const Indices modelTypes(context.factory.getModelTypes());
  const Indices algorithms(context.factory.getAlgorithms());
  const MixtureFactory::Criterion criterion(context.factory.getCriterion());
  const MixtureFactory::Initialization initialization(context.factory.getInitialization());

  // The universal minimum size of a component is 2, the q_m + 2 bound of a
  // family with no parameter. When the marginal family can tell its parameter
  // dimension without a sample, the bound becomes q_m + 2, and a candidate
  // which cannot give every component that many observations is rejected
  // before its two n x K buffers are allocated. This is a necessary condition
  // only: the exact bound depends on the fitted instances and on the copula
  // structure, and checkStateSizes checks it once they are known. A factory
  // which does not implement build() without a sample is simply skipped here,
  // the later checks still apply.
  UnsignedInteger minimumComponentSize = 2;
  try
  {
    const Distribution marginalPrototype(context.factory.getMarginalFactory().build());
    if (marginalPrototype.getDimension() == 1)
      minimumComponentSize = std::max(minimumComponentSize,
                                      marginalPrototype.getParameterDimension() + 2);
  }
  catch (const Exception &)
  {
    // No default instance of the family is available: the universal bound
    // above is all that can be checked before the sample is used.
  }

  Collection<Candidate> grid;
  for (UnsignedInteger indexK = 0; indexK < nbClusters.getSize(); ++indexK)
    for (UnsignedInteger indexM = 0; indexM < modelTypes.getSize(); ++indexM)
    {
      Candidate candidate;
      candidate.nbClusters = nbClusters[indexK];
      candidate.requestedModel = static_cast<MixtureFactory::ModelType>(modelTypes[indexM]);
      candidate.effectiveModel = candidate.requestedModel;
      // A one dimensional sample has no dependence to model: the copula of
      // dimension one is the identity, so only the independent structure is
      // meaningful. Forcing the effective model here, before the initialization,
      // is what keeps the copula family out of the whole fit: the initializer
      // and the M-step then never build a copula of dimension one, which a
      // bivariate family would reject.
      if (dimension == 1 && candidate.effectiveModel != MixtureFactory::INDEPENDENT)
      {
        LOGWARN(OSS() << "The sample is one dimensional, the structure "
          << candidate.requestedModel << " of the candidate with "
          << candidate.nbClusters << " components is optimized as the"
          << " independent structure");
        candidate.effectiveModel = MixtureFactory::INDEPENDENT;
      }
      // Every component needs at least minimumComponentSize observations, the
      // q_m + 2 bound of the marginal family when it is known and 2 otherwise,
      // so more than size / minimumComponentSize components cannot all reach
      // their bound. Such a cell is infeasible before anything is allocated:
      // without this guard a large cluster count would allocate two n x K
      // responsibility buffers before the partition size check rejects it. The
      // copula part of the bound, and the exact marginal dimensions of the
      // fitted instances, are still checked in checkStateSizes.
      if (candidate.nbClusters > size / minimumComponentSize)
      {
        // The cells of a user partition are not starts which can fail: the
        // partition is a configuration, so its length and its labels are
        // checked before the cell is skipped, and a well formed partition
        // which cannot give every component its minimum is reported as an
        // undersized partition instead of an infeasibility. A randomized
        // initialization keeps the infeasible cell, because a later start may
        // still separate the components.
        if (initialization == MixtureFactory::USER_PARTITION)
        {
          checkUserPartition(context, candidate.nbClusters);
          throw InvalidArgumentException(HERE) << "Error: the user partition"
            << " cannot give each of its " << candidate.nbClusters
            << " components the derived minimum of " << minimumComponentSize
            << " observations out of " << size;
        }
        candidate.feasible = false;
        candidate.diagnostic = OSS() << "the candidate has " << candidate.nbClusters
          << " components for " << size << " observations, but each component"
          << " needs at least " << minimumComponentSize << " observations";
        grid.add(candidate);
        continue;
      }
      // The seed of the cell is derived from the seed of the factory and from
      // the position of the cell in the deterministic grid order, s0 + c modulo
      // 2^32, so that the draws of a cell do not depend on the order in which
      // the cells are evaluated.
      const UnsignedInteger cellIndex = static_cast<UnsignedInteger>(grid.getSize());
      RandomGenerator::SetSeed(context.factory.getRandomSeed() + cellIndex);
      Workspace workspace;
      resizeWorkspace(workspace, size, dimension, candidate.nbClusters);
      try
      {
        fitCell(context, candidate, workspace);
      }
      // A cell which cannot be fitted is kept as infeasible with its reason, so
      // the diagnostics of the grid carry why a candidate was not selected. An
      // InternalException is a bug of the engine and is not caught here.
      catch (const NotDefinedException & ex)
      {
        candidate.feasible = false;
        candidate.diagnostic = String(ex.what());
      }
      catch (const InvalidArgumentException &)
      {
        // An invalid argument is a configuration of the factory, not a
        // property of a cell: the dimension or the values of a box, a user
        // partition whose length or labels are wrong, a family which does not
        // give marginals or a copula of the right dimension concern every
        // cell, and a missing optimization box cannot be repaired by trying
        // another cell. They are reported to the caller instead of being
        // recorded as the infeasibility of one cell; a cell which cannot be
        // fitted for a reason of the data is a NotDefinedException above.
        throw;
      }
      grid.add(candidate);
    }

  // The NEC needs the observed log-likelihood of the best one component cell,
  // which is only known once the whole grid has been fitted.
  Scalar logLikelihoodOne = SpecFunc::LowestScalar;
  for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
    if (grid[index].feasible && grid[index].nbClusters == 1
        && grid[index].state.logLikelihood > logLikelihoodOne)
      logLikelihoodOne = grid[index].state.logLikelihood;

  for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
    if (grid[index].feasible)
    {
      grid[index].parameterCount = parameterCount(grid[index].state,
                                                  grid[index].effectiveModel,
                                                  context.factory.getProportions());
      computeCriteria(context, grid[index], logLikelihoodOne);
    }

  // The common scale of the criterion buckets: the largest absolute criterion
  // of the feasible grid, so the tolerance stays relative as before while the
  // buckets do not depend on the pair of candidates being compared.
  const Scalar tolerance = ResourceMap::GetAsScalar("MixtureFactory-CriterionComparisonTolerance");
  if (! (tolerance > 0.0))
    throw InvalidArgumentException(HERE) << "Error:"
      << " MixtureFactory-CriterionComparisonTolerance must be strictly"
      << " positive, got " << tolerance;
  Scalar criterionScale = 1.0;
  for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
  {
    if (! grid[index].feasible)
      continue;
    const Scalar value = engineCriterionValue(grid[index], criterion);
    if (std::isfinite(value))
      criterionScale = std::max(criterionScale, std::abs(value));
  }
  const Scalar bucket = tolerance * criterionScale;
  Collection<CandidateOrderKey> keys(grid.getSize());
  for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
  {
    CandidateOrderKey & key = keys[index];
    key.parameterCount = grid[index].parameterCount;
    key.nbClusters = grid[index].nbClusters;
    key.effectiveModel = grid[index].effectiveModel;
    if (! grid[index].feasible)
      continue;
    const Scalar value = engineCriterionValue(grid[index], criterion);
    // A non finite criterion is not graded: the NEC of a candidate whose
    // total log likelihood gain is not positive is +inf, and it is ranked
    // after every finite criterion, whatever its value. A NaN cannot be
    // ordered, so it is ranked with the infinite values.
    if (std::isfinite(value))
      key.grade = std::floor(value / bucket);
    else
      key.finite = false;
  }

  UnsignedInteger bestIndex = 0;
  Bool found = false;
  for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
  {
    if (! grid[index].feasible)
      continue;
    if (! found)
    {
      found = true;
      bestIndex = index;
      continue;
    }
    if (orderKeyLess(keys[index], keys[bestIndex]))
      bestIndex = index;
  }
  if (! found)
  {
    OSS reasons;
    for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
      reasons << "cell " << index << ": " << grid[index].diagnostic << "; ";
    throw NotDefinedException(HERE) << "Error: no candidate of the grid could be"
      << " fitted, the reasons of the cells are " << reasons.str();
  }

  const Candidate & best(grid[bestIndex]);
  Mixture::DistributionCollection atoms(best.nbClusters);
  for (UnsignedInteger k = 0; k < best.nbClusters; ++k)
    atoms[k] = buildAtom(context, best.state, k);
  const Mixture mixture(atoms, best.state.parameters.weights);

  diagnosticsOut = engineToResult(best, criterion, algorithms);
  if (context.factory.getKeepCandidates())
  {
    Indices order(grid.getSize());
    for (UnsignedInteger index = 0; index < grid.getSize(); ++index)
      order[index] = index;
    // The selected candidate must be the first one of the collection, so the
    // order is the selection order: feasible cells first, then the common order
    // of the selection and the diagnostics, then the position in the grid to
    // keep a strict weak ordering.
    std::sort(order.begin(), order.end(), [&grid, &keys](const UnsignedInteger a,
                                                         const UnsignedInteger b)
    {
      if (grid[a].feasible != grid[b].feasible)
        return grid[a].feasible;
      if (! grid[a].feasible)
        return a < b;
      if (orderKeyLess(keys[a], keys[b]))
        return true;
      if (orderKeyLess(keys[b], keys[a]))
        return false;
      return a < b;
    });
    MixtureFactoryResult::MixtureFactoryResultCollection results;
    for (UnsignedInteger index = 0; index < order.getSize(); ++index)
      results.add(engineToResult(grid[order[index]], criterion, algorithms));
    diagnosticsOut.setCandidates(results);
  }
  return mixture;
}

/* Move the parameters of a state inside the optimization boxes of their
 * families, and report whether at least one parameter was moved. The
 * initialization fits the marginals and the copulas without constraints, so
 * its parameters can lie outside of the boxes of the M-step. A bounded M-step
 * started outside the box can give a state whose likelihood is lower than the
 * one of the initializer, and the monotonicity guard would then restore the
 * out-of-box initializer, which the fit would return. Projecting the
 * initializer on the box is the nearest feasible start in the coordinates of
 * the family, and keeps the M-step inside the box the caller asked for.
 *
 * A family whose box does not have its parameter dimension is left as is: the
 * M-step reports that configuration error itself. A projected parameter vector
 * which its family rejects invalidates the attempt, because no feasible start
 * can be built from it. */
Bool projectStateOnBoxes(const Context & context, State & state,
                         const MixtureFactory::ModelType model,
                         String & reasonOut, Bool & movedOut)
{
  movedOut = false;
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  const Interval marginalBox(context.factory.getMarginalOptimizationBounds());
  const Interval copulaBox(context.factory.getCopulaOptimizationBounds());
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const Distribution marginal(state.parameters.marginals[k * dimension + j]);
      const UnsignedInteger parameterDimension = marginal.getParameterDimension();
      if (parameterDimension == 0 || marginalBox.getDimension() != parameterDimension)
        continue;
      Point parameter(marginal.getParameter());
      const Point lowerBound(marginalBox.getLowerBound());
      const Point upperBound(marginalBox.getUpperBound());
      Bool moved = false;
      for (UnsignedInteger i = 0; i < parameterDimension; ++i)
        if (! (parameter[i] >= lowerBound[i]) || ! (parameter[i] <= upperBound[i]))
        {
          parameter[i] = std::min(std::max(parameter[i], lowerBound[i]), upperBound[i]);
          moved = true;
        }
      if (! moved)
        continue;
      try
      {
        Distribution projected(marginal);
        projected.setParameter(parameter);
        state.parameters.marginals[k * dimension + j] = projected;
      }
      // The projection is not a valid member of the family, so the initializer
      // cannot be moved inside the box and the attempt has no feasible start.
      catch (const Exception & ex)
      {
        reasonOut = OSS() << "the initial marginal " << j << " of component "
          << k << " has parameter " << marginal.getParameter() << ", outside the"
          << " marginal optimization box " << marginalBox << ", and its"
          << " projection " << parameter << " is not a valid parameter: " << ex;
        return false;
      }
      movedOut = true;
    }
  if (model == MixtureFactory::INDEPENDENT)
    return true;
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
  {
    // The COMMON structure shares one copula between the components; the loop
    // projects every handle, which is harmless and keeps the free structure
    // and the shared one on the same code path.
    const Distribution copula(state.parameters.copulas[k]);
    const UnsignedInteger parameterDimension = copula.getParameterDimension();
    if (parameterDimension == 0 || copulaBox.getDimension() != parameterDimension)
      continue;
    Point parameter(copula.getParameter());
    const Point lowerBound(copulaBox.getLowerBound());
    const Point upperBound(copulaBox.getUpperBound());
    Bool moved = false;
    for (UnsignedInteger i = 0; i < parameterDimension; ++i)
      if (! (parameter[i] >= lowerBound[i]) || ! (parameter[i] <= upperBound[i]))
      {
        parameter[i] = std::min(std::max(parameter[i], lowerBound[i]), upperBound[i]);
        moved = true;
      }
    if (! moved)
      continue;
    try
    {
      Distribution projected(copula);
      projected.setParameter(parameter);
      state.parameters.copulas[k] = projected;
    }
    catch (const Exception & ex)
    {
      reasonOut = OSS() << "the initial copula of component " << k
        << " has parameter " << copula.getParameter() << ", outside the copula"
        << " optimization box " << copulaBox << ", and its projection "
        << parameter << " is not a valid parameter: " << ex;
      return false;
    }
    movedOut = true;
  }
  return true;
}

void fitCell(Context & context, Candidate & candidate, Workspace & workspace)
{
  const UnsignedInteger nbClusters = candidate.nbClusters;
  const MixtureFactory::Initialization initialization(context.factory.getInitialization());
  const MixtureFactory::OptimizerFailurePolicy policy(context.factory.getOptimizerFailurePolicy());
  const Indices algorithms(context.factory.getAlgorithms());
  const Indices maximumIterations(context.factory.getMaximumIterations());
  const Point epsilons(context.factory.getEpsilons());
  const UnsignedInteger nbTry(context.factory.getNbTry());
  const MixtureFactory::Algorithm lastAlgorithm = static_cast<MixtureFactory::Algorithm>(
    algorithms[algorithms.getSize() - 1]);

  State bestState;
  Bool haveBest = false;
  String initializationFailure;
  context.feasibilityDiagnostic = String();
  for (UnsignedInteger attempt = 0; attempt < nbTry; ++attempt)
  {
    State state;
    Bool attemptFailed = false;
    // A size failure ends only the attempt which produced it, not the cell: the
    // best state of the earlier starts is kept, and a later start of a random
    // initialization can still give a feasible fit. The cell is infeasible
    // only when no attempt succeeds.
    const auto failAttempt = [&](const String & reason)
    {
      initializationFailure = OSS() << "the attempt " << attempt << " of the"
        << " candidate with " << nbClusters << " components failed: " << reason;
      LOGWARN(initializationFailure);
    };
    if (! initializeState(context, state, workspace, candidate, initialization))
    {
      // A failed attempt does not fail the cell: the initialization is random,
      // so the next attempt can separate the components. The reason of the
      // last failed attempt is kept for the diagnostic of the cell when every
      // attempt fails. A configuration error is not a feasibility failure and
      // is not reported here.
      String diagnostic;
      if (! context.feasibilityDiagnostic.empty())
        diagnostic = OSS() << ": " << context.feasibilityDiagnostic;
      initializationFailure = OSS() << "the initialization of the candidate with"
        << " " << nbClusters << " components could not give a partition with"
        << " non empty components, all above their derived size bound"
        << diagnostic;
      LOGWARN(OSS() << "The attempt " << attempt << " of the candidate with"
        << " " << nbClusters << " components failed: " << initializationFailure);
      continue;
    }

    // The unbounded fit of the initialization can leave a family outside of
    // its optimization box, where the monotonicity guard cannot protect the
    // bounded chain: the state is moved to the nearest point of the box first.
    String boxFailure;
    Bool projected = false;
    if (! projectStateOnBoxes(context, state, candidate.effectiveModel,
                              boxFailure, projected))
    {
      initializationFailure = boxFailure;
      LOGWARN(OSS() << "The attempt " << attempt << " of the candidate with"
        << " " << nbClusters << " components has no projection inside the"
        << " optimization boxes: " << boxFailure);
      continue;
    }
    if (projected)
      eStep(context, state, workspace);

    // The degenerate structure rule: a dependence structure which has nothing
    // to share or to fit is reported as the independent structure, because the
    // diagnostics would otherwise carry a COMMON or FREE structure whose only
    // difference with INDEPENDENT is its name. A copula without free parameter
    // is not enough to conclude: a parameterless copula can be dependent, for
    // example an ordinal sum of dependent blocks, and the structure is then a
    // real choice which must be kept.
    Bool allCopulasIndependent = true;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
      if (! state.parameters.copulas[k].hasIndependentCopula())
      {
        allCopulasIndependent = false;
        break;
      }
    if (candidate.effectiveModel != MixtureFactory::INDEPENDENT
        && state.parameters.copulas[0].getParameterDimension() == 0
        && allCopulasIndependent)
    {
      LOGWARN(OSS() << "The copula family " << copulaFamilyName(context) << " has no"
        << " free parameter, the structure " << candidate.effectiveModel
        << " of the candidate with " << nbClusters << " components is"
        << " optimized as the independent structure");
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        state.parameters.copulas[k] = IndependentCopula(context.sample.getDimension());
      candidate.effectiveModel = MixtureFactory::INDEPENDENT;
      // The observed log-likelihood of the state describes the copulas the
      // E-step which follows will read, so it is recomputed here.
      eStep(context, state, workspace);
    }

    for (UnsignedInteger stage = 0; stage < algorithms.getSize(); ++stage)
    {
      const Parameters saved = saveParameters(state);
      const MixtureFactory::Algorithm algorithm = static_cast<MixtureFactory::Algorithm>(
        algorithms[stage]);
      const UnsignedInteger iterations(maximumIterations.getSize() == 1
        ? maximumIterations[0] : maximumIterations[stage]);
      const Scalar epsilon(epsilons.getSize() == 1 ? epsilons[0] : epsilons[stage]);
      Bool converged = false;
      try
      {
        runStage(context, state, workspace, candidate.effectiveModel,
                 algorithm, iterations, epsilon, converged);
      }
      // A size failure of the state is not an optimizer failure: restoring
      // the parameters of the beginning of the stage cannot repair it. When
      // the stage is the last CEM of the chain the hard assignment it produces
      // is what the attempt would return, so the attempt fails and a later
      // start can still give a feasible fit. For an intermediate stage the
      // soft state is what the next stage works on, so the failure policy
      // applies as for an optimizer failure.
      catch (const ComponentSizeException & ex)
      {
        // A size failure of the state is not an optimizer failure: restoring
        // the parameters of the beginning of the stage cannot repair it. A
        // CEM stage is special whatever its position in the chain: its size
        // failure comes from the hard assignment it has just produced, and the
        // soft state of the beginning of the stage is still available when the
        // policy allows a revert. With THROW, ending the attempt rather than
        // throwing is what keeps the earlier successful starts of the cell:
        // the failed hard assignment is not a configuration error, and a later
        // start can still give a feasible fit. For the other algorithms, THROW
        // ends the cell as before.
        if (algorithm == MixtureFactory::CEM
            && (policy == MixtureFactory::THROW
                || stage + 1 == algorithms.getSize()))
        {
          failAttempt(OSS() << ex);
          attemptFailed = true;
          break;
        }
        if (policy == MixtureFactory::THROW)
          throw;
        LOGWARN(OSS() << "The stage " << stage << " of the candidate with"
          << " " << nbClusters << " components failed with " << ex
          << ", the parameters of the beginning of the stage are kept");
        restoreParameters(state, saved);
        eStep(context, state, workspace);
        converged = false;
      }
      // A block whose optimization did not yield a usable optimum. The policy
      // decides: THROW lets the exception reach the grid, which marks the cell
      // infeasible with the message of the block; REVERT keeps the state at the
      // parameters of the beginning of the stage and goes on with the next
      // stage, so that one hard block does not destroy a candidate the other
      // stages can still fit.
      catch (const NotDefinedException & ex)
      {
        if (policy == MixtureFactory::THROW)
          throw;
        LOGWARN(OSS() << "The stage " << stage << " of the candidate with"
          << " " << nbClusters << " components failed with " << ex
          << ", the parameters of the beginning of the stage are kept");
        restoreParameters(state, saved);
        eStep(context, state, workspace);
        converged = false;
      }
      state.converged = converged;
      if (! reassignEmptyComponents(context, state, workspace,
                                    candidate.effectiveModel))
      {
        String diagnostic;
        if (! context.feasibilityDiagnostic.empty())
          diagnostic = OSS() << ": " << context.feasibilityDiagnostic;
        failAttempt(OSS() << "the candidate with " << nbClusters
          << " components kept a component with no mass or below its derived"
          << " size bound after "
          << context.factory.getMaximumReinitializations()
          << " reinitializations" << diagnostic);
        attemptFailed = true;
        break;
      }
      // The effective masses after the stage and the empty component rule: a
      // component below its derived bound would be fitted with fewer points
      // than parameters, so the attempt is infeasible with the reason.
      try
      {
        checkStateSizes(context, state, candidate.effectiveModel);
      }
      catch (const ComponentSizeException & ex)
      {
        failAttempt(OSS() << ex);
        attemptFailed = true;
        break;
      }
    }
    if (attemptFailed)
      continue;
    // Score the density which the factory returns, not the clamped objective:
    // the fitted marginals can give a CDF which the clamp moved, and the
    // returned JointDistribution evaluates the raw value. The E-step on the raw
    // scores rewrites the observed log-likelihood, the responsibilities and the
    // labels, so the diagnostics and the selection criteria describe the
    // returned mixture. A candidate whose returned density is zero on an
    // observation has no finite likelihood and is infeasible.
    try
    {
      eStep(context, state, workspace, false);
    }
    catch (const NotDefinedException & ex)
    {
      failAttempt(OSS() << ex);
      continue;
    }
    // A candidate whose last stage is CEM ends with hard responsibilities,
    // which makes its entropy zero and therefore its ICL equal to its BIC. The
    // hard assignment is rebuilt from the labels of the published density, and
    // the size bound is a property of that assignment: a hard assignment which
    // puts a component below its derived bound makes the attempt infeasible
    // instead of being reported as a feasible fit. For the other algorithms,
    // the published soft responsibilities can differ from the clamped ones
    // enough to change a component mass, so the size bound is rechecked too.
    try
    {
      if (lastAlgorithm == MixtureFactory::CEM)
        setHardLabels(context, state);
      checkStateSizes(context, state, candidate.effectiveModel);
    }
    catch (const ComponentSizeException & ex)
    {
      failAttempt(OSS() << ex);
      continue;
    }
    // The candidate is published as a Mixture, and the Mixture constructor
    // prunes every atom whose weight is below Mixture-SmallWeight times the
    // largest weight. A pruned atom would leave the diagnostics with one
    // responsibility column and one label per fitted component, describing a
    // different mixture than the returned one, so the pruning rule is enforced
    // here, before the candidate is accepted and scored. The threshold is a
    // configuration of the Mixture class, not a property of this fit: a
    // candidate it cannot represent is infeasible with the reason.
    Scalar maximumWeight = 0.0;
    for (UnsignedInteger k = 0; k < candidate.nbClusters; ++k)
      maximumWeight = std::max(maximumWeight, state.parameters.weights[k]);
    // A non positive maximum means every weight is zero: the Mixture
    // constructor would reject the collection as a configuration error,
    // whereas the state is only an infeasible fit.
    if (! (maximumWeight > 0.0))
    {
      failAttempt(OSS() << "the candidate with " << candidate.nbClusters
        << " components has no positive weight");
      continue;
    }
    const Scalar smallWeight = ResourceMap::GetAsScalar("Mixture-SmallWeight")
      * maximumWeight;
    for (UnsignedInteger k = 0; k < candidate.nbClusters; ++k)
      if (state.parameters.weights[k] < smallWeight)
      {
        failAttempt(OSS() << "the weight " << state.parameters.weights[k]
          << " of the component " << k << " is below the Mixture pruning"
          << " threshold " << smallWeight << " = Mixture-SmallWeight times the"
          << " largest weight " << maximumWeight);
        attemptFailed = true;
        break;
      }
    if (attemptFailed)
      continue;
    if (! haveBest || state.logLikelihood > bestState.logLikelihood)
    {
      bestState = state;
      haveBest = true;
    }
  }
  if (! haveBest)
    throw NotDefinedException(HERE) << "Error: none of the " << nbTry
      << " attempt(s) of the candidate with " << nbClusters << " components"
      << " gave a feasible initialization: " << initializationFailure;
  if (! std::isfinite(bestState.logLikelihood))
    throw NotDefinedException(HERE) << "Error: the candidate with"
      << " " << nbClusters << " components did not give a finite"
      << " observed log-likelihood";
  candidate.state = bestState;
  candidate.feasible = true;
}

Bool drawPartition(const Context & context, Indices & partitionOut, const UnsignedInteger nbClusters)
{
  const UnsignedInteger size = context.sample.getSize();
  // A partition whose components are all non empty cannot exist when there are
  // more components than observations.
  if (nbClusters > size)
    return false;
  partitionOut = Indices(size);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar u = RandomGenerator::Generate();
    UnsignedInteger k = static_cast<UnsignedInteger>(u * nbClusters);
    // The upper end of the interval [0, 1[ is not included, but the
    // multiplication is a floating point operation, so the guard is the
    // correct way of reading the draw, not an assumption on the value.
    if (! (k < nbClusters))
      k = nbClusters - 1;
    partitionOut[i] = k;
  }
  Collection<UnsignedInteger> seen(nbClusters, 0);
  for (UnsignedInteger i = 0; i < size; ++i)
    seen[partitionOut[i]] = 1;
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    if (seen[k] == 0)
      return false;
  return true;
}

PartitionFitStatus fitParametersFromPartition(Context & context, State & state, Workspace & workspace,
                                              const MixtureFactory::ModelType model,
                                              const Indices & partition)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger dimension = context.sample.getDimension();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  if (partition.getSize() != size)
    throw InternalException(HERE) << "Error: the partition has size"
      << " " << partition.getSize() << ", the sample has " << size;

  const DistributionFactory marginalFactory(context.factory.getMarginalFactory());
  const DistributionFactory copulaFactory(context.factory.getCopulaFactory());

  Collection<Sample> points(nbClusters);
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    points[k] = Sample(0, dimension);
  Point counts(nbClusters);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const UnsignedInteger k = partition[i];
    if (! (k < nbClusters))
      throw InternalException(HERE) << "Error: the label " << k << " of the"
        << " observation " << i << " is out of the range of the"
        << " " << nbClusters << " components";
    ++counts[k];
    points[k].add(Point(context.sample[i]));
  }
  const Bool equalProportions =
    context.factory.getProportions() == MixtureFactory::EQUAL_PROPORTIONS;
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    state.parameters.weights[k] = equalProportions
      ? 1.0 / (1.0 * nbClusters) : counts[k] / (1.0 * size);

  state.parameters.marginals = Collection<Distribution>(nbClusters * dimension);
  state.parameters.copulas = Collection<Distribution>(nbClusters);
  for (UnsignedInteger k = 0; k < nbClusters; ++k)
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      // A component of one point has no variance to estimate, and a zero
      // standard deviation makes the density useless, so the whole column is
      // used as the fallback: it is still a valid member of the family, which
      // the refinement stages can move.
      const Sample column(points[k].getSize() > 0 ? points[k].getMarginal(j)
                                                  : context.sample.getMarginal(j));
      Distribution marginal;
      try
      {
        marginal = marginalFactory.build(column);
      }
      catch (const InvalidArgumentException & ex)
      {
        LOGWARN(OSS() << "The marginal family " << marginalFamilyName(context)
          << " could not be built on the " << points[k].getSize()
          << " points of the component " << k << " of the coordinate " << j
          << ", " << ex << ", the whole column is used instead");
        marginal = marginalFactory.build(context.sample.getMarginal(j));
      }
      catch (const NotDefinedException & ex)
      {
        LOGWARN(OSS() << "The marginal family " << marginalFamilyName(context)
          << " could not be built on the " << points[k].getSize()
          << " points of the component " << k << " of the coordinate " << j
          << ", " << ex << ", the whole column is used instead");
        marginal = marginalFactory.build(context.sample.getMarginal(j));
      }
      state.parameters.marginals[k * dimension + j] = marginal;
    }

  // The marginal part of the derived size bound does not need the copula, so it
  // is checked before the pooled fit: an undersized user partition is a
  // configuration error, and it must not be reported as a candidate
  // infeasibility just because the copula family happens to reject the
  // pseudo-data first. A copula parameter dimension of zero leaves only the
  // marginal part of the bound in componentSizeBound.
  const UnsignedInteger unknownCopulaParameterDimension = 0;
  if (!checkPartitionSizes(context, state, model, partition,
                          unknownCopulaParameterDimension))
    return PartitionFitStatus::SIZE_FAILURE;

  // The family may not exist in the dimension of the sample at all. That
  // contract is a configuration which the fit of the pseudo-data cannot
  // report: a family which only builds bivariate copulas rejects a sample of
  // any other dimension the same way it rejects data it cannot fit. It is
  // checked before any pseudo-data is fitted, so the error reaches the caller
  // instead of being recorded as the infeasibility of one cell.
  if (model != MixtureFactory::INDEPENDENT
      && ! copulaFactory.getImplementation()->isDimensionSupported(dimension))
    throw InvalidArgumentException(HERE) << "Error: the copula family "
      << copulaFamilyName(context) << " cannot build a copula of dimension "
      << dimension;

  // The scores of the initialized marginals, the input of the copula family.
  computeUniformScores(context, state, workspace, true);

  UnsignedInteger copulaParameterDimension = 0;
  Distribution pooledCopula;
  if (model == MixtureFactory::COMMON)
  {
    // The pooled pseudo-data of the shared copula: for every observation, the
    // score of the component the partition assigns it to.
    Sample pooled(0, dimension);
    for (UnsignedInteger i = 0; i < size; ++i)
      pooled.add(Point(workspace.componentUniformScores[partition[i]][i]));
    try
    {
      pooledCopula = copulaFactory.build(pooled);
    }
    // The family cannot be fitted on the pooled pseudo-data, so the candidate
    // has no shared copula of the requested family: substituting the
    // independent copula would report a COMMON structure whose copulas are not
    // the ones of the family, with a parameter count which does not describe
    // it. The partition is rejected with the reason instead.
    catch (const Exception & ex)
    {
      context.feasibilityDiagnostic = OSS() << "the copula family "
        << copulaFamilyName(context) << " could not be fitted on the "
        << pooled.getSize() << " pooled pseudo-data points: " << ex.what();
      return PartitionFitStatus::DATA_FAILURE;
    }
    copulaParameterDimension = pooledCopula.getParameterDimension();

    // The derived component size bound, copula part included, once the family
    // has given its parameter dimension: the marginal part already passed, and
    // a partition which gives a component fewer points than its copula
    // parameters plus two cannot be fitted either.
    if (!checkPartitionSizes(context, state, model, partition, copulaParameterDimension))
      return PartitionFitStatus::SIZE_FAILURE;
  }

  switch (model)
  {
    case MixtureFactory::INDEPENDENT:
    {
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        state.parameters.copulas[k] = IndependentCopula(dimension);
      break;
    }
    case MixtureFactory::COMMON:
    {
      // The shared copula is the one fitted on the pooled pseudo-data.
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        state.parameters.copulas[k] = pooledCopula;
      break;
    }
    case MixtureFactory::FREE:
    {
      // The pseudo-data of the copula of component k: the scores of its own
      // observations only. The scores of the other observations are computed
      // with the marginals of component k but are not draws from its copula, so
      // using them here would dilute the dependence of the component with the
      // dependence of the whole sample. The M-step estimates the same
      // subsample, weighted by the responsibilities.
      Collection<Sample> componentScores(nbClusters);
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
        componentScores[k] = Sample(0, dimension);
      for (UnsignedInteger i = 0; i < size; ++i)
      {
        const UnsignedInteger k = partition[i];
        componentScores[k].add(Point(workspace.componentUniformScores[k][i]));
      }
      for (UnsignedInteger k = 0; k < nbClusters; ++k)
      {
        Distribution copula;
        try
        {
          copula = copulaFactory.build(componentScores[k]);
        }
        // Same rule as the pooled copula: a FREE component whose copula cannot
        // be fitted makes the candidate a mixture of a different family, so the
        // partition is rejected instead of being completed with the
        // independent copula while its parameter count still describes the
        // requested family.
        catch (const Exception & ex)
        {
          context.feasibilityDiagnostic = OSS() << "the copula family "
            << copulaFamilyName(context) << " could not be fitted on the "
            << componentScores[k].getSize() << " pseudo-data points of the"
            << " component " << k << ": " << ex.what();
          return PartitionFitStatus::DATA_FAILURE;
        }
        // Each component copula has its own parameter dimension: a component
        // with fewer points than that dimension plus two cannot be fitted with
        // it, whatever the parameter dimension of the other components.
        const UnsignedInteger componentBound = componentSizeBound(context, state,
          k, model, copula.getParameterDimension());
        if (! (counts[k] >= 1.0 * componentBound))
        {
          context.feasibilityDiagnostic = OSS() << "the component " << k
            << " has a size of " << counts[k] << ", below its derived minimum "
            << componentBound << " = max(q_m + 2, q_cop + 2), where q_cop is"
            << " the parameter dimension of its own copula";
          return PartitionFitStatus::SIZE_FAILURE;
        }
        state.parameters.copulas[k] = copula;
      }
      break;
    }
    default:
      throw InternalException(HERE) << "Error: the model type " << model
        << " is not a valid dependence structure";
  }

  // The partition fit is unconstrained: every marginal and every copula is
  // built by its family factory on its subsample, without the optimization
  // boxes the refinement and the M-step work in. The state is moved to the
  // nearest point of the boxes here, before any caller can start a stage from
  // it or keep it as the parameters of the cell, so the box invariant does not
  // depend on which initialization strategy produced the partition.
  String projectionFailure;
  Bool projected = false;
  if (! projectStateOnBoxes(context, state, model, projectionFailure, projected))
  {
    context.feasibilityDiagnostic = projectionFailure;
    return PartitionFitStatus::DATA_FAILURE;
  }
  if (projected)
    LOGDEBUG(OSS() << "The partition fit was projected on the optimization boxes");
  return PartitionFitStatus::SUCCESS;
}

/* Check the user partition against the size of the sample and the number of
 * components of a candidate. The length and the labels are a configuration of
 * the factory, so they are reported as such, before any cell can be skipped by
 * the universal size guard. */
void checkUserPartition(const Context & context, const UnsignedInteger nbClusters)
{
  const Indices partition(context.factory.getUserPartition());
  const UnsignedInteger size = context.sample.getSize();
  if (partition.getSize() != size)
    throw InvalidArgumentException(HERE) << "Error: the user partition has"
      << " size " << partition.getSize() << ", the sample has " << size;
  for (UnsignedInteger i = 0; i < size; ++i)
    if (! (partition[i] < nbClusters))
      throw InvalidArgumentException(HERE) << "Error: the label"
        << " " << partition[i] << " of the observation " << i << " is out"
        << " of the range of the " << nbClusters << " components of the"
        << " candidate";
}

Bool initializeState(Context & context, State & state, Workspace & workspace,
                                        const Candidate & candidate,
                                        const MixtureFactory::Initialization initialization)
{
  const UnsignedInteger nbClusters = candidate.nbClusters;
  state = State();
  state.parameters.weights = Point(nbClusters, 1.0 / nbClusters);

  switch (initialization)
  {
    case MixtureFactory::USER_PARTITION:
    {
      const Indices partition(context.factory.getUserPartition());
      checkUserPartition(context, nbClusters);
      // A user partition below its derived size bound is a configuration error
      // and keeps the InvalidArgumentException of the public contract. A fit
      // which the data makes impossible, such as a copula its family cannot
      // estimate on the pseudo-data or a projection outside the optimization
      // box, is a property of that candidate: it is reported as a
      // NotDefinedException so that the grid records the candidate as
      // infeasible and keeps fitting the other cells.
      const PartitionFitStatus partitionFit(
        fitParametersFromPartition(context, state, workspace,
                                   candidate.effectiveModel, partition));
      if (partitionFit == PartitionFitStatus::SIZE_FAILURE)
        throw InvalidArgumentException(HERE) << "Error: the user partition"
          << " gives a component below its derived minimum size: "
          << context.feasibilityDiagnostic;
      if (partitionFit == PartitionFitStatus::DATA_FAILURE)
        throw NotDefinedException(HERE) << "Error: the user partition fit"
          << " failed: " << context.feasibilityDiagnostic;
      eStep(context, state, workspace);
      return true;
    }
    case MixtureFactory::RANDOM:
    {
      // Rejection sampling on the random partition: a draw which gives a
      // component fewer points than its derived bound is discarded and a new
      // one is drawn, up to the partition draw budget. A sample too small for
      // the candidate fails every draw and the cell is infeasible.
      const UnsignedInteger maximumDraws(context.factory.getMaximumPartitionDraws());
      for (UnsignedInteger attempt = 0; attempt < maximumDraws; ++attempt)
      {
        Indices partition;
        if (! drawPartition(context, partition, nbClusters))
          continue;
        State trial;
        trial.parameters.weights = Point(nbClusters, 1.0 / nbClusters);
        if (fitParametersFromPartition(context, trial, workspace,
                                       candidate.effectiveModel, partition)
            != PartitionFitStatus::SUCCESS)
          continue;
        eStep(context, trial, workspace);
        state = trial;
        return true;
      }
      return false;
    }
    case MixtureFactory::SMALL_EM:
    case MixtureFactory::CEM_INIT:
    case MixtureFactory::SEM_INIT:
    {
      const UnsignedInteger nbTryInInit(context.factory.getNbTryInInit());
      const MixtureFactory::Algorithm refinement =
        (initialization == MixtureFactory::CEM_INIT) ? MixtureFactory::CEM
        : ((initialization == MixtureFactory::SEM_INIT) ? MixtureFactory::SEM
                                                        : MixtureFactory::EM);
      const UnsignedInteger refinementIterations(
        initialization == MixtureFactory::SEM_INIT
          ? context.factory.getMaximumIterationsInInitSem()
          : context.factory.getMaximumIterationsInInit());
      const Scalar epsilonInInit(context.factory.getEpsilonInInit());
      State best;
      Bool haveBest = false;
      for (UnsignedInteger start = 0; start < nbTryInInit; ++start)
      {
        Indices partition;
        if (! drawPartition(context, partition, nbClusters))
          continue;
        State trial;
        trial.parameters.weights = Point(nbClusters, 1.0 / nbClusters);
        if (fitParametersFromPartition(context, trial, workspace,
                                       candidate.effectiveModel, partition)
            != PartitionFitStatus::SUCCESS)
          continue;
        Bool converged = false;
        try
        {
          runStage(context, trial, workspace, candidate.effectiveModel, refinement,
                   refinementIterations, epsilonInInit, converged);
        }
        // A start whose refinement makes a component fall below its derived
        // size bound is an infeasible start, not a configuration error: the
        // next draw can separate the components, so the loop goes on. An
        // InvalidArgumentException is a configuration error and propagates.
        catch (const NotDefinedException & ex)
        {
          LOGWARN(OSS() << "The refinement of the start " << start
            << " of the initialization failed with " << ex
            << ", the start is discarded");
          continue;
        }
        if (! haveBest || trial.logLikelihood > best.logLikelihood)
        {
          best = trial;
          haveBest = true;
        }
      }
      if (! haveBest)
        return false;
      state = best;
      return true;
    }
    default:
      throw InternalException(HERE) << "Error: the initialization value"
        << " " << initialization << " is not a strategy of the factory";
  }
}

Bool reassignEmptyComponents(Context & context, State & state, Workspace & workspace,
                                                const MixtureFactory::ModelType model)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  const UnsignedInteger budget(context.factory.getMaximumReinitializations());
  Indices partition(size);

  for (UnsignedInteger attempt = 0; attempt <= budget; ++attempt)
  {
    for (UnsignedInteger i = 0; i < size; ++i)
      partition[i] = state.labels[i];

    // The empty components and the component which explains the most. The
    // criterion is the responsibility mass, not the weight: with equal
    // proportions the weights are fixed to 1/K and would hide a component
    // which the data left without any responsibility.
    Indices empty;
    UnsignedInteger donor = 0;
    Scalar donorMass = -1.0;
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
    {
      const Scalar mass = emComponentMass(state, k);
      if (! (mass > 0.0))
        empty.add(k);
      if (mass > donorMass)
      {
        donorMass = mass;
        donor = k;
      }
    }
    if (empty.isEmpty())
      return true;
    // A component of the posterior always has a positive mass, so this is a
    // state whose responsibilities are all zero, which the engine cannot fix.
    if (! (donorMass > 0.0))
      return false;
    // The budget is used and a component is still empty.
    if (attempt == budget)
      return false;

    const UnsignedInteger target = empty[0];
    Indices donors;
    for (UnsignedInteger i = 0; i < size; ++i)
      if (partition[i] == donor)
        donors.add(i);
    // The component which explains the most cannot be split in two, so there
    // is no partition to give the empty component back.
    if (donors.getSize() < 2)
      return false;
    const UnsignedInteger given = static_cast<UnsignedInteger>(donors.getSize() / 2);
    for (UnsignedInteger d = 0; d < given; ++d)
      partition[donors[donors.getSize() - 1 - d]] = target;

    if (fitParametersFromPartition(context, state, workspace, model, partition)
        != PartitionFitStatus::SUCCESS)
      return false;
    eStep(context, state, workspace);
  }
  return false;
}

UnsignedInteger parameterCount(const State & state,
                               const MixtureFactory::ModelType model,
                               const MixtureFactory::Proportions proportions)
{
  const UnsignedInteger nbClusters = state.parameters.weights.getSize();
  // The weights sum to one, so only nbClusters - 1 of them are free. A model
  // of one component has no weight to estimate, and equal proportions estimate
  // none of them.
  UnsignedInteger nu(0);
  if (proportions == MixtureFactory::FREE_PROPORTIONS && nbClusters > 1)
    nu = nbClusters - 1;
  for (UnsignedInteger index = 0; index < state.parameters.marginals.getSize(); ++index)
    nu += state.parameters.marginals[index].getParameterDimension();
  if (model != MixtureFactory::INDEPENDENT && state.parameters.copulas.getSize() > 0)
  {
    const UnsignedInteger copulaParameterDimension(
      state.parameters.copulas[0].getParameterDimension());
    nu += (model == MixtureFactory::COMMON) ? copulaParameterDimension
                                          : state.parameters.copulas.getSize() * copulaParameterDimension;
  }
  return nu;
}

void computeCriteria(const Context & context, Candidate & candidate, const Scalar logLikelihoodOne)
{
  const UnsignedInteger size = context.sample.getSize();
  const UnsignedInteger nbClusters = candidate.state.parameters.weights.getSize();
  const Scalar logLikelihood = candidate.state.logLikelihood;

  // The entropy of the responsibilities. A row which is already hard
  // contributes nothing, because 0 log 0 is 0.
  Scalar entropy = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
    for (UnsignedInteger k = 0; k < nbClusters; ++k)
    {
      const Scalar t = candidate.state.responsibilities(i, k);
      if (t > 0.0)
        entropy -= t * std::log(t);
    }

  // The BIC is divided by the sample size, as FittingTest does: dividing by n
  // is monotone, so the selection does not change, and the value is comparable
  // across samples. The ICL adds the entropy penalty to the normalized BIC, and
  // a CEM candidate, whose final responsibilities are hard, has a zero entropy
  // and therefore ICL = BIC.
  const Scalar logN = std::log(1.0 * size);
  candidate.bic = (-2.0 * logLikelihood + candidate.parameterCount * logN)
    / (1.0 * size);
  candidate.icl = candidate.bic + 2.0 * entropy / (1.0 * size);
  // The entropy is reported with the other criteria: the result exposes it, and
  // the ICL and the NEC above are built from the same value, so the published
  // number and the published criteria cannot disagree.
  candidate.entropy = entropy;

  if (! std::isfinite(logLikelihoodOne))
    candidate.nec = SpecFunc::Infinity;
  else
  {
    // The gain of the K component model over the best one component model, as
    // a total over the observations: entropy and gain are both sums over the n
    // observations, so their ratio is O(1) and does not grow with the sample
    // size. A candidate which does not explain more than the one component
    // model has no gain to divide by, so the criterion is left at infinity; a
    // one component candidate has a zero gain by definition.
    const Scalar gain = logLikelihood - logLikelihoodOne;
    candidate.nec = (gain > 0.0) ? entropy / gain : SpecFunc::Infinity;
  }
}

Distribution buildAtom(const Context & context, const State & state, const UnsignedInteger k)
{
  const UnsignedInteger dimension = context.sample.getDimension();
  // A univariate component is its marginal: a joint distribution of dimension
  // one has no dependence to carry, and wrapping the marginal would only add a
  // layer which evaluates the identity copula.
  if (dimension == 1)
    return state.parameters.marginals[k];
  JointDistribution::DistributionCollection coll(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    coll[j] = state.parameters.marginals[k * dimension + j];
  return JointDistribution(coll, state.parameters.copulas[k]);
}
} /* anonymous namespace */
END_NAMESPACE_OPENTURNS
