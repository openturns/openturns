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
#include "openturns/DistributionFactoryLikelihoodResult.hxx"
#include "openturns/Exception.hxx"
#include "openturns/MixtureFactory.hxx"
#include "openturns/NormalCopulaFactory.hxx"
#include "openturns/NormalFactory.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ResourceMap.hxx"

#include <algorithm>
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MixtureFactory)

static const Factory<MixtureFactory> Factory_MixtureFactory;

/* Map a criterion name read from the ResourceMap to the Criterion enum */
MixtureFactory::Criterion MixtureFactory::criterionFromName(const String & name)
{
  if (name == "BIC") return BIC;
  if (name == "ICL") return ICL;
  if (name == "NEC") return NEC;
  throw InvalidArgumentException(HERE) << "Error: unknown criterion name " << name
       << " in MixtureFactory-DefaultCriterion";
}

/* Map an initialization name read from the ResourceMap to the Initialization enum */
MixtureFactory::Initialization MixtureFactory::initializationFromName(const String & name)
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
MixtureFactory::MStepMode MixtureFactory::mStepModeFromName(const String & name)
{
  if (name == "EXACT") return EXACT;
  if (name == "FAST") return FAST;
  throw InvalidArgumentException(HERE) << "Error: unknown M-step mode " << name
       << " in MixtureFactory-MStepMode";
}

/* Map an optimizer failure policy name read from the ResourceMap to the
 * OptimizerFailurePolicy enum */
MixtureFactory::OptimizerFailurePolicy MixtureFactory::optimizerFailurePolicyFromName(const String & name)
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
  , criterion_(criterionFromName(ResourceMap::GetAsString("MixtureFactory-DefaultCriterion")))
  , initialization_(initializationFromName(ResourceMap::GetAsString("MixtureFactory-DefaultInitialization")))
  , nbTry_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultNbTry"))
  , nbTryInInit_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultNbTryInInit"))
  , maximumIterationsInInit_(ResourceMap::GetAsUnsignedInteger("MixtureFactory-DefaultMaximumIterationsInInit"))
  , epsilonInInit_(ResourceMap::GetAsScalar("MixtureFactory-DefaultEpsilonInInit"))
  , mStepMode_(mStepModeFromName(ResourceMap::GetAsString("MixtureFactory-MStepMode")))
  , optimizerFailurePolicy_(optimizerFailurePolicyFromName(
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
void MixtureFactory::checkEnumCollection(const Indices & values,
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

/* Check that an unsigned integer setting is strictly positive */
void MixtureFactory::checkPositiveUnsignedInteger(const UnsignedInteger value,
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
  checkEnumCollection(modelTypes, FREE, "model type");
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
  checkEnumCollection(algorithms, SEM, "algorithm");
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
  checkPositiveUnsignedInteger(nbTry, "nbTry");
  nbTry_ = nbTry;
}

UnsignedInteger MixtureFactory::getNbTry() const
{
  return nbTry_;
}

/* Number of random starts of the initialization accessor */
void MixtureFactory::setNbTryInInit(const UnsignedInteger nbTryInInit)
{
  checkPositiveUnsignedInteger(nbTryInInit, "nbTryInInit");
  nbTryInInit_ = nbTryInInit;
}

UnsignedInteger MixtureFactory::getNbTryInInit() const
{
  return nbTryInInit_;
}

/* Maximum number of iterations of the initialization accessor */
void MixtureFactory::setMaximumIterationsInInit(const UnsignedInteger maximumIterationsInInit)
{
  checkPositiveUnsignedInteger(maximumIterationsInInit, "maximumIterationsInInit");
  maximumIterationsInInit_ = maximumIterationsInInit;
}

UnsignedInteger MixtureFactory::getMaximumIterationsInInit() const
{
  return maximumIterationsInInit_;
}

/* Stopping epsilon of the initialization accessor */
void MixtureFactory::setEpsilonInInit(const Scalar epsilonInInit)
{
  // Negated form to reject nan as well; zero is accepted, the initialization
  // then stops by iteration count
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
 * must be at least MixtureFactory-SEMMinimumIterations because a SEM stage
 * stops by iteration count and has no epsilon rule */
void MixtureFactory::setMaximumIterationsInInitSem(const UnsignedInteger maximumIterationsInInitSem)
{
  const UnsignedInteger minimumIterations =
    ResourceMap::GetAsUnsignedInteger("MixtureFactory-SEMMinimumIterations");
  if (maximumIterationsInInitSem < minimumIterations)
    throw InvalidArgumentException(HERE) << "Error: the number of SEM initialization"
         << " iterations " << maximumIterationsInInitSem << " is less than"
         << " MixtureFactory-SEMMinimumIterations " << minimumIterations;
  maximumIterationsInInitSem_ = maximumIterationsInInitSem;
}

UnsignedInteger MixtureFactory::getMaximumIterationsInInitSem() const
{
  return maximumIterationsInInitSem_;
}

/* Maximum number of empty-component reinitializations per stage accessor */
void MixtureFactory::setMaximumReinitializations(const UnsignedInteger maximumReinitializations)
{
  checkPositiveUnsignedInteger(maximumReinitializations, "maximumReinitializations");
  maximumReinitializations_ = maximumReinitializations;
}

UnsignedInteger MixtureFactory::getMaximumReinitializations() const
{
  return maximumReinitializations_;
}

/* Maximum number of partition draws of the initializer accessor */
void MixtureFactory::setMaximumPartitionDraws(const UnsignedInteger maximumPartitionDraws)
{
  checkPositiveUnsignedInteger(maximumPartitionDraws, "maximumPartitionDraws");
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

/* Check the configuration against the sample, at the start of
 * buildAsMixture(const Sample &, MixtureFactoryResult &), so that the order in
 * which the setters were called never matters. The feasibility of a candidate,
 * n >= K * n_min, is not checked here: an infeasible K is a per candidate
 * condition, not a configuration error. The checks that need an instance of the
 * marginal family or of the copula family, the univariate and continuous check
 * of the marginal and the isCopula() and dimension check of the copula, are
 * done at build time by the engine, because they need a fit and a fit needs the
 * sample: they are not configuration errors of the factory. */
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
  // identity and the model is a univariate mixture, which is out of scope.
  if (dimension < 2)
    throw InvalidDimensionException(HERE) << "Error: the sample dimension " << dimension
         << " must be at least 2 for a mixture of joint distributions";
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
  checkEnumCollection(modelTypes_, FREE, "model type");
  checkEnumCollection(algorithms_, SEM, "algorithm");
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
  checkPositiveUnsignedInteger(nbTry_, "nbTry");
  checkPositiveUnsignedInteger(nbTryInInit_, "nbTryInInit");
  checkPositiveUnsignedInteger(maximumIterationsInInit_, "maximumIterationsInInit");
  const UnsignedInteger minimumIterations =
    ResourceMap::GetAsUnsignedInteger("MixtureFactory-SEMMinimumIterations");
  if (maximumIterationsInInitSem_ < minimumIterations)
    throw InvalidArgumentException(HERE) << "Error: maximumIterationsInInitSem"
         << " " << maximumIterationsInInitSem_ << " is less than"
         << " MixtureFactory-SEMMinimumIterations " << minimumIterations;
  checkPositiveUnsignedInteger(maximumReinitializations_, "maximumReinitializations");
  checkPositiveUnsignedInteger(maximumPartitionDraws_, "maximumPartitionDraws");
  if (!(epsilonInInit_ >= 0.0))
    throw InvalidArgumentException(HERE) << "Error: epsilonInInit " << epsilonInInit_
         << " must be non negative";
  if (criterion_ > NEC)
    throw InvalidArgumentException(HERE) << "Error: the criterion value " << criterion_
         << " is not in the range 0.." << NEC;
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

/* Build the mixture selected over the candidate grid, discarding the
 * diagnostics */
Mixture MixtureFactory::buildAsMixture(const Sample & sample) const
{
  MixtureFactoryResult result;
  return buildAsMixture(sample, result);
}

/* Build the mixture and fill the diagnostics: the entry point of the
 * estimation. The candidate grid, the engine and the algorithms are
 * implemented in the following phases. */
Mixture MixtureFactory::buildAsMixture(const Sample & sample,
                                       MixtureFactoryResult & result) const
{
  checkConfiguration(sample);
  result = MixtureFactoryResult();
  throw NotYetImplementedException(HERE) << "In MixtureFactory::buildAsMixture(const Sample & sample, MixtureFactoryResult & result) const";
}

/* Build the selected mixture */
Distribution MixtureFactory::build(const Sample & sample) const
{
  return buildAsMixture(sample);
}

/* Build the distribution and the parameter distribution. The parameter
 * distribution of a mixture model has no simple finite dimensional
 * asymptotic form and is returned empty. The returned object is the base
 * DistributionFactoryResult type, so the diagnostics of the mixture, the
 * criteria, the responsibilities and the candidate grid are lost: use
 * buildAsMixture(sample, result) to keep them. */
DistributionFactoryResult MixtureFactory::buildEstimator(const Sample & sample) const
{
  MixtureFactoryResult result;
  const Mixture mixture(buildAsMixture(sample, result));
  return DistributionFactoryLikelihoodResult(mixture, Distribution(), result.getLogLikelihood());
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
  const UnsignedInteger storedInitialization = initialization_;
  adv.saveAttribute("initialization_", storedInitialization);
  adv.saveAttribute("nbTry_", nbTry_);
  adv.saveAttribute("nbTryInInit_", nbTryInInit_);
  adv.saveAttribute("maximumIterationsInInit_", maximumIterationsInInit_);
  adv.saveAttribute("epsilonInInit_", epsilonInInit_);
  const UnsignedInteger storedMStepMode = mStepMode_;
  adv.saveAttribute("mStepMode_", storedMStepMode);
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

END_NAMESPACE_OPENTURNS
