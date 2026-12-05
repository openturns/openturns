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
#ifndef OPENTURNS_MIXTUREFACTORY_HXX
#define OPENTURNS_MIXTUREFACTORY_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/Collection.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/DistributionFactory.hxx"
#include "openturns/DistributionFactoryImplementation.hxx"
#include "openturns/DistributionFactoryResult.hxx"
#include "openturns/Indices.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/MixtureFactoryResult.hxx"
#include "openturns/PersistentCollection.hxx"
#include "openturns/Point.hxx"
#include "openturns/Sample.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class MixtureFactory
 *
 * Estimates a mixture of joint distributions and selects the model over a grid
 * of numbers of components and dependence structures. Each component is a
 * joint distribution built from:
 *
 * - one continuous univariate marginal per input dimension, all drawn from the
 *   same family given by the marginal factory; the family is imposed, every
 *   parameter of every marginal of every component is fitted;
 * - a copula drawn from the same family given by the copula factory, whose
 *   parameters are fitted and shared among the components according to the
 *   dependence structure of the model.
 *
 * The learning algorithms are the EM family: EM/ECM, CEM, SEM, and chained
 * strategies. The selection criteria are BIC, ICL and NEC, all of them
 * minimized.
 *
 * The dependence structures describe how the copula parameter vector is shared
 * among the components; they are families of models on the parameter space of
 * the given copula family, so their parameter count comes from the fitted
 * copulas and not from the dimension of the sample:
 *
 * - INDEPENDENT: every component carries the independent copula, so there is no
 *   copula parameter;
 * - COMMON: every component carries the same copula parameter vector;
 * - FREE: every component carries its own copula parameter vector.
 */
class OT_API MixtureFactory
  : public DistributionFactoryImplementation
{
  CLASSNAME

public:
  /** Copula dependence structure of a candidate:
   * INDEPENDENT: the independent copula for every component, no copula
   *              parameter, the product of the marginals;
   * COMMON: one copula parameter vector shared by every component;
   * FREE: one copula parameter vector per component. */
  enum ModelType {
    INDEPENDENT = 0,
    COMMON,
    FREE
  };

  /** Estimation algorithm of a chain stage:
   * EM: Expectation Maximization with an ECM split of the M-step;
   * CEM: Classification EM, hard labels;
   * SEM: Stochastic EM, simulated labels. */
  enum Algorithm {
    EM = 0,
    CEM,
    SEM
  };

  /** Model selection criterion, all of them minimized:
   * BIC: -2 log likelihood + parameter count times log n, unnormalized;
   * ICL: BIC plus two times the entropy of the responsibilities;
   * NEC: entropy divided by the log likelihood difference with the one
   *      component model, equal to one for K = 1. */
  enum Criterion {
    BIC = 0,
    ICL,
    NEC
  };

  /** Initialization strategy:
   * RANDOM: one random partition with a non empty component;
   * SMALL_EM: nbTryInInit random partitions, each refined by a few EM
   *           iterations, the best log likelihood kept;
   * SEM_INIT: as SMALL_EM with SEM iterations;
   * CEM_INIT: as SMALL_EM with CEM iterations;
   * USER_PARTITION: the labels given by setUserPartition. */
  enum Initialization {
    RANDOM = 0,
    SMALL_EM,
    SEM_INIT,
    CEM_INIT,
    USER_PARTITION
  };

  /** M-step mode:
   * EXACT: each block of the M-step is maximized to convergence with the
   *        configured solver, ECM style;
   * FAST: each block is maximized with a limited inner budget, so that a
   *       stage is a partial block coordinate descent step, protected by the
   *       monotonicity guard. */
  enum MStepMode {
    EXACT = 0,
    FAST
  };

  /** Behaviour when an optimizer returns an empty or fully penalized point:
   * THROW: throw NotDefinedException naming the candidate and the iteration;
   * REVERT: log a warning and keep the previous parameters. */
  enum OptimizerFailurePolicy {
    THROW = 0,
    REVERT
  };

  /** Default constructor: the marginal family is NormalFactory and the copula
   * family is NormalCopulaFactory, the candidate numbers of components are
   * 1 to MixtureFactory-DefaultMaximumNbClusters, all three dependence
   * structures are candidates, the chain is (EM), the criterion is BIC, the
   * initialization is SMALL_EM, the M-step mode is EXACT, the optimizer failure
   * policy is THROW and the seed is a deterministic zero. The normal families
   * are only the defaults: the marginal and copula families are set with
   * setMarginalFactory and setCopulaFactory, and any family whose fitted
   * marginals are univariate and continuous, and whose fitted copulas satisfy
   * isCopula(), is accepted. */
  MixtureFactory();

  /** Parameters constructor with one marginal family and one copula family;
   * all the one dimensional marginals of all the components belong to the
   * marginal family, with parameters fitted independently per component and
   * per dimension, and all the copulas belong to the copula family */
  MixtureFactory(const DistributionFactory & marginalFactory,
                 const DistributionFactory & copulaFactory);

  /** Parameters constructor with one marginal family, one copula family and a
   * list of candidate numbers of components */
  MixtureFactory(const DistributionFactory & marginalFactory,
                 const DistributionFactory & copulaFactory,
                 const Indices & nbClusters);

  /** Virtual constructor */
  MixtureFactory * clone() const override;

  /** String converter */
  String __repr__() const override;

  /** Build a distribution using the default constructor: an empty mixture.
   * This is the registration and persistence path, not an estimator. */
  Distribution build() const override;

  /** Build a distribution from a parameter vector: not defined for a mixture,
   * whose layout depends on the number of components, on the dependence
   * structure and on the marginal and copula parameterizations. */
  Distribution build(const Point & parameters) const override;

  /** Build the mixture selected over the candidate grid */
  Distribution build(const Sample & sample) const override;

  /** Build the mixture selected over the candidate grid and fill the
   * diagnostics of the selected candidate into diagnosticsOut. This is the
   * entry point of the estimation: the grid is explored, every cell is fitted
   * and the best one is selected. The mixture is the return value and the
   * diagnostics argument is written, so that the same call gives either the
   * model or the model with its diagnostics. In Python the argument is not
   * passed: the binding turns it into an output value, so the call returns
   * (mixture, diagnostics). Use build(sample) when only the distribution is
   * needed. */
  Mixture buildAsMixture(const Sample & sample,
                         MixtureFactoryResult & diagnosticsOut) const;

  /** Build the distribution and the parameter distribution; the parameter
   * distribution of a mixture is not available in this version and is
   * returned empty */
  DistributionFactoryResult buildEstimator(const Sample & sample) const override;

  /** Marginal family accessor: the family of every one dimensional marginal of
   * every component */
  void setMarginalFactory(const DistributionFactory & marginalFactory);
  DistributionFactory getMarginalFactory() const;

  /** Copula family accessor: the family of the copula of every component */
  void setCopulaFactory(const DistributionFactory & copulaFactory);
  DistributionFactory getCopulaFactory() const;

  /** Candidate numbers of components accessor; the setter sorts and
   * deduplicates the collection so that the stored value is always strictly
   * increasing, and rejects a non positive value */
  void setNbClusters(const Indices & nbClusters);
  Indices getNbClusters() const;

  /** Candidate dependence structures accessor, as values of the ModelType enum */
  void setModelTypes(const Indices & modelTypes);
  Indices getModelTypes() const;

  /** Algorithm chain accessor, as values of the Algorithm enum; the size
   * consistency of the per stage settings is checked at build time, so the
   * order in which the setters are called never matters */
  void setAlgorithms(const Indices & algorithms);
  Indices getAlgorithms() const;

  /** Maximum number of iterations per stage accessor, size one broadcast to
   * every stage; the size consistency with the algorithm chain is checked at
   * build time, so the order in which the setters are called never matters */
  void setMaximumIterations(const Indices & maximumIterations);
  Indices getMaximumIterations() const;

  /** Stopping epsilon per stage accessor, size one broadcast to every stage;
   * the SEM stage ignores its epsilon and stops by iteration count; the size
   * consistency with the algorithm chain is checked at build time */
  void setEpsilons(const Point & epsilons);
  Point getEpsilons() const;

  /** Selection criterion accessor */
  void setCriterion(const Criterion criterion);
  Criterion getCriterion() const;

  /** Initialization strategy accessor */
  void setInitialization(const Initialization initialization);
  Initialization getInitialization() const;

  /** Number of repetitions of the whole strategy per candidate accessor */
  void setNbTry(const UnsignedInteger nbTry);
  UnsignedInteger getNbTry() const;

  /** Number of random starts of the initialization accessor */
  void setNbTryInInit(const UnsignedInteger nbTryInInit);
  UnsignedInteger getNbTryInInit() const;

  /** Maximum number of iterations of the initialization accessor */
  void setMaximumIterationsInInit(const UnsignedInteger maximumIterationsInInit);
  UnsignedInteger getMaximumIterationsInInit() const;

  /** Stopping epsilon of the initialization accessor */
  void setEpsilonInInit(const Scalar epsilonInInit);
  Scalar getEpsilonInInit() const;

  /** Maximum number of iterations of the SEM initialization accessor; the
   * value must be at least MixtureFactory-SEMMinimumIterations */
  void setMaximumIterationsInInitSem(const UnsignedInteger maximumIterationsInInitSem);
  UnsignedInteger getMaximumIterationsInInitSem() const;

  /** Maximum number of empty-component reinitializations per stage accessor;
   * the value must be strictly positive */
  void setMaximumReinitializations(const UnsignedInteger maximumReinitializations);
  UnsignedInteger getMaximumReinitializations() const;

  /** Maximum number of partition draws of the initializer accessor; the value
   * must be strictly positive */
  void setMaximumPartitionDraws(const UnsignedInteger maximumPartitionDraws);
  UnsignedInteger getMaximumPartitionDraws() const;

  /** M-step mode accessor */
  void setMStepMode(const MStepMode mStepMode);
  MStepMode getMStepMode() const;

  /** Optimizer failure policy accessor */
  void setOptimizerFailurePolicy(const OptimizerFailurePolicy optimizerFailurePolicy);
  OptimizerFailurePolicy getOptimizerFailurePolicy() const;

  /** Random seed accessor; a deterministic seed of zero is used by default, so
   * a default constructed factory is fully reproducible */
  void setRandomSeed(const UnsignedInteger randomSeed);
  UnsignedInteger getRandomSeed() const;

  /** Keep the candidate collection flag accessor; when true,
   * MixtureFactoryResult::getCandidates() carries the outcome of every cell of
   * the grid */
  void setKeepCandidates(const Bool keepCandidates);
  Bool getKeepCandidates() const;

  /** User partition accessor: one label per observation, in 0..K-1, used by
   * the USER_PARTITION initialization */
  void setUserPartition(const Indices & labels);
  Indices getUserPartition() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

private:
  /** Map a criterion name read from the ResourceMap to the Criterion enum */
  static Criterion criterionFromName(const String & name);

  /** Map an initialization name read from the ResourceMap to the Initialization enum */
  static Initialization initializationFromName(const String & name);

  /** Map a M-step mode name read from the ResourceMap to the MStepMode enum */
  static MStepMode mStepModeFromName(const String & name);

  /** Map an optimizer failure policy name read from the ResourceMap to the
   * OptimizerFailurePolicy enum */
  static OptimizerFailurePolicy optimizerFailurePolicyFromName(const String & name);

  /** Check the configuration against the sample, called at the start of
   * buildAsMixture(const Sample &, MixtureFactoryResult &), so that the order
   * in which the setters were called never matters */
  void checkConfiguration(const Sample & sample) const;

  /** Check that a collection of enum values is non empty and in range */
  static void checkEnumCollection(const Indices & values,
                                  const UnsignedInteger lastValue,
                                  const String & name);

  /** Check that an unsigned integer setting is strictly positive */
  static void checkPositiveUnsignedInteger(const UnsignedInteger value,
                                           const String & name);

  /** Family of every one dimensional marginal of every component */
  DistributionFactory marginalFactory_;

  /** Family of the copula of every component */
  DistributionFactory copulaFactory_;

  /** Candidate numbers of components */
  Indices nbClusters_;

  /** Candidate dependence structures */
  Indices modelTypes_;

  /** Algorithm chain */
  Indices algorithms_;

  /** Maximum number of iterations per stage */
  Indices maximumIterations_;

  /** Stopping epsilon per stage */
  Point epsilons_;

  /** Selection criterion */
  Criterion criterion_;

  /** Initialization strategy */
  Initialization initialization_;

  /** Number of repetitions of the whole strategy per candidate */
  UnsignedInteger nbTry_;

  /** Number of random starts of the initialization */
  UnsignedInteger nbTryInInit_;

  /** Maximum number of iterations of the initialization */
  UnsignedInteger maximumIterationsInInit_;

  /** Stopping epsilon of the initialization */
  Scalar epsilonInInit_;

  /** M-step mode */
  MStepMode mStepMode_ = EXACT;

  /** Optimizer failure policy */
  OptimizerFailurePolicy optimizerFailurePolicy_ = THROW;

  /** Maximum number of iterations of the SEM initialization */
  UnsignedInteger maximumIterationsInInitSem_ = 100;

  /** Maximum number of empty-component reinitializations per stage */
  UnsignedInteger maximumReinitializations_ = 10;

  /** Maximum number of partition draws of the initializer */
  UnsignedInteger maximumPartitionDraws_ = 10;

  /** Random seed */
  UnsignedInteger randomSeed_;

  /** Keep the candidate collection flag */
  Bool keepCandidates_;

  /** User partition */
  Indices userPartition_;

}; /* class MixtureFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_MIXTUREFACTORY_HXX */
