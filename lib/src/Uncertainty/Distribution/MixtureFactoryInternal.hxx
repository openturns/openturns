//                                               -*- C++ -*-
/**
 *  @brief Internal data structures of MixtureFactory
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
#ifndef OPENTURNS_MIXTUREFACTORYINTERNAL_HXX
#define OPENTURNS_MIXTUREFACTORYINTERNAL_HXX

#include "openturns/Collection.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/Indices.hxx"
#include "openturns/MixtureFactory.hxx"
#include "openturns/Point.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @namespace MixtureFactoryInternal
 *
 * @brief Internal machinery of MixtureFactory.
 *
 * Nothing in this namespace is exposed to Python and nothing is installed
 * as a public header: the declarations live here, in the source directory,
 * and the classes carry no OT_API macro. The structures below are plain
 * data holders; the algorithms operating on them are stateless classes
 * declared in the same namespace.
 */
namespace MixtureFactoryInternal
{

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
struct StateParameters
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
  /** Mixture weights, size K, positive, summing to one */
  Point weights;
  /** Marginal of component k at coordinate j, index k * d + j */
  Collection<Distribution> marginals;
  /** Copula of each component */
  Collection<Distribution> copulas;
  /** Responsibilities, n rows of K nonnegative entries summing to one */
  Sample responsibilities;
  /** MAP label of each observation, in 0..K-1 */
  Indices labels;
  /** Observed log-likelihood of the mixture */
  Scalar logLikelihood = SpecFunc::LowestScalar;
  /** Completed log-likelihood, the CEM objective; -inf for EM and SEM */
  Scalar completedLogLikelihood = SpecFunc::LowestScalar;
  /** Iterations actually performed, summed over the stages of the chain */
  UnsignedInteger iterations = 0;
  /** Whether the last stage of the chain met its stopping rule */
  Bool converged = false;
};

/** Scratch arrays of one candidate, allocated once with the sample size, the
 * dimension and the number of components, and reused across iterations and
 * across the stages of the chain. The candidate owns it: the engine never
 * shares a workspace between candidates, which removes the aliasing that makes
 * the monotonicity guard fragile. The counters are reset at the beginning of
 * each E-step. */
struct Workspace
{
  /** Uniform scores of the component currently being processed, n x d: the
   * marginals transformed by their own CDF; a copula of the given family is
   * evaluated on them, so no normal score is needed */
  Sample uniformScores;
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
  /** True if at least one CDF value was clamped during the last E-step */
  Bool clampingActive = false;
  /** Number of clamped CDF values during the last E-step */
  UnsignedInteger clampedCount = 0;

  /** Allocate every buffer for the given sample size, dimension and number of
   * components */
  void resize(UnsignedInteger size, UnsignedInteger dimension,
              UnsignedInteger nbClusters);
  /** Clear the clamp counters, called at the beginning of each E-step */
  void resetCounters();
};

/** A cell of the model selection grid: one number of components, one copula
 * structure, one algorithm chain. The requested and effective models can
 * differ when a requested structure is degenerate for the given copula family,
 * for example a COMMON structure on a family whose parameter space is empty.
 * The candidate owns its workspace: the engine never shares a workspace
 * between candidates. */
struct Candidate
{
  /** Number of components */
  UnsignedInteger nbClusters = 0;
  /** Model as requested by the user */
  MixtureFactory::ModelType requestedModel = MixtureFactory::INDEPENDENT;
  /** Model actually optimized, after the degenerate structure rule */
  MixtureFactory::ModelType effectiveModel = MixtureFactory::INDEPENDENT;
  /** Last algorithm of the chain */
  MixtureFactory::Algorithm lastAlgorithm = MixtureFactory::EM;
  /** Fitted state */
  State state;
  /** Scratch arrays of this candidate, allocated once in runCandidate */
  Workspace workspace;
  /** Bayesian Information Criterion, unnormalized */
  Scalar bic = SpecFunc::Infinity;
  /** Integrated Completed Likelihood */
  Scalar icl = SpecFunc::Infinity;
  /** Normalized Entropy Criterion */
  Scalar nec = SpecFunc::Infinity;
  /** Number of estimated parameters */
  UnsignedInteger parameterCount = 0;
  /** False when the candidate could not be fitted */
  Bool feasible = false;
  /** Reason of the infeasibility, empty when feasible */
  String diagnostic;
};

/** Save the parameter part of a state */
StateParameters saveParameters(const State & state);

/** Write a saved parameter part back into a state, leaving the responsibilities,
 * the labels, the log-likelihoods, the iteration count and the convergence
 * flag untouched */
void restoreParameters(State & state, const StateParameters & saved);

} /* namespace MixtureFactoryInternal */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_MIXTUREFACTORYINTERNAL_HXX */
