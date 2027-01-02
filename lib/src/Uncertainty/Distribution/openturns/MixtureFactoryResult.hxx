//                                               -*- C++ -*-
/**
 *  @brief Diagnostics of the mixture of joint distributions factory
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
#ifndef OPENTURNS_MIXTUREFACTORYRESULT_HXX
#define OPENTURNS_MIXTUREFACTORYRESULT_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/Indices.hxx"
#include "openturns/PersistentCollection.hxx"
#include "openturns/PersistentObject.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class MixtureFactoryResult
 *
 * The diagnostics filled by MixtureFactory::buildAsMixture(const Sample &,
 * MixtureFactoryResult &). The estimated mixture is the return value of that
 * method, so nothing of the mixture is duplicated here: its number of
 * components, its weights, its marginals and its copulas are read from the
 * returned Mixture.
 *
 * What is stored here is the data that a mixture cannot express: the
 * responsibilities and the labels of the observations, the criteria values,
 * the dependence structure that was requested and the one that was optimized,
 * the convergence state of the algorithm chain, and the outcome of the other
 * cells of the candidate grid.
 *
 * The model type, the criterion and the algorithm chain are stored and
 * returned as UnsignedInteger values matching the values of the corresponding
 * enums of MixtureFactory, because the result header does not include the
 * factory header: the factory needs the complete result type for its method
 * signature, so the include direction is one way only. In Python the
 * comparison with the enum values works directly:
 * result.getModelType() == otexp.MixtureFactory.FREE. The value sets are:
 * model type 0 INDEPENDENT, 1 COMMON, 2 FREE; criterion 0 BIC, 1 ICL, 2 NEC;
 * algorithm 0 EM, 1 CEM, 2 SEM.
 */
class OT_API MixtureFactoryResult
  : public PersistentObject
{
  CLASSNAME

public:
  /** A type for the collection of candidate results */
  typedef Collection<MixtureFactoryResult>           MixtureFactoryResultCollection;
  /** A type for the persistent collection of candidate results */
  typedef PersistentCollection<MixtureFactoryResult> MixtureFactoryResultPersistentCollection;

  /** Default constructor: an empty, non feasible result */
  MixtureFactoryResult();

  /** Virtual constructor */
  MixtureFactoryResult * clone() const override;

  /** String converter */
  String __repr__() const override;

  /** Observed log-likelihood of the estimated mixture accessor */
  void setLogLikelihood(const Scalar logLikelihood);
  Scalar getLogLikelihood() const;

  /** Completed log-likelihood of the estimated mixture accessor: the log
   * likelihood of the observations assigned to their MAP component, which is
   * the objective a CEM stage maximizes. It is a total over the observations,
   * and it is at most the observed log-likelihood, with equality when the
   * posterior of every observation is degenerate. */
  void setCompletedLogLikelihood(const Scalar completedLogLikelihood);
  Scalar getCompletedLogLikelihood() const;

  /** Entropy of the responsibilities accessor: minus the sum over the
   * observations and the components of the responsibility times its logarithm,
   * a total over the observations. It is zero when the responsibilities are
   * hard, i.e. for a candidate whose last stage is CEM. */
  void setEntropy(const Scalar entropy);
  Scalar getEntropy() const;

  /** Bayesian Information Criterion accessor, divided by the sample size */
  void setBIC(const Scalar bic);
  Scalar getBIC() const;

  /** Integrated Completed Likelihood accessor */
  void setICL(const Scalar icl);
  Scalar getICL() const;

  /** Normalized Entropy Criterion accessor; +inf means that the criterion is
   * not defined for this candidate */
  void setNEC(const Scalar nec);
  Scalar getNEC() const;

  /** Selected criterion accessor, as a value of the MixtureFactory::Criterion
   * enum */
  void setCriterion(const UnsignedInteger criterion);
  UnsignedInteger getCriterion() const;

  /** Model type requested by the user, as a value of the MixtureFactory::ModelType
   * enum */
  void setModelType(const UnsignedInteger modelType);
  UnsignedInteger getModelType() const;

  /** Model type actually optimized, as a value of the MixtureFactory::ModelType
   * enum. It differs from getModelType() when the requested structure was
   * replaced by another one, for example a COMMON structure on a copula family
   * whose parameter space is empty, in which case the independent structure is
   * optimized instead */
  void setEffectiveModelType(const UnsignedInteger effectiveModelType);
  UnsignedInteger getEffectiveModelType() const;

  /** Responsibilities, n rows of K nonnegative entries summing to one; the
   * number of components K is the dimension of the sample */
  void setResponsibilities(const Sample & responsibilities);
  Sample getResponsibilities() const;

  /** MAP labels, one entry per observation, in 0..K-1 */
  void setLabels(const Indices & labels);
  Indices getLabels() const;

  /** Algorithm chain, as values of the MixtureFactory::Algorithm enum */
  void setAlgorithmChain(const Indices & algorithmChain);
  Indices getAlgorithmChain() const;

  /** Total number of iterations over the stages of the chain accessor */
  void setIterations(const UnsignedInteger iterations);
  UnsignedInteger getIterations() const;

  /** Convergence flag of the last stage of the chain accessor */
  void setConverged(const Bool converged);
  Bool getConverged() const;

  /** Feasibility flag accessor: false when the candidate could not be fitted */
  void setFeasible(const Bool feasible);
  Bool getFeasible() const;

  /** Reason of the infeasibility accessor, empty when the candidate is
   * feasible */
  void setDiagnostic(const String & diagnostic);
  String getDiagnostic() const;

  /** Results of the cells of the candidate grid, sorted by the selected
   * criterion and the tie-breaking rules of MixtureFactory. The selected
   * candidate is the first one. A cell carries the diagnostics of the fit but
   * not its mixture: only the selected mixture is returned by
   * buildAsMixture(). Empty when MixtureFactory::setKeepCandidates() is false */
  void setCandidates(const MixtureFactoryResultCollection & candidates);
  MixtureFactoryResultCollection getCandidates() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

private:
  /** Observed log-likelihood of the estimated mixture */
  Scalar logLikelihood_ = 0.0;

  /** Completed log-likelihood of the estimated mixture */
  Scalar completedLogLikelihood_ = 0.0;

  /** Entropy of the responsibilities */
  Scalar entropy_ = 0.0;

  /** BIC divided by the sample size */
  Scalar bic_ = SpecFunc::Infinity;

  /** ICL */
  Scalar icl_ = SpecFunc::Infinity;

  /** NEC */
  Scalar nec_ = SpecFunc::Infinity;

  /** Selected criterion */
  UnsignedInteger criterion_ = 0;

  /** Requested dependence structure */
  UnsignedInteger modelType_ = 0;

  /** Optimized dependence structure */
  UnsignedInteger effectiveModelType_ = 0;

  /** Final responsibilities */
  Sample responsibilities_;

  /** MAP labels */
  Indices labels_;

  /** Algorithm chain */
  Indices algorithmChain_;

  /** Total iteration count */
  UnsignedInteger iterations_ = 0;

  /** Convergence flag of the last stage */
  Bool converged_ = false;

  /** Feasibility flag */
  Bool feasible_ = false;

  /** Reason of the infeasibility */
  String diagnostic_;

  /** Results of the cells of the candidate grid */
  MixtureFactoryResultPersistentCollection candidates_;

}; /* class MixtureFactoryResult */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_MIXTUREFACTORYRESULT_HXX */
