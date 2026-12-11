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
#include "openturns/MixtureFactoryResult.hxx"
// The header of the result does not include the header of the factory: the
// factory needs the complete result type for the signature of
// buildAsMixture(const Sample &, MixtureFactoryResult &), so the include
// direction is one way only. The source file needs the factory enums to
// validate the unsigned integer fields, and may include the factory header
// because the result header is already complete by then.
#include "openturns/MixtureFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MixtureFactoryResult)

static const Factory<MixtureFactoryResult> Factory_MixtureFactoryResult;
// The candidate collection is saved as a PersistentCollection of the result
// class, so that class name must also be registered in the catalog: the XML
// storage manager skips silently any object whose class is unknown, and the
// object carrying the study label would then never be registered under it.
static const Factory<PersistentCollection<MixtureFactoryResult> > Factory_PersistentCollection_MixtureFactoryResult;

/* Default constructor: an empty, non feasible result */
MixtureFactoryResult::MixtureFactoryResult()
  : PersistentObject()
{
  // Nothing to do
}

/* Virtual constructor */
MixtureFactoryResult * MixtureFactoryResult::clone() const
{
  return new MixtureFactoryResult(*this);
}

/* String converter */
String MixtureFactoryResult::__repr__() const
{
  return OSS(true) << "class=" << this->getClassName()
         << " logLikelihood=" << logLikelihood_
         << " completedLogLikelihood=" << completedLogLikelihood_
         << " entropy=" << entropy_
         << " bic=" << bic_
         << " icl=" << icl_
         << " nec=" << nec_
         << " criterion=" << criterion_
         << " modelType=" << modelType_
         << " effectiveModelType=" << effectiveModelType_
         << " iterations=" << iterations_
         << " converged=" << converged_
         << " feasible=" << feasible_
         << " diagnostic=" << diagnostic_;
}

/* Observed log-likelihood of the estimated mixture accessor */
void MixtureFactoryResult::setLogLikelihood(const Scalar logLikelihood)
{
  logLikelihood_ = logLikelihood;
}

Scalar MixtureFactoryResult::getLogLikelihood() const
{
  return logLikelihood_;
}

/* Completed log-likelihood of the estimated mixture accessor */
void MixtureFactoryResult::setCompletedLogLikelihood(const Scalar completedLogLikelihood)
{
  completedLogLikelihood_ = completedLogLikelihood;
}

Scalar MixtureFactoryResult::getCompletedLogLikelihood() const
{
  return completedLogLikelihood_;
}

/* Entropy of the responsibilities accessor */
void MixtureFactoryResult::setEntropy(const Scalar entropy)
{
  entropy_ = entropy;
}

Scalar MixtureFactoryResult::getEntropy() const
{
  return entropy_;
}

/* Bayesian Information Criterion accessor, divided by the sample size */
void MixtureFactoryResult::setBIC(const Scalar bic)
{
  bic_ = bic;
}

Scalar MixtureFactoryResult::getBIC() const
{
  return bic_;
}

/* Integrated Completed Likelihood accessor */
void MixtureFactoryResult::setICL(const Scalar icl)
{
  icl_ = icl;
}

Scalar MixtureFactoryResult::getICL() const
{
  return icl_;
}

/* Normalized Entropy Criterion accessor */
void MixtureFactoryResult::setNEC(const Scalar nec)
{
  nec_ = nec;
}

Scalar MixtureFactoryResult::getNEC() const
{
  return nec_;
}

/* Selected criterion accessor; the stored value is one of the values of
 * MixtureFactory::Criterion: 0 BIC, 1 ICL, 2 NEC */
void MixtureFactoryResult::setCriterion(const UnsignedInteger criterion)
{
  if (criterion > MixtureFactory::NEC)
    throw InvalidArgumentException(HERE) << "Error: the criterion " << criterion
         << " is not in the range 0.." << MixtureFactory::NEC;
  criterion_ = criterion;
}

UnsignedInteger MixtureFactoryResult::getCriterion() const
{
  return criterion_;
}

/* Model type requested by the user; the stored value is one of the values of
 * MixtureFactory::ModelType: 0 INDEPENDENT, 1 COMMON, 2 FREE */
void MixtureFactoryResult::setModelType(const UnsignedInteger modelType)
{
  if (modelType > MixtureFactory::FREE)
    throw InvalidArgumentException(HERE) << "Error: the model type " << modelType
         << " is not in the range 0.." << MixtureFactory::FREE;
  modelType_ = modelType;
}

UnsignedInteger MixtureFactoryResult::getModelType() const
{
  return modelType_;
}

/* Model type actually optimized; the value set is the one of setModelType */
void MixtureFactoryResult::setEffectiveModelType(const UnsignedInteger effectiveModelType)
{
  if (effectiveModelType > MixtureFactory::FREE)
    throw InvalidArgumentException(HERE) << "Error: the effective model type "
         << effectiveModelType << " is not in the range 0.." << MixtureFactory::FREE;
  effectiveModelType_ = effectiveModelType;
}

UnsignedInteger MixtureFactoryResult::getEffectiveModelType() const
{
  return effectiveModelType_;
}

/* Responsibilities accessor */
void MixtureFactoryResult::setResponsibilities(const Sample & responsibilities)
{
  responsibilities_ = responsibilities;
}

Sample MixtureFactoryResult::getResponsibilities() const
{
  return responsibilities_;
}

/* Labels accessor */
void MixtureFactoryResult::setLabels(const Indices & labels)
{
  labels_ = labels;
}

Indices MixtureFactoryResult::getLabels() const
{
  return labels_;
}

/* Algorithm chain accessor; the stored values are the values of
 * MixtureFactory::Algorithm: 0 EM, 1 CEM, 2 SEM */
void MixtureFactoryResult::setAlgorithmChain(const Indices & algorithmChain)
{
  if (algorithmChain.getSize() == 0)
    throw InvalidArgumentException(HERE) << "Error: the algorithm chain is empty";
  for (UnsignedInteger stage = 0; stage < algorithmChain.getSize(); ++stage)
    if (algorithmChain[stage] > MixtureFactory::SEM)
      throw InvalidArgumentException(HERE) << "Error: the algorithm of stage " << stage
           << " is " << algorithmChain[stage] << " and is not in the range 0.."
           << MixtureFactory::SEM;
  algorithmChain_ = algorithmChain;
}

Indices MixtureFactoryResult::getAlgorithmChain() const
{
  return algorithmChain_;
}

/* Total number of iterations over the stages of the chain accessor */
void MixtureFactoryResult::setIterations(const UnsignedInteger iterations)
{
  iterations_ = iterations;
}

UnsignedInteger MixtureFactoryResult::getIterations() const
{
  return iterations_;
}

/* Convergence flag accessor */
void MixtureFactoryResult::setConverged(const Bool converged)
{
  converged_ = converged;
}

Bool MixtureFactoryResult::getConverged() const
{
  return converged_;
}

/* Feasibility flag accessor */
void MixtureFactoryResult::setFeasible(const Bool feasible)
{
  feasible_ = feasible;
}

Bool MixtureFactoryResult::getFeasible() const
{
  return feasible_;
}

/* Reason of the infeasibility accessor */
void MixtureFactoryResult::setDiagnostic(const String & diagnostic)
{
  diagnostic_ = diagnostic;
}

String MixtureFactoryResult::getDiagnostic() const
{
  return diagnostic_;
}

/* Results of the cells of the candidate grid accessor */
void MixtureFactoryResult::setCandidates(const MixtureFactoryResultCollection & candidates)
{
  candidates_.assign(candidates.begin(), candidates.end());
}

MixtureFactoryResult::MixtureFactoryResultCollection MixtureFactoryResult::getCandidates() const
{
  return candidates_;
}

/* Method save() stores the object through the StorageManager */
void MixtureFactoryResult::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("logLikelihood_", logLikelihood_);
  adv.saveAttribute("completedLogLikelihood_", completedLogLikelihood_);
  adv.saveAttribute("entropy_", entropy_);
  adv.saveAttribute("bic_", bic_);
  adv.saveAttribute("icl_", icl_);
  adv.saveAttribute("nec_", nec_);
  const UnsignedInteger storedCriterion = criterion_;
  adv.saveAttribute("criterion_", storedCriterion);
  const UnsignedInteger storedModelType = modelType_;
  adv.saveAttribute("modelType_", storedModelType);
  const UnsignedInteger storedEffectiveModelType = effectiveModelType_;
  adv.saveAttribute("effectiveModelType_", storedEffectiveModelType);
  adv.saveAttribute("responsibilities_", responsibilities_);
  adv.saveAttribute("labels_", labels_);
  adv.saveAttribute("algorithmChain_", algorithmChain_);
  adv.saveAttribute("iterations_", iterations_);
  adv.saveAttribute("converged_", converged_);
  adv.saveAttribute("feasible_", feasible_);
  adv.saveAttribute("diagnostic_", diagnostic_);
  adv.saveAttribute("candidates_", candidates_);
}

/* Method load() reloads the object from the StorageManager */
void MixtureFactoryResult::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute("logLikelihood_", logLikelihood_);
  // The completed log-likelihood and the entropy were not persisted before they
  // got their accessors, so they are optional and keep their default when absent
  if (adv.hasAttribute("completedLogLikelihood_"))
    adv.loadAttribute("completedLogLikelihood_", completedLogLikelihood_);
  if (adv.hasAttribute("entropy_"))
    adv.loadAttribute("entropy_", entropy_);
  adv.loadAttribute("bic_", bic_);
  adv.loadAttribute("icl_", icl_);
  adv.loadAttribute("nec_", nec_);
  // The enum valued fields are read into temporary unsigned integers and
  // validated by the setters, so that a corrupted study cannot produce an
  // out of range value
  UnsignedInteger storedCriterion = 0;
  adv.loadAttribute("criterion_", storedCriterion);
  setCriterion(storedCriterion);
  UnsignedInteger storedModelType = 0;
  adv.loadAttribute("modelType_", storedModelType);
  setModelType(storedModelType);
  UnsignedInteger storedEffectiveModelType = 0;
  adv.loadAttribute("effectiveModelType_", storedEffectiveModelType);
  setEffectiveModelType(storedEffectiveModelType);
  adv.loadAttribute("responsibilities_", responsibilities_);
  adv.loadAttribute("labels_", labels_);
  Indices storedAlgorithmChain;
  adv.loadAttribute("algorithmChain_", storedAlgorithmChain);
  // The chain of a result written by an older build may be empty; the setter
  // rejects an empty chain, so the empty value is kept as is
  if (storedAlgorithmChain.getSize() != 0)
    setAlgorithmChain(storedAlgorithmChain);
  else
    algorithmChain_ = storedAlgorithmChain;
  adv.loadAttribute("iterations_", iterations_);
  adv.loadAttribute("converged_", converged_);
  adv.loadAttribute("feasible_", feasible_);
  adv.loadAttribute("diagnostic_", diagnostic_);
  adv.loadAttribute("candidates_", candidates_);
}

END_NAMESPACE_OPENTURNS
