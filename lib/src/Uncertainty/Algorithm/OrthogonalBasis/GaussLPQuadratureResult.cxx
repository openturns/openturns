//                                               -*- C++ -*-
/**
 *  @brief Gauss-LP quadrature result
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
#include "openturns/GaussLPQuadratureResult.hxx"
#include "openturns/OSS.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GaussLPQuadratureResult)

static const Factory<GaussLPQuadratureResult> Factory_GaussLPQuadratureResult;
static const Factory<PersistentCollection<OptimizationResult> > Factory_PersistentCollection_OptimizationResult;

GaussLPQuadratureResult::GaussLPQuadratureResult()
  : PersistentObject()
  , functionCount_(0)
  , requestedFunctionCount_(0)
  , dimension_(0)
  , moments_()
  , candidateBoxLowerBound_()
  , candidateBoxUpperBound_()
  , candidateRequestedCount_(0)
  , candidateDrawCount_(0)
  , candidates_()
  , anchors_()
  , momentRuleNodes_()
  , momentRuleWeights_()
  , fallbackRuleNodes_()
  , fallbackRuleWeights_()
  , linearProgramNames_()
  , linearProgramSolvers_()
  , linearProgramResults_()
  , refinementRuleSizes_()
  , refinementStartingNodes_()
  , refinementStartingWeights_()
  , refinementStartingResiduals_()
  , refinementOptimizationPerformed_()
  , refinementCandidateAccepted_()
  , refinementSupportViolationCounts_()
  , refinementOptimizationResults_()
  , refinementNodes_()
  , refinementWeights_()
  , refinementResiduals_()
  , finalNodes_()
  , finalWeights_()
  , finalResidual_(-1.0)
  , tolerance_(-1.0)
  , converged_(false)
{
  // Nothing to do
}

GaussLPQuadratureResult * GaussLPQuadratureResult::clone() const
{
  return new GaussLPQuadratureResult(*this);
}

UnsignedInteger GaussLPQuadratureResult::getFunctionCount() const
{
  return functionCount_;
}

UnsignedInteger GaussLPQuadratureResult::getRequestedFunctionCount() const
{
  return requestedFunctionCount_;
}

UnsignedInteger GaussLPQuadratureResult::getDimension() const
{
  return dimension_;
}

Point GaussLPQuadratureResult::getMoments() const
{
  return moments_;
}

Point GaussLPQuadratureResult::getCandidateBoxLowerBound() const
{
  return candidateBoxLowerBound_;
}

Point GaussLPQuadratureResult::getCandidateBoxUpperBound() const
{
  return candidateBoxUpperBound_;
}

UnsignedInteger GaussLPQuadratureResult::getCandidateRequestedCount() const
{
  return candidateRequestedCount_;
}

UnsignedInteger GaussLPQuadratureResult::getCandidateAcceptedCount() const
{
  return candidates_.getSize();
}

UnsignedInteger GaussLPQuadratureResult::getCandidateDrawCount() const
{
  return candidateDrawCount_;
}

Scalar GaussLPQuadratureResult::getCandidateAcceptanceRate() const
{
  if (candidateDrawCount_ == 0)
    return 0.0;
  return 1.0 * candidates_.getSize() / (1.0 * candidateDrawCount_);
}

Sample GaussLPQuadratureResult::getCandidates() const
{
  return candidates_;
}

Sample GaussLPQuadratureResult::getAnchors() const
{
  return anchors_;
}

UnsignedInteger GaussLPQuadratureResult::getMomentRuleSize() const
{
  return momentRuleNodes_.getSize();
}

Sample GaussLPQuadratureResult::getMomentRuleNodes() const
{
  return momentRuleNodes_;
}

Point GaussLPQuadratureResult::getMomentRuleWeights() const
{
  return momentRuleWeights_;
}

Bool GaussLPQuadratureResult::hasFallbackRule() const
{
  return fallbackRuleNodes_.getSize() > 0;
}

Sample GaussLPQuadratureResult::getFallbackRuleNodes() const
{
  return fallbackRuleNodes_;
}

Point GaussLPQuadratureResult::getFallbackRuleWeights() const
{
  return fallbackRuleWeights_;
}

Description GaussLPQuadratureResult::getLinearProgramNames() const
{
  return linearProgramNames_;
}

Description GaussLPQuadratureResult::getLinearProgramSolvers() const
{
  return linearProgramSolvers_;
}

Collection<OptimizationResult> GaussLPQuadratureResult::getLinearProgramResults() const
{
  return OptimizationResultCollection(linearProgramResults_);
}

Indices GaussLPQuadratureResult::getRefinementRuleSizes() const
{
  return refinementRuleSizes_;
}

Collection<Sample> GaussLPQuadratureResult::getRefinementStartingNodes() const
{
  return SampleCollection(refinementStartingNodes_);
}

Collection<Point> GaussLPQuadratureResult::getRefinementStartingWeights() const
{
  return PointCollection(refinementStartingWeights_);
}

Point GaussLPQuadratureResult::getRefinementStartingResiduals() const
{
  return refinementStartingResiduals_;
}

Indices GaussLPQuadratureResult::getRefinementOptimizationPerformed() const
{
  return refinementOptimizationPerformed_;
}

Indices GaussLPQuadratureResult::getRefinementCandidateAccepted() const
{
  return refinementCandidateAccepted_;
}

Indices GaussLPQuadratureResult::getRefinementSupportViolationCounts() const
{
  return refinementSupportViolationCounts_;
}

Collection<OptimizationResult> GaussLPQuadratureResult::getRefinementOptimizationResults() const
{
  return OptimizationResultCollection(refinementOptimizationResults_);
}

Collection<Sample> GaussLPQuadratureResult::getRefinementNodes() const
{
  return SampleCollection(refinementNodes_);
}

Collection<Point> GaussLPQuadratureResult::getRefinementWeights() const
{
  return PointCollection(refinementWeights_);
}

Point GaussLPQuadratureResult::getRefinementResiduals() const
{
  return refinementResiduals_;
}

Sample GaussLPQuadratureResult::getNodes() const
{
  return finalNodes_;
}

Point GaussLPQuadratureResult::getWeights() const
{
  return finalWeights_;
}

Scalar GaussLPQuadratureResult::getResidual() const
{
  return finalResidual_;
}

Scalar GaussLPQuadratureResult::getTolerance() const
{
  return tolerance_;
}

Bool GaussLPQuadratureResult::getConverged() const
{
  return converged_;
}

String GaussLPQuadratureResult::__repr__() const
{
  OSS oss(true);
  oss << "class=" << getClassName()
      << " functionCount=" << functionCount_
      << " requestedFunctionCount=" << requestedFunctionCount_
      << " dimension=" << dimension_
      << " candidateRequestedCount=" << candidateRequestedCount_
      << " candidateDrawCount=" << candidateDrawCount_
      << " momentRuleSize=" << momentRuleNodes_.getSize()
      << " linearProgramAttemptCount=" << linearProgramResults_.getSize()
      << " refinementCount=" << refinementRuleSizes_.getSize()
      << " nodeCount=" << finalNodes_.getSize()
      << " residual=" << finalResidual_
      << " converged=" << converged_;
  return oss;
}

String GaussLPQuadratureResult::__str__(const String & /*offset*/) const
{
  OSS oss(false);
  oss << getClassName()
      << "(requested=" << requestedFunctionCount_
      << ", dimension=" << dimension_
      << ", nodes=" << finalNodes_.getSize()
      << ", residual=" << finalResidual_
      << ", converged=" << converged_
      << ")";
  return oss;
}

void GaussLPQuadratureResult::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("functionCount_", functionCount_);
  adv.saveAttribute("requestedFunctionCount_", requestedFunctionCount_);
  adv.saveAttribute("dimension_", dimension_);
  adv.saveAttribute("moments_", moments_);
  adv.saveAttribute("candidateBoxLowerBound_", candidateBoxLowerBound_);
  adv.saveAttribute("candidateBoxUpperBound_", candidateBoxUpperBound_);
  adv.saveAttribute("candidateRequestedCount_", candidateRequestedCount_);
  adv.saveAttribute("candidateDrawCount_", candidateDrawCount_);
  adv.saveAttribute("candidates_", candidates_);
  adv.saveAttribute("anchors_", anchors_);
  adv.saveAttribute("momentRuleNodes_", momentRuleNodes_);
  adv.saveAttribute("momentRuleWeights_", momentRuleWeights_);
  adv.saveAttribute("fallbackRuleNodes_", fallbackRuleNodes_);
  adv.saveAttribute("fallbackRuleWeights_", fallbackRuleWeights_);
  adv.saveAttribute("linearProgramNames_", linearProgramNames_);
  adv.saveAttribute("linearProgramSolvers_", linearProgramSolvers_);
  adv.saveAttribute("linearProgramResults_", linearProgramResults_);
  adv.saveAttribute("refinementRuleSizes_", refinementRuleSizes_);
  adv.saveAttribute("refinementStartingNodes_", refinementStartingNodes_);
  adv.saveAttribute("refinementStartingWeights_", refinementStartingWeights_);
  adv.saveAttribute("refinementStartingResiduals_", refinementStartingResiduals_);
  adv.saveAttribute("refinementOptimizationPerformed_", refinementOptimizationPerformed_);
  adv.saveAttribute("refinementCandidateAccepted_", refinementCandidateAccepted_);
  adv.saveAttribute("refinementSupportViolationCounts_", refinementSupportViolationCounts_);
  adv.saveAttribute("refinementOptimizationResults_", refinementOptimizationResults_);
  adv.saveAttribute("refinementNodes_", refinementNodes_);
  adv.saveAttribute("refinementWeights_", refinementWeights_);
  adv.saveAttribute("refinementResiduals_", refinementResiduals_);
  adv.saveAttribute("finalNodes_", finalNodes_);
  adv.saveAttribute("finalWeights_", finalWeights_);
  adv.saveAttribute("finalResidual_", finalResidual_);
  adv.saveAttribute("tolerance_", tolerance_);
  adv.saveAttribute("converged_", converged_);
}

void GaussLPQuadratureResult::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute("functionCount_", functionCount_);
  adv.loadAttribute("requestedFunctionCount_", requestedFunctionCount_);
  adv.loadAttribute("dimension_", dimension_);
  adv.loadAttribute("moments_", moments_);
  adv.loadAttribute("candidateBoxLowerBound_", candidateBoxLowerBound_);
  adv.loadAttribute("candidateBoxUpperBound_", candidateBoxUpperBound_);
  adv.loadAttribute("candidateRequestedCount_", candidateRequestedCount_);
  adv.loadAttribute("candidateDrawCount_", candidateDrawCount_);
  adv.loadAttribute("candidates_", candidates_);
  adv.loadAttribute("anchors_", anchors_);
  adv.loadAttribute("momentRuleNodes_", momentRuleNodes_);
  adv.loadAttribute("momentRuleWeights_", momentRuleWeights_);
  adv.loadAttribute("fallbackRuleNodes_", fallbackRuleNodes_);
  adv.loadAttribute("fallbackRuleWeights_", fallbackRuleWeights_);
  adv.loadAttribute("linearProgramNames_", linearProgramNames_);
  adv.loadAttribute("linearProgramSolvers_", linearProgramSolvers_);
  adv.loadAttribute("linearProgramResults_", linearProgramResults_);
  adv.loadAttribute("refinementRuleSizes_", refinementRuleSizes_);
  adv.loadAttribute("refinementStartingNodes_", refinementStartingNodes_);
  adv.loadAttribute("refinementStartingWeights_", refinementStartingWeights_);
  adv.loadAttribute("refinementStartingResiduals_", refinementStartingResiduals_);
  adv.loadAttribute("refinementOptimizationPerformed_", refinementOptimizationPerformed_);
  adv.loadAttribute("refinementCandidateAccepted_", refinementCandidateAccepted_);
  adv.loadAttribute("refinementSupportViolationCounts_", refinementSupportViolationCounts_);
  adv.loadAttribute("refinementOptimizationResults_", refinementOptimizationResults_);
  adv.loadAttribute("refinementNodes_", refinementNodes_);
  adv.loadAttribute("refinementWeights_", refinementWeights_);
  adv.loadAttribute("refinementResiduals_", refinementResiduals_);
  adv.loadAttribute("finalNodes_", finalNodes_);
  adv.loadAttribute("finalWeights_", finalWeights_);
  adv.loadAttribute("finalResidual_", finalResidual_);
  adv.loadAttribute("tolerance_", tolerance_);
  adv.loadAttribute("converged_", converged_);
}

END_NAMESPACE_OPENTURNS
