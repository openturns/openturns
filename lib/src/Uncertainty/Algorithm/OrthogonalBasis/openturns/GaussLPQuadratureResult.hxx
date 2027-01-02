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
#ifndef OPENTURNS_GAUSSLPQUADRATURERESULT_HXX
#define OPENTURNS_GAUSSLPQUADRATURERESULT_HXX

#include "openturns/PersistentObject.hxx"
#include "openturns/StorageManager.hxx"
#include "openturns/Description.hxx"
#include "openturns/Indices.hxx"
#include "openturns/Point.hxx"
#include "openturns/Sample.hxx"
#include "openturns/PersistentCollection.hxx"
#include "openturns/OptimizationResult.hxx"

BEGIN_NAMESPACE_OPENTURNS

class GaussLPQuadrature;

/**
 * @class GaussLPQuadratureResult
 *
 * Complete intermediate and final results of the GaussLPQuadrature builder:
 * candidate sampling statistics, every linear-programming solve attempt and
 * every local refinement step along the clustering path. Accessors are
 * read-only; instances are produced by GaussLPQuadrature::build() and
 * retrieved through GaussLPQuadrature::getResult().
 */
class OT_API GaussLPQuadratureResult
  : public PersistentObject
{
  CLASSNAME

  friend class GaussLPQuadrature;

public:

  typedef Collection<Sample> SampleCollection;
  typedef PersistentCollection<Sample> SamplePersistentCollection;
  typedef Collection<Point> PointCollection;
  typedef PersistentCollection<Point> PointPersistentCollection;
  typedef Collection<OptimizationResult> OptimizationResultCollection;
  typedef PersistentCollection<OptimizationResult> OptimizationResultPersistentCollection;

  GaussLPQuadratureResult();

  GaussLPQuadratureResult * clone() const override;

  /** Requested parameters and target moments */
  UnsignedInteger getFunctionCount() const;
  UnsignedInteger getRequestedFunctionCount() const;
  UnsignedInteger getDimension() const;
  Point getMoments() const;

  /** Candidate box and rejection-sampling statistics */
  Point getCandidateBoxLowerBound() const;
  Point getCandidateBoxUpperBound() const;
  UnsignedInteger getCandidateRequestedCount() const;
  UnsignedInteger getCandidateAcceptedCount() const;
  UnsignedInteger getCandidateDrawCount() const;
  Scalar getCandidateAcceptanceRate() const;
  Sample getCandidates() const;

  /** Anchors retained by the builder */
  Sample getAnchors() const;

  /** Measure-adapted rules used for the moments and as LP fallback */
  UnsignedInteger getMomentRuleSize() const;
  Sample getMomentRuleNodes() const;
  Point getMomentRuleWeights() const;
  Bool hasFallbackRule() const;
  Sample getFallbackRuleNodes() const;
  Point getFallbackRuleWeights() const;

  /** All linear-programming attempts, including failed ones */
  Description getLinearProgramNames() const;
  Description getLinearProgramSolvers() const;
  Collection<OptimizationResult> getLinearProgramResults() const;

  /** All refinement steps tested along the clustering path */
  Indices getRefinementRuleSizes() const;
  Collection<Sample> getRefinementStartingNodes() const;
  Collection<Point> getRefinementStartingWeights() const;
  Point getRefinementStartingResiduals() const;
  Indices getRefinementOptimizationPerformed() const;
  Indices getRefinementCandidateAccepted() const;
  Indices getRefinementSupportViolationCounts() const;
  Collection<OptimizationResult> getRefinementOptimizationResults() const;
  Collection<Sample> getRefinementNodes() const;
  Collection<Point> getRefinementWeights() const;
  Point getRefinementResiduals() const;

  /** Final selected rule */
  Sample getNodes() const;
  Point getWeights() const;
  Scalar getResidual() const;
  Scalar getTolerance() const;
  Bool getConverged() const;

  String __repr__() const override;
  String __str__(const String & offset = "") const override;

  void save(Advocate & adv) const override;
  void load(Advocate & adv) override;

private:

  UnsignedInteger functionCount_ = 0;
  UnsignedInteger requestedFunctionCount_ = 0;
  UnsignedInteger dimension_ = 0;
  Point moments_;
  Point candidateBoxLowerBound_;
  Point candidateBoxUpperBound_;
  UnsignedInteger candidateRequestedCount_ = 0;
  UnsignedInteger candidateDrawCount_ = 0;
  Sample candidates_;
  Sample anchors_;
  Sample momentRuleNodes_;
  Point momentRuleWeights_;
  Sample fallbackRuleNodes_;
  Point fallbackRuleWeights_;

  Description linearProgramNames_;
  Description linearProgramSolvers_;
  OptimizationResultPersistentCollection linearProgramResults_;

  Indices refinementRuleSizes_;
  SamplePersistentCollection refinementStartingNodes_;
  PointPersistentCollection refinementStartingWeights_;
  Point refinementStartingResiduals_;
  Indices refinementOptimizationPerformed_;
  Indices refinementCandidateAccepted_;
  Indices refinementSupportViolationCounts_;
  OptimizationResultPersistentCollection refinementOptimizationResults_;
  SamplePersistentCollection refinementNodes_;
  PointPersistentCollection refinementWeights_;
  Point refinementResiduals_;

  Sample finalNodes_;
  Point finalWeights_;
  Scalar finalResidual_ = -1.0;
  Scalar tolerance_ = -1.0;
  Bool converged_ = false;

}; /* class GaussLPQuadratureResult */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_GAUSSLPQUADRATURERESULT_HXX */
