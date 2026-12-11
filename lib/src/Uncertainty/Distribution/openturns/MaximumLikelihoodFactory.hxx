//                                               -*- C++ -*-
/**
 *  @brief Maximum likelihood estimation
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
#ifndef OPENTURNS_MAXIMUMLIKELIHOODFACTORY_HXX
#define OPENTURNS_MAXIMUMLIKELIHOODFACTORY_HXX

#include "openturns/DistributionFactoryImplementation.hxx"
#include "openturns/DistributionFactory.hxx"
#include "openturns/Interval.hxx"
#include "openturns/OptimizationAlgorithm.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class MaximumLikelihoodFactory
 */
class OT_API MaximumLikelihoodFactory
  : public DistributionFactoryImplementation
{
  CLASSNAME
public:
  /** Default constructor */
  MaximumLikelihoodFactory();

  /** Parameters constructor */
  explicit MaximumLikelihoodFactory(const Distribution & distribution);

  /** Virtual constructor */
  MaximumLikelihoodFactory * clone() const override;

  /** String converter */
  String __repr__() const override;

  /** String converter */
  String __str__(const String & offset = "") const override;

  using DistributionFactoryImplementation::build;

  /* Here is the interface that all derived class must implement */
  /** Build a distribution based on a sample */
  Distribution build(const Sample & sample) const override;

  /** Build a distribution based on a set of parameters */
  Distribution build(const Point & parameters) const override;

  /** Build a distribution using its default constructor */
  Distribution build() const override;

  /** Build a distribution based on a set of parameters */
  Point buildParameter(const Sample & sample) const;

  /** Build a distribution based on a weighted sample. The weights are
   * nonnegative, of the same size as the sample, and with a strictly positive
   * sum; they are normalized internally, so a zero weight removes the
   * observation from the objective. */
  Distribution build(const Sample & sample, const Point & weights) const;

  /** Build the maximum likelihood parameter vector of a weighted sample */
  Point buildParameter(const Sample & sample, const Point & weights) const;

  /** Build the maximum likelihood parameter vector of a weighted sample, on
   * the closed box given here instead of the configured optimization bounds.
   * The weights are nonnegative, of the same size as the sample, and with a
   * strictly positive sum; they are normalized internally, so a zero weight
   * removes the observation from the objective. The box must be closed on every
   * coordinate and of the parameter dimension of the distribution: the solver
   * works on its unit cube, so the parameter it returns belongs to the box. */
  Point buildParameter(const Sample & sample, const Point & weights,
                       const Interval & bounds) const;

  /** Optimization solver accessor */
  void setOptimizationAlgorithm(const OptimizationAlgorithm & solver);
  OptimizationAlgorithm getOptimizationAlgorithm() const;

  /** Accessor to optimization bounds */
  void setOptimizationBounds(const Interval & optimizationBounds);
  Interval getOptimizationBounds() const;

  /** Accessor to inequality constraint */
  void setOptimizationInequalityConstraint(const Function & optimizationInequalityConstraint);

  /** MultiStart fallback accessor. On an empty or fully penalized optimum, the
   * log likelihood optimization is retried with a MultiStart of the configured
   * solver, whose starting points are the current parameter and low discrepancy
   * points sampled in the optimization bounds, instead of the derivative free
   * Cobyla retry. The MultiStart needs a closed box: when the bounds are unset,
   * do not have the dimension of the parameters in question, or are open on
   * either side of one of them, the Cobyla retry is used instead. */
  void setUseMultiStart(const Bool useMultiStart);
  Bool getUseMultiStart() const;

  /** Number of starting points of the MultiStart fallback, the current parameter
   * included, so the low discrepancy sample has one point less. */
  void setMultiStartNbPoints(const UnsignedInteger multiStartNbPoints);
  UnsignedInteger getMultiStartNbPoints() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

  /* Build the distribution and the parameter distribution */
  static DistributionFactoryResult BuildEstimator(
    const DistributionFactoryImplementation & factory,
    const Sample & sample, const Bool isRegular = false);

  static Distribution BuildGaussianEstimator(const Distribution & distribution, const Sample & sample);
private:
  /** Build the maximum likelihood parameter vector. An empty normalizedWeights
   * selects the unweighted sample mean of the log PDF, a non empty one the
   * weighted mean, so that both public paths share a single implementation. An
   * empty affineBounds selects the optimization bounds as configured on the
   * object, a non empty one makes the optimization work on the unit cube of
   * that box, see buildParameterOnUnitCube. */
  Point buildParameterImpl(const Sample & sample,
                           const Point & normalizedWeights,
                           const Interval & affineBounds = Interval()) const;

  /** Configure the fallback policy from the ResourceMap. Both constructors call
   * it, so that a default constructed object, as used by the persistence layer,
   * is configured like an explicit one. */
  void configureFallbackFromResourceMap();
protected:
  /** Build the maximum likelihood parameter vector of a weighted sample, with
   * the optimization performed on the unit cube of the given box: the solver
   * works on t in [0, 1]^q and the parameter of the family is
   * theta_j = box.lowerBound[j] + (box.upperBound[j] - box.lowerBound[j]) * t_j,
   * so that the step of a derivative free solver has the same meaning on every
   * coordinate. The box must be closed and of the parameter dimension of the
   * family, and every coordinate must have a finite bound on both sides; the
   * admissibility of the family parameter that the box cannot express is
   * handled by the penalty of the objective, as in the unbounded case.
   * Protected, not public: it is the implementation of the three argument
   * buildParameter overload, which is the public entry point of the
   * box-constrained weighted estimation. */
  Point buildParameterOnUnitCube(const Sample & sample,
                                 const Point & weights,
                                 const Interval & affineBounds) const;

  /* The underlying distribution */
  Distribution distribution_;

  /* Solver & optimization problem for log-likelihood maximization */
  OptimizationAlgorithm solver_;

  // Bounds used for parameter optimization
  Interval optimizationBounds_;

  // Inequality constraint used for parameter optimization
  Function optimizationInequalityConstraint_;

  // On an empty or fully penalized optimum, retry with a MultiStart of the
  // configured solver instead of the Cobyla retry
  Bool useMultiStart_ = false;

  // Number of starting points of the MultiStart fallback
  UnsignedInteger multiStartNbPoints_ = 0;

}; /* class MaximumLikelihoodFactory */


END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_MAXIMUMLIKELIHOODFACTORY_HXX */
