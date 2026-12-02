//                                               -*- C++ -*-
/**
 *  @brief ExpectedImprovement is the expected improvement criterion of the EGO
 *  algorithm, with its augmented variant for noisy objectives
 *
 *  Copyright 2005-2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#ifndef OPENTURNS_EXPECTEDIMPROVEMENT_HXX
#define OPENTURNS_EXPECTEDIMPROVEMENT_HXX

#include "openturns/EfficientGlobalOptimizationCriterionImplementation.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class ExpectedImprovement
 *
 * Expected improvement criterion, the historical enrichment rule of the EGO
 * algorithm.
 *
 * Without a noise function, the reference level is the best objective value
 * observed so far, and the criterion is the usual expected improvement of the
 * Gaussian process over that value.
 *
 * With a noise function, the true best value is unknown, so the reference
 * level is a quantile of the conditional prediction over the current design,
 * min or max of m(x_i) + c * s(x_i) according to the direction of the problem,
 * c being the AEI tradeoff. The expected improvement is then multiplied by
 *
 *   1 - sqrt(noiseVariance) / sqrt(noiseVariance + predictiveVariance)
 *
 * this augmented expected improvement (AEI) attenuation, a ratio of standard
 * deviations, not the fraction of the predictive variance that is not noise.
 * The AEI is defined in D. Huang, T. T. Allen, W. I. Notz and N. Zeng, "Global
 * Optimization of Stochastic Black-Box Systems via Sequential Kriging
 * Meta-Models", Journal of Global Optimization, 34(3), pp. 441-466, 2006,
 * https://doi.org/10.1007/s10898-005-2454-3, with an erratum in the same
 * journal, 54(2), p. 431, 2012, https://doi.org/10.1007/s10898-011-9821-z; the
 * erratum is not consulted here, so the implemented form is the one above and
 * its agreement with the corrected paper is not verified.
 */
class OT_API ExpectedImprovement
  : public EfficientGlobalOptimizationCriterionImplementation
{

  CLASSNAME
public:

  /** Default constructor */
  ExpectedImprovement();

  /** Constructor with the AEI tradeoff constant */
  explicit ExpectedImprovement(const Scalar aeiTradeoff);

  /** Virtual constructor */
  ExpectedImprovement * clone() const override;

  /** AEI tradeoff constant accessor */
  void setAEITradeoff(const Scalar aeiTradeoff);

  Scalar getAEITradeoff() const;

  /** The improvement criterion, to be maximized by the algorithm */
  Function buildObjective() const override;

  /** String converter */
  String __repr__() const override;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

protected:

  /** Reference level of the improvement, computed on the current state */
  Scalar computeReferenceLevel() const;

  /** AEI tradeoff constant u(x) = m(x) + c * s(x) */
  Scalar aeiTradeoff_ = 0.0;

} ; /* class ExpectedImprovement */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_EXPECTEDIMPROVEMENT_HXX */
