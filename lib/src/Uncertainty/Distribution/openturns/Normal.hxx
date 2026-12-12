//                                               -*- C++ -*-
/**
 *  @brief The Normal distribution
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
#ifndef OPENTURNS_NORMAL_HXX
#define OPENTURNS_NORMAL_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/EllipticalDistribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Normal
 *
 * The Normal (gaussian) distribution.
 */
class OT_API Normal
  : public EllipticalDistribution
{

  CLASSNAME

  /** The NormalCopula class is closely related with the Normal class */
  friend class NormalCopula;

public:

  /** Default constructor */
  explicit Normal(const UnsignedInteger dimension = 1);

  /** Dimension 1 constructor */
  Normal(const Scalar mu, const Scalar sd);

  /** Constructor for multiD normal distribution */
  Normal(const Point & mean,
         const Point & sigma);

  Normal(const Point & mean,
         const Point & sigma,
         const CorrelationMatrix & R);

  Normal(const Point & mean,
         const CovarianceMatrix & C);


  /** Comparison operator */
  using EllipticalDistribution::operator==;
  Bool operator ==(const Normal & other) const;

  /** String converter */
  String __repr__() const override;
  String __str__(const String & offset = "") const override;

  /* Interface inherited from Distribution */

  /** Virtual constructor */
  Normal * clone() const override;

  /** Compute the density generator of the ellipticalal generator, i.e.
   *  the function phi such that the density of the distribution can
   *  be written as p(x) = phi(t(x-mu)R^(-1)(x-mu))                      */
  Scalar computeDensityGenerator(const Scalar betaSquare) const override;
  Scalar computeLogDensityGenerator(const Scalar betaSquare) const override;

  /** Compute the derivative of the density generator */
  Scalar computeDensityGeneratorDerivative(const Scalar betaSquare) const override;

  /** Compute the seconde derivative of the density generator */
  Scalar computeDensityGeneratorSecondDerivative(const Scalar betaSquare) const override;

  /** Get one realization of the Normal distribution */
  Point getRealization() const override;
  Sample getSample(const UnsignedInteger size) const override;

  /** Get the PDF of the Normal distribution */
  using EllipticalDistribution::computePDF;
  Scalar computePDF(const Scalar scalar) const override;
  Scalar computePDF(const Point & point) const override;

  /** Get the CDF of the Normal distribution */
  using EllipticalDistribution::computeCDF;
  Scalar computeCDF(const Scalar scalar) const override;
  Scalar computeCDF(const Point & point) const override;
  Sample computeCDF(const Sample & sample) const override;

  using EllipticalDistribution::computeComplementaryCDF;
  Scalar computeComplementaryCDF(const Scalar scalar) const override;
  Scalar computeComplementaryCDF(const Point & point) const override;

  /** Compute the entropy of the distribution */
  Scalar computeEntropy() const override;

  /** Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
  Complex computeCharacteristicFunction(const Scalar x) const override;
  Complex computeCharacteristicFunction(const Point & x) const override;
  Complex computeLogCharacteristicFunction(const Scalar x) const override;
  Complex computeLogCharacteristicFunction(const Point & x) const override;

  /** Get the probability content of an interval */
  Scalar computeProbability(const Interval & interval) const override;

  /** Get the CDF gradient of the distribution */
  using EllipticalDistribution::computeCDFGradient;
  Point computeCDFGradient(const Point & point) const override;

  /** Compute the radial distribution CDF */
  Scalar computeRadialDistributionCDF(const Scalar radius,
                                      const Bool tail = false) const override;

  /** Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using EllipticalDistribution::computeConditionalPDF;
  Scalar computeConditionalPDF(const Scalar xj, const Point & xcond) const override;
  using EllipticalDistribution::computeSequentialConditionalPDF;
  Point computeSequentialConditionalPDF(const Point & x) const override;

  /** Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using EllipticalDistribution::computeConditionalCDF;
  Scalar computeConditionalCDF(const Scalar xj, const Point & xcond) const override;
  using EllipticalDistribution::computeSequentialConditionalCDF;
  Point computeSequentialConditionalCDF(const Point & x) const override;

  /** Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
  using EllipticalDistribution::computeConditionalQuantile;
  Scalar computeConditionalQuantile(const Scalar p, const Point & xcond) const override;
  using DistributionImplementation::computeSequentialConditionalQuantile;
  Point computeSequentialConditionalQuantile(const Point & q) const override;

  /** Get the i-th marginal distribution */
  Distribution getMarginal(const UnsignedInteger i) const override;

  /** Get the distribution of the marginal distribution corresponding to indices dimensions */
  Distribution getMarginal(const Indices & indices) const override;

  /** Get the roughness, i.e. the L2-norm of the PDF */
  Scalar getRoughness() const override;

  /** Get the skewness of the distribution */
  Point getSkewness() const override;

  /** Get the kurtosis of the distribution */
  Point getKurtosis() const override;

  /** Get the standard representative in the parametric family, associated with the standard moments */
  Distribution getStandardRepresentative() const override;

  /** Correlation matrix accessor */
  void setR(const CorrelationMatrix & R);

  /** Parameters accessors */
  using EllipticalDistribution::setParametersCollection;
  void setParametersCollection(const PointCollection & parametersCollection) override;
  void setParameter(const Point & parameter) override;

  /** Get the copula of a distribution */
  Distribution getCopula() const override;

  /* Interface specific to Implementation */

  /** Tell if the distribution has independent copula */
  Bool hasIndependentCopula() const override;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

protected:

private:

  /** Compute the numerical range of the distribution given the parameters values */
  void computeRange() override;

  /** Quantile computation for dimension=1 */
  Scalar computeScalarQuantile(const Scalar prob, const Bool tail = false) const override;

  /** Check if the distribution has independent copula */
  void checkIndependentCopula();

  /** Threshold of the smallest eigenvalue of the correlation matrix above
      which the tensor quadrature is trusted in the given dimension */
  Scalar getQuadratureMinimumEigenvalue(const UnsignedInteger dimension) const;

  /** Bounds of the box in the standardized coordinates of the standard
      representative, once restricted to the numerical range of the distribution
      and to the support where its density is not negligible. Returns false when
      the restrictions leave an empty box. */
  Bool getStandardizedQuadratureBox(const Point & lowerBound,
                                    const Point & upperBound,
                                    Point & lower,
                                    Point & upper) const;

  /** Number of nodes of the tensor quadrature in the given dimension, or zero
      when the count does not fit in the index type */
  UnsignedInteger getQuadratureNodeNumber(const UnsignedInteger dimension) const;

  /** Whether the tensor quadrature is affordable in the given dimension,
      independently of the conditioning of the correlation matrix and of the
      width of the box */
  Bool hasAffordableQuadrature(const UnsignedInteger dimension) const;

  /** Whether the tensor quadrature can be trusted for this correlation matrix
      and this integration domain. The thresholds are ResourceMap values which
      may be NaN, so that the comparisons are written in their affirmative
      form. */
  Bool useQuadrature(const Point & lowerBound,
                     const Point & upperBound) const;

  /** Mass of the event which the restrictions of the quadrature on the box
      discard, bounded by the sum over the coordinates of the marginal tails
      beyond the effective bounds */
  Scalar getTruncatedSupportMass(const Interval & interval,
                                 const Point & lower,
                                 const Point & upper) const;

  /** Largest probability an event contained in the box can carry: the smallest
      of the marginal probabilities of the box */
  Scalar getMarginalProbabilityBound(const Point & lower,
                                     const Point & upper) const;

  /** Probability content of a finite box by tensor Gauss-Kronrod quadrature,
      evaluated in the standardized coordinates of the standard representative */
  Scalar computeProbabilityByQuadrature(const Point & lowerBound,
                                        const Point & upperBound) const;

  /** The log normalization factor of the Normal distribution */
  Scalar logNormalizationFactor_ = 0.0;

  /** Store the independence status */
  Bool hasIndependentCopula_ = false;

}; /* class Normal */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NORMAL_HXX */
