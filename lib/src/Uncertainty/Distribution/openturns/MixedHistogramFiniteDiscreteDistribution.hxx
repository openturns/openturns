//                                               -*- C++ -*-
/**
 *  @brief The MixedHistogramFiniteDiscreteDistribution distribution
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

#ifndef OPENTURNS_MIXEDHISTOGRAMFINITEDISCRETEDISTRIBUTION_HXX
#define OPENTURNS_MIXEDHISTOGRAMFINITEDISCRETEDISTRIBUTION_HXX

#include "openturns/DistributionImplementation.hxx"
#include "openturns/Mixture.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class MixedHistogramFiniteDiscreteDistribution
 *
 * The MixedHistogramFiniteDiscreteDistribution distribution.
 */
class OT_API MixedHistogramFiniteDiscreteDistribution
  : public DistributionImplementation
{
  CLASSNAME
public:

  typedef Pointer<DistributionImplementation>   Implementation;

  enum Kind { DISCRETE, CONTINUOUS };

  /** Default constructor */
  MixedHistogramFiniteDiscreteDistribution();

  /** Parameters constructor */
  MixedHistogramFiniteDiscreteDistribution(const PointCollection & ticksCollection,
      const Indices & kind,
      const Point & probabilityTable);

  /** Comparison operator */
  using DistributionImplementation::operator ==;
  Bool operator ==(const MixedHistogramFiniteDiscreteDistribution & other) const;
protected:
  Bool equals(const DistributionImplementation & other) const override;
public:

  /** String converter */
  String __repr__() const override;
  String __str__(const String & offset = "") const override;



  /* Interface inherited from Distribution */

  /** Virtual constructor */
  MixedHistogramFiniteDiscreteDistribution * clone() const override;

  /** Get one realization of the distribution */
  Point getRealization() const override;
  Sample getSample(const UnsignedInteger size) const override;

  /** Get the PDF of the distribution, i.e. P(point < X < point+dx) = PDF(point)dx + o(dx) */
  using DistributionImplementation::computePDF;
  Scalar computePDF(const Point & point) const override;

  /** Get the CDF of the distribution, i.e. P(X <= point) = CDF(point) */
  using DistributionImplementation::computeCDF;
  Scalar computeCDF(const Point & point) const override;
  using DistributionImplementation::computeComplementaryCDF;
  Scalar computeComplementaryCDF(const Point & point) const override;

  /** Get the quantile of the distribution */
  using DistributionImplementation::computeQuantile;
  Point computeQuantile(const Scalar prob, const Bool tail = false) const override;

  /** Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
  Complex computeCharacteristicFunction(const Scalar x) const override;

  /** Get the logarithm of the characteristic function of the distribution */
  using DistributionImplementation::computeLogCharacteristicFunction;
  Complex computeLogCharacteristicFunction(const Scalar x) const override;

  /** Get the i-th marginal distribution */
  Distribution getMarginal(const UnsignedInteger i) const override;

  /** Get the distribution of the marginal distribution corresponding to indices dimensions */
  Distribution getMarginal(const Indices & indices) const override;

  /** Check if the distribution is continuous */
  Bool isContinuous() const override;

  /** Check if the distribution is discrete */
  Bool isDiscrete() const override;

  /** Check if the distribution is integral */
  Bool isIntegral() const override;

  /** Get the standard deviation of the distribution */
  Point getStandardDeviation() const override;

  /** Get the skewness of the distribution */
  Point getSkewness() const override;

  /** Get the kurtosis of the distribution */
  Point getKurtosis() const override;

  /** Get the standard representative in the parametric family, associated with the standard moments */
  Distribution getStandardRepresentative() const override;

  /** Parameters accessors */
  void setParameter(const Point & parameter) override;
  Point getParameter() const override;
  Description getParameterDescription() const override;

  /* Interface specific to MixedHistogramFiniteDiscreteDistribution */

  /** Ticks collection accessor */
  void setTicksCollection(const PointCollection & ticksCollection);
  PointCollection getTicksCollection() const;

  /** Kind accessor */
  void setKind(const Indices & kind);
  Indices getKind() const;

  /** Probability table accessor */
  void setProbabilityTable(const Point & probabilityTable);
  Point getProbabilityTable() const;

  /** Conversion as a Mixture */
  Mixture asMixture() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

  /** Description accessor */
  void setDescription(const Description & description);

protected:

private:

  /** Compute the mean of the distribution */
  void computeMean() const override;

  /** Compute the covariance of the distribution */
  void computeCovariance() const override;

  /** Compute the numerical range of the distribution given the parameters values */
  void computeRange() override;

  /** The main parameter set of the distribution */
  /** Ticks per dimension */
  PersistentCollection<Point> ticksCollection_;

  /** Nature of each marginal (continuous/discrete) */
  Indices kind_;

  /** Probability table as a flat vector (no d-dim array available) */
  Point probabilityTable_;

  /** Cache some data */
  Indices discreteIndices_;
  Indices continuousIndices_;
  IndicesCollection allIndices_;
  Point normalizedProbabilityTable_;

  /** Structures for the alias sampling method */
  Point base_;
  Indices alias_;

}; /* class MixedHistogramFiniteDiscreteDistribution */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_MIXEDHISTOGRAMFINITEDISCRETEDISTRIBUTION_HXX */
