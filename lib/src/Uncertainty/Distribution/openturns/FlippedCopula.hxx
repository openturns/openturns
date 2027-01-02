//                                               -*- C++ -*-
/**
 *  @brief The FlippedCopula distribution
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
#ifndef OPENTURNS_FLIPPEDCOPULA_HXX
#define OPENTURNS_FLIPPEDCOPULA_HXX

#include "openturns/DistributionImplementation.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/Indices.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class FlippedCopula
 *
 * The class describes the copula obtained by reflecting a chosen set of
 * coordinates of a base copula: U_i -> 1 - U_i for flipped indices.
 */
class OT_API FlippedCopula
  : public DistributionImplementation
{
  CLASSNAME
public:

  /** Default constructor */
  FlippedCopula();

  /** Parameters constructor */
  FlippedCopula(const Distribution & copula, const Indices & flippedIndices);

  /** Comparison operator */
  using DistributionImplementation::operator ==;
  Bool operator ==(const FlippedCopula & other) const;
protected:
  Bool equals(const DistributionImplementation & other) const override;
public:

  /** String converter */
  String __repr__() const override;
  String __str__(const String & offset = "") const override;

  /** Virtual constructor */
  FlippedCopula * clone() const override;

  /* Sampling */
  /** Get one realization of the FlippedCopula distribution */
  Point getRealization() const override;
  /** Get a sample of the FlippedCopula distribution */
  Sample getSample(const UnsignedInteger size) const override;

  /* Density */
  /** Get the PDF of the FlippedCopula distribution */
  using DistributionImplementation::computePDF;
  Scalar computePDF(const Point & point) const override;
  /** Get the log-PDF of the FlippedCopula distribution */
  using DistributionImplementation::computeLogPDF;
  Scalar computeLogPDF(const Point & point) const override;
  /** Get the DDF of the FlippedCopula distribution */
  using DistributionImplementation::computeDDF;
  Point computeDDF(const Point & point) const override;

  /* Distribution functions */
  /** Get the CDF of the FlippedCopula distribution */
  using DistributionImplementation::computeCDF;
  Scalar computeCDF(const Point & point) const override;
  /** Get the survival function of the FlippedCopula distribution */
  using DistributionImplementation::computeSurvivalFunction;
  Scalar computeSurvivalFunction(const Point & point) const override;
  /** Get the probability content of an interval */
  Scalar computeProbability(const Interval & interval) const override;

  /* Marginals */
  /** Get the distribution of the marginal distribution corresponding to indices dimensions */
  using DistributionImplementation::getMarginal;
  Distribution getMarginal(const Indices & indices) const override;

  /* Parameters: forwarded to the base copula, preserving the flip set */
  /** Parameters value and description accessor */
  PointWithDescriptionCollection getParametersCollection() const override;
  /** Parameters value accessor */
  Point getParameter() const override;
  /** Parameters value accessor */
  void setParameter(const Point & parameters) override;
  /** Parameters description accessor */
  Description getParameterDescription() const override;

  /* Dependence and type predicates */
  /** Get the Kendall concordance of the distribution */
  CorrelationMatrix getKendallTau() const override;
  /** Get the Spearman correlation of the distribution */
  CorrelationMatrix getSpearmanCorrelation() const override;
  /** Get the shape matrix of the distribution, ie the correlation matrix
      of its copula if it is elliptical */
  CorrelationMatrix getShapeMatrix() const override;
  /** Compute the entropy of the distribution */
  Scalar computeEntropy() const override;
  /** Check if the distribution is elliptical */
  Bool isElliptical() const override;
  /** Check if the distribution is continuous */
  Bool isContinuous() const override;
  /** Check if the distribution is discrete */
  Bool isDiscrete() const override;
  /** Tell if the distribution is integer valued */
  Bool isIntegral() const override;
  /** Check if the distribution has an independent copula */
  Bool hasIndependentCopula() const override;
  /** Check if the distribution has an elliptical copula */
  Bool hasEllipticalCopula() const override;

  /** Get the isoprobabilist transformation */
  IsoProbabilisticTransformation getIsoProbabilisticTransformation() const override;
  /** Get the inverse isoprobabilist transformation */
  InverseIsoProbabilisticTransformation getInverseIsoProbabilisticTransformation() const override;
  /** Get the standard distribution */
  Distribution getStandardDistribution() const override;

  /* Class-specific accessors */
  /** Base copula accessor */
  void setBaseCopula(const Distribution & copula);
  Distribution getBaseCopula() const;
  /** Flipped indices accessor */
  void setFlippedIndices(const Indices & flippedIndices);
  Indices getFlippedIndices() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;
  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

protected:

  /** Compute the covariance of the distribution */
  void computeCovariance() const override;

private:

  /** Update the equivalent elliptical copula cache */
  void updateEquivalentEllipticalCopula();

  /** The wrapped copula */
  Distribution copula_;
  /** The sorted indices of the flipped coordinates */
  Indices flippedIndices_;
  /** Equivalent elliptical copula when the base is a supported family */
  Distribution equivalentEllipticalCopula_;
  /** Flag telling whether the equivalent elliptical copula is available */
  Bool hasEquivalentEllipticalCopula_ = false;
}; /* class FlippedCopula */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_FLIPPEDCOPULA_HXX */
