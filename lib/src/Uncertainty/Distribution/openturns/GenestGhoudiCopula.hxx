//                                               -*- C++ -*-
/**
 *  @brief The GenestGhoudiCopula distribution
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
#ifndef OPENTURNS_GENESTGHOUDICOPULA_HXX
#define OPENTURNS_GENESTGHOUDICOPULA_HXX

#include "openturns/ArchimedeanCopula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class GenestGhoudiCopula
 *
 * Family (4.2.15) of Table 4.1 in Nelsen, R.B., "An Introduction to
 * Copulas", 2nd ed., Springer, 2006: an unnamed one-parameter family
 * of Archimedean copulas with generator phi(t)=(1-t^{1/theta})^theta,
 * theta in [1, +infinity[, copula C_theta(u,v)={max(1-[(1-u^{1/theta})^theta+
 * (1-v^{1/theta})^theta]^{1/theta},0)}^theta. Limiting cases: theta=1 gives W
 * and theta->+infinity gives M. The copula is absolutely continuous for
 * theta>1; at theta=1 it reduces to W with a singular component on the clip
 * curve (1-u^{1/theta})^theta+(1-v^{1/theta})^theta=1. The upper tail
 * dependence index is 2-2^{1/theta} and the lower one is 0.
 */
class OT_API GenestGhoudiCopula : public ArchimedeanCopula
{
  CLASSNAME
public:
  /** Default constructor */
  GenestGhoudiCopula();

  /** Parameters constructor */
  explicit GenestGhoudiCopula(const Scalar theta);

  /** Comparison operator */
  using ArchimedeanCopula::operator==;
  Bool operator==(const GenestGhoudiCopula &other) const;

protected:
  Bool equals(const DistributionImplementation &other) const override;

public:
  /** String converter */
  String __repr__() const override;
  String __str__(const String &offset = "") const override;

  /** Virtual constructor */
  GenestGhoudiCopula *clone() const override;

  /** Get the quantile of the distribution */
  using ArchimedeanCopula::computeQuantile;
  Point computeQuantile(const Scalar prob, const Bool tail = false) const override;

  /** Get the DDF of the distribution */
  using ArchimedeanCopula::computeDDF;
  Point computeDDF(const Point &point) const override;

  /** Get the PDF of the distribution */
  using ArchimedeanCopula::computePDF;
  Scalar computePDF(const Point &point) const override;

  /** Get the CDF of the distribution */
  using ArchimedeanCopula::computeCDF;
  Scalar computeCDF(const Point &point) const override;

  /** Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using ArchimedeanCopula::computeConditionalCDF;
  Scalar computeConditionalCDF(const Scalar xj, const Point &xcond) const override;

  /** Compute the archimedean generator of the archimedean copula, i.e.
   * phi(t)=(1-t^{1/theta})^theta
   */
  Scalar computeArchimedeanGenerator(const Scalar t) const override;

  /** Compute the inverse of the archimedean generator */
  Scalar computeInverseArchimedeanGenerator(const Scalar t) const override;

  /** Compute the derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorDerivative(const Scalar t) const override;

  /** Compute the second derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorSecondDerivative(const Scalar t) const override;

  /** Compute the upper tail dependence matrix */
  CorrelationMatrix computeUpperTailDependenceMatrix() const override;

  /** Compute the lower tail dependence matrix */
  CorrelationMatrix computeLowerTailDependenceMatrix() const override;

  /** Get the Kendall concordance of the distribution */
  CorrelationMatrix getKendallTau() const override;

  /** Tell if the distribution has independent copula */
  Bool hasIndependentCopula() const override;

  /** Tell if the distribution is continuous */
  Bool isContinuous() const override;

  /** Parameters value accessors */
  void setParameter(const Point &parameter) override;
  Point getParameter() const override;
  Description getParameterDescription() const override;

  /** Theta accessor */
  void setTheta(const Scalar theta);
  Scalar getTheta() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate &adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate &adv) override;

private:
  /** Compute the third derivative of the archimedean generator, needed by
   * computeDDF only
   */
  Scalar computeArchimedeanGeneratorThirdDerivative(const Scalar t) const;

  /** The parameter theta */
  Scalar theta_;

}; /* class GenestGhoudiCopula */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_GENESTGHOUDICOPULA_HXX */