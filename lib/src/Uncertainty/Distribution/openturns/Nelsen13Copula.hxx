//                                               -*- C++ -*-
/**
 *  @brief The Nelsen13Copula distribution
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
#ifndef OPENTURNS_NELSEN13COPULA_HXX
#define OPENTURNS_NELSEN13COPULA_HXX

#include "openturns/ArchimedeanCopula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Nelsen13Copula
 *
 * Family (4.2.20) of Table 4.1 in Nelsen, R.B., "An Introduction to
 * Copulas", 2nd ed., Springer, 2006: an unnamed one-parameter family
 * of Archimedean copulas with generator phi(t)=exp(t^{-theta})-e, theta in
 * ]0, +infinity[, copula C_theta(u,v)=[log(exp(u^{-theta})+exp(v^{-theta})
 * -e)]^{-1/theta}. Limiting cases: theta->0+ gives Pi and theta->+infinity
 * gives M. The generator is strict, so the law is absolutely continuous;
 * the upper tail dependence index is lambda_U=0 and the lower one is
 * lambda_L=1. The PDF, DDF and generator are evaluated with scaled
 * logarithmic terms so that generator overflow does not truncate the
 * density.
 */
class OT_API Nelsen13Copula : public ArchimedeanCopula
{
  CLASSNAME
public:
  /** Default constructor */
  Nelsen13Copula();

  /** Parameters constructor */
  explicit Nelsen13Copula(const Scalar theta);

  /** Comparison operator */
  using ArchimedeanCopula::operator==;
  Bool operator==(const Nelsen13Copula &other) const;

protected:
  Bool equals(const DistributionImplementation &other) const override;

public:
  /** String converter */
  String __repr__() const override;
  String __str__(const String &offset = "") const override;

  /** Virtual constructor */
  Nelsen13Copula *clone() const override;

  /** Get the quantile of the distribution */
  using ArchimedeanCopula::computeQuantile;
  Point computeQuantile(const Scalar prob, const Bool tail = false) const override;

  /** Get the DDF of the distribution */
  using ArchimedeanCopula::computeDDF;
  Point computeDDF(const Point &point) const override;

  /** Compute the PDF of the distribution */
  using ArchimedeanCopula::computePDF;
  Scalar computePDF(const Point &point) const override;

  /** Get the CDF of the distribution */
  using ArchimedeanCopula::computeCDF;
  Scalar computeCDF(const Point &point) const override;

  /** Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using ArchimedeanCopula::computeConditionalCDF;
  Scalar computeConditionalCDF(const Scalar xj, const Point &xcond) const override;

  /** Compute the archimedean generator of the archimedean copula, i.e.
   * phi(t)=exp(t^(-theta))-e
   */
  Scalar computeArchimedeanGenerator(const Scalar t) const override;

  /** Compute the inverse of the archimedean generator
   *
   * psi(s)=[log(s+e)]^(-1/theta)
   */
  Scalar computeInverseArchimedeanGenerator(const Scalar t) const override;

  /** Compute the derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorDerivative(const Scalar t) const override;

  /** Compute the second derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorSecondDerivative(const Scalar t) const override;

  /** Compute the upper tail dependence matrix */
  CorrelationMatrix computeUpperTailDependenceMatrix() const override;

  /** Compute the lower tail dependence matrix */
  CorrelationMatrix computeLowerTailDependenceMatrix() const override;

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

}; /* class Nelsen13Copula */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NELSEN13COPULA_HXX */