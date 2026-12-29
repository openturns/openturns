//                                               -*- C++ -*-
/**
 *  @brief The Joe93Copula distribution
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
#ifndef OPENTURNS_JOE93COPULA_HXX
#define OPENTURNS_JOE93COPULA_HXX

#include "openturns/ArchimedeanCopula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Joe93Copula
 *
 * Family (4.2.6) of Table 4.1 in Nelsen, R.B., "An Introduction to
 * Copulas", 2nd ed., Springer, 2006: the Archimedean Joe copula
 * (Joe 1993), with additive generator phi(t) = -log(1-(1-t)^theta),
 * theta in [1, +inf), copula C_theta(u,v) = 1-[ (1-u)^theta +
 * (1-v)^theta - ((1-u)(1-v))^theta ]^{1/theta}.  Limiting cases:
 * theta=1 gives the product copula P, theta -> +inf gives M.
 */
class OT_API Joe93Copula
  : public ArchimedeanCopula
{
  CLASSNAME
public:
  /** Default constructor */
  Joe93Copula();

  /** Parameters constructor */
  explicit Joe93Copula(const Scalar theta);

  /** Comparison operator */
  using ArchimedeanCopula::operator==;
  Bool operator==(const Joe93Copula &other) const;

protected:
  Bool equals(const DistributionImplementation &other) const override;

public:
  /** String converter */
  String __repr__() const override;
  String __str__(const String &offset = "") const override;

  /** Virtual constructor */
  Joe93Copula *clone() const override;

  /** Get the DDF of the distribution */
  using ArchimedeanCopula::computeDDF;
  Point computeDDF(const Point &point) const override;

  /** Get the PDF of the distribution */
  using ArchimedeanCopula::computePDF;
  Scalar computePDF(const Point &point) const override;

  /** Get the CDF of the distribution */
  using ArchimedeanCopula::computeCDF;
  Scalar computeCDF(const Point &point) const override;

  /** Get the quantile of the distribution */
  using ArchimedeanCopula::computeQuantile;
  Point computeQuantile(const Scalar prob, const Bool tail = false) const override;

  /** Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
  using ArchimedeanCopula::computeConditionalCDF;
  Scalar computeConditionalCDF(const Scalar xj, const Point &xcond) const override;

  /** Compute the archimedean generator of the archimedean copula, i.e.
   * phi(t) = -log(1-(1-t)^theta)
   */
  Scalar computeArchimedeanGenerator(const Scalar t) const override;

  /** Compute the inverse of the archimedean generator */
  Scalar computeInverseArchimedeanGenerator(const Scalar t) const override;

  /** Compute the derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorDerivative(const Scalar t) const override;

  /** Compute the second derivative of the archimedean generator */
  Scalar computeArchimedeanGeneratorSecondDerivative(const Scalar t) const override;

  /** Dependence coefficients */
  CorrelationMatrix computeUpperTailDependenceMatrix() const override;
  CorrelationMatrix computeLowerTailDependenceMatrix() const override;

  /** Tell if the distribution has independent copula */
  Bool hasIndependentCopula() const override;

  /* Interface specific to Joe93Copula */

  /** Parameters value accessors */
  void setParameter(const Point &parameter) override;
  Point getParameter() const override;

  /** Parameters description accessor */
  Description getParameterDescription() const override;

  /** Theta accessor */
  void setTheta(const Scalar theta);
  Scalar getTheta() const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate &adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate &adv) override;

protected:
private:
  /** The parameter of the Joe93Copula distribution */
  Scalar theta_;

}; /* class Joe93Copula */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_JOE93COPULA_HXX */