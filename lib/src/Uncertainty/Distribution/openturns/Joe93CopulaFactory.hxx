//                                               -*- C++ -*-
/**
 *  @brief Factory for Joe93Copula distribution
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
#ifndef OPENTURNS_JOE93COPULAFACORY_HXX
#define OPENTURNS_JOE93COPULAFACORY_HXX

#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/Joe93Copula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Joe93CopulaFactory
 *
 * Factory of the Joe93Copula distribution, family (4.2.6) of Table 4.1
 * in Nelsen, "An Introduction to Copulas", 2nd ed. The fitting cascade is
 * the one implemented by the ArchimedeanCopulaFactory base class: Kendall's
 * tau, then Spearman's rho, then the maximum log-likelihood.
 */
class OT_API Joe93CopulaFactory : public ArchimedeanCopulaFactory
{
  CLASSNAME
public:
  /** Default constructor */
  Joe93CopulaFactory();

  /** Virtual constructor */
  Joe93CopulaFactory *clone() const override;

  /* Here is the interface that all derived class must implement */
  using ArchimedeanCopulaFactory::build;

  /** Build a distribution from a sample */
  Distribution build(const Sample &sample) const override;

  /** Build a distribution from the parameter values */
  Distribution build(const Point &parameters) const override;

  /** Build a distribution with the default parameter */
  Distribution build() const override;

  /** Build a Joe93Copula from a sample */
  Joe93Copula buildAsJoe93Copula(const Sample &sample) const;

  /** Build a Joe93Copula from the parameter values */
  Joe93Copula buildAsJoe93Copula(const Point &parameters) const;

  /** Build a Joe93Copula with the default parameter */
  Joe93Copula buildAsJoe93Copula() const;

  /** Bounds of the parameter, used by the maximum likelihood stage */
  Point getThetaBounds() const override;

  /** Kendall's tau of the copula whose parameter is theta */
  Point KendallTauFromParameter(const Point &theta) const override;

  /** Spearman's rho of the copula whose parameter is theta */
  Point SpearmanCorrelationFromParameter(const Point &theta) const override;

  /** Mean log-likelihood of the sample under the copula of parameter theta */
  Point MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const override;

}; /* class Joe93CopulaFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_JOE93COPULAFACORY_HXX */