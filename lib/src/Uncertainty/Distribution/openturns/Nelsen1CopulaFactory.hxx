//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen1Copula distribution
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
#ifndef OPENTURNS_NELSEN1COPULAFACORY_HXX
#define OPENTURNS_NELSEN1COPULAFACORY_HXX

#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/Nelsen1Copula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Nelsen1CopulaFactory
 *
 * Factory of the Nelsen1Copula distribution, family (4.2.2) of Table 4.1
 * in Nelsen, "An Introduction to Copulas", 2nd ed. The fitting cascade is
 * the one implemented by the ArchimedeanCopulaFactory base class: Kendall's
 * tau, then Spearman's rho, then the maximum log-likelihood.
 */
class OT_API Nelsen1CopulaFactory : public ArchimedeanCopulaFactory
{
  CLASSNAME
public:
  /** Default constructor */
  Nelsen1CopulaFactory();

  /** Virtual constructor */
  Nelsen1CopulaFactory *clone() const override;

  /* Here is the interface that all derived class must implement */
  using ArchimedeanCopulaFactory::build;

  /** Build a distribution from a sample */
  Distribution build(const Sample &sample) const override;

  /** Build a distribution from the parameter values */
  Distribution build(const Point &parameters) const override;

  /** Build a distribution with the default parameter */
  Distribution build() const override;

  /** Build a Nelsen1Copula from a sample */
  Nelsen1Copula buildAsNelsen1Copula(const Sample &sample) const;

  /** Build a Nelsen1Copula from the parameter values */
  Nelsen1Copula buildAsNelsen1Copula(const Point &parameters) const;

  /** Build a Nelsen1Copula with the default parameter */
  Nelsen1Copula buildAsNelsen1Copula() const;

  /** Bounds of the parameter, used by the maximum likelihood stage */
  Point getThetaBounds() const override;

  /** Kendall's tau of the copula whose parameter is theta */
  Point KendallTauFromParameter(const Point &theta) const override;

  /** Invert Kendall's tau in closed form */
  Scalar thetaFromKendallTau(const Scalar tau) const override;

  /** Spearman's rho of the copula whose parameter is theta */
  Point SpearmanCorrelationFromParameter(const Point &theta) const override;

  /** Mean log-likelihood of the sample under the copula of parameter theta */
  Point MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const override;

}; /* class Nelsen1CopulaFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NELSEN1COPULAFACORY_HXX */