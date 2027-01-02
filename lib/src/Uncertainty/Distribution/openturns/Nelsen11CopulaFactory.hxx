//                                               -*- C++ -*-
/**
 *  @brief Factory for Nelsen11Copula distribution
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
#ifndef OPENTURNS_NELSEN11COPULAFACORY_HXX
#define OPENTURNS_NELSEN11COPULAFACORY_HXX

#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/Nelsen11Copula.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class Nelsen11CopulaFactory
 *
 * Factory of the Nelsen11Copula distribution, family (4.2.18) of Table 4.1
 * in Nelsen, "An Introduction to Copulas", 2nd ed. The fitting cascade is
 * the one implemented by the ArchimedeanCopulaFactory base class: Kendall's
 * tau, then Spearman's rho, then the maximum log-likelihood.
 */
class OT_API Nelsen11CopulaFactory : public ArchimedeanCopulaFactory
{
  CLASSNAME
public:
  /** Default constructor */
  Nelsen11CopulaFactory();

  /** Virtual constructor */
  Nelsen11CopulaFactory *clone() const override;

  /* Here is the interface that all derived class must implement */
  using ArchimedeanCopulaFactory::build;

  /** Build a distribution from a sample */
  Distribution build(const Sample &sample) const override;

  /** Build a distribution from the parameter values */
  Distribution build(const Point &parameters) const override;

  /** Build a distribution with the default parameter */
  Distribution build() const override;

  /** Build a Nelsen11Copula from a sample */
  Nelsen11Copula buildAsNelsen11Copula(const Sample &sample) const;

  /** Build a Nelsen11Copula from the parameter values */
  Nelsen11Copula buildAsNelsen11Copula(const Point &parameters) const;

  /** Build a Nelsen11Copula with the default parameter */
  Nelsen11Copula buildAsNelsen11Copula() const;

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

}; /* class Nelsen11CopulaFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_NELSEN11COPULAFACORY_HXX */