//                                               -*- C++ -*-
/**
 *  @brief Factory for ClaytonCopula distribution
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
#ifndef OPENTURNS_CLAYTONCOPULAFACTORY_HXX
#define OPENTURNS_CLAYTONCOPULAFACTORY_HXX

#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/ClaytonCopula.hxx"
#include "openturns/OTprivate.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class ClaytonCopulaFactory
 */
class OT_API ClaytonCopulaFactory : public ArchimedeanCopulaFactory
{
  CLASSNAME
public:
  /** Default constructor */
  ClaytonCopulaFactory();

  /** Virtual constructor */
  ClaytonCopulaFactory *clone() const override;

  /* Hooks of the ArchimedeanCopulaFactory base */
  Point getThetaBounds() const override;
  Scalar thetaFromKendallTau(const Scalar tau) const override;
  Point KendallTauFromParameter(const Point &theta) const override;
  Point SpearmanCorrelationFromParameter(const Point &theta) const override;
  Point MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const override;

  /* Here is the interface that all derived class must implement */
  using DistributionFactoryImplementation::build;

  Distribution build(const Point &parameters) const override;
  Distribution build() const override;
  ClaytonCopula buildAsClaytonCopula(const Sample &sample) const;
  ClaytonCopula buildAsClaytonCopula(const Point &parameters) const;
  ClaytonCopula buildAsClaytonCopula() const;

}; /* class ClaytonCopulaFactory */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_CLAYTONCOPULAFACTORY_HXX */
