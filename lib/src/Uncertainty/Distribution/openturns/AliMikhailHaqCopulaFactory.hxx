//                                               -*- C++ -*-
/**
 *  @brief Factory for AliMikhailHaqCopula distribution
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
#ifndef OPENTURNS_ALIMIKHAILHAQCOPULAFACTORY_HXX
#define OPENTURNS_ALIMIKHAILHAQCOPULAFACTORY_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/ArchimedeanCopulaFactory.hxx"
#include "openturns/AliMikhailHaqCopula.hxx"

BEGIN_NAMESPACE_OPENTURNS



/**
 * @class AliMikhailHaqCopulaFactory
 */
class OT_API AliMikhailHaqCopulaFactory
  : public ArchimedeanCopulaFactory
{
  CLASSNAME
public:

  /** Default constructor */
  AliMikhailHaqCopulaFactory();

  /** Virtual constructor */
  AliMikhailHaqCopulaFactory * clone() const override;

  /* Hooks of the ArchimedeanCopulaFactory base */
  Point getThetaBounds() const override;
  Point KendallTauFromParameter(const Point &theta) const override;
  Point SpearmanCorrelationFromParameter(const Point &theta) const override;
  Point MeanLogLikelihoodFromParameter(const Point &theta, const Sample &sample) const override;

  /* Here is the interface that all derived class must implement */
  using DistributionFactoryImplementation::build;

  Distribution build(const Point & parameters) const override;
  Distribution build() const override;
  AliMikhailHaqCopula buildAsAliMikhailHaqCopula(const Sample & sample) const;
  AliMikhailHaqCopula buildAsAliMikhailHaqCopula(const Point & parameters) const;
  AliMikhailHaqCopula buildAsAliMikhailHaqCopula() const;

private:
  // Compute Kendall's tau from AliMikhailHaq copula's parameter
  Scalar KendallTauFromParameter(const Scalar theta) const;

}; /* class AliMikhailHaqCopulaFactory */


END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_ALIMIKHAILHAQCOPULAFACTORY_HXX */
