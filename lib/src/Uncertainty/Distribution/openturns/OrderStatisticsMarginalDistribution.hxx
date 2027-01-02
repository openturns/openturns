//                                               -*- C++ -*-
/**
 *  @brief The class that implements the marginal distribution of a subset of order statistics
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
#ifndef OPENTURNS_ORDERSTATISTICSMARGINALDISTRIBUTION_HXX
#define OPENTURNS_ORDERSTATISTICSMARGINALDISTRIBUTION_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/MarginalDistribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class OrderStatisticsMarginalDistribution
 *
 * The class describes the marginal distribution of a subset of the order
 * statistics of an underlying distribution. The remaining coordinates are
 * integrated out over the interval allowed by the ordering and by the kept
 * coordinates, so that the density is not identically zero when the kept
 * coordinates are close to each other.
 */
class OT_API OrderStatisticsMarginalDistribution
  : public MarginalDistribution
{
  CLASSNAME

public:

  /** Default constructor */
  OrderStatisticsMarginalDistribution();

  /** Parameters constructor */
  OrderStatisticsMarginalDistribution(const Distribution & distribution,
                                      const Indices & indices);

  /* Interface inherited from Distribution */

  /** Virtual constructor */
  OrderStatisticsMarginalDistribution * clone() const override;

  /** Compute the PDF of the distribution */
  using MarginalDistribution::computePDF;
  Scalar computePDF(const Point & point) const override;

  /** Get the distribution of the marginal distribution corresponding to indices dimensions */
  using MarginalDistribution::getMarginal;
  Distribution getMarginal(const Indices & indices) const override;

  /** String converter */
  String __repr__() const override;
  String __str__(const String & offset = "") const override;

}; /* class OrderStatisticsMarginalDistribution */


END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_ORDERSTATISTICSMARGINALDISTRIBUTION_HXX */
