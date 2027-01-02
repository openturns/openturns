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
#include <cmath>

#include "openturns/OrderStatisticsMarginalDistribution.hxx"
#include "openturns/ParametricFunction.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(OrderStatisticsMarginalDistribution)

static const Factory<OrderStatisticsMarginalDistribution> Factory_OrderStatisticsMarginalDistribution;

/* Default constructor */
OrderStatisticsMarginalDistribution::OrderStatisticsMarginalDistribution()
  : MarginalDistribution()
{
  setName("OrderStatisticsMarginalDistribution");
}

/* Parameters constructor */
OrderStatisticsMarginalDistribution::OrderStatisticsMarginalDistribution(const Distribution & distribution,
    const Indices & indices)
  : MarginalDistribution(distribution, indices)
{
  setName("OrderStatisticsMarginalDistribution");
}

/* Virtual constructor */
OrderStatisticsMarginalDistribution * OrderStatisticsMarginalDistribution::clone() const
{
  return new OrderStatisticsMarginalDistribution(*this);
}

/* String converter */
String OrderStatisticsMarginalDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << OrderStatisticsMarginalDistribution::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " distribution=" << distribution_
      << " indices=" << indices_;
  return oss;
}

String OrderStatisticsMarginalDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "(distribution=" << distribution_.__str__()
      << ", indices=" << indices_ << ")";
  return oss;
}

/* Get the PDF of the distribution */
Scalar OrderStatisticsMarginalDistribution::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dimension << ", got dimension=" << point.getDimension();
  const UnsignedInteger distributionDimension = distribution_.getDimension();
  // A selection of every coordinate is a mere reordering, which the generic
  // implementation handles exactly, and so does a discrete distribution whose
  // support is summed up instead of integrated
  if ((distributionDimension == dimension) || (!usePDF_) || (!isContinuous()))
    return MarginalDistribution::computePDF(point);
  // The density is the integral of the joint density over the removed
  // coordinates. The joint density of order statistics is zero as soon as a
  // coordinate is below another one of smaller index, so a removed coordinate
  // is confined between the kept coordinates surrounding it: integrating it
  // over its whole range samples points which all violate the ordering when
  // the kept coordinates are close to each other, and the numerically
  // estimated integral then collapses to zero. Restricting each removed
  // coordinate to the box delimited by the kept coordinates around it removes
  // these points. The box is not the ordered region itself, which couples the
  // removed coordinates together, but the joint density is zero outside of the
  // ordered region and the integral over the box is the required one.
  const Indices complement(indices_.complement(distributionDimension));
  const Interval marginalInterval(distribution_.getRange().getMarginal(complement));
  Point lowerBound(marginalInterval.getLowerBound());
  Point upperBound(marginalInterval.getUpperBound());
  Interval::BoolCollection finiteLowerBound(marginalInterval.getFiniteLowerBound());
  Interval::BoolCollection finiteUpperBound(marginalInterval.getFiniteUpperBound());
  for (UnsignedInteger k = 0; k < complement.getSize(); ++k)
  {
    const UnsignedInteger removedIndex = complement[k];
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      const UnsignedInteger keptIndex = indices_[i];
      if (keptIndex < removedIndex)
      {
        lowerBound[k] = std::max(lowerBound[k], point[i]);
        finiteLowerBound[k] = true;
      }
      else
      {
        upperBound[k] = std::min(upperBound[k], point[i]);
        finiteUpperBound[k] = true;
      }
    }
    // The kept coordinates are not themselves ordered: the ordering region is
    // empty and the kept point has a zero joint density
    if (finiteLowerBound[k] && finiteUpperBound[k] && (lowerBound[k] > upperBound[k])) return 0.0;
  }
  const ParametricFunction kernel(distribution_.getPDF(), indices_, point);
  return integrationAlgorithm_.integrate(kernel, Interval(lowerBound, upperBound, finiteLowerBound, finiteUpperBound))[0];
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution OrderStatisticsMarginalDistribution::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  // The selected coordinates are selected in the parent distribution through
  // the composition of the two index sets: returning the plain marginal of the
  // parent would lose the ordered integration of the removed coordinates
  const UnsignedInteger outputDimension = indices.getSize();
  // Selecting all the coordinates in their current order is the identity:
  // return a clone so that the description, the integration algorithm and the
  // subclass are preserved.
  Bool isIdentity = (outputDimension == dimension);
  for (UnsignedInteger i = 0; isIdentity && (i < dimension); ++i)
    isIdentity = (indices[i] == i);
  if (isIdentity) return clone();
  Indices composedIndices(outputDimension);
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
    composedIndices[i] = indices_[indices[i]];
  OrderStatisticsMarginalDistribution marginal(distribution_, composedIndices);
  marginal.setIntegrationAlgorithm(getIntegrationAlgorithm());
  return marginal.clone();
}

END_NAMESPACE_OPENTURNS
