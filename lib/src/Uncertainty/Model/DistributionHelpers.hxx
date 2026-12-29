//                                               -*- C++ -*-
/**
 *  @brief Shared helpers for the probability content of a closed interval
 *
 *  This private header is shared by DistributionImplementation and
 *  JointDistribution. Both need the left limit F(x-) of a scalar CDF to
 *  include the atom at the lower bound of a closed interval, so the
 *  computation is defined once. The helpers are inline because the header is
 *  included by several translation units, and the include guard keeps a single
 *  definition in unity builds.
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
#ifndef OPENTURNS_DISTRIBUTIONHELPERS_HXX
#define OPENTURNS_DISTRIBUTIONHELPERS_HXX

#include <algorithm>
#include <cmath>
#include "openturns/OTtypes.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace DistributionHelpers
{

/* Value used to leave the atom identified with a point. The distributions
   identify a support value with any point closer than their support epsilon,
   so a single nextafter is not enough: a point just below 0 is still read as 0
   by a Bernoulli. Subtract twice the tolerance before taking the previous
   representable value, so that the shift is effective down to zero and, for
   large values, the nextafter step is the effective one. */
inline Scalar GetSupportEpsilon(const Distribution & distribution)
{
  // getSupportEpsilon() is restricted to discrete distributions. A mixed
  // distribution captures the same ResourceMap value at construction time.
  return distribution.isDiscrete()
         ? distribution.getImplementation()->getSupportEpsilon()
         : ResourceMap::GetAsScalar("Distribution-SupportEpsilon");
}

/* Largest point strictly below x, in the sense of the support tolerance */
inline Scalar GetLeftPoint(const Distribution & distribution, const Scalar x)
{
  return std::nextafter(x - 2.0 * GetSupportEpsilon(distribution), -SpecFunc::Infinity);
}

/* Point at which to evaluate the CDF to get its left limit F(x-). For a
   discrete distribution, move below x only when the support check identifies
   x with an atom: if x is not on the support, the CDF is already left
   continuous at x and a fixed shift could cross an atom below x (for
   example 1 + 1.5 * eps for a Poisson distribution). */
inline Scalar GetLeftLimitPoint(const Distribution & distribution, const Scalar x)
{
  if (distribution.isContinuous()) return x;
  if (distribution.isDiscrete() && !(distribution.computePDF(x) > 0.0)) return x;
  return GetLeftPoint(distribution, x);
}

/* Left limit F(x-) of the CDF of a scalar distribution at a finite x, used to
   include the atom at the closed lower bound of a rectangular probability
   following the copula representation:
     R. B. Nelsen, "An Introduction to Copulas", 2nd edition, Springer Series
     in Statistics, Springer, New York, 2006, DOI: 10.1007/0-387-28678-0.
   The support-tolerance shifts below are implementation-specific numerical
   rules for locating that left limit.  A mixture of continuous and atomic
   components cannot be moved below x by a fixed support shift: the shift would
   discard the continuous mass lying between x and the atom identified with x.
   Decompose such a mixture and sum the weighted left limits of its components
   instead. */
inline Scalar ComputeCDFLeftLimit(const Distribution & distribution, const Scalar x)
{
  if (!distribution.isContinuous() && !distribution.isDiscrete())
  {
    const Mixture * mixture = dynamic_cast<const Mixture *>(distribution.getImplementation().get());
    if (mixture)
    {
      const Mixture::DistributionCollection collection(mixture->getDistributionCollection());
      const Point weights(mixture->getWeights());
      Scalar cdfLeft = 0.0;
      for (UnsignedInteger i = 0; i < collection.getSize(); ++i)
        if (weights[i] > 0.0)
          cdfLeft += weights[i] * ComputeCDFLeftLimit(collection[i], x);
      return SpecFunc::Clip01(cdfLeft);
    }
    const JointDistribution * joint = dynamic_cast<const JointDistribution *>(distribution.getImplementation().get());
    if (joint && (joint->getDimension() == 1) && joint->hasIndependentCopula() && joint->getCore().isCopula())
    {
      const JointDistribution::DistributionCollection collection(joint->getDistributionCollection());
      if (collection.getSize() == 1)
        return ComputeCDFLeftLimit(collection[0], x);
    }
  }
  return distribution.computeCDF(GetLeftLimitPoint(distribution, x));
}

}

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_DISTRIBUTIONHELPERS_HXX */
