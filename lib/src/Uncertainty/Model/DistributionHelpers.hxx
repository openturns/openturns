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
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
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

/* Left limit F(x-) of the CDF of a scalar distribution at a finite x */
inline Scalar ComputeCDFLeftLimit(const Distribution & distribution, const Scalar x)
{
  if (distribution.isContinuous()) return distribution.computeCDF(x);
  if (distribution.isDiscrete())
  {
    // Evaluating the CDF below x avoids subtracting a mass that the CDF does
    // not include: some distributions identify x with an atom through their
    // support tolerance while their CDF still evaluates the left point value.
    return distribution.computeCDF(GetLeftPoint(distribution, x));
  }
  // A mixed distribution has a density and possibly atoms, and no way to
  // separate the density from the mass at x. Evaluate the CDF just below the
  // atom: the discrete part gives its exact left limit, and the continuous
  // part is moved by at most 2 support epsilons.
  return distribution.computeCDF(GetLeftPoint(distribution, x));
}

}

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_DISTRIBUTIONHELPERS_HXX */
