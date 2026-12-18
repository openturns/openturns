//                                               -*- C++ -*-
/**
 *  @brief Shared rank calculation for uniform-weight empirical inverses
 *
 *  This private header is shared by the Monte Carlo, batch and
 *  inverse-probability quantile estimators.  They all select an order
 *  statistic from a uniformly weighted sample, so the rank calculation is
 *  defined once.  It is inline because the header is included by several
 *  translation units, and the include guard keeps a single definition in
 *  unity builds.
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
#ifndef OPENTURNS_QUANTILERANK_HXX
#define OPENTURNS_QUANTILERANK_HXX

#include <cmath>

#include "openturns/OTtypes.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace QuantileRank
{

/**
 * Zero-based rank of the uniform-weight empirical inverse at level alpha.
 *
 * For n ordered observations the empirical CDF at the k-th value (zero
 * based) is (k + 1) / n.  The empirical inverse is the first order
 * statistic whose empirical CDF reaches alpha, so its rank is
 * ceil(n * alpha) - 1.  The product n * alpha and the subtraction of one
 * round independently, and the ceiling can then select a rank whose
 * boundary is actually below alpha: with n = 3 and
 * alpha = nextafter(1 / 3, 1), 3 * alpha rounds to 1 and the formula
 * selects rank 0 although 1 / 3 is below alpha.
 *
 * The initial estimate is therefore checked against its two neighbouring
 * boundaries, compared as double values.  Comparing against the rounded
 * boundary rather than its exact rational value keeps alpha = 0.9 on the
 * lower rank for n = 10, while nextafter(1 / 3, 1) still moves to the
 * next rank.  An alpha equal to a boundary keeps the lower rank.
 */
inline UnsignedInteger UniformEmpiricalRank(const UnsignedInteger size, const Scalar alpha)
{
  if (size == 0)
    return 0;
  UnsignedInteger rank = 0;
  const Scalar scaledAlpha = 1.0 * size * alpha;
  if (scaledAlpha > 0.0)
  {
    const Scalar ceiling = std::ceil(scaledAlpha);
    rank = (ceiling >= 1.0 * size)
           ? size - 1
           : static_cast<UnsignedInteger>(ceiling) - 1;
  }
  // Move up while the upper boundary of the current rank is below alpha:
  // (rank + 1) / n < alpha.
  while ((rank + 1 < size)
         && ((1.0 * (rank + 1)) / (1.0 * size) < alpha))
    ++rank;
  // Move down while the lower boundary of the current rank already
  // reaches alpha: rank / n >= alpha.
  while ((rank > 0)
         && ((1.0 * rank) / (1.0 * size) >= alpha))
    --rank;
  return rank;
}

} // namespace QuantileRank

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_QUANTILERANK_HXX */
