//                                               -*- C++ -*-
/**
 *  @brief Private quadrature helpers for arithmetic distributions
 *
 *  This private header provides the coordinate transformations used by the
 *  arithmetic distributions when their integration variable has an
 *  unbounded support.  The stored numerical range is only a quantile
 *  placeholder in that case: the central scale is estimated from the
 *  distribution quartiles and the integration domain is extended well
 *  beyond the stored bounds.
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
#ifndef OPENTURNS_DISTRIBUTIONARITHMETICTOOLS_HXX
#define OPENTURNS_DISTRIBUTIONARITHMETICTOOLS_HXX

#include "openturns/Collection.hxx"
#include "openturns/DistributionImplementation.hxx"
#include "openturns/OTtypes.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace DistributionArithmeticTools
{

/** Change of variable mapping the real line onto an unbounded support. */
class UnboundedMapping
{
public:
  enum Mode
  {
    TWO_SIDED,
    LOWER_FINITE,
    UPPER_FINITE
  };

  UnboundedMapping()
    : mode_(TWO_SIDED)
    , origin_(0.0)
    , scale_(1.0)
  {
    // Nothing to do
  }

  UnboundedMapping(const Mode mode,
                   const Scalar origin,
                   const Scalar scale)
    : mode_(mode)
    , origin_(origin)
    , scale_(scale)
  {
    // Nothing to do
  }

  /** Evaluate the coordinate and the absolute value of its derivative. */
  Bool evaluate(const Scalar parameter,
                Scalar & coordinate,
                Scalar & jacobian) const
  {
    if (!(scale_ > 0.0) || !std::isfinite(scale_)) return false;
    if (mode_ == TWO_SIDED)
    {
      coordinate = origin_ + scale_ * std::sinh(parameter);
      jacobian = scale_ * std::cosh(parameter);
      return std::isfinite(coordinate) && std::isfinite(jacobian) && (jacobian > 0.0);
    }
    // Double-exponential map from (-inf, +inf) to [origin, +inf) or
    // (-inf, origin].  The derivative vanishes faster than any power at the
    // finite endpoint, which resolves integrable endpoint singularities.
    if (parameter < -700.0) return false;
    const Scalar expMinusParameter = std::exp(-parameter);
    const Scalar shifted = parameter - expMinusParameter;
    if (shifted < -745.0) return false;
    const Scalar offset = scale_ * std::exp(shifted);
    if (!(offset > 0.0) || !std::isfinite(offset)) return false;
    jacobian = offset * (1.0 + expMinusParameter);
    if (!(jacobian > 0.0) || !std::isfinite(jacobian)) return false;
    coordinate = (mode_ == LOWER_FINITE) ? origin_ + offset : origin_ - offset;
    return std::isfinite(coordinate);
  }

  Mode getMode() const
  {
    return mode_;
  }

  Scalar getOrigin() const
  {
    return origin_;
  }

  Scalar getScale() const
  {
    return scale_;
  }

private:
  Mode mode_;
  Scalar origin_;
  Scalar scale_;
}; // class UnboundedMapping

/** Exponentiate a logarithmic characteristic function. */
inline Complex characteristicFunctionFromLog(const Complex & logValue)
{
  if (!std::isfinite(logValue.real())) return Complex(0.0);
  const Scalar magnitude = std::exp(logValue.real());
  return Complex(magnitude * std::cos(logValue.imag()),
                 magnitude * std::sin(logValue.imag()));
}

namespace Internal
{
inline Bool tryQuantile(const DistributionImplementation & distribution,
                        const Scalar probability,
                        Scalar & value)
{
  try
  {
    value = distribution.computeScalarQuantile(probability);
    return std::isfinite(value);
  }
  catch (...)
  {
    return false;
  }
}

inline void appendBreakpoint(Collection<Scalar> & breakpoints,
                             const Scalar lower,
                             const Scalar upper,
                             const Scalar value)
{
  if (std::isfinite(value) && (value > lower) && (value < upper))
    breakpoints.add(value);
}

inline void sortAndUnique(Collection<Scalar> & values)
{
  std::sort(values.begin(), values.end());
  values.erase(std::unique(values.begin(), values.end()), values.end());
}
} // namespace Internal

/**
 * Build a transformed integration domain when the range of the distribution
 * has at least one unbounded side.  Return false when the stored range is
 * genuinely bounded and no transformation is needed.
 */
inline Bool buildUnboundedMapping(const DistributionImplementation & distribution,
                                  UnboundedMapping & mapping,
                                  Collection<Scalar> & breakpoints)
{
  const Interval range = distribution.getRange();
  const Bool finiteLower = range.getFiniteLowerBound()[0];
  const Bool finiteUpper = range.getFiniteUpperBound()[0];
  if (finiteLower && finiteUpper) return false;
  const Scalar lowerBound = range.getLowerBound()[0];
  const Scalar upperBound = range.getUpperBound()[0];
  const Scalar maximumReach = 0.25 * SpecFunc::MaxScalar;

  Scalar median = 0.0;
  Scalar lowerQuartile = 0.0;
  Scalar upperQuartile = 0.0;
  const Bool hasMedian = Internal::tryQuantile(distribution, 0.5, median);
  const Bool hasLowerQuartile = Internal::tryQuantile(distribution, 0.25, lowerQuartile);
  const Bool hasUpperQuartile = Internal::tryQuantile(distribution, 0.75, upperQuartile);

  breakpoints = Collection<Scalar>();
  if (!finiteLower && !finiteUpper)
  {
    // The two-sided transform is linear around the centre and exponential in
    // both tails.  A quartile-based scale keeps the bulk at order one in the
    // transformed variable even for heavy-tailed laws whose stored numerical
    // range is enormous.
    Scalar center = hasMedian ? median : 0.0;
    if (!hasMedian)
    {
      try
      {
        center = distribution.getPositionIndicator();
      }
      catch (...)
      {
        center = 0.5 * (lowerBound + upperBound);
      }
      if (!std::isfinite(center)) center = 0.0;
    }
    Scalar scale = 0.0;
    if (hasLowerQuartile && hasUpperQuartile && (upperQuartile > lowerQuartile))
      scale = upperQuartile - lowerQuartile;
    if (!(scale > 0.0) || !std::isfinite(scale))
    {
      try
      {
        scale = distribution.getDispersionIndicator();
      }
      catch (...)
      {
        scale = 0.0;
      }
    }
    if (!(scale > 0.0) || !std::isfinite(scale))
    {
      const Scalar span = upperBound - lowerBound;
      if ((span > 0.0) && std::isfinite(span)) scale = 0.125 * span;
      else scale = std::max(1.0, std::abs(center));
    }
    if (!(scale > 0.0) || !std::isfinite(scale)) scale = 1.0;
    mapping = UnboundedMapping(UnboundedMapping::TWO_SIDED, center, scale);

    Scalar reach = std::max(std::abs(lowerBound - center), std::abs(upperBound - center));
    if (!std::isfinite(reach) || !(reach > 0.0)) reach = scale;
    reach = std::min(maximumReach, std::max(reach, scale) * 100.0);
    Scalar parameterLimit = std::asinh(reach / scale);
    if (!std::isfinite(parameterLimit)) parameterLimit = 700.0;
    parameterLimit = std::min(700.0, std::max(8.0, parameterLimit));
    breakpoints.add(-parameterLimit);
    breakpoints.add(0.0);
    breakpoints.add(parameterLimit);
    const Scalar centralValues[] = {0.5, 1.0};
    for (UnsignedInteger i = 0; i < 2; ++i)
    {
      Internal::appendBreakpoint(breakpoints, -parameterLimit, parameterLimit, -centralValues[i]);
      Internal::appendBreakpoint(breakpoints, -parameterLimit, parameterLimit, centralValues[i]);
    }
    for (Scalar distance = 2.0; distance < parameterLimit; distance *= 2.0)
    {
      Internal::appendBreakpoint(breakpoints, -parameterLimit, parameterLimit, -distance);
      Internal::appendBreakpoint(breakpoints, -parameterLimit, parameterLimit, distance);
    }
    Internal::sortAndUnique(breakpoints);
    return true;
  }

  const Bool lowerIsFinite = finiteLower;
  const Scalar finiteEndpoint = lowerIsFinite ? lowerBound : upperBound;
  Scalar scale = 0.0;
  if (hasMedian)
  {
    const Scalar distance = lowerIsFinite ? (median - finiteEndpoint) : (finiteEndpoint - median);
    if ((distance > 0.0) && std::isfinite(distance)) scale = distance;
  }
  if (!(scale > 0.0) || !std::isfinite(scale))
  {
    if (hasUpperQuartile && lowerIsFinite)
    {
      const Scalar distance = upperQuartile - finiteEndpoint;
      if ((distance > 0.0) && std::isfinite(distance)) scale = distance;
    }
    if (hasLowerQuartile && !lowerIsFinite && !(scale > 0.0))
    {
      const Scalar distance = finiteEndpoint - lowerQuartile;
      if ((distance > 0.0) && std::isfinite(distance)) scale = distance;
    }
  }
  if (!(scale > 0.0) || !std::isfinite(scale))
  {
    try
    {
      scale = distribution.getDispersionIndicator();
    }
    catch (...)
    {
      scale = 0.0;
    }
  }
  if (!(scale > 0.0) || !std::isfinite(scale))
  {
    const Scalar span = upperBound - lowerBound;
    if ((span > 0.0) && std::isfinite(span)) scale = span;
    else scale = std::max(1.0, std::abs(finiteEndpoint));
  }
  if (!(scale > 0.0) || !std::isfinite(scale)) scale = 1.0;

  mapping = UnboundedMapping(lowerIsFinite ? UnboundedMapping::LOWER_FINITE : UnboundedMapping::UPPER_FINITE,
                             finiteEndpoint,
                             scale);
  Scalar storedSpan = std::abs(upperBound - lowerBound);
  if (!std::isfinite(storedSpan) || !(storedSpan > 0.0)) storedSpan = scale;
  const Scalar targetOffset = std::min(maximumReach, 100.0 * std::max(storedSpan, scale));
  Scalar targetShift = std::log(std::max(100.0, targetOffset / scale));
  // Solve s - exp(-s) = targetShift for the upper end of the transformed
  // interval.  The fixed-point iteration converges because targetShift > 4.
  Scalar upperParameter = targetShift;
  for (UnsignedInteger i = 0; i < 12; ++i)
    upperParameter = targetShift + std::exp(-upperParameter);
  upperParameter = std::min(700.0, upperParameter);
  const Scalar lowerParameter = -40.0;

  breakpoints.add(lowerParameter);
  breakpoints.add(upperParameter);
  const Scalar negativeCandidates[] = {
    -32.0, -24.0, -20.0, -16.0, -14.0, -12.0, -10.0, -8.0, -6.0, -4.0, -3.0, -2.0, -1.0
  };
  for (UnsignedInteger i = 0; i < 13; ++i)
    Internal::appendBreakpoint(breakpoints, lowerParameter, upperParameter, negativeCandidates[i]);
  Internal::appendBreakpoint(breakpoints, lowerParameter, upperParameter, 0.0);
  Internal::appendBreakpoint(breakpoints, lowerParameter, upperParameter, 1.0);
  Internal::appendBreakpoint(breakpoints, lowerParameter, upperParameter, 2.0);
  for (Scalar distance = 4.0; distance < upperParameter; distance *= 2.0)
    Internal::appendBreakpoint(breakpoints, lowerParameter, upperParameter, distance);
  Internal::sortAndUnique(breakpoints);
  return true;
}

} // namespace DistributionArithmeticTools

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_DISTRIBUTIONARITHMETICTOOLS_HXX */
