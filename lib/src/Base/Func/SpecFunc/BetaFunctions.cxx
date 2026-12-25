//                                               -*- C++ -*-
/**
 *  @brief Efficient implementation of the computation of the incomplete
 *         regularized beta function and related functions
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

#include "openturns/BetaFunctions.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#ifdef OPENTURNS_HAVE_BOOST
// boost::math::ibeta_inv can error in extended precision causing t_DistFunc_beta failure
#define BOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS
#include <boost/math/special_functions/beta.hpp>
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace BetaFunctions
{

Scalar IncompleteBeta(const Scalar a,
                      const Scalar b,
                      const Scalar x,
                      const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (!(b > 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be positive, here b=" << b;
  const Scalar beta = SpecFunc::Beta(a, b);
  if (x <= 0.0) return (tail ? beta : 0.0);
  if (x >= 1.0) return (tail ? 0.0 : beta);
  // The regularized evaluation may itself overflow inside Boost
  // (tgamma of a denormal parameter) depending on the Boost version:
  // skip it when beta already overflowed, and fall through to the
  // direct evaluation below on overflow.
  Scalar result = std::numeric_limits<Scalar>::quiet_NaN();
  if (std::isfinite(beta))
  {
    try
    {
      result = RegularizedIncompleteBeta(a, b, x, tail) * beta;
    }
    catch (const std::overflow_error &)
    {
      // fall through to the direct evaluation
    }
  }
  if (std::isfinite(result)) return result;
  // Fallback without forming RegularizedIncompleteBeta * Beta: for tiny b
  // the regularized value underflows to 0 while Beta overflows to inf.
  // The Beta factors cancel analytically (see RegularizedIncompleteBetaP/Q).
  // Evaluate the requested integral directly from its own continued
  // fraction: forming it as beta minus the complementary integral would
  // subtract two overflowing quantities (inf - inf = nan) here.
  const Scalar f = std::exp(a * std::log(x) + b * std::log1p(-x));
  if (!tail) return RegularizedIncompleteBetaContinuedFraction(a, b, x) * f / a;
  return RegularizedIncompleteBetaContinuedFraction(b, a, 1.0 - x) * f / b;
}

Scalar IncompleteBetaInverse(const Scalar a,
                             const Scalar b,
                             const Scalar x,
                             const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (!(b > 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be positive, here b=" << b;
  return (tail ? RegularizedIncompleteBetaInverse(a, b, 1.0 - x * SpecFunc::Beta(a, b)) : RegularizedIncompleteBetaInverse(a, b, x * SpecFunc::Beta(a, b)));
}

Scalar RegularizedIncompleteBeta(const Scalar a,
                                 const Scalar b,
                                 const Scalar x,
                                 const Bool tail)
{
  if (!(a >= 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be nonnegative, here a=" << a;
  if (!(b >= 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be nonnegative, here b=" << b;
  if ((a <= 0.0) && (b <= 0.0)) throw InvalidArgumentException(HERE) << "Error: a and b cannot be null at the same time";
  if (x <= 0.0) return (tail ? 1.0 : 0.0);
  if (x >= 1.0) return (tail ? 0.0 : 1.0);
#ifdef OPENTURNS_HAVE_BOOST
  return (tail ? boost::math::ibetac(a, b, x) : boost::math::ibeta(a, b, x));
#else
  if (tail) return RegularizedIncompleteBetaQ(a, b, x);
  return RegularizedIncompleteBetaP(a, b, x);
#endif
}

Scalar RegularizedIncompleteBetaSlatec(const Scalar a,
                                       const Scalar b,
                                       const Scalar x,
                                       const Bool tail)
{
  Scalar p = a;
  Scalar q = b;
  Scalar y = x;
  Bool isSwapped = false;
  if (((q <= p) && (x >= 0.8)) || ((q > p) && (x >= 0.2)))
  {
    p = b;
    q = a;
    y = 0.5 + (0.5 - x);
    isSwapped = true;
  }
  if ((p + q) * y < SpecFunc::ScalarEpsilon * (p + 1.0)) return (tail == isSwapped ? 1.0 : 0.0);
  const Scalar qFrac = std::max(1.0, q - floor(q));
  Scalar xBeta = p * log(y) - SpecFunc::LogBeta(qFrac, p) - log(p);
  Scalar value = exp(xBeta);
  Scalar term = p * value;
  if (qFrac < 1.0)
  {
    const UnsignedInteger n = static_cast<UnsignedInteger>(std::max(4.0, round(log(SpecFunc::ScalarEpsilon) / log(y))));
    for (UnsignedInteger i = 1; i <= n; ++i)
    {
      term *= (i - qFrac) * y / i;
      value += term / (p + i);
    }
  } // bFrac < 1.0
  if (q <= 1.0) return (tail == isSwapped ? value : 0.5 + (0.5 - value));
  xBeta = p * log(y) + q * log1p(-y) - SpecFunc::LogBeta(p, q) - log(q);
  UnsignedInteger iBeta = static_cast<UnsignedInteger>(std::max(0.0, xBeta / SpecFunc::LogMinScalar));
  term = exp(xBeta - iBeta * SpecFunc::LogMinScalar);
  const Scalar c = 1.0 / (1.0 - y);
  const Bool smallCase = q * c <= (p + q - 1.0);
  Scalar finiteSum = 0.0;
  const UnsignedInteger n = static_cast<UnsignedInteger>(ceil(q));
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    if (smallCase && (term <= SpecFunc::ScalarEpsilon * finiteSum)) break;
    term *= (q - i) * c / (p + q - i - 1.0);
    if (term > 1.0)
    {
      --iBeta;
      term *= SpecFunc::MinScalar;
    } // term > 1.0
    if (iBeta == 0)
    {
      finiteSum += term;
      break;
    } // ib == 0
  } // for i
  value += finiteSum;
  return (tail == isSwapped ? value : 0.5 + (0.5 - value));
}

namespace
{

// Compute log(a * B(a, b)) = logGamma(a + 1) + logGamma(b) - logGamma(a + b).
// For small a, shifting both gamma arguments by an integer avoids the
// cancellation between logGamma(b) and logGamma(a + b).
Scalar ComputeLogBetaNormalization(const Scalar a,
                                   const Scalar b)
{
  // Above this threshold, log(a) + LogBeta(a, b) keeps enough accuracy left
  // after the division by a.
  if (a > 1.0e-2) return std::log(a) + SpecFunc::LogBeta(a, b);
  // Keep z >= 8 for the asymptotic polygamma expansion and a / z <= 1e-4 so
  // that the cubic Taylor remainder is below 1e-15 in the log root.
  const Scalar target = std::max(8.0, 1.0e4 * a);
  UnsignedInteger shift = 0;
  if (b < target) shift = static_cast<UnsignedInteger>(std::ceil(target - b));
  const Scalar z = b + 1.0 * shift;
  const Scalar inverseZ = 1.0 / z;
  const Scalar inverseZ2 = inverseZ * inverseZ;
  // psi''(z) = -1/z^2 - 1/z^3 - 1/(2 z^4) + 1/(6 z^6) - 1/(6 z^8) + O(1/z^10)
  const Scalar inverseZ4 = inverseZ2 * inverseZ2;
  const Scalar secondDerivative = -inverseZ2 * (1.0 + inverseZ + 0.5 * inverseZ2 - inverseZ4 / 6.0 + (inverseZ4 * inverseZ2) / 6.0);
  const Scalar logGammaShift = a * SpecFunc::DiGamma(z) + 0.5 * a * a * SpecFunc::TriGamma(z) + (a * a * a / 6.0) * secondDerivative;
  Scalar shiftSum = 0.0;
  Scalar compensation = 0.0;
  for (UnsignedInteger k = 0; k < shift; ++k)
  {
    const Scalar base = b + 1.0 * k;
    const Scalar ratio = a / base;
    // log1p is accurate for finite ratios; the difference of logarithms
    // remains the overflow-safe fallback when a / base overflows.
    const Scalar term = std::isfinite(ratio) ? std::log1p(ratio) : std::log(base + a) - std::log(base);
    const Scalar corrected = term - compensation;
    const Scalar updated = shiftSum + corrected;
    compensation = (updated - shiftSum) - corrected;
    shiftSum = updated;
  }
  return SpecFunc::LogGamma1p(a) - logGammaShift + shiftSum;
}

} // anonymous namespace

Scalar RegularizedIncompleteBetaInverse(const Scalar a,
                                        const Scalar b,
                                        const Scalar x,
                                        const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (!(b > 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be positive, here b=" << b;
  if (x <= 0.0) return (tail ? 1.0 : 0.0);
  if (x >= 1.0) return (tail ? 0.0 : 1.0);
  if (!tail && (x > 0.0) && ((a < 1.0) || (x <= SpecFunc::MinScalar)))
  {
    // For a small root, the small-x expansion
    // I_x(a, b) = x^a / (a B(a, b)) * (1 + O((b - 1) x)) is exact to double precision
    const Scalar logRoot = (std::log(x) + ComputeLogBetaNormalization(a, b)) / a;
    if (logRoot <= 0.0)
    {
      const Scalar root = std::exp(logRoot);
      if (std::abs(b - 1.0) * root <= SpecFunc::ScalarEpsilon) return root;
    }
  }
  if (tail && (x > 0.0) && ((b < 1.0) || (x <= SpecFunc::MinScalar)))
  {
    // Same expansion for the complementary root y = 1 - x, with I_y(b, a)
    const Scalar logTail = (std::log(x) + ComputeLogBetaNormalization(b, a)) / b;
    if (logTail <= 0.0)
    {
      const Scalar complement = std::exp(logTail);
      if (std::abs(a - 1.0) * complement <= SpecFunc::ScalarEpsilon) return 1.0 - complement;
    }
  }
#ifdef OPENTURNS_HAVE_BOOST
  return (tail ? boost::math::ibetac_inv(a, b, x) : boost::math::ibeta_inv(a, b, x));
#else
  Scalar lower = 0.0;
  Scalar betaLower = tail ? 1.0 : 0.0;
  Scalar upper = 1.0;
  const Bool lowerLessThanX = betaLower < x;
  for (UnsignedInteger k = 0; k < SpecFunc::MaximumIteration; ++k)
  {
    if (std::abs(upper - lower) <= SpecFunc::Precision) break;
    const Scalar middle = 0.5 * (lower + upper);
    const Scalar betaMiddle = RegularizedIncompleteBeta(a, b, middle, tail);
    const Bool middleLessThanX = betaMiddle < x;
    if (middleLessThanX == lowerLessThanX) lower = middle;
    else upper = middle;
  } // Bisection loop
  return 0.5 * (upper + lower);
#endif
}

Scalar RegularizedIncompleteBetaP(const Scalar a,
                                  const Scalar b,
                                  const Scalar x)
{
  if (!(a >= 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be nonnegative, here a=" << a;
  if (!(b >= 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be nonnegative, here b=" << b;
  if ((a <= 0.0) && (b <= 0.0)) throw InvalidArgumentException(HERE) << "Error: a and b cannot be null at the same time";
  if (x <= 0.0) return 0.0;
  if (x >= 1.0) return 1.0;
  if (a == 0.0) return 1.0;
  if (b == 0.0) return 0.0;
  if (x * (a + b + 2) < a + 1.0) return RegularizedIncompleteBetaContinuedFraction(a, b, x) * exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)) / a;
  return 1.0 - RegularizedIncompleteBetaContinuedFraction(b, a, 1.0 - x) * exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)) / b;
}

Scalar RegularizedIncompleteBetaQ(const Scalar a,
                                  const Scalar b,
                                  const Scalar x)
{
  if (!(a >= 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be nonnegative, here a=" << a;
  if (!(b >= 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be nonnegative, here b=" << b;
  if ((a <= 0.0) && (b <= 0.0)) throw InvalidArgumentException(HERE) << "Error: a and b cannot be null at the same time";
  if (x >= 1.0) return 0.0;
  if (x <= 0.0) return 1.0;
  if (a == 0.0) return 0.0;
  if (b == 0.0) return 1.0;
  if (x * (a + b + 2) < a + 1.0) return 1.0 - RegularizedIncompleteBetaContinuedFraction(a, b, x) * exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)) / a;
  return RegularizedIncompleteBetaContinuedFraction(b, a, 1.0 - x) * exp(lgamma(a + b) - lgamma(a) - lgamma(b) + a * log(x) + b * log1p(-x)) / b;
}

// Based on DLMF 8.17(v) (https://dlmf.nist.gov/8.17), equations 8.17.22--8.17.23.
// Implementation using the modified Lentz method as in Boost.Math and in
// W. H. Press et al., Numerical Recipes: The Art of Scientific Computing,
// 3rd ed., Cambridge University Press, 2007.
Scalar RegularizedIncompleteBetaContinuedFraction(const Scalar a,
    const Scalar b,
    const Scalar x)
{
  if (!(a >= 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be nonnegative, here a=" << a;
  if (!(b >= 0.0)) throw InvalidArgumentException(HERE) << "Error: b must be nonnegative, here b=" << b;
  if ((a <= 0.0) && (b <= 0.0)) throw InvalidArgumentException(HERE) << "Error: a and b cannot be null at the same time";
  if (x <= 0.0) return 1.0;
  const Scalar epsilon = SpecFunc::Precision * SpecFunc::Precision;
  const Scalar aPb = a + b;
  const Scalar aP1 = a + 1.0;
  const Scalar aM1 = a - 1.0;
  Scalar c = 1.0;
  Scalar d = 1.0 - aPb * x / aP1;
  if (std::abs(d) < epsilon) d = epsilon;
  Scalar value = c / d;
  for (UnsignedInteger k = 1; k <= SpecFunc::MaximumIteration; ++k)
  {
    const UnsignedInteger k2 = 2 * k;
    Scalar aK = k * (k - b) * x / ((aM1 + k2) * (a + k2));
    d = 1.0 - aK / d;
    if (std::abs(d) < epsilon) d = epsilon;
    c = 1.0 - aK / c;
    if (std::abs(c) < epsilon) c = epsilon;
    Scalar delta = c / d;
    value *= delta;
    if (std::abs(delta - 1) <= epsilon) break;
    aK = (a + k) * (aPb + k) * x / ((a + k2) * (aP1 + k2));
    d = 1.0 - aK / d;
    if (std::abs(d) < epsilon) d = epsilon;
    c = 1.0 - aK / c;
    if (std::abs(c) < epsilon) c = epsilon;
    delta = c / d;
    value *= delta;
    if (std::abs(delta - 1) <= epsilon) break;
  }
  return value;
}

} // BetaFunctions

END_NAMESPACE_OPENTURNS
