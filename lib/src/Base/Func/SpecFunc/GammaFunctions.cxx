//                                               -*- C++ -*-
/**
 *  @brief Efficient implementation of the computation of the incomplete
 *         regularized gamma function and related functions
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

#include "openturns/GammaFunctions.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"
#ifdef OPENTURNS_HAVE_BOOST
#include <boost/math/special_functions/gamma.hpp>
#else
#include "openturns/incgam.hxx"
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace GammaFunctions
{

namespace
{
// Preserve log(1 + a) for small a, where LogGamma(a + 1) loses the
// increment; LogGamma(a + 1) is accurate for larger shapes.
Scalar ComputeLogGamma1p(const Scalar a)
{
  return (a < 0.5) ? SpecFunc::LogGamma1p(a) : SpecFunc::LogGamma(a + 1.0);
}
} // anonymous namespace

Scalar IncompleteGamma(const Scalar a,
                       const Scalar x,
                       const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (x <= 0.0) return (tail ? SpecFunc::Gamma(a) : 0.0);
  if (std::isinf(x)) return (tail ? 0.0 : SpecFunc::Gamma(a));
  // The regularized evaluation may itself overflow inside Boost
  // depending on the Boost version: fall through to the direct tail
  // evaluation below on overflow.
  Scalar result = std::numeric_limits<Scalar>::quiet_NaN();
  try
  {
    result = RegularizedIncompleteGamma(a, x, tail) * SpecFunc::Gamma(a);
  }
  catch (const std::overflow_error &)
  {
    // fall through to the direct tail evaluation
  }
  if (std::isfinite(result)) return result;
  // For huge a the regularized value underflows to 0 while Gamma(a)
  // overflows to inf: evaluate the requested tail directly instead of
  // the product, via the series / continued-fraction expansions of
  // Numerical Recipes in C (Press, Teukolsky, Vetterling and Flannery,
  // Cambridge University Press, 2nd ed., 1992, section 6.2), accumulated
  // in the log domain so that the under/overflowing factors never
  // materialize. Boost provides only the unregularized lower tail.
  if (!tail)
  {
#ifdef OPENTURNS_HAVE_BOOST
    try
    {
      return boost::math::tgamma_lower(a, x);
    }
    catch (const std::overflow_error &)
    {
      // The exact value exceeds the Scalar range.
      return SpecFunc::Infinity;
    }
#else
    // Lower tail: gamma(a, x) = exp(-x) x^a * sum_{n>=0} x^n/(a(a+1)...(a+n)),
    // convergent for x < a+1. Beyond that the lower tail is Gamma(a)
    // itself, which overflowed (otherwise result would be finite).
    if (!(x < a + 1.0)) return SpecFunc::Infinity;
    Scalar sum = 1.0 / a;
    Scalar term = sum;
    Scalar ap = a;
    for (UnsignedInteger k = 0; k < SpecFunc::MaximumIteration; ++k)
    {
      ap += 1.0;
      term *= x / ap;
      sum += term;
      if (std::abs(term) <= std::abs(sum) * SpecFunc::ScalarEpsilon) break;
    }
    return std::exp(-x + a * std::log(x) + std::log(sum));
#endif
  }
  if (!(x > a)) return SpecFunc::Infinity;
  // Upper tail: Gamma(a, x) = exp(-x) x^a * h, h from the modified Lentz
  // continued fraction, convergent for x > a.
  const Scalar tiny = SpecFunc::ScalarEpsilon;
  Scalar b = x + 1.0 - a;
  Scalar c = 1.0 / tiny;
  Scalar d = 1.0 / b;
  Scalar h = d;
  for (UnsignedInteger k = 1; k <= SpecFunc::MaximumIteration; ++k)
  {
    const Scalar an = -1.0 * k * (k - a);
    b += 2.0;
    d = an * d + b;
    if (std::abs(d) < tiny) d = tiny;
    c = b + an / c;
    if (std::abs(c) < tiny) c = tiny;
    d = 1.0 / d;
    const Scalar del = d * c;
    h *= del;
    if (std::abs(del - 1.0) <= SpecFunc::ScalarEpsilon) break;
  }
  if (!(h > 0.0)) return SpecFunc::Infinity;
  return std::exp(-x + a * std::log(x) + std::log(h));
}

Scalar IncompleteGammaInverse(const Scalar a,
                              const Scalar x,
                              const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  return RegularizedIncompleteGammaInverse(a, x / SpecFunc::Gamma(a), tail);
}

Scalar RegularizedIncompleteGamma(const Scalar a,
                                  const Scalar x,
                                  const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (x <= 0.0) return (tail ? 1.0 : 0.0);
  // for incgam or old boost versions
  if (std::isinf(x)) return (tail ? 0.0 : 1.0);
#ifdef OPENTURNS_HAVE_BOOST
  return (tail ? boost::math::gamma_q(a, x) : boost::math::gamma_p(a, x));
#else
  Scalar p = -1.0;
  Scalar q = -1.0;
  SignedInteger ierr;
  incgam(a, x, p, q, ierr);
  if (ierr == 1) LOGWARN(OSS() << "underflow or overflow in RegularizedIncompleteGamma for a=" << a << ", x=" << x);
  return (tail ? q : p);
#endif
}

Scalar RegularizedIncompleteGammaInverse(const Scalar a,
    const Scalar x,
    const Bool tail)
{
  if (!(a > 0.0)) throw InvalidArgumentException(HERE) << "Error: a must be positive, here a=" << a;
  if (!(x >= 0.0) || !(x <= 1.0)) throw InvalidArgumentException(HERE) << "Quantile level must be in [0, 1] here x=" << x;
  if ((!tail && (x >= 1.0)) || (tail && (x <= 0.0))) return SpecFunc::Infinity;
  if (!tail && (x > 0.0) && ((a <= 1.0) || (x <= SpecFunc::MinScalar)))
  {
    // For a small root, the small-x expansion
    // P(a, x) = x^a / Gamma(a + 1) * (1 + O(a x)) is exact to double precision
    const Scalar logRoot = (std::log(x) + ComputeLogGamma1p(a)) / a;
    if (logRoot <= 0.0)
    {
      const Scalar root = std::exp(logRoot);
      // The small-root expansion also carries a relative inverse correction
      // root / (a + 1), so require both effects to be at roundoff.
      if ((a * root <= SpecFunc::ScalarEpsilon) && (root / (a + 1.0) <= SpecFunc::ScalarEpsilon)) return root;
    }
  }
#ifdef OPENTURNS_HAVE_BOOST
  try
  {
    return (tail ? boost::math::gamma_q_inv(a, x) : boost::math::gamma_p_inv(a, x));
  }
  catch (const boost::math::evaluation_error & ex)
  {
    // Boost 1.93 halley_iterate throws when the iteration converges onto
    // the lower search bound (smallest normal) without f changing sign,
    // e.g. gamma_p_inv(1, MinScalar) whose root is MinScalar itself.
    // The leading term gamma_p(a, x) = x^a / Gamma(a + 1) + O(x^(a+1))
    // inverts to an accurate estimate at such a tiny root.
    if (!tail)
    {
      const Scalar estimate = std::exp((std::log(x) + SpecFunc::LogGamma(a + 1.0)) / a);
      if (estimate <= 2.0 * SpecFunc::MinScalar) return estimate;
    }
    throw InvalidArgumentException(HERE) << ex.what();
  }
#else
  const Scalar y = 0.5 + (0.5 - x);
  Scalar xr = -1.0;
  SignedInteger ierr;
  invincgam(a, (tail ? y : x), (tail ? x : y), xr, ierr);
  if (ierr == -1) LOGWARN(OSS() << "cannot compute the RegularizedIncompleteGammaInverse function to full precision for a=" << a << ", x=" << x << ", tail=" << tail << " because of an overflow.");
  if (ierr == -2) LOGWARN(OSS() << "up to 15 Newton iterations have been made to compute the RegularizedIncompleteGammaInverse function for a=" << a << ", x=" << x << ", tail=" << tail << ". The accuracy may be reduced.");
  return xr;
#endif
}

} // GammaFunctions

END_NAMESPACE_OPENTURNS
