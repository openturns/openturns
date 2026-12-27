//                                               -*- C++ -*-
/**
 *  @brief Bessel functions and related special functions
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
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "openturns/SpecFunc.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Function.hxx"
#ifdef OPENTURNS_HAVE_BOOST
#include <boost/math/constants/constants.hpp>
#include <boost/math/special_functions/bessel.hpp>
#include <boost/math/special_functions/bessel_prime.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#else
#include "openturns/GaussKronrod.hxx"
#include "openturns/Interval.hxx"
#include "openturns/PlatformInfo.hxx"
#endif

BEGIN_NAMESPACE_OPENTURNS

// Modified first kind Bessel function of order 0: BesselI0(x) = \sum_{m=0}\infty\frac{1}{m!^2}\left(\frac{x}{2}\right)^{2m}
static Scalar SmallCaseBesselI0(const Scalar x)
{
  const Scalar x2 = x * x;
  Scalar value = 1.0;
  Scalar r = 1.0;
  UnsignedInteger k = 1;
  while ((std::abs(r / value) > 0.0) && (k < SpecFunc::MaximumIteration))
  {
    r *= 0.25 * x2 / (k * k);
    value += r;
    ++k;
  }
  return value;
}

static Scalar LargeCaseLogBesselI0(const Scalar x)
{
  static Scalar A[12] = {0.125, 7.03125e-02,
                         7.32421875e-02, 1.1215209960938e-01,
                         2.2710800170898e-01, 5.7250142097473e-01,
                         1.7277275025845, 6.0740420012735,
                         2.4380529699556e+01, 1.1001714026925e+02,
                         5.5133589612202e+02, 3.0380905109224e+03
                        };
  const Scalar ax = std::abs(x);
  UnsignedInteger k0 = 12;
  if (ax >= 35.0) k0 = 9;
  if (ax >= 50.0) k0 = 7;
  Scalar value = 1.0;
  const Scalar xR = 1.0 / ax;
  Scalar xRPow = xR;
  for (UnsignedInteger k = 0; k < k0; ++k)
  {
    value += A[k] * xRPow;
    xRPow *= xR;
  }
  value = std::log(value) + ax - 0.5 * (std::log(2.0 * M_PI) + std::log(ax));
  return value;
}

Scalar SpecFunc::BesselI0(const Scalar x)
{
  if (x == 0.0) return 1.0;
  // Small argument
  if (std::abs(x) <= 23.5) return SmallCaseBesselI0(x);
  // Large argument
  else return std::exp(LargeCaseLogBesselI0(x));
}

Scalar SpecFunc::LogBesselI0(const Scalar x)
{
  if (x == 0.0) return 0.0;
  // Small argument
  if (std::abs(x) <= 23.5) return std::log(SmallCaseBesselI0(x));
  // Large argument
  else return LargeCaseLogBesselI0(x);
}

// Modified first kind Bessel function of order 1: BesselI1(x) = \sum_{m=0}\infty\frac{1}{m!(m+1)!}\left(\frac{x}{2}\right)^{2m+1}
static Scalar SmallCaseBesselI1(const Scalar x)
{
  const Scalar x2 = x * x;
  Scalar value = 1.0;
  Scalar r = 1.0;
  UnsignedInteger k = 1;
  while ((std::abs(r / value) > 0.0) && (k < SpecFunc::MaximumIteration))
  {
    r *= 0.25 * x2 / (k * (k + 1));
    value += r;
    ++k;
  }
  value *= 0.5 * x;
  return value;
}

static Scalar LargeCaseLogBesselI1(const Scalar x)
{
  static Scalar B[12] = { -0.375, -1.171875e-01,
                          -1.025390625e-01, -1.4419555664063e-01,
                          -2.7757644653320e-01, -6.7659258842468e-01,
                          -1.9935317337513, -6.8839142681099,
                          -2.7248827311269e+01, -1.2159789187654e+02,
                          -6.0384407670507e+02, -3.3022722944809e+03
                        };
  const Scalar ax = std::abs(x);
  UnsignedInteger k0 = 12;
  if (ax >= 35.0) k0 = 9;
  if (ax >= 50.0) k0 = 7;
  Scalar value = 1.0;
  const Scalar xR = 1.0 / ax;
  Scalar xRPow = xR;
  for (UnsignedInteger k = 0; k < k0; ++k)
  {
    value += B[k] * xRPow;
    xRPow *= xR;
  }
  value = std::log(value) + ax - 0.5 * (std::log(2.0 * M_PI) + std::log(ax));
  return value;
}

Scalar SpecFunc::BesselI1(const Scalar x)
{
  if (x == 0.0) return 0.0;
  // Small argument
  if (std::abs(x) <= 22.0) return SmallCaseBesselI1(x);
  else
  {
    const Scalar signX = x <= 0.0 ? -1.0 : 1.0;
    const Scalar value = signX * std::exp(LargeCaseLogBesselI1(x));
    return value;
  }
}

Scalar SpecFunc::LogBesselI1(const Scalar x)
{
  if (x <= 0.0) return LowestScalar;
  // Small argument
  if (std::abs(x) <= 22.0) return std::log(SmallCaseBesselI1(x));
  else return LargeCaseLogBesselI1(x);
}

// Difference between the logarithms of BesselI1 and BesselI0:
// DeltaLogBesselI10(x) = log(BesselI1(x)) - log(BesselI0(x))
static Scalar LargeCaseDeltaLogBesselI10(const Scalar x)
{
  static Scalar A[12] = {0.125, 7.03125e-02,
                         7.32421875e-02, 1.1215209960938e-01,
                         2.2710800170898e-01, 5.7250142097473e-01,
                         1.7277275025845, 6.0740420012735,
                         2.4380529699556e+01, 1.1001714026925e+02,
                         5.5133589612202e+02, 3.0380905109224e+03
                        };
  static Scalar B[12] = { -0.375, -1.171875e-01,
                          -1.025390625e-01, -1.4419555664063e-01,
                          -2.7757644653320e-01, -6.7659258842468e-01,
                          -1.9935317337513, -6.8839142681099,
                          -2.7248827311269e+01, -1.2159789187654e+02,
                          -6.0384407670507e+02, -3.3022722944809e+03
                        };
  const Scalar ax = std::abs(x);
  UnsignedInteger k0 = 12;
  if (ax >= 35.0) k0 = 9;
  if (ax >= 50.0) k0 = 7;
  Scalar valueI0 = 1.0;
  Scalar valueI1 = 1.0;
  const Scalar xR = 1.0 / ax;
  Scalar xRPow = xR;
  for (UnsignedInteger k = 0; k < k0; ++k)
  {
    valueI0 += A[k] * xRPow;
    valueI1 += B[k] * xRPow;
    xRPow *= xR;
  }
  return std::log(valueI1) - std::log(valueI0);
}

Scalar SpecFunc::DeltaLogBesselI10(const Scalar x)
{
  if (!(x > 0.0)) return LowestScalar;
  // Small argument. The threshold is such that the relative error is less than
  // epsilon machine in double precision (Maple)
  if (!(x > 0.848296173838189821792665527416e-2)) return (std::log(x) - M_LN2) + x * x * (-0.125 + 5.0 * x * x / 384.0);
  // Medium argument
  if (!(x > 22.0)) return std::log(SmallCaseBesselI1(x) / SmallCaseBesselI0(x));
  // Large argument
  else return LargeCaseDeltaLogBesselI10(x);
}

Scalar SpecFunc::BesselInu(const Scalar x, const Scalar nu)
{
  if (!(nu >= 0.0)) throw InvalidArgumentException(HERE) << "Expected a positive value for nu, got nu=" << nu;
  if (nu == 0.0) return BesselI0(x);
  if (x == 0.0) return 0.0;
  // Check if nu is an integer
  const UnsignedInteger inu = nu;
  if (nu == inu)
  {
    Scalar sign = 1.0;
    // Check if nu is odd and x is negative
    if ((inu % 2 == 1) && (x < 0.0))
      sign = -1.0;
    return sign * std::exp(LogBesselInu(std::abs(x), nu));
  } // nu integer
  if (!(x > 0.0)) throw InvalidArgumentException(HERE) << "Expected a nonnegative value for x=" << x << " when nu=" << nu << " is not an integer";
  return std::exp(LogBesselInu(x, nu));
}

#ifndef OPENTURNS_HAVE_BOOST
// Sign of Gamma(argument) on the negative real axis, using the parity of
// floor(argument); argument is never a non-positive integer here.
static Scalar GammaArgumentSign(const Scalar argument)
{
  if (!(argument < 0.0))
    return 1.0;
  const Scalar floorArgument = std::floor(argument);
  return (std::abs(std::remainder(floorArgument, 2.0)) == 1.0) ? -1.0 : 1.0;
}

// Double-double arithmetic for the alternating power series: at moderate
// arguments (x around 10) the terms cancel by several orders of magnitude,
// so plain double accumulation cannot reach the requested accuracy.
struct DoubleDouble
{
  DoubleDouble() = default;
  explicit DoubleDouble(const Scalar value) : high(value), low(0.0) {}
  DoubleDouble(const Scalar highValue, const Scalar lowValue) : high(highValue), low(lowValue) {}
  Scalar value() const
  {
    return high + low;
  }
  Scalar high = 0.0;
  Scalar low = 0.0;
};

static DoubleDouble quickTwoSum(const Scalar a, const Scalar b)
{
  const Scalar sum = a + b;
  return DoubleDouble(sum, b - (sum - a));
}

static DoubleDouble twoSum(const Scalar a, const Scalar b)
{
  const Scalar sum = a + b;
  const Scalar virtualB = sum - a;
  return DoubleDouble(sum, (a - (sum - virtualB)) + (b - virtualB));
}

static DoubleDouble twoProduct(const Scalar a, const Scalar b)
{
  const Scalar product = a * b;
  return DoubleDouble(product, std::fma(a, b, -product));
}

static DoubleDouble operator-(const DoubleDouble & a)
{
  return DoubleDouble(-a.high, -a.low);
}

static DoubleDouble operator+(const DoubleDouble & a, const DoubleDouble & b)
{
  const DoubleDouble highSum = twoSum(a.high, b.high);
  const DoubleDouble lowSum = twoSum(a.low, b.low);
  const DoubleDouble middle = quickTwoSum(highSum.high, highSum.low + lowSum.high);
  return quickTwoSum(middle.high, middle.low + lowSum.low);
}

static DoubleDouble operator-(const DoubleDouble & a, const DoubleDouble & b)
{
  return a + (-b);
}

static DoubleDouble operator*(const DoubleDouble & a, const DoubleDouble & b)
{
  const DoubleDouble product = twoProduct(a.high, b.high);
  return quickTwoSum(product.high, product.low + a.high * b.low + a.low * b.high + a.low * b.low);
}

static DoubleDouble operator/(const DoubleDouble & a, const DoubleDouble & b)
{
  const Scalar quotient = a.high / b.high;
  const DoubleDouble remainder = a - b * DoubleDouble(quotient);
  return quickTwoSum(quotient, remainder.high / b.high);
}

static Scalar SmallArgumentBesselJ(const Scalar nu,
                                   const Scalar x,
                                   Bool & converged)
{
  const Scalar gammaArgument = nu + 1.0;
  const Scalar gammaSign = GammaArgumentSign(gammaArgument);
  const Scalar logHalfX = std::log(x) - M_LN2;
  const DoubleDouble initialTerm(gammaSign * std::exp(nu * logHalfX - SpecFunc::LogGamma(gammaArgument)));
  DoubleDouble term = initialTerm;
  DoubleDouble sum = term;
  const DoubleDouble numerator = DoubleDouble(x) * DoubleDouble(x) * DoubleDouble(-0.25);
  converged = false;
  for (UnsignedInteger m = 1; m < 10000; ++m)
  {
    const DoubleDouble orderFactor = DoubleDouble(1.0 * m) + DoubleDouble(nu);
    const DoubleDouble denominator = DoubleDouble(1.0 * m) * orderFactor;
    if (denominator.high == 0.0)
      return sum.value();
    const DoubleDouble nextTerm = term * (numerator / denominator);
    if (!std::isfinite(nextTerm.high))
      return sum.value();
    sum = sum + nextTerm;
    term = nextTerm;
    if (std::abs(term.high) <= SpecFunc::ScalarEpsilon * std::abs(sum.high))
    {
      converged = true;
      return sum.value();
    }
  }
  return sum.value();
}

// Large-argument asymptotic expansion of J_nu(x), DLMF 10.17.3.
static Scalar LargeArgumentBesselJAsymptotic(const Scalar nu,
                                             const Scalar x)
{
  const Scalar phase = (0.5 * nu + 0.25) * M_PI;
  const Scalar cosX = std::cos(x);
  const Scalar sinX = std::sin(x);
  const Scalar cosPhase = std::cos(phase);
  const Scalar sinPhase = std::sin(phase);
  const Scalar cosOmega = cosX * cosPhase + sinX * sinPhase;
  const Scalar sinOmega = sinX * cosPhase - cosX * sinPhase;
  const Scalar fourNuSquared = 4.0 * nu * nu;
  Scalar evenSum = 1.0;
  Scalar oddSum = 0.0;
  Scalar coefficient = 1.0;
  Scalar previousMagnitude = 1.0;
  Bool decreasing = false;
  for (UnsignedInteger k = 1; k <= 200; ++k)
  {
    const Scalar oddInteger = 1.0 * (2 * k - 1);
    const Scalar factor = fourNuSquared - oddInteger * oddInteger;
    coefficient *= factor / (8.0 * k * x);
    if (!std::isfinite(coefficient))
      break;
    const Scalar magnitude = std::abs(coefficient);
    if ((k > 1) && (magnitude > previousMagnitude) && decreasing)
      break;
    if (magnitude < previousMagnitude)
      decreasing = true;
    previousMagnitude = magnitude;
    if (k % 2 == 0)
      evenSum += (((k / 2) % 2 == 0) ? coefficient : -coefficient);
    else
      oddSum += ((((k - 1) / 2) % 2 == 0) ? coefficient : -coefficient);
    if (magnitude == 0.0)
      break;
  }
  return (std::sqrt(2.0 / M_PI) / std::sqrt(x)) * (cosOmega * evenSum - sinOmega * oddSum);
}

static const UnsignedInteger MaximumNonBoostBesselOrder = 1000000;

static Scalar UpwardBesselJ(const Scalar nu,
                            const Scalar x)
{
  const Scalar floorOrder = std::floor(nu);
  if (!(floorOrder <= 1.0 * MaximumNonBoostBesselOrder))
    throw InternalException(HERE) << "Error: BesselJ order nu=" << nu << " exceeds the recurrence range";
  const SignedInteger targetOrder = static_cast<SignedInteger>(floorOrder);
  const Scalar orderFraction = nu - floorOrder;
  Scalar current = LargeArgumentBesselJAsymptotic(orderFraction, x);
  if (targetOrder == 0)
    return current;
  Scalar next = LargeArgumentBesselJAsymptotic(orderFraction + 1.0, x);
  for (SignedInteger k = 1; k < targetOrder; ++k)
  {
    const Scalar following = (2.0 * (orderFraction + 1.0 * k) / x) * next - current;
    current = next;
    next = following;
    if (!std::isfinite(next))
      throw InternalException(HERE) << "Error: BesselJ recurrence overflowed for nu=" << nu << ", x=" << x;
  }
  return next;
}

static Scalar DownwardBesselJ(const Scalar nu,
                              const Scalar x)
{
  const Scalar floorOrder = std::floor(nu);
  if (!(std::abs(floorOrder) <= 1.0 * MaximumNonBoostBesselOrder))
    throw InternalException(HERE) << "Error: BesselJ order nu=" << nu << " exceeds the recurrence range";
  const SignedInteger targetOrder = static_cast<SignedInteger>(floorOrder);
  const Scalar orderFraction = nu - floorOrder;
  const Scalar maxOrder = std::max(std::abs(1.0 * targetOrder), x);
  const Scalar required = std::ceil(maxOrder)
                          + std::ceil(std::sqrt(40.0 * (maxOrder + x))) + 20.0;
  if (!(required <= 1.0 * MaximumNonBoostBesselOrder))
    throw InternalException(HERE) << "Error: BesselJ recurrence order exceeds the supported range for nu=" << nu << ", x=" << x;
  const SignedInteger initialOrder = static_cast<SignedInteger>(required);
  const SignedInteger stopOrder = std::min(targetOrder, static_cast<SignedInteger>(0));
  Scalar nextValue = 0.0;
  Scalar currentValue = 1.0;
  Scalar logScale = 0.0;
  Scalar targetValue = 0.0;
  Scalar targetLogScale = 0.0;
  Scalar originValue0 = 0.0;
  Scalar originLogScale0 = 0.0;
  Scalar originValue1 = 0.0;
  Scalar originLogScale1 = 0.0;
  Bool targetFound = false;
  Bool originFound0 = false;
  Bool originFound1 = false;
  for (SignedInteger k = initialOrder; ; --k)
  {
    if (k == targetOrder)
    {
      targetValue = currentValue;
      targetLogScale = logScale;
      targetFound = true;
    }
    if (k == 0)
    {
      originValue0 = currentValue;
      originLogScale0 = logScale;
      originFound0 = true;
    }
    if (k == 1)
    {
      originValue1 = currentValue;
      originLogScale1 = logScale;
      originFound1 = true;
    }
    if (k == stopOrder)
      break;
    const Scalar previousValue = (2.0 * (orderFraction + 1.0 * k) / x) * currentValue
                                 - nextValue;
    nextValue = currentValue;
    currentValue = previousValue;
    const Scalar magnitude = std::max(std::abs(nextValue), std::abs(currentValue));
    if (!std::isfinite(magnitude) || (magnitude == 0.0))
      throw InternalException(HERE) << "Error: BesselJ recurrence failed for nu=" << nu << ", x=" << x;
    if ((magnitude > 1.0e100) || (magnitude < 1.0e-100))
    {
      nextValue /= magnitude;
      currentValue /= magnitude;
      logScale += std::log(magnitude);
    }
  }
  if (!targetFound || !originFound0 || !originFound1)
    throw InternalException(HERE) << "Error: BesselJ recurrence failed for nu=" << nu << ", x=" << x;
  // Two adjacent orders provide the normalization reference: near a zero of
  // one of them, the other one remains well conditioned.  The recurrence
  // values are homogeneous, so normalizing with either order yields the same
  // result when the reference is accurate.
  const Scalar baseValue0 = LargeArgumentBesselJAsymptotic(orderFraction, x);
  const Scalar baseValue1 = LargeArgumentBesselJAsymptotic(orderFraction + 1.0, x);
  const Bool useSecondOrigin = std::abs(baseValue1) > std::abs(baseValue0);
  const Scalar baseValue = useSecondOrigin ? baseValue1 : baseValue0;
  const Scalar originValue = useSecondOrigin ? originValue1 : originValue0;
  const Scalar originLogScale = useSecondOrigin ? originLogScale1 : originLogScale0;
  if (originValue == 0.0)
    throw InternalException(HERE) << "Error: BesselJ recurrence failed for nu=" << nu << ", x=" << x;
  return baseValue * (targetValue / originValue) * std::exp(targetLogScale - originLogScale);
}

static Scalar NonBoostBesselJ(const Scalar nu,
                              const Scalar x)
{
  if (x <= 12.0)
  {
    Bool converged = false;
    const Scalar value = SmallArgumentBesselJ(nu, x, converged);
    if (!converged)
      throw InternalException(HERE) << "Error: BesselJ series did not converge for nu=" << nu << ", x=" << x;
    return value;
  }
  if ((std::abs(nu) <= 2.0) || ((nu * nu <= x) && (std::abs(nu) <= 200.0)))
    return LargeArgumentBesselJAsymptotic(nu, x);
  if ((nu >= 0.0) && (nu < x))
    return UpwardBesselJ(nu, x);
  return DownwardBesselJ(nu, x);
}
#endif

// First kind Bessel function of order nu: BesselJ(nu, x)=J_\nu(x)=\sum_{m=0}^\infty (-1)^m (x/2)^{2m+\nu}/(m!\Gamma(m+\nu+1))
Scalar SpecFunc::BesselJ(const Scalar nu,
                         const Scalar x)
{
  if (!std::isfinite(nu)) throw InvalidArgumentException(HERE) << "Expected a finite value for nu, got nu=" << nu;
  if (!std::isfinite(x)) throw InvalidArgumentException(HERE) << "Expected a finite value for x, got x=" << x;
  // Integer order: reflection formulas extend to negative x and negative nu,
  // J_{-k}(x) = (-1)^k J_k(x) and J_k(-x) = (-1)^k J_k(x)
  const Scalar nearestInteger = std::round(nu);
  Scalar nn = nu;
  Scalar xx = x;
  Scalar sign = 1.0;
  if (nu == nearestInteger)
  {
    const Scalar absNearest = std::abs(nearestInteger);
    if (!(absNearest < std::ldexp(1.0, std::numeric_limits<UnsignedInteger>::digits))) throw InvalidArgumentException(HERE) << "Error: |nu|=" << absNearest << " is too large for an integer order";
    const UnsignedInteger order = static_cast<UnsignedInteger>(absNearest);
    if (xx < 0.0)
    {
      xx = -xx;
      if (order % 2 == 1) sign = -sign;
    }
    if ((nearestInteger < 0.0) && (order % 2 == 1)) sign = -sign;
    nn = (1.0 * order);
  }
  else
  {
    if (!(xx >= 0.0)) throw InvalidArgumentException(HERE) << "Error: x must be nonnegative for noninteger nu=" << nu << ", here x=" << x;
  }
#ifdef OPENTURNS_HAVE_BOOST
  return sign * boost::math::cyl_bessel_j(nn, xx);
#else
  if (xx == 0.0)
  {
    if (nn == 0.0) return sign;
    return (nn > 0.0) ? 0.0 : sign * Infinity;
  }
  return sign * NonBoostBesselJ(nn, xx);
#endif
}

// First kind Bessel derivative function of order nu: BesselJDerivative(nu, x)=dBesselJ(nu, x) / dx
Scalar SpecFunc::BesselJDerivative(const Scalar nu,
                                   const Scalar x)
{
  if (!std::isfinite(nu)) throw InvalidArgumentException(HERE) << "Expected a finite value for nu, got nu=" << nu;
  if (!std::isfinite(x)) throw InvalidArgumentException(HERE) << "Expected a finite value for x, got x=" << x;
  // J_{-k}(x) = (-1)^k J_k(x) gives J'_{-k}(x) = (-1)^k J'_k(x), and
  // J_k(-x) = (-1)^k J_k(x) gives J'_k(-x) = (-1)^{k+1} J'_k(x)
  const Scalar nearestInteger = std::round(nu);
  Scalar nn = nu;
  Scalar xx = x;
  Scalar sign = 1.0;
  if (nu == nearestInteger)
  {
    const Scalar absNearest = std::abs(nearestInteger);
    if (!(absNearest < std::ldexp(1.0, std::numeric_limits<UnsignedInteger>::digits))) throw InvalidArgumentException(HERE) << "Error: |nu|=" << absNearest << " is too large for an integer order";
    const UnsignedInteger order = static_cast<UnsignedInteger>(absNearest);
    if (xx < 0.0)
    {
      xx = -xx;
      if (order % 2 == 0) sign = -sign;
    }
    if ((nearestInteger < 0.0) && (order % 2 == 1)) sign = -sign;
    nn = (1.0 * order);
  }
  else
  {
    if (!(xx >= 0.0)) throw InvalidArgumentException(HERE) << "Error: x must be nonnegative for noninteger nu=" << nu << ", here x=" << x;
  }
#ifdef OPENTURNS_HAVE_BOOST
  return sign * boost::math::cyl_bessel_j_prime(nn, xx);
#else
  // Recurrence J'_nu = (J_{nu-1} - J_{nu+1}) / 2, exact for integer orders
  // through the reflection formulas above
  return sign * 0.5 * (BesselJ(nn - 1.0, xx) - BesselJ(nn + 1.0, xx));
#endif
}

// Polynomials Uk(t) = u_k(t)/t^k of the Plesner et al. (2024) uniform
// asymptotic expansion, generated by Maple in factorized form for improved
// numerical stability.
template <typename T>
static T BesselU1(const T t)
{
  return (-0.20833333333333333 * (t + 0.77459666924148338)) * (t - 0.77459666924148338);
}

template <typename T>
static T BesselU2(const T t)
{
  return (0.33420138888888889 * (t + 0.99337556982854302)) * (t + 0.46174124492817127) * (t - 0.46174124492817127) * (t - 0.99337556982854302);
}

template <typename T>
static T BesselU3(const T t)
{
  return (-1.0258125964506173 * (t + 1.0046555674733784)) * (t + 0.82935054325189063) * (t + 0.32069435160684980) * (t - 0.32069435160684980) * (t - 0.82935054325189063) * (t - 1.0046555674733784);
}

template <typename T>
static T BesselU4(const T t)
{
  return (4.6695844234262474 * (t + 1.0004184103551594)) * (t + 0.94111090144693673) * (t + 0.67361861617014370) * (t + 0.24435882498737511) * (t - 0.24435882498737511) * (t - 0.67361861617014370) * (t - 0.94111090144693673) * (t - 1.0004184103551594);
}

template <typename T>
static T BesselU5(const T t)
{
  return (-28.212072558200245 * (t + 0.99840764594992256)) * (t + 0.97810754452152945) * (t + 0.83338996230331075) * (t + 0.55958538121280712) * (t + 0.19701059799869142) * (t - 0.19701059799869142) * (t - 0.55958538121280712) * (t - 0.83338996230331075) * (t - 0.97810754452152945) * (t - 0.99840764594992256);
}

template <typename T>
static T BesselU6(const T t)
{
  return (212.57013003921712 * (t + 0.99986938592120727)) * (t + 0.98937374278987914) * (t + 0.91039636333942206) * (t + 0.73395687736495199) * (t + 0.47612583127285472) * (t + 0.16489622420562242) * (t - 0.16489622420562242) * (t - 0.47612583127285472) * (t - 0.73395687736495199) * (t - 0.91039636333942206) * (t - 0.98937374278987914) * (t - 0.99986938592120727);
}

template <typename T>
static T BesselU7(const T t)
{
  return (-1919.4576623184070 * (t + 1.0008917586639547)) * (t + 0.99385498265447565) * (t + 0.94932845745015188) * (t + 0.83378634780848332) * (t + 0.65047628471030761) * (t + 0.41332648777572373) * (t + 0.14172362014644258) * (t - 0.14172362014644258) * (t - 0.41332648777572373) * (t - 0.65047628471030761) * (t - 0.83378634780848332) * (t - 0.94932845745015188) * (t - 0.99385498265447565) * (t - 1.0008917586639547);
}

template <typename T>
static T BesselU8(const T t)
{
  return (20204.291330966149 * (t + 1.0000913044350426)) * (t + 0.99753819916735608) * (t + 0.96989672317247450) * (t + 0.89301343798030280) * (t + 0.76143598290678447) * (t + 0.58167758797239267) * (t + 0.36468523249315409) * (t + 0.12423115047391226) * (t - 0.12423115047391226) * (t - 0.36468523249315409) * (t - 0.58167758797239267) * (t - 0.76143598290678447) * (t - 0.89301343798030280) * (t - 0.96989672317247450) * (t - 0.99753819916735608) * (t - 1.0000913044350426);
}

template <typename T>
static T BesselU9(const T t)
{
  return (-2.4291918790055133e5 * (t + 0.98158259001585429)) * (t + 0.92929732156366408) * (t + 0.83376180762227885) * (t + 0.69690128200442930) * (t + 0.52483414989485500) * (t + 0.32603530516727116) * (t + 0.11056590276465110) * (t - 0.11056590276465110) * (t - 0.32603530516727116) * (t - 0.52483414989485500) * (t - 0.69690128200442930) * (t - 0.83376180762227885) * (t - 0.92929732156366408) * (t - 0.98158259001585429) * (t * t + 1.9990498972659430 * t + 0.99905162866056494) * (t * t - 1.9990498972659430 * t + 0.99905162866056494);
}

template <typename T>
static T BesselU10(const T t)
{
  return (3.2844698530720378e6 * (t + 0.98880973571074488)) * (t + 0.95223842332159875) * (t + 0.88201458919188102) * (t + 0.77703225463168755) * (t + 0.64043461318217393) * (t + 0.47744202703933162) * (t + 0.29464953984769807) * (t + 0.99599483240041273e-1) * (t - 0.99599483240041273e-1) * (t - 0.29464953984769807) * (t - 0.47744202703933162) * (t - 0.64043461318217393) * (t - 0.77703225463168755) * (t - 0.88201458919188102) * (t - 0.95223842332159875) * (t - 0.98880973571074488) * (t * t + 1.9994612478927074 * t + 0.99946132086785818) * (t * t - 1.9994612478927074 * t + 0.99946132086785818);
}

template <typename T>
static T BesselU11(const T t)
{
  return (-4.9329253664509962e7 * (t + 1.0007736305119772)) * (t + 0.99872408576220335) * (t + 0.99329761928069737) * (t + 0.96722220418388031) * (t + 0.91491675894150211) * (t + 0.83370670022785865) * (t + 0.72477625553853312) * (t + 0.59126209578866511) * (t + 0.43750296560645399) * (t + 0.26868944736756248) * (t + 0.90606290667180476e-1) * (t - 0.90606290667180476e-1) * (t - 0.26868944736756248) * (t - 0.43750296560645399) * (t - 0.59126209578866511) * (t - 0.72477625553853312) * (t - 0.83370670022785865) * (t - 0.91491675894150211) * (t - 0.96722220418388031) * (t - 0.99329761928069737) * (t - 0.99872408576220335) * (t - 1.0007736305119772);
}

template <typename T>
static T BesselU12(const T t)
{
  return (8.1478909611831211e8 * (t + 1.0001395237390696)) * (t + 0.99971444452813620) * (t + 0.99562455289892799) * (t + 0.97727655370443013) * (t + 0.93781839662533590) * (t + 0.87444836165701956) * (t + 0.78707500187002931) * (t + 0.67744229906038361) * (t + 0.54838267815735331) * (t + 0.40348204881709327) * (t + 0.24687869435391206) * (t + 0.83098887935637689e-1) * (t - 0.83098887935637689e-1) * (t - 0.24687869435391206) * (t - 0.40348204881709327) * (t - 0.54838267815735331) * (t - 0.67744229906038361) * (t - 0.78707500187002931) * (t - 0.87444836165701956) * (t - 0.93781839662533590) * (t - 0.97727655370443013) * (t - 0.99562455289892799) * (t - 0.99971444452813620) * (t - 1.0001395237390696);
}

template <typename T>
static T BesselU13(const T t)
{
  return (-1.4679261247695617e10 * (t + 0.99685899317493083)) * (t + 0.98410163838326928) * (t + 0.95406147056411588) * (t + 0.90418742233360804) * (t + 0.83366587749170256) * (t + 0.74328958239963429) * (t + 0.63485626061198897) * (t + 0.51083917920458419) * (t + 0.37420880072317122) * (t + 0.22830704344590139) * (t + 0.76737872420980019e-1) * (t - 0.76737872420980019e-1) * (t - 0.22830704344590139) * (t - 0.37420880072317122) * (t - 0.51083917920458419) * (t - 0.63485626061198897) * (t - 0.74328958239963429) * (t - 0.83366587749170256) * (t - 0.90418742233360804) * (t - 0.95406147056411588) * (t - 0.98410163838326928) * (t - 0.99685899317493083) * (t * t + 2.0002534348020824 * t + 1.0002541228185118) * (t * t - 2.0002534348020824 * t + 1.0002541228185118);
}

template <typename T>
static T ComputeBesselU(const UnsignedInteger order, const T t)
{
  switch (order)
  {
    case 1: return BesselU1(t);
    case 2: return BesselU2(t);
    case 3: return BesselU3(t);
    case 4: return BesselU4(t);
    case 5: return BesselU5(t);
    case 6: return BesselU6(t);
    case 7: return BesselU7(t);
    case 8: return BesselU8(t);
    case 9: return BesselU9(t);
    case 10: return BesselU10(t);
    case 11: return BesselU11(t);
    case 12: return BesselU12(t);
    case 13: return BesselU13(t);
    default: return T(0.0);
  }
}

// Large-argument asymptotic coefficient ratio
// (4 nu^2 - (2k - 1)^2) / (8 k x) with the given sign, evaluated without
// overflowing the intermediate 4 nu^2 or 8 k x.
static Scalar computeLargeArgumentAsymptoticRatio(const Scalar nu,
                                                  const Scalar x,
                                                  const UnsignedInteger k,
                                                  const Scalar sign)
{
  const Scalar kScalar = 1.0 * k;
  const Scalar oddScalar = 1.0 * (2 * k - 1);
  const Scalar numerator = 4.0 * nu * nu - oddScalar * oddScalar;
  const Scalar denominator = 8.0 * kScalar * x;
  if (std::isfinite(numerator) && std::isfinite(denominator))
    return sign * numerator / denominator;
  const Scalar scaledNumerator = nu * (nu / x) - 0.25 * oddScalar * oddScalar / x;
  return sign * scaledNumerator / (2.0 * kScalar);
}

#ifdef OPENTURNS_HAVE_BOOST
// High-precision leading logarithm of the uniform asymptotic expansion.  Near
// the turning point eta is the difference of two quantities of order one, so
// its rounding error would be amplified by the order.  Evaluate eta and the
// leading combination in extended precision and reduce the phase to (-pi, pi].
Complex computeUniformLeadingLog(const Scalar nu, const Complex & z, const Bool firstKind)
{
  using HighPrecisionFloat = boost::multiprecision::cpp_dec_float_100;
  const HighPrecisionFloat order(nu);
  const HighPrecisionFloat scaledReal(HighPrecisionFloat(z.real()) / order);
  const HighPrecisionFloat scaledImaginary(HighPrecisionFloat(z.imag()) / order);
  const HighPrecisionFloat turningReal(1.0 + scaledReal * scaledReal - scaledImaginary * scaledImaginary);
  const HighPrecisionFloat turningImaginary(2.0 * scaledReal * scaledImaginary);
  const HighPrecisionFloat turningModulus = boost::multiprecision::sqrt(
      turningReal * turningReal + turningImaginary * turningImaginary);
  HighPrecisionFloat rootReal;
  HighPrecisionFloat rootImaginary;
  if (turningReal >= 0.0)
  {
    rootReal = boost::multiprecision::sqrt(0.5 * (turningModulus + turningReal));
    rootImaginary = (rootReal != 0.0) ? turningImaginary / (2.0 * rootReal) : HighPrecisionFloat(0.0);
  }
  else
  {
    rootImaginary = boost::multiprecision::sqrt(0.5 * (turningModulus - turningReal));
    if (turningImaginary < 0.0) rootImaginary = -rootImaginary;
    rootReal = (rootImaginary != 0.0) ? turningImaginary / (2.0 * rootImaginary) : HighPrecisionFloat(0.0);
  }
  const HighPrecisionFloat scaledModulus = boost::multiprecision::sqrt(
      scaledReal * scaledReal + scaledImaginary * scaledImaginary);
  const HighPrecisionFloat scaledArgument = boost::multiprecision::atan2(scaledImaginary, scaledReal);
  const HighPrecisionFloat onePlusRootReal = 1.0 + rootReal;
  const HighPrecisionFloat onePlusRootModulus = boost::multiprecision::sqrt(
      onePlusRootReal * onePlusRootReal + rootImaginary * rootImaginary);
  const HighPrecisionFloat onePlusRootArgument = boost::multiprecision::atan2(rootImaginary, onePlusRootReal);
  const HighPrecisionFloat etaReal = rootReal
      + boost::multiprecision::log(scaledModulus / onePlusRootModulus);
  const HighPrecisionFloat etaImaginary = rootImaginary + scaledArgument - onePlusRootArgument;
  const HighPrecisionFloat pi = boost::math::constants::pi<HighPrecisionFloat>();
  const HighPrecisionFloat logNu = boost::multiprecision::log(order);
  const HighPrecisionFloat signedOrder = firstKind ? order : -order;
  HighPrecisionFloat constantTerm;
  if (firstKind)
    constantTerm = -0.5 * logNu - 0.5 * boost::multiprecision::log(2.0 * pi);
  else
    constantTerm = -0.5 * logNu + 0.5 * boost::multiprecision::log(pi / 2.0);
  const HighPrecisionFloat turningLogReal = 0.5 * boost::multiprecision::log(
      turningReal * turningReal + turningImaginary * turningImaginary);
  const HighPrecisionFloat turningPhase = boost::multiprecision::atan2(turningImaginary, turningReal);
  const HighPrecisionFloat leadingReal = signedOrder * etaReal + constantTerm - 0.25 * turningLogReal;
  const HighPrecisionFloat leadingImaginary = signedOrder * etaImaginary - 0.25 * turningPhase;
  const HighPrecisionFloat twoPi = 2.0 * pi;
  const HighPrecisionFloat quotient = boost::multiprecision::floor((leadingImaginary + pi) / twoPi);
  HighPrecisionFloat reducedPhase = leadingImaginary - quotient * twoPi;
  if (reducedPhase <= -pi) reducedPhase += twoPi;
  return Complex(leadingReal.convert_to<Scalar>(), reducedPhase.convert_to<Scalar>());
}
#endif

// Uniform asymptotic expansion shared by LogBesselInu and LogBesselK.
// firstKind selects I_nu(x) (positive series, exponential growth) or
// K_nu(x) (alternating series, exponential decay).
static Scalar ComputeBesselUniformAsymptotic(const Scalar x,
                                             const Scalar nu,
                                             const UnsignedInteger kMax,
                                             const Bool firstKind)
{
  const Scalar xp = x / nu;
  const Scalar invt = std::sqrt(1.0 + xp * xp);
  const Scalar t = 1.0 / invt;
  const Scalar tOverNu = t / nu;
  Scalar sum = 0.0;
  for (UnsignedInteger k = kMax; k > 0; --k)
  {
    if (firstKind)
      sum = tOverNu * (ComputeBesselU(k, t) + sum);
    else
      sum = -tOverNu * (ComputeBesselU(k, t) + sum);
  }
#ifdef OPENTURNS_HAVE_BOOST
  const Scalar leadingReal = computeUniformLeadingLog(nu, Complex(x, 0.0), firstKind).real();
#else
  const Scalar eta = invt + std::log(xp / (1.0 + invt));
  const Scalar logNu = std::log(nu);
  const Scalar leadingReal = firstKind
    ? eta * nu - 0.5 * logNu - SpecFunc::LOGSQRT2PI - 0.25 * std::log1p(xp * xp)
    : -eta * nu - 0.5 * logNu + SpecFunc::LOGSQRT2PI - M_LN2 - 0.25 * std::log1p(xp * xp);
#endif
  return leadingReal + std::log1p(sum);
}

// Evaluate the logarithm of the first kind modified Bessel function
// using the algorithm described in:
// Andreas Plesner, Hans Henrik Brandenborg Sørensen, Søren Hauberg,
// "Accurate Computation of the Logarithm of Modified Bessel Functions on GPUs",
// ICS '24: Proceedings of the 38th ACM International Conference on
// Supercomputing, 2024, pp. 213--224,
// https://doi.org/10.1145/3650200.3656624, arXiv:2409.08729.
Scalar SpecFunc::LogBesselInu(const Scalar x, const Scalar nu)
{
  if (!(nu >= 0.0)) throw InvalidArgumentException(HERE) << "Expected a positive value for nu, got nu=" << nu;
  if (nu == 0.0) return LogBesselI0(x);
  if (nu == 1.0) return LogBesselI1(x);
  if (x <= 0.0) return LowestScalar;
  const Scalar logX = std::log(x);
  const Scalar logNu = std::log(nu);
  auto asymptoticMu = [&](const UnsignedInteger kMax)
  {
    Scalar sum = 0.0;
    Scalar term = 1.0;
    for (UnsignedInteger k = 1; k <= kMax; ++k)
    {
      term *= computeLargeArgumentAsymptoticRatio(nu, x, k, -1.0);
      sum += term;
    }

    const Scalar value = x - 0.5 * logX - LOGSQRT2PI + std::log(std::abs(1.0 + sum));
    return value;
  };

  // First case, use mu3
  if (((x > 1400.0) && (nu < 3.05)) || (((0.6229 * logX - 3.2318) > logNu) && (nu > 3.1)))
    return asymptoticMu(4);
  // Second case, use mu23 (extended from mu20 for higher accuracy)
  if (((x > 30.0) && (nu < 15.3919)) || (((0.5113 * logX + 0.7939) > logNu) && (x > 59.6925)))
    return asymptoticMu(23);
  // Third case, use U4
  if (((x > 274.2377) && (nu > 0.3)) || (nu > 163.6993))
    return ComputeBesselUniformAsymptotic(x, nu, 4, true);
  // Fourth case, use U6
  if (((x > 84.4153) && (nu > 0.46)) || (nu > 56.9971))
    return ComputeBesselUniformAsymptotic(x, nu, 6, true);
  // Fifth case, use U9
  if (((x > 35.9074) && (nu > 0.6)) || (nu > 20.1534))
    return ComputeBesselUniformAsymptotic(x, nu, 9, true);
  // Sixth case, use U13 (require x > 15 to avoid polynomial accuracy loss at small x)
  if (((x > 19.6931) && (nu > 0.7)) || ((nu > 12.6964) && (x > 15.0)))
    return ComputeBesselUniformAsymptotic(x, nu, 13, true);

// Non-asymptotic case
// Index of the maximum term in the summation
  const UnsignedInteger kMax = (std::sqrt(x * x + nu * nu) - nu) / 2;
  // The terms are increasing for k=0..K then decreasing (fast)
  // so we keep at most 2*K+1 terms
  Point logA(kMax + 1);
  logA[0] = -LogGamma(nu + 1.0);
  for (UnsignedInteger k = 1; k <= kMax; ++k)
  {
    logA[k] = logA[k - 1] + 2.0 * (logX - M_LN2) - std::log(k) - std::log(k + nu);
  }
  const Scalar logAMax = logA[kMax];
  Scalar sum = 0.0;
  Scalar delta = 0.0;
  UnsignedInteger k = 0;
  // Sum only significant terms
  // Sum backward from the max, if needed
  if (kMax > 0)
  {
    k = kMax - 1;
    delta = logA[k] - logAMax;
    while ((k > 0) && (delta >= std::log(ScalarEpsilon)))
    {
      sum += std::exp(delta);
      --k;
      delta = logA[k] - logAMax;
    }
    // Add the last term if loop ended with k == 0
    if (k == 0) sum += std::exp(delta);
  }
  // Sum forward from the max
  k = kMax + 1;
  Scalar logAk = logAMax + 2.0 * (logX - M_LN2) - std::log(k) - std::log(k + nu);
  delta = logAk - logAMax;
  while (delta >= std::log(ScalarEpsilon))
  {
    sum += std::exp(delta);
    ++k;
    logAk += 2.0 * (logX - M_LN2) - std::log(k) - std::log(k + nu);
    delta = logAk - logAMax;
  }
  const Scalar value = nu * (logX - M_LN2) + logAMax + std::log1p(sum);
  return value;
}

class LogBesselKIntegrandEvaluation : public EvaluationImplementation
{
public:
  LogBesselKIntegrandEvaluation(const Scalar nu, const Scalar x) : EvaluationImplementation(), nu_(nu), x_(x) {}
  LogBesselKIntegrandEvaluation * clone() const override
  {
    return new LogBesselKIntegrandEvaluation(*this);
  }
  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }
  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Point operator()(const Point & inP) const override
  {
    const Scalar t = inP[0];
    Point outP(1);
    if (nu_ == 0)
      outP[0] = exp(-x_ * cosh(t));
    else
      outP[0] = exp(-x_ * cosh(t)) * std::pow(sinh(t), 2.0 * nu_);
    return outP;
  }

private:
  Scalar nu_ = 0.0;
  Scalar x_ = 0.0;
};

#ifdef OPENTURNS_HAVE_BOOST
// Log-domain addition of two positive quantities given by their logarithms
static Scalar logAddExp(const Scalar logA, const Scalar logB)
{
  if (logA == -SpecFunc::Infinity) return logB;
  if (logB == -SpecFunc::Infinity) return logA;
  const Scalar maxLog = std::max(logA, logB);
  return maxLog + std::log1p(std::exp(-std::abs(logA - logB)));
}
#endif

// Small-argument expansion of LogBesselK for large orders, obtained from
// K_nu(x) = Gamma(nu)/2 (x/2)^{-nu} sum_{k>=0} (x^2/4)^k/(k!(1-nu)_k) + (subdominant branch).
// When nu >= 10 and x <= 1 the subdominant branch contributes less than double precision.
static Bool computeLogBesselKSmallArgument(const Scalar nu, const Scalar x, Scalar & logK)
{
  if ((nu < 10.0) || (x > 1.0)) return false;
  const Scalar x2Over4 = 0.25 * x * x;
  Scalar term = 1.0;
  Scalar sum = 1.0;
  Bool converged = false;
  for (UnsignedInteger k = 1; k < SpecFunc::MaximumIteration; ++k)
  {
    const Scalar denominator = 1.0 * k * (1.0 * k - nu);
    if (std::abs(denominator) <= 1.0e-12) break;
    term *= x2Over4 / denominator;
    if (!std::isfinite(term)) break;
    sum += term;
    if (std::abs(term) <= SpecFunc::ScalarEpsilon * std::abs(sum))
    {
      converged = true;
      break;
    }
  }
  if (!converged || !(sum > 0.0) || !std::isfinite(sum)) return false;
  logK = -M_LN2 + SpecFunc::LogGamma(nu) - nu * (std::log(x) - M_LN2) + std::log(sum);
  return true;
}

static Scalar logOnePlusInverse(const Scalar x)
{
  return (x > 1.0) ? std::log1p(1.0 / x) : std::log1p(x) - std::log(x);
}

static Scalar logHalfIntegerNumerator25(const Scalar x)
{
  if (x > 1.0) return std::log1p((3.0 / x) * (1.0 + 1.0 / x));
  return std::log(3.0 * (1.0 + x * (1.0 + x / 3.0))) - 2.0 * std::log(x);
}

// Logarithm of the modified second kind Bessel function of order nu: LogBesselK(nu, x)=log(\frac{\pi}{2}\frac{I_{-\nu}(x)-I_[\nu}(x)}{\sin{\nu\pi}})
Scalar SpecFunc::LogBesselK(const Scalar nuIn,
                            const Scalar x)
{
  if (!(x > 0.0)) throw InvalidArgumentException(HERE) << "Error: x must be positive, here x=" << x;
  if (!std::isfinite(nuIn)) throw InvalidArgumentException(HERE) << "Error: nu must be finite, here nu=" << nuIn;
  // Reflection formula
  const Scalar nu = std::abs(nuIn);
  // Special cases
  const Scalar halfIntegerLogPrefactor = 0.5 * (std::log(M_PI / 2.0) - std::log(x)) - x;
  if (nu == 0.5) return halfIntegerLogPrefactor;
  if (nu == 1.5) return halfIntegerLogPrefactor + logOnePlusInverse(x);
  if (nu == 2.5) return halfIntegerLogPrefactor + logHalfIntegerNumerator25(x);
  const Scalar logX = std::log(x);
  const Scalar logNu = std::log(nu);
  // Large-argument asymptotic expansion of LogBesselK, DLMF 10.40.2:
  // K_nu(x) ~ sqrt(pi/(2x)) exp(-x) sum_{k>=0} prod_{j=1}^k (4 nu^2 - (2j-1)^2)/(k! (8x)^k).
  auto asymptoticMu = [&](const UnsignedInteger kMax)
  {
    Scalar sum = 0.0;
    Scalar term = 1.0;
    for (UnsignedInteger k = 1; k <= kMax; ++k)
    {
      term *= computeLargeArgumentAsymptoticRatio(nu, x, k, 1.0);
      sum += term;
    }
    return 0.5 * (std::log(M_PI) - logX - M_LN2) - x + std::log(std::abs(1.0 + sum));
  };

  // First case, use mu3
  if (((x > 1400.0) && (nu < 3.05)) || (((0.6229 * logX - 3.2318) > logNu) && (nu > 3.1)))
    return asymptoticMu(4);
  // Second case, use mu23 (extended from mu20 for higher accuracy)
  if (((x > 30.0) && (nu < 15.3919)) || (((0.5113 * logX + 0.7939) > logNu) && (x > 59.6925)))
    return asymptoticMu(23);

  // Small-argument expansion is exact to double precision for nu >= 10 and x <= 1
  Scalar logK = 0.0;
  if (computeLogBesselKSmallArgument(nu, x, logK)) return logK;

  // Third case, use U4
  if (((x > 274.2377) && (nu > 0.3)) || (nu > 163.6993))
    return ComputeBesselUniformAsymptotic(x, nu, 4, false);
  // Fourth case, use U6
  if (((x > 84.4153) && (nu > 0.46)) || (nu > 56.9971))
    return ComputeBesselUniformAsymptotic(x, nu, 6, false);
  // Fifth case, use U9
  if (((x > 35.9074) && (nu > 0.6)) || (nu > 20.1534))
    return ComputeBesselUniformAsymptotic(x, nu, 9, false);
  // Sixth case, use U13 (require x > 15 to avoid polynomial accuracy loss at small x)
  if (((x > 19.6931) && (nu > 0.7)) || ((nu > 12.6964) && (x > 15.0)))
    return ComputeBesselUniformAsymptotic(x, nu, 13, false);
#ifdef OPENTURNS_HAVE_BOOST
  const Scalar leadingLog = -M_LN2 + SpecFunc::LogGamma(nu) - nu * (std::log(x) - M_LN2);
  if ((nu < 1.0) || ((x <= 700.0) && (leadingLog < 600.0))) return std::log(boost::math::cyl_bessel_k(nu, x));
  // For large orders, use the forward recurrence
  // K_{mu+1}(x) = K_{mu-1}(x) + (2 mu / x) K_mu(x) in log form
  // (Cuingnet, arXiv:2308.11964; also HAL hal-04180298)
  // starting from orders in [0, 2), where Boost is safe or the asymptotic expansion applies.
  const Scalar orderLimit = std::ldexp(1.0, std::numeric_limits<UnsignedInteger>::digits);
  if (!(nu < orderLimit))
    throw NotYetImplementedException(HERE) << "Error: LogBesselK order nu=" << nuIn << " exceeds the recurrence range";
  const UnsignedInteger order = static_cast<UnsignedInteger>(std::floor(nu));
  if (order < 2) return std::log(boost::math::cyl_bessel_k(nu, x));
  const Scalar fractionalOrder = nu - 1.0 * order;
  Scalar logPrevious = (fractionalOrder == 0.0) ? LogBesselK(0.0, x) : LogBesselK(fractionalOrder, x);
  Scalar logCurrent = (fractionalOrder == 0.0) ? LogBesselK(1.0, x) : LogBesselK(fractionalOrder + 1.0, x);
  for (UnsignedInteger k = 1; k < order; ++k)
  {
    const Scalar currentOrder = fractionalOrder + 1.0 * k;
    const Scalar logNext = logAddExp(logPrevious, std::log(2.0 * currentOrder / x) + logCurrent);
    logPrevious = logCurrent;
    logCurrent = logNext;
  }
  return logCurrent;
#else
  // The complex right-half-plane implementation combines the Hankel
  // asymptotic expansion, the Temme pair and Miller's recurrence, which is
  // accurate throughout the domain. The direct numerical integral of the
  // integral representation converges too slowly near its endpoint
  // singularity for noninteger orders.
  try
  {
    const Complex complexValue = LogBesselK(nu, Complex(x, 0.0));
    if (std::isfinite(complexValue.real()) && std::isfinite(complexValue.imag())) return complexValue.real();
  }
  catch (const Exception &)
  {
    // Keep the integral representation as a last resort.
  }
  Scalar logFactor = 0.0;
  const Function integrand(LogBesselKIntegrandEvaluation(nu, x));
  UnsignedInteger precision = PlatformInfo::GetNumericalPrecision();
  PlatformInfo::SetNumericalPrecision(16);
  Scalar upper = -1.0;
  if (nu == 0.0)
  {
    upper = std::log(-2.0 * std::log(ScalarEpsilon) / x);
  }
  else
  {
    logFactor = nu * (std::log(x) - M_LN2) - LogGamma(0.5 + nu) + 0.5 * std::log(M_PI);
    upper = std::log(ScalarEpsilon) / (2.0 * nu) - LambertW(-0.25 * x * std::exp(0.5 * std::log(ScalarEpsilon) / nu) / nu, false);
  }
  Scalar epsilon = -1.0;
  const Scalar integral = GaussKronrod().integrate(integrand, Interval(ScalarEpsilon, upper), epsilon)[0];
  PlatformInfo::SetNumericalPrecision(precision);
  if (!std::isfinite(integral) || (integral == 0.0)) return LowestScalar;
  return logFactor + std::log(integral);
#endif
}

// Complex-argument LogBesselK.  The value returned is the principal
// logarithm of the analytic continuation of K_nu(z) from the positive real
// axis, with its imaginary part reduced to (-pi, pi].  For some real orders
// K_nu(z) has zeros in the left half-plane (for example K_{5/2} vanishes at
// z = (-3 +/- i sqrt(3))/2), where the logarithm has a singularity.
namespace
{

// Recurrences cost O(order) complex operations; larger orders are expected to
// be handled by the uniform asymptotic expansion.  The cap prevents unbounded
// loops and integer overflow if the uniform expansion fails near a turning
// point.
const Scalar MaximumComplexBesselRecurrenceOrder = 1.0e6;

Bool isFiniteComplex(const Complex & value)
{
  return std::isfinite(value.real()) && std::isfinite(value.imag());
}

// Principal logarithm of a complex number computed from the scaled
// components.  The standard library implementations disagree on subnormal
// arguments because forming |z| from its squared components loses the smaller
// component and underflows to zero.
Complex computeComplexLog(const Complex & z)
{
  const Scalar absReal = std::abs(z.real());
  const Scalar absImaginary = std::abs(z.imag());
  const Scalar largestComponent = std::max(absReal, absImaginary);
  const Scalar smallestComponent = std::min(absReal, absImaginary);
  const Scalar componentRatio = (largestComponent > 0.0) ? smallestComponent / largestComponent : 0.0;
  const Scalar logMagnitude = std::log(largestComponent) + 0.5 * std::log1p(componentRatio * componentRatio);
  return Complex(logMagnitude, std::atan2(z.imag(), z.real()));
}

// Principal logarithm of positiveNumerator / z without overflowing the
// quotient for tiny |z|.  For finite nonzero quotients the rounded quotient
// gives the expected branch; otherwise log(numerator) - log(z) keeps the same
// principal branch because numerator is positive real.
Complex computeLogPositiveOverZ(const Scalar numerator, const Complex & z)
{
  const Complex quotient = Complex(numerator) / z;
  if (isFiniteComplex(quotient) && (std::abs(quotient) > 0.0))
    return std::log(quotient);
  return Complex(std::log(numerator)) - computeComplexLog(z);
}

// Reduce a phase to (-pi, pi], matching the principal complex logarithm.
// libm sine and cosine perform accurate argument reduction for huge angles,
// unlike subtracting multiples of the rounded 2*pi.
Scalar reducePrincipalPhase(const Scalar angle)
{
  const Scalar phase = std::atan2(std::sin(angle), std::cos(angle));
  return (phase <= -M_PI) ? M_PI : phase;
}

// Reduce the imaginary part of a logarithm to (-pi, pi], matching the
// principal complex logarithm.
Complex normalizeComplexLog(const Complex & value)
{
  return Complex(value.real(), reducePrincipalPhase(value.imag()));
}

// Log-domain addition of two complex exponentials: log(exp(logA) + exp(logB)).
Complex logAddExpComplex(const Complex & logA, const Complex & logB)
{
  Complex dominant = logA;
  Complex secondary = logB;
  if (dominant.real() < secondary.real()) std::swap(dominant, secondary);
  const Complex difference = secondary - dominant;
  if (difference.real() < -750.0) return dominant;
  const Scalar reducedImaginaryPart = reducePrincipalPhase(difference.imag());
  const Complex reducedDifference(difference.real(), reducedImaginaryPart);
  // Near an odd multiple of pi, 1 + exp(reducedDifference) suffers from
  // cancellation; rewrite it as -expm1(reducedDifference - i*pi*sign).
  const Scalar piSign = (reducedImaginaryPart >= 0.0) ? M_PI : -M_PI;
  const Complex shift(difference.real(), reducedImaginaryPart - piSign);
  if (std::abs(shift) < 0.5) return dominant + std::log(-SpecFunc::Expm1(shift));
  return dominant + std::log(Complex(1.0) + std::exp(reducedDifference));
}

// Temme's series for K_dnu(z) and K_{dnu+1}(z) (DLMF 10.31), used for
// |z| <= 2 where the series converges rapidly for |dnu| <= 1/2.
Bool computeTemmeLogBesselKPair(const Scalar dnu, const Complex & z, Complex & logK0, Complex & logK1)
{
  static const Scalar coefficients[8] =
  {
    5.77215664901532861e-01, -4.20026350340952355e-02,
    -4.21977345555443367e-02, 7.21894324666309954e-03,
    -2.15241674114950973e-04, -2.01348547807882387e-05,
    1.13302723198169588e-06, 6.11609510448141582e-09
  };
  const Complex logTwoOverZ = computeLogPositiveOverZ(2.0, z);
  const Complex scaledLog = dnu * logTwoOverZ;
  const Complex sinhScaled = std::sinh(scaledLog);
  const Complex coshScaled = std::cosh(scaledLog);
  Scalar sincFactor = 1.0;
  Complex sinhOverOrder = logTwoOverZ;
  if (dnu != 0.0)
  {
    sincFactor = dnu * M_PI / std::sin(dnu * M_PI);
    sinhOverOrder = sinhScaled / dnu;
  }
  const Scalar gammaTerm = std::exp(-SpecFunc::LogGamma(1.0 + dnu));
  const Scalar inverseGammaTerm = 1.0 / (gammaTerm * sincFactor);
  Scalar firstCoefficient = 0.0;
  if (std::abs(dnu) <= 0.1)
  {
    Scalar series = coefficients[0];
    Scalar power = 1.0;
    for (UnsignedInteger k = 1; k < 8; ++k)
    {
      power *= dnu * dnu;
      series += coefficients[k] * power;
      if (std::abs(coefficients[k] * power) < 1.0e-17) break;
    }
    firstCoefficient = -series;
  }
  else
  {
    firstCoefficient = (inverseGammaTerm - gammaTerm) / (2.0 * dnu);
  }
  const Scalar secondCoefficient = 0.5 * (inverseGammaTerm + gammaTerm);
  Complex fValue = sincFactor * (coshScaled * firstCoefficient + sinhOverOrder * secondCoefficient);
  const Complex expScaled = std::exp(scaledLog);
  Complex pValue = Complex(0.5) * expScaled / gammaTerm;
  Complex qValue = Complex(0.5) / (expScaled * inverseGammaTerm);
  Complex sumK = fValue;
  Complex sumSecond = pValue;
  Scalar iterationIndex = 1.0;
  Scalar termEstimate = 1.0;
  Complex seriesTerm(1.0);
  Scalar denominator = 1.0 - dnu * dnu;
  const Complex quarterArgumentSquared = 0.25 * z * z;
  const Scalar quarterArgumentNorm = 0.25 * std::norm(z);
  Bool converged = false;
  for (UnsignedInteger iteration = 0; iteration < SpecFunc::MaximumIteration; ++iteration)
  {
    fValue = (fValue * iterationIndex + pValue + qValue) / denominator;
    pValue = pValue / (iterationIndex - dnu);
    qValue = qValue / (iterationIndex + dnu);
    seriesTerm = seriesTerm * quarterArgumentSquared / iterationIndex;
    sumK += seriesTerm * fValue;
    sumSecond += seriesTerm * (pValue - fValue * iterationIndex);
    termEstimate *= quarterArgumentNorm / iterationIndex;
    denominator += 2.0 * iterationIndex + 1.0;
    iterationIndex += 1.0;
    if (termEstimate <= 2.220446049250313e-16)
    {
      converged = true;
      break;
    }
  }
  if (!converged) return false;
  logK0 = std::log(sumK);
  logK1 = logTwoOverZ + std::log(sumSecond);
  return isFiniteComplex(logK0) && isFiniteComplex(logK1);
}

void computeHalfIntegerLogBesselKPair(const Complex & z, Complex & logK0, Complex & logK1)
{
  const Complex logZ = computeComplexLog(z);
  logK0 = 0.5 * (Complex(std::log(M_PI / 2.0)) - logZ) - z;
  // For tiny right-half-plane arguments 1/z overflows before its logarithm
  // is formed; log(1+z)-log(z) has the same branch there and stays finite.
  if (std::abs(z) < 0.5)
    logK1 = logK0 + SpecFunc::Log1p(z) - logZ;
  else
    logK1 = logK0 + std::log(Complex(1.0) + Complex(1.0) / z);
}

// Miller's backward recurrence for K_dnu(z) and K_{dnu+1}(z), evaluated in
// log space to avoid overflow of the dominant solution.
Bool computeMillerLogBesselKPair(const Scalar dnu, const Complex & z, const UnsignedInteger order, Complex & logK0, Complex & logK1)
{
  const Scalar quarterMinusOrderSquared = std::abs(0.25 - dnu * dnu);
  Scalar currentOrder = 1.0 * order;
  Scalar currentOrderSquared = currentOrder * currentOrder;
  Complex previousTerm(0.0);
  Complex currentTerm(1.0e-16);
  Complex seriesSum = currentTerm;
  for (UnsignedInteger iteration = 0; iteration < order; ++iteration)
  {
    const Scalar firstDifference = currentOrderSquared - currentOrder;
    const Scalar coefficient = (currentOrderSquared + currentOrder) / (firstDifference + quarterMinusOrderSquared);
    const Scalar inverseScale = 2.0 / (currentOrder + 1.0);
    const Complex multiplier((currentOrder + z.real()) * inverseScale, z.imag() * inverseScale);
    const Complex savedTerm = currentTerm;
    currentTerm = (currentTerm * multiplier - previousTerm) * coefficient;
    previousTerm = savedTerm;
    seriesSum += currentTerm;
    currentOrderSquared = firstDifference - currentOrder + 1.0;
    currentOrder -= 1.0;
    const Scalar scale = std::max(std::max(std::abs(previousTerm), std::abs(currentTerm)), std::abs(seriesSum));
    if (scale == 0.0) return false;
    if ((scale > 1.0e100) || (scale < 1.0e-100))
    {
      previousTerm /= scale;
      currentTerm /= scale;
      seriesSum /= scale;
    }
  }
  if (!(std::abs(seriesSum) > 0.0) || !(std::abs(currentTerm) > 0.0)) return false;
  const Complex logZ = computeComplexLog(z);
  const Complex logCoef = 0.5 * (Complex(std::log(M_PI / 2.0)) - logZ) - z;
  logK0 = logCoef + std::log(currentTerm / seriesSum);
  const Scalar currentTermAbs = std::abs(currentTerm);
  const Complex conjugateRatio = (previousTerm / currentTermAbs) * std::conj(currentTerm / currentTermAbs);
  Complex logNextOrderFactor;
  if (std::abs(z) < 0.5)
    logNextOrderFactor = std::log(Complex(dnu + 0.5) - conjugateRatio + z) - logZ;
  else
    logNextOrderFactor = std::log((Complex(dnu + 0.5) - conjugateRatio) / z + Complex(1.0));
  logK1 = logK0 + logNextOrderFactor;
  return isFiniteComplex(logK0) && isFiniteComplex(logK1);
}

// Forward recurrence in log space:
// K_{mu+1}(z) = K_{mu-1}(z) + (2 mu / z) K_mu(z).
Complex recurLogBesselK(const Scalar dnu, const Complex & logK0, const Complex & logK1, const UnsignedInteger order, const Complex & z)
{
  if (order == 0) return logK0;
  if (order == 1) return logK1;
  Complex previous = logK0;
  Complex current = logK1;
  for (UnsignedInteger k = 1; k < order; ++k)
  {
    const Scalar mu = dnu + 1.0 * k;
    // Keep the accumulated phase in the principal branch so adding the
    // bounded phase increment does not lose low bits into a large imaginary
    // part over thousands of recurrence steps.
    const Complex next = normalizeComplexLog(logAddExpComplex(previous, computeLogPositiveOverZ(2.0 * mu, z) + current));
    previous = current;
    current = next;
  }
  return current;
}

// Hankel asymptotic expansion of K_nu(z) for large |z| (DLMF 10.40.2).
Bool computeHankelLogBesselK(const Scalar nu, const Complex & z, Complex & logK)
{
  const UnsignedInteger kMax = 60;
  const Scalar tolerance = 1.0e-15;
  const Scalar fourOrderSquared = 4.0 * nu * nu;
  Complex seriesTerm(1.0);
  Complex seriesSum(1.0);
  Scalar previousAbs = 1.0e300;
  Scalar lastAbs = 0.0;
  Bool decreasing = true;
  for (UnsignedInteger k = 1; k <= kMax; ++k)
  {
    const Scalar oddInteger = 1.0 * (2 * k - 1);
    seriesTerm *= Complex(fourOrderSquared - oddInteger * oddInteger) / (Complex(1.0 * k * 8.0) * z);
    const Scalar termAbs = std::abs(seriesTerm);
    if (termAbs > previousAbs)
    {
      decreasing = false;
      break;
    }
    seriesSum += seriesTerm;
    previousAbs = termAbs;
    lastAbs = termAbs;
    if (termAbs <= 1.0e-17 * std::abs(seriesSum)) break;
  }
  if (!decreasing || !(std::abs(seriesSum) > 0.0) || (lastAbs > tolerance * std::abs(seriesSum))) return false;
  const Complex correction = 0.5 * (Complex(std::log(M_PI / 2.0)) - computeComplexLog(z)) + std::log(seriesSum);
  // Keep the exponential phase separate from the bounded correction:
  // adding Im(correction) to the huge Im(-z) would discard it.  Combine the
  // two unit phases through accurately reduced trigonometric values.
  const Scalar cosCorrection = std::cos(correction.imag());
  const Scalar sinCorrection = std::sin(correction.imag());
  const Scalar cosZ = std::cos(z.imag());
  const Scalar sinZ = std::sin(z.imag());
  const Scalar directionReal = cosCorrection * cosZ + sinCorrection * sinZ;
  const Scalar directionImaginary = sinCorrection * cosZ - cosCorrection * sinZ;
  const Scalar imaginaryPart = std::atan2(directionImaginary, directionReal);
  logK = Complex(correction.real() - z.real(),
                 (imaginaryPart <= -M_PI) ? M_PI : imaginaryPart);
  return isFiniteComplex(logK);
}

#ifndef OPENTURNS_HAVE_BOOST
// Without Boost.Multiprecision a leading phase is computed in double precision
// before being multiplied by the order.  A phase rounding error above 1e-12
// cannot support the accuracy expected from the double-precision API, so
// reject those orders instead of returning a silently inaccurate result.
Bool doublePhaseIsAccurate(const Scalar order, const Scalar phaseScale)
{
  return order * SpecFunc::ScalarEpsilon * std::abs(phaseScale) <= 1.0e-12;
}
#endif

// Small-argument expansion for nu >= 10 and |z| <= 1, keeping only the
// dominant branch K_nu(z) ~ Gamma(nu)/2 (z/2)^{-nu} sum_k (z^2/4)^k/(k!(1-nu)_k).
Bool computeSmallArgumentLogBesselK(const Scalar nu, const Complex & z, Complex & logK)
{
  const Complex quarterArgumentSquared = 0.25 * z * z;
  Complex seriesTerm(1.0);
  Complex seriesSum(1.0);
  const Scalar roundedNu = std::round(nu);
  const Bool integerOrder = std::abs(nu - roundedNu) <= 1.0e-12;
  if (integerOrder)
  {
    for (UnsignedInteger k = 1; k < SpecFunc::MaximumIteration; ++k)
    {
      if (1.0 * k >= roundedNu) break;
      const Scalar denominator = 1.0 * k * (1.0 * k - nu);
      if (denominator == 0.0) return false;
      seriesTerm *= quarterArgumentSquared / denominator;
      seriesSum += seriesTerm;
      if (std::abs(seriesTerm) <= 1.0e-17 * std::abs(seriesSum)) break;
    }
  }
  else
  {
    Bool converged = false;
    for (UnsignedInteger k = 1; k < 200; ++k)
    {
      const Scalar denominator = 1.0 * k * (1.0 * k - nu);
      if (std::abs(denominator) < 1.0e-10)
      {
        const Scalar estimate = (denominator != 0.0) ? std::abs(seriesTerm * quarterArgumentSquared / denominator) : SpecFunc::Infinity;
        if (estimate <= 1.0e-15 * std::abs(seriesSum))
        {
          converged = true;
          break;
        }
        return false;
      }
      seriesTerm *= quarterArgumentSquared / denominator;
      if (!isFiniteComplex(seriesTerm)) return false;
      if (std::abs(seriesTerm) > 1.0e6 * std::abs(seriesSum)) return false;
      seriesSum += seriesTerm;
      if (std::abs(seriesTerm) <= 1.0e-17 * std::abs(seriesSum))
      {
        converged = true;
        break;
      }
    }
    if (!converged) return false;
  }
  if (!(std::abs(seriesSum) > 0.0)) return false;
  const Scalar logAbsZ = computeComplexLog(z).real();
  const Scalar logHalfAbsZ = logAbsZ - M_LN2;
  const Scalar logMagnitude = -M_LN2 + SpecFunc::LogGamma(nu) - nu * logHalfAbsZ;
  Scalar prefactorPhase = 0.0;
#ifdef OPENTURNS_HAVE_BOOST
  // The rounded double value of arg(0.5 z) is multiplied by nu before being
  // reduced, so large orders amplify its rounding error.  Evaluate the
  // product and its trigonometric reduction in extended precision.
  const boost::multiprecision::cpp_dec_float_100 argumentReal(z.real());
  const boost::multiprecision::cpp_dec_float_100 argumentImaginary(z.imag());
  const boost::multiprecision::cpp_dec_float_100 order(nu);
  const boost::multiprecision::cpp_dec_float_100 phase =
    -order * boost::multiprecision::atan2(argumentImaginary, argumentReal);
  const Scalar phaseCosine = boost::multiprecision::cos(phase).convert_to<Scalar>();
  const Scalar phaseSine = boost::multiprecision::sin(phase).convert_to<Scalar>();
  prefactorPhase = std::atan2(phaseSine, phaseCosine);
#else
  // Without Boost.Multiprecision only double precision is available; reject
  // orders whose phase error would exceed the targeted accuracy.
  const Scalar argumentPhase = std::atan2(z.imag(), z.real());
  if (!doublePhaseIsAccurate(nu, argumentPhase)) return false;
  const Scalar phase = -nu * argumentPhase;
  prefactorPhase = std::atan2(std::sin(phase), std::cos(phase));
#endif
  const Complex logSeries = std::log(seriesSum);
  const Scalar seriesCosine = std::cos(logSeries.imag());
  const Scalar seriesSine = std::sin(logSeries.imag());
  const Scalar totalCosine = std::cos(prefactorPhase) * seriesCosine - std::sin(prefactorPhase) * seriesSine;
  const Scalar totalSine = std::sin(prefactorPhase) * seriesCosine + std::cos(prefactorPhase) * seriesSine;
  const Scalar totalPhase = reducePrincipalPhase(std::atan2(totalSine, totalCosine));
  logK = Complex(logMagnitude + logSeries.real(), totalPhase);
  return isFiniteComplex(logK);
}

// Uniform asymptotic expansion of Olver/Plesner for K_nu(z) (firstKind false)
// or I_nu(z) (firstKind true).
Bool computeUniformBesselTerms(const Scalar nu, const Complex & z, const Bool firstKind, const UnsignedInteger kMax, Complex & leadingLog, Complex & sumValue)
{
  if (!(nu > 0.0)) return false;
  const Complex scaledArgument = z / nu;
  const Complex turningFactor = Complex(1.0) + scaledArgument * scaledArgument;
  if (std::abs(turningFactor) < 1.0e-8) return false;
  const Complex root = std::sqrt(turningFactor);
  if (!isFiniteComplex(root)) return false;
  const Complex inverseRoot = Complex(1.0) / root;
  const Complex rootOverOrder = inverseRoot / nu;
  const Complex eta = root + std::log(scaledArgument / (Complex(1.0) + root));
  if (!isFiniteComplex(eta)) return false;
  // The single-exponential expansion of I_nu(z) omits a comparable
  // exponential near the imaginary axis, where eta.real vanishes and its
  // rounded sign is unreliable.  Reject a bounded neighbourhood of that
  // boundary while keeping the deep eta.real < 0 region where the omitted
  // term is exponentially small.
  if (firstKind && (std::abs(nu * eta.real()) <= 20.0)
      && (std::abs(std::arg(z)) > 0.25 * M_PI)) return false;
  const Complex seriesStep = firstKind ? rootOverOrder : -rootOverOrder;
  Complex power(1.0);
  Complex seriesSum(0.0);
  Scalar previousAbs = 0.0;
  Scalar lastAbs = 0.0;
  for (UnsignedInteger k = 1; k <= kMax; ++k)
  {
    power *= seriesStep;
    const Complex term = power * ComputeBesselU(k, inverseRoot);
    if (!isFiniteComplex(term)) return false;
    const Scalar termAbs = std::abs(term);
    if ((k > 1) && (termAbs > previousAbs)) return false;
    seriesSum += term;
    previousAbs = termAbs;
    lastAbs = termAbs;
  }
  sumValue = Complex(1.0) + seriesSum;
  if (!(std::abs(sumValue) > 0.0) || (lastAbs > 1.0e-15 * std::abs(sumValue))) return false;
#ifdef OPENTURNS_HAVE_BOOST
  leadingLog = computeUniformLeadingLog(nu, z, firstKind);
#else
  // eta is formed in double precision before multiplication by nu.  Reject
  // orders whose rounding error would exceed the targeted phase accuracy.
  const Scalar phaseScale = std::abs(eta.imag()) + std::abs(root.imag())
                            + std::abs(std::arg(scaledArgument))
                            + std::abs(std::arg(Complex(1.0) + root));
  if (!doublePhaseIsAccurate(nu, phaseScale)) return false;
  if (firstKind)
    leadingLog = eta * nu + Complex(-0.5 * std::log(nu) - 0.5 * std::log(2.0 * M_PI)) - 0.25 * std::log(turningFactor);
  else
    leadingLog = -eta * nu + Complex(-0.5 * std::log(nu) + 0.5 * std::log(M_PI / 2.0)) - 0.25 * std::log(turningFactor);
#endif
  return isFiniteComplex(leadingLog);
}

Bool computeUniformLogBesselK(const Scalar nu, const Complex & z, Complex & logK)
{
  if (z.real() < 0.0) return false;
  Complex argument = z;
  Bool conjugateResult = false;
  if ((z.real() == 0.0) && (z.imag() < 0.0))
  {
    argument = std::conj(z);
    conjugateResult = true;
  }
  Complex leadingLog;
  Complex sumValue;
  if (!computeUniformBesselTerms(nu, argument, false, 13, leadingLog, sumValue)) return false;
  logK = leadingLog + std::log(sumValue);
  if (conjugateResult) logK = std::conj(logK);
  return isFiniteComplex(logK);
}

Bool computeUniformLogBesselI(const Scalar nu, const Complex & z, Complex & logI)
{
  if (z.real() <= 0.0) return false;
  Complex leadingLog;
  Complex sumValue;
  if (!computeUniformBesselTerms(nu, z, true, 13, leadingLog, sumValue)) return false;
  logI = leadingLog + std::log(sumValue);
  return isFiniteComplex(logI);
}

Bool computePowerLogBesselI(const Scalar nu, const Complex & w, Complex & logI)
{
  Complex seriesTerm(1.0);
  Complex seriesSum(1.0);
  const Complex quarterArgumentSquared = 0.25 * w * w;
  Bool converged = false;
  for (UnsignedInteger k = 1; k < SpecFunc::MaximumIteration; ++k)
  {
    const Scalar denominator = 1.0 * k * (nu + 1.0 * k);
    if (denominator == 0.0) return false;
    seriesTerm *= quarterArgumentSquared / denominator;
    if (!isFiniteComplex(seriesTerm)) return false;
    seriesSum += seriesTerm;
    if (std::abs(seriesTerm) <= 1.0e-17 * std::abs(seriesSum))
    {
      converged = true;
      break;
    }
  }
  if (!converged || !(std::abs(seriesSum) > 0.0)) return false;
  const Complex logHalfW = std::log(w) - Complex(M_LN2);
  const Complex logPrefactor = (nu == 0.0)
                               ? Complex(0.0)
                               : nu * logHalfW - Complex(SpecFunc::LogGamma(nu + 1.0));
  logI = logPrefactor + std::log(seriesSum);
  return isFiniteComplex(logI);
}

Bool computeHankelLogBesselISeries(const Scalar nu, const Complex & w, const Scalar sign, Complex & series)
{
  const UnsignedInteger kMax = 60;
  const Scalar tolerance = 1.0e-15;
  const Scalar fourOrderSquared = 4.0 * nu * nu;
  Complex seriesTerm(1.0);
  Complex seriesSum(1.0);
  Scalar previousAbs = 1.0e300;
  Scalar lastAbs = 0.0;
  Bool decreasing = true;
  for (UnsignedInteger k = 1; k <= kMax; ++k)
  {
    const Scalar oddInteger = 1.0 * (2 * k - 1);
    seriesTerm *= Complex(sign * (fourOrderSquared - oddInteger * oddInteger)) / (Complex(1.0 * k * 8.0) * w);
    const Scalar termAbs = std::abs(seriesTerm);
    if (termAbs > previousAbs)
    {
      decreasing = false;
      break;
    }
    seriesSum += seriesTerm;
    previousAbs = termAbs;
    lastAbs = termAbs;
    if (termAbs <= 1.0e-17 * std::abs(seriesSum)) break;
  }
  if (!decreasing || !(std::abs(seriesSum) > 0.0) || (lastAbs > tolerance * std::abs(seriesSum))) return false;
  series = seriesSum;
  return isFiniteComplex(series);
}

Bool computeHankelLogBesselI(const Scalar nu, const Complex & w, Complex & logI)
{
  Complex seriesPlus;
  Complex seriesMinus;
  if (!computeHankelLogBesselISeries(nu, w, -1.0, seriesPlus)) return false;
  if (!computeHankelLogBesselISeries(nu, w, 1.0, seriesMinus)) return false;
  const Scalar reducedOrder = std::remainder(nu, 2.0);
  const Complex phase = (w.imag() >= 0.0)
                        ? Complex(0.0, 1.0) * std::exp(Complex(0.0, M_PI * reducedOrder))
                        : Complex(0.0, -1.0) * std::exp(Complex(0.0, -M_PI * reducedOrder));
  // Compute exp(-2 w) without overflowing -2*Im(w): the exponential magnitude
  // is bounded because w lies in the right half-plane, and the unit phase is
  // obtained from the double angle of the accurately reduced cos/sin(Im(w)).
  const Scalar cosW = std::cos(w.imag());
  const Scalar sinW = std::sin(w.imag());
  const Complex doubledAnglePhase(cosW * cosW - sinW * sinW, -2.0 * cosW * sinW);
  const Scalar exponentialMagnitude = std::exp(-2.0 * w.real());
  const Complex secondTerm = exponentialMagnitude * doubledAnglePhase * phase * seriesMinus;
  const Complex value = seriesPlus + secondTerm;
  if (!(std::abs(value) > 0.0)) return false;
  const Complex correction = Complex(-0.5 * std::log(2.0 * M_PI))
                             - 0.5 * std::log(w) + std::log(value);
  // Keep the exponential phase exp(i Im(w)) separate from the bounded
  // correction so that adding a large Im(w) does not discard the correction.
  const Scalar cosCorrection = std::cos(correction.imag());
  const Scalar sinCorrection = std::sin(correction.imag());
  const Scalar directionReal = cosW * cosCorrection - sinW * sinCorrection;
  const Scalar directionImaginary = sinW * cosCorrection + cosW * sinCorrection;
  const Scalar imaginaryPart = std::atan2(directionImaginary, directionReal);
  logI = Complex(w.real() + correction.real(),
                 (imaginaryPart <= -M_PI) ? M_PI : imaginaryPart);
  return isFiniteComplex(logI);
}

Bool computeLogBesselIFractional(const Scalar dnu, const Complex & w, Complex & logI)
{
  const Scalar absW = std::abs(w);
  if ((absW <= 12.0) || ((absW <= 100.0) && ((absW - w.real()) <= 12.0)))
    return computePowerLogBesselI(dnu, w, logI);
  if (computeHankelLogBesselI(dnu, w, logI)) return true;
  return computePowerLogBesselI(dnu, w, logI);
}

Bool computeLogBesselIRightHalfPlane(const Scalar nu, const Complex & w, Complex & logI)
{
  const Scalar absW = std::abs(w);
  if ((absW <= 12.0) || ((absW <= 100.0) && ((absW - w.real()) <= 12.0)))
  {
    if (computePowerLogBesselI(nu, w, logI)) return true;
  }
  if (absW > 12.0)
  {
    if (computeHankelLogBesselI(nu, w, logI)) return true;
  }
  if ((nu > 20.0) && (w.real() > 0.0))
  {
    if (computeUniformLogBesselI(nu, w, logI)) return true;
  }
  if (nu > MaximumComplexBesselRecurrenceOrder) return false;
  const UnsignedInteger n = static_cast<UnsignedInteger>(std::floor(nu + 0.5));
  Scalar dnu = nu - 1.0 * n;
  if (std::abs(dnu) <= 1.0e-15) dnu = 0.0;
  Complex logFractional;
  if (!computeLogBesselIFractional(dnu, w, logFractional)) return false;
  if (n == 0)
  {
    logI = logFractional;
    return true;
  }
  const Scalar requiredOrder = std::max(1.0 * n + 60.0, 1.5 * absW + 60.0);
  if (!(requiredOrder <= MaximumComplexBesselRecurrenceOrder)) return false;
  const UnsignedInteger recurrenceOrder = static_cast<UnsignedInteger>(requiredOrder);
  Complex nextValue(0.0);
  Complex currentValue(1.0);
  Complex logTarget(0.0);
  Bool targetFound = false;
  Scalar logScale = 0.0;
  for (UnsignedInteger k = recurrenceOrder; k > 0; --k)
  {
    if (k == n)
    {
      logTarget = std::log(currentValue) + logScale;
      targetFound = true;
    }
    const Scalar order = dnu + 1.0 * k;
    const Complex previousValue = nextValue + (Complex(2.0 * order) / w) * currentValue;
    nextValue = currentValue;
    currentValue = previousValue;
    const Scalar scale = std::max(std::abs(nextValue), std::abs(currentValue));
    if (!std::isfinite(scale) || (scale == 0.0)) return false;
    if ((scale > 1.0e100) || (scale < 1.0e-100))
    {
      nextValue /= scale;
      currentValue /= scale;
      logScale += std::log(scale);
    }
  }
  const Complex logCurrent = std::log(currentValue) + logScale;
  if (!targetFound) logTarget = logCurrent;
  logI = logFractional + (logTarget - logCurrent);
  return isFiniteComplex(logI);
}

Bool computeLogBesselKRightHalfPlane(const Scalar nu, const Complex & z, Complex & logK)
{
  const Scalar absZ = std::abs(z);
  if ((nu >= 10.0) && (absZ <= 1.0))
  {
    if (computeSmallArgumentLogBesselK(nu, z, logK)) return true;
  }
  if (absZ > 6.0)
  {
    if (computeHankelLogBesselK(nu, z, logK)) return true;
  }
  if ((nu > 20.0) && (z.real() >= 0.0))
  {
    if (computeUniformLogBesselK(nu, z, logK)) return true;
  }
  if (nu > MaximumComplexBesselRecurrenceOrder) return false;
  const UnsignedInteger n = static_cast<UnsignedInteger>(std::floor(nu + 0.5));
  Scalar dnu = nu - 1.0 * n;
  if (std::abs(dnu) <= 1.0e-15) dnu = 0.0;
  if (std::abs(std::abs(dnu) - 0.5) <= 1.0e-15)
  {
    const UnsignedInteger halfIntegerBase = static_cast<UnsignedInteger>(std::floor(nu));
    Complex logK0;
    Complex logK1;
    computeHalfIntegerLogBesselKPair(z, logK0, logK1);
    logK = recurLogBesselK(0.5, logK0, logK1, halfIntegerBase, z);
    return isFiniteComplex(logK);
  }
  if (absZ <= 2.0)
  {
    Complex logK0;
    Complex logK1;
    if (computeTemmeLogBesselKPair(dnu, z, logK0, logK1))
    {
      logK = recurLogBesselK(dnu, logK0, logK1, n, z);
      return isFiniteComplex(logK);
    }
  }
  const Scalar requiredOrder = std::max(150.0, 1.5 * absZ + 60.0);
  if (!(requiredOrder <= MaximumComplexBesselRecurrenceOrder)) return false;
  const UnsignedInteger millerOrder = static_cast<UnsignedInteger>(requiredOrder);
  Complex logK0;
  Complex logK1;
  if (!computeMillerLogBesselKPair(dnu, z, millerOrder, logK0, logK1)) return false;
  logK = recurLogBesselK(dnu, logK0, logK1, n, z);
  return isFiniteComplex(logK);
}

} // anonymous namespace

Complex SpecFunc::LogBesselK(const Scalar nuIn,
                            const Complex & z)
{
  if (!std::isfinite(nuIn)) throw InvalidArgumentException(HERE) << "Error: nu must be finite, here nu=" << nuIn;
  if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) throw InvalidArgumentException(HERE) << "Error: z must be finite, here z=" << z;
  if ((z.real() == 0.0) && (z.imag() == 0.0)) throw InvalidArgumentException(HERE) << "Error: z must be nonzero";
  if ((z.imag() == 0.0) && (z.real() < 0.0)) throw InvalidArgumentException(HERE) << "Error: z must not lie on the negative real axis, here z=" << z;
  // Reflection formula K_{-nu}(z) = K_nu(z)
  const Scalar nu = std::abs(nuIn);
  Complex logK;
  if (z.real() < 0.0)
  {
    // Analytic continuation from the right half-plane to Re(z) < 0 through
    // the upper/lower half-plane, using K_nu(z) = exp(-i s pi nu) K_nu(-z)
    // - i s pi I_nu(-z) with s = sign(Im z).
    const Complex w = -z;
    const Scalar sign = (z.imag() >= 0.0) ? 1.0 : -1.0;
    Complex logKw;
    Complex logIw;
    if (!computeLogBesselKRightHalfPlane(nu, w, logKw) || !computeLogBesselIRightHalfPlane(nu, w, logIw))
      throw InternalException(HERE) << "Error: complex LogBesselK failed to converge for nu=" << nuIn << ", z=" << z;
    const Complex termA = Complex(0.0, -sign * M_PI * std::remainder(nu, 2.0)) + logKw;
    const Complex termB = Complex(std::log(M_PI), -sign * M_PI / 2.0) + logIw;
    logK = logAddExpComplex(termA, termB);
  }
  else
  {
    if (!computeLogBesselKRightHalfPlane(nu, z, logK))
      throw InternalException(HERE) << "Error: complex LogBesselK failed to converge for nu=" << nuIn << ", z=" << z;
  }
  return normalizeComplexLog(logK);
}

// Modified second kind Bessel function of order nu: BesselK(nu, x)=\frac{\pi}{2}\frac{I_{-\nu}(x)-I_[\nu}(x)}{\sin{\nu\pi}}
Scalar SpecFunc::BesselK(const Scalar nu,
                         const Scalar x)
{
#ifdef OPENTURNS_HAVE_BOOST
  const Scalar absNu = std::abs(nu);
  const Scalar leadingLog = (absNu >= 1.0) ? -M_LN2 + SpecFunc::LogGamma(absNu) - absNu * (std::log(x) - M_LN2) : 0.0;
  if ((x > 700.0) || (leadingLog > 600.0))
  {
    const Scalar logK = LogBesselK(nu, x);
    if (logK >= LogMaxScalar) return Infinity;
    return std::exp(logK);
  }
  return boost::math::cyl_bessel_k(nu, x);
#else
  if (!(x > 0.0)) throw InvalidArgumentException(HERE) << "Error: x must be positive, here x=" << x;
  // Reflection formula
  if (nu < 0.0) return BesselK(-nu, x);
  // First the limit cases
  if ((std::abs(x) < 0.0056) && (nu == 0.0))
  {
    const Scalar logX = std::log(x);
    const Scalar x2 = 0.25 * x * x;
    return M_LN2 - logX - EulerConstant + x2 * (M_LN2 - logX + 1.0 - EulerConstant + 0.25 * x2 * (M_LN2 - logX + 1.5 - EulerConstant));
  }
  if (std::abs(x) < 1e-8) return 0.5 * std::exp(LogGamma(nu) - nu * (std::log(x) - M_LN2));
  if ((std::abs(x) > 1e4) && (x > nu)) return std::sqrt(M_PI / (2.0 * x)) * std::exp(-x);
  const Scalar logK = LogBesselK(nu, x);
  if (logK >= LogMaxScalar) return Infinity;
  return std::exp(logK);
#endif
}

// Modified second kind Bessel derivative function of order nu: BesselKDerivative(nu, x)=dBesselK(nu, x) / dx
Scalar SpecFunc::BesselKDerivative(const Scalar nu,
                                   const Scalar x)
{
#if defined(OPENTURNS_HAVE_BOOST)
  return boost::math::cyl_bessel_k_prime(nu, x);
#else
  if (x == 0.0) return LowestScalar;
  return -0.5 * (BesselK(nu - 1, x) + BesselK(nu + 1.0, x));
#endif
}

END_NAMESPACE_OPENTURNS
