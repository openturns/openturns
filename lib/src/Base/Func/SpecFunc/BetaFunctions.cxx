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
#include <algorithm>
#include <cmath>
#include <limits>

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

namespace
{
// Some C libraries flush subnormal arguments to zero in logarithms.  Scale
// positive subnormal values into the normal range before calling the
// library, preserving the exact scaling in the result.
Scalar betaLogPositive(const Scalar value)
{
  if ((value > 0.0) && (value < std::numeric_limits<Scalar>::min()))
    return std::log(value * 18446744073709551616.0) - 64.0 * M_LN2;
  return std::log(value);
}

// For subnormal arguments log(1 + x) rounds to x exactly, while a library
// that flushes subnormal inputs would return zero.
Scalar betaLog1p(const Scalar value)
{
  if ((value != 0.0) && (std::abs(value) < std::numeric_limits<Scalar>::min()))
    return value;
  return std::log1p(value);
}
} // anonymous namespace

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
  const Scalar f = std::exp(a * betaLogPositive(x) + b * betaLog1p(-x));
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

// Minimal double-double arithmetic used by the small-root inverse when the
// normalization and log(probability) nearly cancel.  Only addition,
// subtraction, multiplication, division and logarithms of positive values are
// needed.
struct DoubleDouble
{
  Scalar high;
  Scalar low;
};

DoubleDouble twoSumDoubleDouble(const Scalar first,
                                const Scalar second)
{
  const Scalar sum = first + second;
  const Scalar secondVirtual = sum - first;
  const Scalar firstVirtual = sum - secondVirtual;
  const Scalar secondRounding = second - secondVirtual;
  const Scalar firstRounding = first - firstVirtual;
  return {sum, firstRounding + secondRounding};
}

DoubleDouble addDoubleDouble(const DoubleDouble & first,
                             const DoubleDouble & second)
{
  const DoubleDouble highSum = twoSumDoubleDouble(first.high, second.high);
  const DoubleDouble lowSum = twoSumDoubleDouble(first.low, second.low);
  const Scalar combinedLow = highSum.low + lowSum.high;
  const DoubleDouble normalized = twoSumDoubleDouble(highSum.high, combinedLow);
  return twoSumDoubleDouble(normalized.high, normalized.low + lowSum.low);
}

DoubleDouble subtractDoubleDouble(const DoubleDouble & first,
                                  const DoubleDouble & second)
{
  return addDoubleDouble(first, DoubleDouble{-second.high, -second.low});
}

DoubleDouble multiplyDoubleDouble(const DoubleDouble & first,
                                  const DoubleDouble & second)
{
  const Scalar product = first.high * second.high;
  const Scalar productError = std::fma(first.high, second.high, -product);
  const Scalar lowPart = productError + first.high * second.low
                         + first.low * second.high;
  return twoSumDoubleDouble(product, lowPart);
}

// Split a positive finite double as value = mantissa * 2^exponent with
// |mantissa| in [0.5, 1).  Subnormal values are pre-scaled before std::frexp
// so that C libraries that flush subnormal inputs still return the exact
// exponent.
void splitBinaryExponent(const Scalar value,
                         Scalar & mantissa,
                         int & exponent)
{
  Scalar scaledValue = value;
  int scaleExponent = 0;
  if (value < std::numeric_limits<Scalar>::min())
  {
    scaledValue = value * 18446744073709551616.0;
    scaleExponent = -64;
  }
  int binaryExponent = 0;
  mantissa = std::frexp(scaledValue, &binaryExponent);
  exponent = binaryExponent + scaleExponent;
}

DoubleDouble divideDoubleDouble(const DoubleDouble & numerator,
                                const DoubleDouble & denominator)
{
  // Scale both operands by the same exact power of two so that subnormal
  // components keep their full multiplication residual in the compensated
  // product.  The ratio is unchanged; the larger component stays bounded.
  const Scalar numeratorScale = std::max(std::abs(numerator.high), std::abs(numerator.low));
  const Scalar denominatorScale = std::max(std::abs(denominator.high), std::abs(denominator.low));
  const Scalar maxMagnitude = std::max(numeratorScale, denominatorScale);
  DoubleDouble scaledNumerator = numerator;
  DoubleDouble scaledDenominator = denominator;
  if ((maxMagnitude > 0.0) && std::isfinite(maxMagnitude))
  {
    Scalar mantissa = 0.0;
    int binaryExponent = 0;
    splitBinaryExponent(maxMagnitude, mantissa, binaryExponent);
    const int shift = -binaryExponent;
    scaledNumerator.high = std::ldexp(numerator.high, shift);
    scaledNumerator.low = std::ldexp(numerator.low, shift);
    scaledDenominator.high = std::ldexp(denominator.high, shift);
    scaledDenominator.low = std::ldexp(denominator.low, shift);
  }
  const Scalar quotientHigh = scaledNumerator.high / scaledDenominator.high;
  const DoubleDouble quotient{quotientHigh, 0.0};
  const DoubleDouble product = multiplyDoubleDouble(scaledDenominator, quotient);
  const DoubleDouble residual = subtractDoubleDouble(scaledNumerator, product);
  const Scalar correction = residual.high / scaledDenominator.high;
  return twoSumDoubleDouble(quotientHigh, correction);
}

// Natural logarithm of a positive double, accurate to double-double.
DoubleDouble computeLogDouble(const Scalar value)
{
  Scalar mantissa = 0.0;
  int binaryExponent = 0;
  splitBinaryExponent(value, mantissa, binaryExponent);
  // Bring the mantissa near 1 so the atanh series converges rapidly.
  if (mantissa < 0.70710678118654752440)
  {
    mantissa *= 2.0;
    --binaryExponent;
  }
  const DoubleDouble offset = twoSumDoubleDouble(mantissa, -1.0);
  const DoubleDouble denominator = twoSumDoubleDouble(mantissa, 1.0);
  const DoubleDouble ratio = divideDoubleDouble(offset, denominator);
  const DoubleDouble ratioSquared = multiplyDoubleDouble(ratio, ratio);
  DoubleDouble seriesTerm = ratio;
  DoubleDouble seriesSum = ratio;
  for (UnsignedInteger k = 1; k <= 80; ++k)
  {
    seriesTerm = multiplyDoubleDouble(seriesTerm, ratioSquared);
    const Scalar divisor = 1.0 * (2 * k + 1);
    seriesSum = addDoubleDouble(seriesSum,
                                divideDoubleDouble(seriesTerm, DoubleDouble{divisor, 0.0}));
    if (std::abs(seriesTerm.high) <= 1.0e-34 * std::abs(seriesSum.high)) break;
  }
  const DoubleDouble mantissaLog = multiplyDoubleDouble(DoubleDouble{2.0, 0.0}, seriesSum);
  // Split of log(2) to double-double precision.
  const DoubleDouble logTwo{0.6931471805599453, 2.3190468138462996e-17};
  const DoubleDouble exponentTerm{1.0 * binaryExponent, 0.0};
  return addDoubleDouble(mantissaLog, multiplyDoubleDouble(exponentTerm, logTwo));
}

DoubleDouble logValueDoubleDouble(const DoubleDouble & value);

// Natural logarithm of 1 + argument, accurate to double-double for positive
// arguments.
DoubleDouble log1pDoubleDouble(const DoubleDouble & argument)
{
  // Keep non-finite arguments out of the mutually recursive logarithm path,
  // which would otherwise recurse until the stack overflows.
  if (!std::isfinite(argument.high) || !std::isfinite(argument.low))
    return {std::log1p(argument.high + argument.low), 0.0};
  if (argument.high < 0.5)
  {
    const DoubleDouble denominator = addDoubleDouble(DoubleDouble{2.0, 0.0}, argument);
    const DoubleDouble ratio = divideDoubleDouble(argument, denominator);
    const DoubleDouble ratioSquared = multiplyDoubleDouble(ratio, ratio);
    DoubleDouble seriesTerm = ratio;
    DoubleDouble seriesSum = ratio;
    for (UnsignedInteger k = 1; k <= 80; ++k)
    {
      seriesTerm = multiplyDoubleDouble(seriesTerm, ratioSquared);
      const Scalar divisor = 1.0 * (2 * k + 1);
      seriesSum = addDoubleDouble(seriesSum,
                                divideDoubleDouble(seriesTerm, DoubleDouble{divisor, 0.0}));
      if (std::abs(seriesTerm.high) <= 1.0e-34 * std::abs(seriesSum.high)) break;
    }
    return multiplyDoubleDouble(DoubleDouble{2.0, 0.0}, seriesSum);
  }
  return logValueDoubleDouble(addDoubleDouble(DoubleDouble{1.0, 0.0}, argument));
}

DoubleDouble logValueDoubleDouble(const DoubleDouble & value)
{
  if (!(value.high > 0.0) || !std::isfinite(value.high) || !std::isfinite(value.low))
    return {betaLogPositive(value.high + value.low), 0.0};
  DoubleDouble result = computeLogDouble(value.high);
  if (value.low != 0.0)
  {
    const DoubleDouble ratio = divideDoubleDouble(DoubleDouble{value.low, 0.0},
                                                  DoubleDouble{value.high, 0.0});
    result = addDoubleDouble(result, log1pDoubleDouble(ratio));
  }
  return result;
}

// log(1 + numerator / denominator) when the ratio itself may overflow.
DoubleDouble log1pRatioDoubleDouble(const Scalar numerator,
                                    const Scalar denominator)
{
  const Scalar ratio = numerator / denominator;
  if (!std::isfinite(ratio))
  {
    // Here numerator / denominator exceeds the double range, so
    // log1p(numerator / denominator) = log(numerator) - log(denominator)
    // up to a correction below double-double precision.
    return subtractDoubleDouble(computeLogDouble(numerator),
                                computeLogDouble(denominator));
  }
  const DoubleDouble ratioValue = divideDoubleDouble(DoubleDouble{numerator, 0.0},
                                                     DoubleDouble{denominator, 0.0});
  return log1pDoubleDouble(ratioValue);
}

// exp(x) - 1 to double-double precision without subtracting two nearly
// equal exponentials for a small argument.
DoubleDouble expm1DoubleDouble(const DoubleDouble & value)
{
  if (std::abs(value.high) <= 0.5)
  {
    DoubleDouble seriesSum{0.0, 0.0};
    DoubleDouble seriesTerm{value.high, value.low};
    for (UnsignedInteger k = 1; k <= 60; ++k)
    {
      seriesSum = addDoubleDouble(seriesSum, seriesTerm);
      if (std::abs(seriesTerm.high) <= 1.0e-34 * std::abs(seriesSum.high)) break;
      seriesTerm = multiplyDoubleDouble(seriesTerm, value);
      seriesTerm = divideDoubleDouble(seriesTerm, DoubleDouble{1.0 * (k + 1), 0.0});
    }
    return seriesSum;
  }
  const Scalar highExpm1 = std::expm1(value.high);
  if (!std::isfinite(highExpm1) || (highExpm1 == -1.0))
    return {highExpm1, 0.0};
  return {highExpm1 + std::exp(value.high) * value.low, 0.0};
}

// logGamma(z + a) - logGamma(z) from the Stirling expansion at fixed,
// bounded z.  Keeping z >= 32 makes the omitted Bernoulli remainder below
// double-double precision with twelve terms, and each inverse-power
// difference is evaluated as powerZ * expm1(-p log(1 + a/z)) so that it is
// proportional to a instead of cancelling two nearly equal powers.
DoubleDouble computeShiftedLogGammaDifference(const Scalar a,
                                              const Scalar z)
{
  const DoubleDouble aValue{a, 0.0};
  const DoubleDouble zValue{z, 0.0};
  const DoubleDouble zPlusA = addDoubleDouble(zValue, aValue);
  if (!std::isfinite(zPlusA.high))
    return {SpecFunc::Infinity, 0.0};
  const DoubleDouble logZ = computeLogDouble(z);
  const DoubleDouble log1pRatio = log1pRatioDoubleDouble(a, z);
  const DoubleDouble shiftedArgument = addDoubleDouble(zPlusA, DoubleDouble{-0.5, 0.0});
  const DoubleDouble logGammaDifference = subtractDoubleDouble(
      addDoubleDouble(multiplyDoubleDouble(aValue, logZ),
                      multiplyDoubleDouble(shiftedArgument, log1pRatio)),
      aValue);
  if (!std::isfinite(logGammaDifference.high) || !std::isfinite(logGammaDifference.low))
    return {logGammaDifference.high + logGammaDifference.low, 0.0};
  static const Scalar bernoulliNumerators[12] = {
    1.0, -1.0, 1.0, -1.0, 1.0, -691.0,
    1.0, -3617.0, 43867.0, -174611.0, 854513.0, -236364091.0
  };
  static const Scalar bernoulliDenominators[12] = {
    12.0, 360.0, 1260.0, 1680.0, 1188.0, 360360.0,
    156.0, 122400.0, 244188.0, 125400.0, 63756.0, 1506960.0
  };
  const DoubleDouble inverseZ = divideDoubleDouble(DoubleDouble{1.0, 0.0}, zValue);
  const DoubleDouble inverseZSquared = multiplyDoubleDouble(inverseZ, inverseZ);
  DoubleDouble powerZ = inverseZ;
  DoubleDouble shiftCorrection{0.0, 0.0};
  for (UnsignedInteger n = 0; n < 12; ++n)
  {
    const DoubleDouble coefficient = divideDoubleDouble(
        DoubleDouble{bernoulliNumerators[n], 0.0},
        DoubleDouble{bernoulliDenominators[n], 0.0});
    const DoubleDouble negativeExponent = multiplyDoubleDouble(
        DoubleDouble{-1.0 * (2 * n + 1), 0.0}, log1pRatio);
    const DoubleDouble powerDifference = multiplyDoubleDouble(
        powerZ, expm1DoubleDouble(negativeExponent));
    shiftCorrection = addDoubleDouble(shiftCorrection,
                                      multiplyDoubleDouble(coefficient, powerDifference));
    if (n + 1 < 12)
      powerZ = multiplyDoubleDouble(powerZ, inverseZSquared);
  }
  return addDoubleDouble(logGammaDifference, shiftCorrection);
}

DoubleDouble computeLogBetaNormalizationDoubleDouble(const Scalar a,
                                                     const Scalar b)
{
  // Shift the second gamma argument to a bounded 32 so that the Stirling
  // expansion converges to double-double precision in a constant number of
  // operations, independently of the shapes.
  const Scalar target = 32.0;
  UnsignedInteger shift = 0;
  if (b < target) shift = static_cast<UnsignedInteger>(std::ceil(target - b));
  const Scalar z = b + 1.0 * shift;
  DoubleDouble shiftSum{0.0, 0.0};
  for (UnsignedInteger k = 0; k < shift; ++k)
  {
    const Scalar base = b + 1.0 * k;
    shiftSum = addDoubleDouble(shiftSum, log1pRatioDoubleDouble(a, base));
  }
  DoubleDouble result{SpecFunc::LogGamma1p(a), 0.0};
  result = addDoubleDouble(result, shiftSum);
  return subtractDoubleDouble(result, computeShiftedLogGammaDifference(a, z));
}

// Exponential of a double-double value: exp(high + low) = exp(high) (1 + low)
// up to a negligible low^2 term.  Collapsing high + low first would turn the
// low part into a relative error amplified by |high| in the double root.
Scalar expDoubleDouble(const DoubleDouble & value)
{
  const Scalar highExponential = std::exp(value.high);
  if (!(highExponential > 0.0) || !std::isfinite(highExponential))
    return highExponential;
  return highExponential * (1.0 + value.low);
}

// Evaluate the small-x root expansion with double-double cancellation
// handling.  Returns true only when the short expansion is reliable to double
// precision for this probability level.
Bool computeSmallRootFromProbability(const Scalar firstShape,
                                     const Scalar secondShape,
                                     const DoubleDouble & probabilityLevel,
                                     Scalar & root)
{
  if (!(probabilityLevel.high > 0.0)) return false;
  const Scalar epsilon = SpecFunc::ScalarEpsilon;
  const Scalar denormalLogBound = betaLogPositive(std::numeric_limits<Scalar>::denorm_min()) - M_LN2;
  const DoubleDouble logProbability = logValueDoubleDouble(probabilityLevel);
  const DoubleDouble normalization = computeLogBetaNormalizationDoubleDouble(firstShape, secondShape);
  const DoubleDouble numerator = addDoubleDouble(logProbability, normalization);
  // Detect a root that overflows below the representable range before the
  // double-double division turns the infinite quotient into a NaN residual.
  const Scalar numeratorValue = numerator.high + numerator.low;
  if (std::isnan(numeratorValue)) return false;
  const Scalar logRootEstimate = numeratorValue / firstShape;
  if (!std::isfinite(logRootEstimate))
  {
    if (logRootEstimate < 0.0)
    {
      root = 0.0;
      return true;
    }
    return false;
  }
  const DoubleDouble logRoot = divideDoubleDouble(numerator, DoubleDouble{firstShape, 0.0});
  const Scalar logRootValue = logRoot.high + logRoot.low;
  if (std::isnan(logRootValue)) return false;
  if (std::isinf(logRootValue) && (logRootValue < 0.0))
  {
    root = 0.0;
    return true;
  }
  if (!std::isfinite(logRootValue)) return false;
  const Scalar ddEpsilon = epsilon * epsilon;
  const Scalar numeratorScale = std::abs(logProbability.high)
                                + std::abs(normalization.high) + 1.0;
  const Scalar gammaScale = std::abs(firstShape)
                            * (1.0 + std::abs(SpecFunc::DiGamma(std::max(secondShape, std::max(8.0, 1.0e4 * firstShape)))));
  const Scalar numeratorError = 64.0 * ddEpsilon * numeratorScale
                                + 16.0 * epsilon * gammaScale;
  const Scalar logRootError = numeratorError / firstShape
                              + 2.0 * epsilon * std::abs(logRootValue);
  if (std::abs(logRootValue) <= logRootError) return false;
  if (logRootValue > 0.0) return false;
  if (logRootValue + logRootError <= denormalLogBound)
  {
    root = 0.0;
    return true;
  }
  const Scalar candidateRoot = expDoubleDouble(logRoot);
  // First-order correction from S(x) = 1 - a (b - 1) x / (a + 1) + ...
  // The neglected quadratic term and the nonlinearity of log(1 + c x) are
  // bounded below before accepting the expansion.
  const Scalar relativeShift = (secondShape - 1.0) * candidateRoot;
  const Scalar shiftMagnitude = std::abs(relativeShift);
  const Scalar quadraticBound = shiftMagnitude * std::abs(secondShape - 2.0)
                                * candidateRoot / (2.0 * (firstShape + 2.0));
  const Scalar nonlinearBound = shiftMagnitude * shiftMagnitude;
  if ((quadraticBound <= 0.25 * epsilon) && (nonlinearBound <= 0.25 * epsilon))
  {
    root = candidateRoot + relativeShift * candidateRoot / (firstShape + 1.0);
    return true;
  }
  return false;
}

// Absolute magnitude scale of the terms combined by LogBeta(a, b), used to
// bound its rounding error.
Scalar ComputeLogBetaRoundingScale(const Scalar a,
                                   const Scalar b)
{
  const Scalar first = std::min(a, b);
  const Scalar second = std::max(a, b);
  const Scalar sum = a + b;
  if (second < 7.75)
    return 1.0 + std::abs(SpecFunc::LogGamma(first)) + std::abs(SpecFunc::LogGamma(second))
           + std::abs(SpecFunc::LogGamma(sum));
  if (first >= 7.75)
  {
    if (second < 103.25 * first)
    {
      if (!std::isfinite(sum))
      {
        const Scalar ratio = second / first;
        return 1.0 + std::abs(std::log(second))
               + first * (1.0 + std::abs(ratio * std::log(ratio))
                          + std::abs((1.0 + ratio) * std::log1p(ratio)));
      }
      return 1.0 + std::abs(std::log(second))
             + std::abs(second * std::log(second / first))
             + std::abs((sum - 0.5) * std::log1p(-second / sum));
    }
    return 1.0 + first * (1.0 + std::abs(std::log(second)))
           + std::abs(SpecFunc::LogGamma(first));
  }
  if (std::isfinite(sum))
    return 1.0 + std::abs(SpecFunc::LogGamma(first))
           + std::abs(std::log(sum))
           + std::abs(first * (1.0 - std::log(sum)))
           + std::abs((second + 0.5) * betaLog1p(-first / sum));
  const Scalar ratio = first / second;
  const Scalar logSum = std::log(second) + betaLog1p(ratio);
  return 1.0 + std::abs(SpecFunc::LogGamma(first)) + std::abs(logSum)
         + std::abs(first * (1.0 - logSum))
         + std::abs((second + 0.5) * betaLog1p(ratio));
}

// Compute log(a * B(a, b)) = logGamma(a + 1) + logGamma(b) - logGamma(a + b).
// For small a, shifting both gamma arguments by an integer avoids the
// cancellation between logGamma(b) and logGamma(a + b). The absolute error
// bound on the returned value is stored in uncertainty.
Scalar ComputeLogBetaNormalization(const Scalar a,
                                   const Scalar b,
                                   Scalar & uncertainty)
{
  const Scalar epsilon = SpecFunc::ScalarEpsilon;
  // Above this threshold, log(a) + LogBeta(a, b) keeps enough accuracy left
  // after the division by a.
  if (a > 1.0e-2)
  {
    const Scalar logA = std::log(a);
    const Scalar logBeta = SpecFunc::LogBeta(a, b);
    const Scalar value = logA + logBeta;
    uncertainty = 16.0 * epsilon
                  * (std::abs(logA) + std::abs(logBeta) + std::abs(value)
                     + ComputeLogBetaRoundingScale(a, b));
    return value;
  }
  // Keep z >= 8 for the asymptotic polygamma expansion and a / z <= 1e-4 so
  // that the cubic Taylor remainder is below 1e-15 in the log root.
  const Scalar target = std::max(8.0, 1.0e4 * a);
  UnsignedInteger shift = 0;
  if (b < target) shift = static_cast<UnsignedInteger>(std::ceil(target - b));
  const Scalar z = b + 1.0 * shift;
  const Scalar inverseZ = 1.0 / z;
  const Scalar inverseZ2 = inverseZ * inverseZ;
  // psi''(z) = -1/z^2 - 1/z^3 - 1/(2 z^4) + 1/(6 z^6) - 1/(6 z^8) + O(1/z^10)
  const Scalar inverseZ3 = inverseZ2 * inverseZ;
  const Scalar inverseZ4 = inverseZ2 * inverseZ2;
  const Scalar inverseZ5 = inverseZ4 * inverseZ;
  const Scalar inverseZ7 = inverseZ5 * inverseZ2;
  const Scalar inverseZ9 = inverseZ7 * inverseZ2;
  const Scalar secondDerivative = -inverseZ2 * (1.0 + inverseZ + 0.5 * inverseZ2 - inverseZ4 / 6.0 + (inverseZ4 * inverseZ2) / 6.0);
  // psi'''(z) = 2/z^3 + 3/z^4 + 2/z^5 - 1/z^7 + 4/(3 z^9) + O(1/z^11)
  const Scalar thirdDerivative = 2.0 * inverseZ3 + 3.0 * inverseZ4
                                 + 2.0 * inverseZ5 - inverseZ7
                                 + (4.0 / 3.0) * inverseZ9;
  const Scalar linearTerm = a * SpecFunc::DiGamma(z);
  const Scalar quadraticTerm = 0.5 * a * a * SpecFunc::TriGamma(z);
  const Scalar cubicTerm = (a * a * a / 6.0) * secondDerivative;
  const Scalar quarticTerm = (a * a * a * a / 24.0) * thirdDerivative;
  const Scalar logGammaShift = linearTerm + quadraticTerm + cubicTerm + quarticTerm;
  const Scalar termScale = std::abs(linearTerm) + std::abs(quadraticTerm)
                           + std::abs(cubicTerm) + std::abs(quarticTerm);
  Scalar shiftSum = 0.0;
  Scalar compensation = 0.0;
  Scalar shiftSumUncertainty = 0.0;
  for (UnsignedInteger k = 0; k < shift; ++k)
  {
    const Scalar base = b + 1.0 * k;
    const Scalar ratio = a / base;
    // log1p is accurate for finite ratios; the difference of logarithms
    // remains the overflow-safe fallback when a / base overflows.
    const Scalar term = std::isfinite(ratio) ? betaLog1p(ratio) : betaLogPositive(base + a) - betaLogPositive(base);
    const Scalar termErrorScale = std::isfinite(ratio)
                                  ? std::abs(term)
                                  : std::abs(betaLogPositive(base + a)) + std::abs(betaLogPositive(base)) + std::abs(term);
    shiftSumUncertainty += 8.0 * epsilon * termErrorScale;
    const Scalar corrected = term - compensation;
    const Scalar updated = shiftSum + corrected;
    compensation = (updated - shiftSum) - corrected;
    shiftSum = updated;
  }
  shiftSumUncertainty += 2.0 * epsilon * std::abs(shiftSum);
  const Scalar logGamma1pValue = SpecFunc::LogGamma1p(a);
  const Scalar value = logGamma1pValue - logGammaShift + shiftSum;
  // Omitted Taylor term |a^5/120 psi''''(z)| <= |a| (a / z)^4 / 10 for z >= 8.
  const Scalar scaledOrder = a / z;
  const Scalar scaledOrder2 = scaledOrder * scaledOrder;
  const Scalar remainderBound = 0.1 * std::abs(a) * scaledOrder2 * scaledOrder2;
  const Scalar accumulationScale = std::abs(logGamma1pValue) + std::abs(logGammaShift) + std::abs(shiftSum);
  uncertainty = remainderBound
                + 16.0 * epsilon * (std::abs(a) + termScale + std::abs(logGamma1pValue))
                + shiftSumUncertainty
                + 4.0 * epsilon * accumulationScale;
  return value;
}

#ifndef OPENTURNS_HAVE_BOOST
// Continued fraction of the regularized incomplete beta integral evaluated in
// double-double arithmetic, so that the residual of the inverse root finder is
// not limited by the scalar rounding of the beta value.
DoubleDouble regularizedIncompleteBetaContinuedFractionDoubleDouble(const Scalar a,
                                                                    const Scalar b,
                                                                    const Scalar x)
{
  const Scalar epsilon = SpecFunc::Precision * SpecFunc::Precision;
  const DoubleDouble aValue{a, 0.0};
  const DoubleDouble bValue{b, 0.0};
  const DoubleDouble xValue{x, 0.0};
  const DoubleDouble aPb = addDoubleDouble(aValue, bValue);
  const DoubleDouble aP1 = addDoubleDouble(aValue, DoubleDouble{1.0, 0.0});
  const DoubleDouble aM1 = addDoubleDouble(aValue, DoubleDouble{-1.0, 0.0});
  DoubleDouble c{1.0, 0.0};
  DoubleDouble d = subtractDoubleDouble(DoubleDouble{1.0, 0.0},
                                        divideDoubleDouble(multiplyDoubleDouble(aPb, xValue), aP1));
  if (std::abs(d.high) + std::abs(d.low) < epsilon) d = DoubleDouble{epsilon, 0.0};
  DoubleDouble value = divideDoubleDouble(c, d);
  for (UnsignedInteger k = 1; k <= SpecFunc::MaximumIteration; ++k)
  {
    const Scalar kScalar = 1.0 * k;
    const Scalar k2Scalar = 2.0 * kScalar;
    const DoubleDouble kValue{kScalar, 0.0};
    const DoubleDouble k2Value{k2Scalar, 0.0};
    DoubleDouble aK = divideDoubleDouble(
        multiplyDoubleDouble(multiplyDoubleDouble(kValue, subtractDoubleDouble(kValue, bValue)), xValue),
        multiplyDoubleDouble(addDoubleDouble(aM1, k2Value), addDoubleDouble(aValue, k2Value)));
    d = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, divideDoubleDouble(aK, d));
    if (std::abs(d.high) + std::abs(d.low) < epsilon) d = DoubleDouble{epsilon, 0.0};
    c = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, divideDoubleDouble(aK, c));
    if (std::abs(c.high) + std::abs(c.low) < epsilon) c = DoubleDouble{epsilon, 0.0};
    DoubleDouble delta = divideDoubleDouble(c, d);
    value = multiplyDoubleDouble(value, delta);
    const DoubleDouble firstDifference = subtractDoubleDouble(delta, DoubleDouble{1.0, 0.0});
    if (std::abs(firstDifference.high) + std::abs(firstDifference.low) <= epsilon) break;
    aK = divideDoubleDouble(
        multiplyDoubleDouble(multiplyDoubleDouble(addDoubleDouble(aValue, kValue),
                                                  addDoubleDouble(aPb, kValue)), xValue),
        multiplyDoubleDouble(addDoubleDouble(aValue, k2Value), addDoubleDouble(aP1, k2Value)));
    d = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, divideDoubleDouble(aK, d));
    if (std::abs(d.high) + std::abs(d.low) < epsilon) d = DoubleDouble{epsilon, 0.0};
    c = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, divideDoubleDouble(aK, c));
    if (std::abs(c.high) + std::abs(c.low) < epsilon) c = DoubleDouble{epsilon, 0.0};
    delta = divideDoubleDouble(c, d);
    value = multiplyDoubleDouble(value, delta);
    const DoubleDouble secondDifference = subtractDoubleDouble(delta, DoubleDouble{1.0, 0.0});
    if (std::abs(secondDifference.high) + std::abs(secondDifference.low) <= epsilon) break;
  }
  return value;
}

// Logarithm of the direct continued-fraction representation
//   CF(a, b, x) * exp(a log(x) + b log(1 - x) - log(a B(a, b)))
// where a B(a, b) is the beta normalization.  Evaluating the logarithm rather
// than the value keeps absolute accuracy even when the value is close to one.
DoubleDouble logDirectRegularizedIncompleteBeta(const Scalar a,
                                                const Scalar b,
                                                const Scalar x)
{
  const DoubleDouble continuedFraction = regularizedIncompleteBetaContinuedFractionDoubleDouble(a, b, x);
  const DoubleDouble logContinuedFraction = logValueDoubleDouble(continuedFraction);
  const DoubleDouble logX = logValueDoubleDouble(DoubleDouble{x, 0.0});
  const DoubleDouble oneMinusX = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, DoubleDouble{x, 0.0});
  const DoubleDouble logOneMinusX = logValueDoubleDouble(oneMinusX);
  const DoubleDouble logKernel = addDoubleDouble(
      multiplyDoubleDouble(DoubleDouble{a, 0.0}, logX),
      multiplyDoubleDouble(DoubleDouble{b, 0.0}, logOneMinusX));
  return subtractDoubleDouble(addDoubleDouble(logContinuedFraction, logKernel),
                              computeLogBetaNormalizationDoubleDouble(a, b));
}
#endif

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
  // Exact symmetry of Beta(a, a) around its median, valid for both tails.
  if ((a == b) && (x == 0.5)) return 0.5;
  // Closed forms for unit shapes avoid the small-root expansion and its
  // normalization cost entirely, including for swapped tails.
  if (a == 1.0)
  {
    if (tail)
    {
      const Scalar logX = (x > 0.5) ? betaLog1p(x - 1.0) : betaLogPositive(x);
      return -std::expm1(logX / b);
    }
    return -std::expm1(betaLog1p(-x) / b);
  }
  if (b == 1.0)
  {
    if (tail) return std::exp(betaLog1p(-x) / a);
    const Scalar logX = (x > 0.5) ? betaLog1p(x - 1.0) : betaLogPositive(x);
    return std::exp(logX / a);
  }
  const Scalar epsilon = SpecFunc::ScalarEpsilon;
  const Scalar denormalLogBound = betaLogPositive(std::numeric_limits<Scalar>::denorm_min()) - M_LN2;
  if (!tail && (x > 0.0) && ((a < 1.0) || (x <= SpecFunc::MinScalar)))
  {
    // For a small root, the small-x expansion
    // I_x(a, b) = x^a / (a B(a, b)) * (1 + O((b - 1) x)) is exact to double precision
    Scalar normalizationUncertainty = 0.0;
    const Scalar logX = betaLogPositive(x);
    const Scalar normalization = ComputeLogBetaNormalization(a, b, normalizationUncertainty);
    const Scalar numerator = logX + normalization;
    const Scalar numeratorUncertainty = normalizationUncertainty
                                        + 2.0 * epsilon * (std::abs(logX) + std::abs(numerator));
    const Scalar logRoot = numerator / a;
    const Scalar logRootUncertainty = numeratorUncertainty / a
                                      + 2.0 * epsilon * std::abs(logRoot);
    if (logRoot <= 0.0)
    {
      // If even the upper bound is in the underflow range, the root rounds to
      // zero regardless of the normalization rounding.
      if (logRoot + logRootUncertainty <= denormalLogBound) return 0.0;
      const Scalar root = std::exp(logRoot);
      const Scalar relativeShiftMagnitude = std::abs(b - 1.0) * root;
      if (relativeShiftMagnitude <= std::sqrt(epsilon))
      {
        if ((relativeShiftMagnitude <= epsilon)
            && (logRootUncertainty <= 4.0 * epsilon * std::max(1.0, std::abs(logRoot))))
          return root;
        // Keep relative accuracy for a representable small root when the
        // scalar uncertainty estimate rejects the shortcut.
        if (a > 1.0e-2)
        {
          Scalar doubleDoubleRoot = 0.0;
          if (computeSmallRootFromProbability(a, b, DoubleDouble{x, 0.0}, doubleDoubleRoot))
            return doubleDoubleRoot;
        }
      }
    }
    // Resolve a cancelled normalization with double-double arithmetic.
    if (a <= 1.0e-2)
    {
      Scalar doubleDoubleRoot = 0.0;
      if (computeSmallRootFromProbability(a, b, DoubleDouble{x, 0.0}, doubleDoubleRoot))
        return doubleDoubleRoot;
    }
    if (b <= 1.0e-2)
    {
      const DoubleDouble complementProbability = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, DoubleDouble{x, 0.0});
      Scalar complementRoot = 0.0;
      if (computeSmallRootFromProbability(b, a, complementProbability, complementRoot))
        return 1.0 - complementRoot;
    }
  }
  if (tail && (x > 0.0) && ((b < 1.0) || (x <= SpecFunc::MinScalar)))
  {
    // Same expansion for the complementary root y = 1 - x, with I_y(b, a)
    Scalar normalizationUncertainty = 0.0;
    const Scalar logX = betaLogPositive(x);
    const Scalar normalization = ComputeLogBetaNormalization(b, a, normalizationUncertainty);
    const Scalar numerator = logX + normalization;
    const Scalar numeratorUncertainty = normalizationUncertainty
                                        + 2.0 * epsilon * (std::abs(logX) + std::abs(numerator));
    const Scalar logTail = numerator / b;
    const Scalar logTailUncertainty = numeratorUncertainty / b
                                      + 2.0 * epsilon * std::abs(logTail);
    if (logTail <= 0.0)
    {
      if (logTail + logTailUncertainty <= denormalLogBound) return 1.0;
      const Scalar complement = std::exp(logTail);
      const Scalar relativeShiftMagnitude = std::abs(a - 1.0) * complement;
      if (relativeShiftMagnitude <= std::sqrt(epsilon))
      {
        if ((relativeShiftMagnitude <= epsilon)
            && (logTailUncertainty <= 4.0 * epsilon * std::max(1.0, std::abs(logTail))))
          return 1.0 - complement;
        if (b > 1.0e-2)
        {
          Scalar doubleDoubleTailRoot = 0.0;
          if (computeSmallRootFromProbability(b, a, DoubleDouble{x, 0.0}, doubleDoubleTailRoot))
            return 1.0 - doubleDoubleTailRoot;
        }
      }
    }
    if (b <= 1.0e-2)
    {
      Scalar doubleDoubleTailRoot = 0.0;
      if (computeSmallRootFromProbability(b, a, DoubleDouble{x, 0.0}, doubleDoubleTailRoot))
        return 1.0 - doubleDoubleTailRoot;
    }
    if (a <= 1.0e-2)
    {
      const DoubleDouble complementProbability = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, DoubleDouble{x, 0.0});
      Scalar doubleDoubleLowerRoot = 0.0;
      if (computeSmallRootFromProbability(a, b, complementProbability, doubleDoubleLowerRoot))
        return doubleDoubleLowerRoot;
    }
  }
#ifdef OPENTURNS_HAVE_BOOST
  return (tail ? boost::math::ibetac_inv(a, b, x) : boost::math::ibeta_inv(a, b, x));
#else
  Scalar lower = 0.0;
  Scalar betaLower = tail ? 1.0 : 0.0;
  Scalar upper = 1.0;
  const Bool lowerLessThanX = betaLower < x;
  const DoubleDouble logProbability = logValueDoubleDouble(DoubleDouble{x, 0.0});
  const DoubleDouble complementProbability = subtractDoubleDouble(DoubleDouble{1.0, 0.0}, DoubleDouble{x, 0.0});
  const DoubleDouble logComplementProbability = logValueDoubleDouble(complementProbability);
  for (UnsignedInteger k = 0; k < SpecFunc::MaximumIteration; ++k)
  {
    const Scalar scale = std::max(upper, lower);
    if ((upper - lower) <= 0.25 * SpecFunc::ScalarEpsilon * scale) break;
    const Scalar middle = 0.5 * (lower + upper);
    // Stop once the bracket has no representable interior point, which also
    // bounds the loop for subnormal roots.
    if ((middle == lower) || (middle == upper)) break;
    const Bool directBranch = middle * (a + b + 2.0) < a + 1.0;
    Bool middleLessThanX = false;
    if (!tail)
    {
      if (directBranch)
      {
        const DoubleDouble logP = logDirectRegularizedIncompleteBeta(a, b, middle);
        const DoubleDouble difference = subtractDoubleDouble(logP, logProbability);
        middleLessThanX = (difference.high < 0.0)
                          || ((difference.high == 0.0) && (difference.low < 0.0));
      }
      else
      {
        const DoubleDouble logQ = logDirectRegularizedIncompleteBeta(b, a, 1.0 - middle);
        const DoubleDouble difference = subtractDoubleDouble(logQ, logComplementProbability);
        middleLessThanX = (difference.high > 0.0)
                          || ((difference.high == 0.0) && (difference.low > 0.0));
      }
    }
    else if (directBranch)
    {
      const DoubleDouble logP = logDirectRegularizedIncompleteBeta(a, b, middle);
      const DoubleDouble difference = subtractDoubleDouble(logP, logComplementProbability);
      middleLessThanX = (difference.high > 0.0)
                        || ((difference.high == 0.0) && (difference.low > 0.0));
    }
    else
    {
      const DoubleDouble logQ = logDirectRegularizedIncompleteBeta(b, a, 1.0 - middle);
      const DoubleDouble difference = subtractDoubleDouble(logQ, logProbability);
      middleLessThanX = (difference.high < 0.0)
                        || ((difference.high == 0.0) && (difference.low < 0.0));
    }
    if (middleLessThanX == lowerLessThanX) lower = middle;
    else upper = middle;
  } // Bisection loop
  return 0.5 * (lower + upper);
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
  const Scalar logKernel = a * betaLogPositive(x) + b * betaLog1p(-x);
  if (x * (a + b + 2) < a + 1.0)
  {
    Scalar normalizationUncertainty = 0.0;
    const Scalar normalization = ComputeLogBetaNormalization(a, b, normalizationUncertainty);
    return RegularizedIncompleteBetaContinuedFraction(a, b, x) * std::exp(logKernel - normalization);
  }
  Scalar normalizationUncertainty = 0.0;
  const Scalar normalization = ComputeLogBetaNormalization(b, a, normalizationUncertainty);
  return 1.0 - RegularizedIncompleteBetaContinuedFraction(b, a, 1.0 - x) * std::exp(logKernel - normalization);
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
  const Scalar logKernel = a * betaLogPositive(x) + b * betaLog1p(-x);
  if (x * (a + b + 2) < a + 1.0)
  {
    Scalar normalizationUncertainty = 0.0;
    const Scalar normalization = ComputeLogBetaNormalization(a, b, normalizationUncertainty);
    return 1.0 - RegularizedIncompleteBetaContinuedFraction(a, b, x) * std::exp(logKernel - normalization);
  }
  Scalar normalizationUncertainty = 0.0;
  const Scalar normalization = ComputeLogBetaNormalization(b, a, normalizationUncertainty);
  return RegularizedIncompleteBetaContinuedFraction(b, a, 1.0 - x) * std::exp(logKernel - normalization);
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
