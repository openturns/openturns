//                                               -*- C++ -*-
/**
 *  @brief The Trapezoidal distribution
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
#include "openturns/Trapezoidal.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Distribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Trapezoidal)

static const Factory<Trapezoidal> Factory_Trapezoidal;

/* Default constructor */
Trapezoidal::Trapezoidal()
  : DistributionImplementation()
  , a_(-2.0)
  , b_(-1.0)
  , c_(1.0)
  , d_(2.0)
{
  setName("Trapezoidal");
  update();
}

/* Parameters constructor */
Trapezoidal::Trapezoidal(const Scalar a,
                         const Scalar b,
                         const Scalar c,
                         const Scalar d)
  : DistributionImplementation()
  , a_(a)
  , b_(b)
  , c_(c)
  , d_(d)
{
  setName("Trapezoidal");
  update();
}

/* Comparison operator */
Bool Trapezoidal::operator ==(const Trapezoidal & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (a_ == other.a_) && (b_ == other.b_) && (c_ == other.c_) && (d_ == other.d_);
}

Bool Trapezoidal::equals(const DistributionImplementation & other) const
{
  const Trapezoidal* p_other = dynamic_cast<const Trapezoidal*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Trapezoidal::__repr__() const
{
  OSS oss;
  oss << "class=" << Trapezoidal::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " a=" << a_
      << " b=" << b_
      << " c=" << c_
      << " d=" << d_
      << " h=" << h_;
  return oss;
}

String Trapezoidal::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "(a = " << a_ << ", b = " << b_ << ", c = " << c_ << ", d = " << d_ << ")";
  return oss;
}

/* Virtual constructor */
Trapezoidal * Trapezoidal::clone() const
{
  return new Trapezoidal(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void Trapezoidal::computeRange()
{
  setRange(Interval(a_, d_));
}


/* Get one realization of the distribution */
Point Trapezoidal::getRealization() const
{
  return Point(1, computeScalarQuantile(RandomGenerator::Generate()));
}


/* Get the DDF of the distribution */
Point Trapezoidal::computeDDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];

  if ((a_ < x) && (x < b_)) return Point(1, h_ / (b_ - a_));
  if ((c_ < x) && (x < d_)) return Point(1, -h_ / (d_ - c_));
  return Point(1, 0.0);
}


/* Get the PDF of the distribution */
Scalar Trapezoidal::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];

  if (x < a_) return 0.0;
  // Will never go there if a_ == b_
  if (x < b_) return h_ * (x - a_) / (b_ - a_);
  if (x < c_) return h_;
  // Will never go there if c_ == d_
  if (x < d_) return h_ * (d_ - x) / (d_ - c_);
  if ((c_ == d_) && (x == d_)) return h_;
  return 0.0;
}

/* Get the CDF of the distribution */
Scalar Trapezoidal::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if (x <= a_) return 0.0;
  // Will never go there if a_ == b_
  if (x < b_) return 0.5 * h_ * ( (x - a_) * (x - a_) / (b_ - a_) );
  if (x < c_) return 0.5 * h_ * (2.0 * x - a_ - b_);
  // Will never go there if c_ == d_
  if (x < d_) return 1.0 - 0.5 * h_ * (x - d_) * (x - d_) / (d_ - c_);
  return 1.0;
}

namespace
{
// A double-double value high + low used to carry the rounding residual of the
// endpoint differences through the phase computations.
struct CompensatedScalar
{
  Scalar high;
  Scalar low;
};

// Error-free difference first - second as high + low (Knuth TwoDiff).
CompensatedScalar subtractExact(const Scalar first,
                                const Scalar second)
{
  const Scalar high = first - second;
  const Scalar secondVirtual = first - high;
  const Scalar firstVirtual = high + secondVirtual;
  const Scalar secondRounding = secondVirtual - second;
  const Scalar firstRounding = first - firstVirtual;
  return {high, firstRounding + secondRounding};
}

CompensatedScalar addCompensated(const CompensatedScalar & first,
                                 const CompensatedScalar & second)
{
  const Scalar highSum = first.high + second.high;
  const Scalar secondVirtual = highSum - first.high;
  const Scalar firstVirtual = highSum - secondVirtual;
  const Scalar secondRounding = second.high - secondVirtual;
  const Scalar firstRounding = first.high - firstVirtual;
  const Scalar lowSum = firstRounding + secondRounding + first.low + second.low;
  const Scalar high = highSum + lowSum;
  const Scalar lowVirtual = high - highSum;
  const Scalar highVirtual = high - lowVirtual;
  const Scalar low = (highSum - highVirtual) + (lowSum - lowVirtual);
  return {high, low};
}

CompensatedScalar multiplyCompensated(const CompensatedScalar & first,
                                      const CompensatedScalar & second)
{
  const Scalar product = first.high * second.high;
  const Scalar productError = std::fma(first.high, second.high, -product);
  const Scalar lowSum = productError + first.high * second.low
                        + first.low * second.high;
  const Scalar high = product + lowSum;
  const Scalar lowVirtual = high - product;
  const Scalar highVirtual = high - lowVirtual;
  const Scalar low = (product - highVirtual) + (lowSum - lowVirtual);
  return {high, low};
}

CompensatedScalar divideCompensated(const CompensatedScalar & numerator,
                                    const CompensatedScalar & denominator)
{
  const Scalar quotient = numerator.high / denominator.high;
  // Evaluate the residuals with fused operations so that a leading product
  // rounding above the maximum finite scalar never materializes as infinity.
  const Scalar leadingResidual = std::fma(-quotient, denominator.high, numerator.high);
  const Scalar lowResidual = std::fma(-quotient, denominator.low, numerator.low);
  const CompensatedScalar remainder = addCompensated(CompensatedScalar{leadingResidual, 0.0},
                                                     CompensatedScalar{lowResidual, 0.0});
  const Scalar correction = remainder.high / denominator.high;
  const Scalar high = quotient + correction;
  const Scalar correctionVirtual = high - quotient;
  const Scalar quotientVirtual = high - correctionVirtual;
  const Scalar low = (quotient - quotientVirtual) + (correction - correctionVirtual);
  return {high, low};
}

// sinc(x) = sin(x) / x with its Taylor expansion near zero
Scalar computeSinc(const Scalar x)
{
  if (std::abs(x) < 1.0e-4)
  {
    const Scalar square = x * x;
    return 1.0 - square / 6.0 + square * square / 120.0;
  }
  return std::sin(x) / x;
}

// (sinc(x) - cos(x)) / x with its Taylor expansion near zero
Scalar computeSincMinusCosOverX(const Scalar x)
{
  const Scalar square = x * x;
  if (std::abs(x) <= 0.5)
  {
    return x * (1.0 / 3.0 + square * (-1.0 / 30.0 + square * (1.0 / 840.0
               + square * (-1.0 / 45360.0 + square * (1.0 / 3991680.0
               + square * (-1.0 / 518918400.0 + square / 93405312000.0))))));
  }
  return (computeSinc(x) - std::cos(x)) / x;
}

// Binary digits of 1/(2*pi) after the binary point, stored most significant
// word first. 2304 bits cover the largest product of two binary64 values: a
// 106-bit significand shifted by at most 1942 bits, plus the 192-bit window
// extracted by the Payne-Hanek reduction below. The reduction follows M. Payne
// and R. Hanek, "Radian reduction for trigonometric functions", SIGNUM
// Newsletter, 18(1), 19-24, 1983, and the fdlibm __kernel_rem_pio2 layout.
const Unsigned64BitsInteger InvTwoPiWords[36] = {
  0x28be60db9391054aULL, 0x7f09d5f47d4d3770ULL, 0x36d8a5664f10e410ULL,
  0x7f9458eaf7aef158ULL, 0x6dc91b8e909374b8ULL, 0x01924bba82746487ULL,
  0x3f877ac72c4a69cfULL, 0xba208d7d4baed121ULL, 0x3a671c09ad17df90ULL,
  0x4e64758e60d4ce7dULL, 0x272117e2ef7e4a0eULL, 0xc7fe25fff7816603ULL,
  0xfbcbc462d6829b47ULL, 0xdb4d9fb3c9f2c26dULL, 0xd3d18fd9a797fa8bULL,
  0x5d49eeb1faf97c5eULL, 0xcf41ce7de294a4baULL, 0x9afed7ec47e35742ULL,
  0x1580cc11bf1edaeaULL, 0xfc33ef0826bd0d87ULL, 0x6a78e45857b986c2ULL,
  0x19666157c5281a10ULL, 0x237ff620135cc9ccULL, 0x41818555b29cea32ULL,
  0x58389ef0231ad1f1ULL, 0x0670d9f3773a024aULL, 0xa0d6711da2e58729ULL,
  0xb76bd13455c6414fULL, 0xa97fc1c14fdf8cfaULL, 0x0cb0b793e60c9f6eULL,
  0xf0cf49bbdac797beULL, 0x27ce87cd72bc9fc7ULL, 0x61fc48641f1f091aULL,
  0xbe9bb55dcb4c10ceULL, 0xc571852d674670f0ULL, 0xb12b50534b174003ULL,
};

// Reduce |first * second| modulo 2*pi when the product overflows the scalar
// range, without requiring a wider exponent range. The exact product is
// written as M * 2^productShift with a 106-bit integer M; a Payne-Hanek bit
// window of 1/(2*pi) starting at productShift gives the fractional part of
// product/(2*pi), which is mapped back to a phase in [0, 2*pi). On return
// reduced.high + reduced.low is that phase and |first * second| = mantissa *
// 2^exponent.
CompensatedScalar reduceOverflowingProduct(const Scalar first,
                                           const Scalar second,
                                           Scalar & mantissa,
                                           SignedInteger & exponent)
{
  // The int exponents are required by std::frexp.
  int firstExponent = 0;
  int secondExponent = 0;
  const Scalar firstMantissa = std::frexp(std::abs(first), &firstExponent);
  const Scalar secondMantissa = std::frexp(std::abs(second), &secondExponent);
  const Scalar mantissaProduct = firstMantissa * secondMantissa;
  mantissa = mantissaProduct + std::fma(firstMantissa, secondMantissa, -mantissaProduct);
  const SignedInteger totalExponent = static_cast<SignedInteger>(firstExponent)
                                      + static_cast<SignedInteger>(secondExponent);
  exponent = totalExponent;
  // Both factors are normal here: a product overflows only when both factors
  // exceed one. Their 53-bit significands form a 106-bit integer product.
  const Unsigned64BitsInteger firstSignificand =
      static_cast<Unsigned64BitsInteger>(std::ldexp(firstMantissa, 53));
  const Unsigned64BitsInteger secondSignificand =
      static_cast<Unsigned64BitsInteger>(std::ldexp(secondMantissa, 53));
  const Unsigned64BitsInteger mask = 0xffffffffULL;
  const Unsigned64BitsInteger firstLow = firstSignificand & mask;
  const Unsigned64BitsInteger firstHigh = firstSignificand >> 32;
  const Unsigned64BitsInteger secondLow = secondSignificand & mask;
  const Unsigned64BitsInteger secondHigh = secondSignificand >> 32;
  const Unsigned64BitsInteger lowProduct = firstLow * secondLow;
  const Unsigned64BitsInteger middleProduct = firstHigh * secondLow + firstLow * secondHigh;
  const Unsigned64BitsInteger highProduct = firstHigh * secondHigh;
  Unsigned64BitsInteger mantissaLimbs[4] = {0, 0, 0, 0};
  mantissaLimbs[0] = lowProduct & mask;
  Unsigned64BitsInteger carry = lowProduct >> 32;
  Unsigned64BitsInteger current = middleProduct + carry;
  mantissaLimbs[1] = current & mask;
  carry = current >> 32;
  current = highProduct + carry;
  mantissaLimbs[2] = current & mask;
  mantissaLimbs[3] = current >> 32;

  const SignedInteger productShift = totalExponent - 106;
  const UnsignedInteger skippedBits = static_cast<UnsignedInteger>(productShift);
  const UnsignedInteger wordIndex = skippedBits / 64;
  const UnsignedInteger bitOffset = skippedBits % 64;
  Unsigned64BitsInteger window[3] = {0, 0, 0};
  if (bitOffset == 0)
  {
    window[0] = InvTwoPiWords[wordIndex];
    window[1] = InvTwoPiWords[wordIndex + 1];
    window[2] = InvTwoPiWords[wordIndex + 2];
  }
  else
  {
    const UnsignedInteger inverseOffset = 64 - bitOffset;
    window[0] = (InvTwoPiWords[wordIndex] << bitOffset)
                | (InvTwoPiWords[wordIndex + 1] >> inverseOffset);
    window[1] = (InvTwoPiWords[wordIndex + 1] << bitOffset)
                | (InvTwoPiWords[wordIndex + 2] >> inverseOffset);
    window[2] = (InvTwoPiWords[wordIndex + 2] << bitOffset)
                | (InvTwoPiWords[wordIndex + 3] >> inverseOffset);
  }
  const Unsigned64BitsInteger windowLimbs[6] = {
    window[2] & mask, window[2] >> 32,
    window[1] & mask, window[1] >> 32,
    window[0] & mask, window[0] >> 32
  };
  // Low 192 bits of M times the 192-bit bit window.
  Unsigned64BitsInteger fractionLimbs[6] = {0, 0, 0, 0, 0, 0};
  for (UnsignedInteger i = 0; i < 4; ++i)
  {
    Unsigned64BitsInteger productCarry = 0;
    for (UnsignedInteger j = 0; i + j < 6; ++j)
    {
      const Unsigned64BitsInteger total = productCarry
                                          + mantissaLimbs[i] * windowLimbs[j]
                                          + fractionLimbs[i + j];
      fractionLimbs[i + j] = total & mask;
      productCarry = total >> 32;
    }
  }
  CompensatedScalar fraction{0.0, 0.0};
  for (UnsignedInteger index = 0; index < 6; ++index)
  {
    const UnsignedInteger limb = 5 - index;
    const SignedInteger scale = 32 * static_cast<SignedInteger>(limb) - 192;
    const Scalar term = std::ldexp(1.0 * fractionLimbs[limb], static_cast<int>(scale));
    fraction = addCompensated(fraction, CompensatedScalar{term, 0.0});
  }
  static const CompensatedScalar twoPi{6.283185307179586, 2.4492935982947064e-16};
  return multiplyCompensated(fraction, twoPi);
}

// exp(i * first * second) for a product beyond the scalar range. The exact
// product and its fma residual are formed in the wider long double range, so
// the trigonometric argument reduction still sees finite arguments.
Complex computeWideProductPhase(const Scalar first,
                                const Scalar second)
{
  const long double wideFirst = first;
  const long double wideSecond = second;
  const long double wideProduct = wideFirst * wideSecond;
  if (!std::isfinite(wideProduct))
  {
    if (!std::isfinite(first) || !std::isfinite(second)) return Complex(0.0);
    if ((first == 0.0) || (second == 0.0)) return Complex(1.0);
    Scalar mantissa = 0.0;
    SignedInteger exponent = 0;
    const CompensatedScalar reduced = reduceOverflowingProduct(first, second, mantissa, exponent);
    const Complex direction = Complex(std::cos(reduced.high), std::sin(reduced.high))
                              * Complex(std::cos(reduced.low), std::sin(reduced.low));
    return ((first < 0.0) != (second < 0.0)) ? std::conj(direction) : direction;
  }
  const long double wideError = std::fma(wideFirst, wideSecond, -wideProduct);
  const Complex productDirection(std::cos(wideProduct), std::sin(wideProduct));
  if (wideError == 0.0L)
    return productDirection;
  return productDirection * Complex(std::cos(wideError), std::sin(wideError));
}

// exp(i * first * second) with the exact product split into its rounded value
// and fma residual, avoiding a large phase rounding before trigonometric
// argument reduction.
Complex computeExactProductPhase(const Scalar first,
                                 const Scalar second)
{
  const Scalar product = first * second;
  if (!std::isfinite(product))
    return computeWideProductPhase(first, second);
  const Scalar productError = std::fma(first, second, -product);
  const Complex productDirection(std::cos(product), std::sin(product));
  if (productError == 0.0)
    return productDirection;
  return productDirection * Complex(std::cos(productError), std::sin(productError));
}

// exp(i * first * second) for a compensated first argument.
Complex computeExactProductPhase(const CompensatedScalar & first,
                                 const Scalar second)
{
  if (first.low == 0.0)
    return computeExactProductPhase(first.high, second);
  return computeExactProductPhase(first.high, second)
         * computeExactProductPhase(first.low, second);
}

// sinc(first * second) for a product beyond the scalar range. The exact
// product and its fma residual stay finite in the wider long double range.
Scalar computeWideProductSinc(const Scalar first,
                              const Scalar second)
{
  const long double wideFirst = first;
  const long double wideSecond = second;
  const long double wideProduct = wideFirst * wideSecond;
  if (!std::isfinite(wideProduct))
  {
    if (!std::isfinite(first) || !std::isfinite(second)) return 0.0;
    if ((first == 0.0) || (second == 0.0)) return 1.0;
    Scalar mantissa = 0.0;
    SignedInteger exponent = 0;
    const CompensatedScalar reduced = reduceOverflowingProduct(first, second, mantissa, exponent);
    const Complex direction = Complex(std::cos(reduced.high), std::sin(reduced.high))
                              * Complex(std::cos(reduced.low), std::sin(reduced.low));
    return std::ldexp(direction.imag() / mantissa, -static_cast<int>(exponent));
  }
  const long double wideError = std::fma(wideFirst, wideSecond, -wideProduct);
  const long double sine = (wideError == 0.0L)
                           ? std::sin(wideProduct)
                           : std::sin(wideProduct) * std::cos(wideError)
                             + std::cos(wideProduct) * std::sin(wideError);
  return sine / wideProduct;
}

// sinc(first * second) with the exact product phase when the argument is not
// near zero.
Scalar computeExactProductSinc(const Scalar first,
                               const Scalar second)
{
  const Scalar product = first * second;
  if (!std::isfinite(product))
    return computeWideProductSinc(first, second);
  if (std::abs(product) < 1.0e-4)
    return computeSinc(product);
  const Scalar productError = std::fma(first, second, -product);
  const Scalar sine = (productError == 0.0)
                      ? std::sin(product)
                      : std::sin(product) * std::cos(productError)
                        + std::cos(product) * std::sin(productError);
  return sine / product;
}

Scalar computeExactProductSinc(const CompensatedScalar & first,
                               const Scalar second)
{
  if (first.low == 0.0)
    return computeExactProductSinc(first.high, second);
  const Scalar product = first.high * second;
  if (!std::isfinite(product))
  {
    if (!std::isfinite(first.high) || !std::isfinite(second)) return 0.0;
    const Complex direction = computeExactProductPhase(first.high, second)
                              * computeExactProductPhase(first.low, second);
    const Bool negativeProduct = (first.high < 0.0) != (second < 0.0);
    const Scalar sine = negativeProduct ? -direction.imag() : direction.imag();
    // The int exponents are required by std::frexp.
    int firstExponent = 0;
    int secondExponent = 0;
    const Scalar firstMantissa = std::frexp(std::abs(first.high), &firstExponent);
    const Scalar secondMantissa = std::frexp(std::abs(second), &secondExponent);
    Scalar mantissa = firstMantissa * secondMantissa * (1.0 + first.low / first.high);
    int normalizationExponent = 0;
    mantissa = std::frexp(mantissa, &normalizationExponent);
    const SignedInteger exponent = static_cast<SignedInteger>(firstExponent)
                                   + static_cast<SignedInteger>(secondExponent)
                                   + static_cast<SignedInteger>(normalizationExponent);
    return std::ldexp(sine / mantissa, -static_cast<int>(exponent));
  }
  const Scalar productError = std::fma(first.high, second, -product)
                              + first.low * second;
  const Scalar total = product + productError;
  if (std::abs(total) < 1.0e-4)
    return computeSinc(total);
  const Scalar sine = (productError == 0.0)
                      ? std::sin(product)
                      : std::sin(product) * std::cos(productError)
                        + std::cos(product) * std::sin(productError);
  return sine / total;
}

Scalar computeSincMinusCosOverX(const CompensatedScalar & first,
                                const Scalar second)
{
  const Scalar product = first.high * second;
  const Scalar productError = std::fma(first.high, second, -product)
                              + first.low * second;
  const Scalar total = product + productError;
  if (std::abs(total) <= 0.5)
    return computeSincMinusCosOverX(total);
  const Scalar sine = (productError == 0.0)
                      ? std::sin(product)
                      : std::sin(product) * std::cos(productError)
                        + std::cos(product) * std::sin(productError);
  const Scalar cosine = (productError == 0.0)
                        ? std::cos(product)
                        : std::cos(product) * std::cos(productError)
                          - std::sin(product) * std::sin(productError);
  return (sine / total - cosine) / total;
}

// Combined boundary expression for large arguments: the derivative of the
// trapezoidal density is piecewise constant, so integrating by parts combines
// the O(1/u) ramp and plateau contributions before they are evaluated.
Complex computeTrapezoidalBoundaryValue(const CompensatedScalar & leftLength,
                                        const CompensatedScalar & plateauLength,
                                        const CompensatedScalar & rightLength,
                                        const Scalar height,
                                        const Scalar u)
{
  const CompensatedScalar leftThetaFactor{0.5 * leftLength.high, 0.5 * leftLength.low};
  const CompensatedScalar rightThetaFactor{0.5 * rightLength.high, 0.5 * rightLength.low};
  const Scalar leftSinc = computeExactProductSinc(leftThetaFactor, u);
  const Scalar rightSinc = computeExactProductSinc(rightThetaFactor, u);
  // The right-to-left midpoint offset in local coordinates is
  // (leftLength + rightLength) / 2 + plateauLength.
  const CompensatedScalar midpointOffset = addCompensated(addCompensated(leftThetaFactor, plateauLength), rightThetaFactor);
  const Complex relativeDirection = computeExactProductPhase(midpointOffset, u);
  const Complex difference = Complex(leftSinc, 0.0)
                             - relativeDirection * rightSinc;
  const Complex midpointDirection = computeExactProductPhase(leftThetaFactor, u);
  // The amplitudes and prefactors both carry u * width; cancel that common
  // factor before multiplying so that the phase product may overflow the
  // width times the frequency without producing an infinity.
  return midpointDirection * difference * Complex(0.0, height / u);
}

// Characteristic function of X - a for a trapezoidal density with the given
// local lengths and height, expressed in local coordinates relative to a.
Complex computeTrapezoidalShiftedValue(const CompensatedScalar & leftLength,
                                       const CompensatedScalar & plateauLength,
                                       const CompensatedScalar & rightLength,
                                       const Scalar height,
                                       const Scalar u)
{
  const CompensatedScalar width = addCompensated(addCompensated(leftLength, plateauLength), rightLength);
  const Scalar absArgument = std::abs(u);
  const Scalar scaledArgument = absArgument * (width.high + width.low);
  if ((leftLength.high > 0.0) && (rightLength.high > 0.0)
      && std::isfinite(scaledArgument) && (scaledArgument >= 1.0))
    return computeTrapezoidalBoundaryValue(leftLength, plateauLength, rightLength, height, u);
  if (!std::isfinite(scaledArgument) && std::isfinite(absArgument))
  {
    // When width * frequency overflows, keep the segmented phases if each
    // segment product is finite; otherwise use the boundary expression. The
    // boundary also handles a zero-length ramp, and its wide product phases
    // stay finite even when the combined midpoint product overflows.
    const Scalar largestSegment = std::max(leftLength.high, std::max(plateauLength.high, rightLength.high));
    if (!std::isfinite(largestSegment * absArgument))
      return computeTrapezoidalBoundaryValue(leftLength, plateauLength, rightLength, height, u);
  }
  Complex localValue(0.0);
  if (leftLength.high > 0.0)
  {
    const CompensatedScalar halfLeft{0.5 * leftLength.high, 0.5 * leftLength.low};
    const Complex midpointPhase = computeExactProductPhase(halfLeft, u);
    const Complex ramp = midpointPhase * Complex(computeExactProductSinc(halfLeft, u),
                                                 computeSincMinusCosOverX(halfLeft, u));
    localValue += ramp * halfLeft.high;
    localValue += ramp * halfLeft.low;
  }
  // Factor the ramp and plateau midpoints into segment phases: the summed
  // midpoint times u may overflow even when the endpoint products are finite.
  if (plateauLength.high > 0.0)
  {
    const CompensatedScalar halfPlateau{0.5 * plateauLength.high, 0.5 * plateauLength.low};
    const Complex midpointPhase = computeExactProductPhase(leftLength, u)
                                  * computeExactProductPhase(halfPlateau, u);
    const Scalar plateauSinc = computeExactProductSinc(halfPlateau, u);
    localValue += midpointPhase * (plateauLength.high * plateauSinc);
    localValue += midpointPhase * (plateauLength.low * plateauSinc);
  }
  if (rightLength.high > 0.0)
  {
    const CompensatedScalar halfRight{0.5 * rightLength.high, 0.5 * rightLength.low};
    const Complex midpointPhase = computeExactProductPhase(leftLength, u)
                                  * computeExactProductPhase(plateauLength, u)
                                  * computeExactProductPhase(halfRight, u);
    const Complex ramp = midpointPhase * Complex(computeExactProductSinc(halfRight, u),
                                                 -computeSincMinusCosOverX(halfRight, u));
    localValue += ramp * halfRight.high;
    localValue += ramp * halfRight.low;
  }
  return height * localValue;
}

// Mean minus the left endpoint, expressed from the local lengths so that the
// quadratic formula in the absolute endpoints cannot overflow.
CompensatedScalar computeTrapezoidalMeanOffset(const CompensatedScalar & leftLength,
                                               const CompensatedScalar & plateauLength,
                                               const CompensatedScalar & rightLength)
{
  const CompensatedScalar doublePlateau = multiplyCompensated(CompensatedScalar{2.0, 0.0}, plateauLength);
  const CompensatedScalar scale = addCompensated(addCompensated(leftLength, doublePlateau), rightLength);
  if (!(scale.high > 0.0)) return {0.0, 0.0};
  const CompensatedScalar l = divideCompensated(leftLength, scale);
  const CompensatedScalar p = divideCompensated(plateauLength, scale);
  const CompensatedScalar r = divideCompensated(rightLength, scale);
  const CompensatedScalar l2 = multiplyCompensated(l, l);
  const CompensatedScalar lp = multiplyCompensated(l, p);
  const CompensatedScalar lr = multiplyCompensated(l, r);
  const CompensatedScalar p2 = multiplyCompensated(p, p);
  const CompensatedScalar pr = multiplyCompensated(p, r);
  const CompensatedScalar r2 = multiplyCompensated(r, r);
  CompensatedScalar polynomial = multiplyCompensated(CompensatedScalar{2.0, 0.0}, l2);
  polynomial = addCompensated(polynomial, multiplyCompensated(CompensatedScalar{6.0, 0.0}, lp));
  polynomial = addCompensated(polynomial, multiplyCompensated(CompensatedScalar{3.0, 0.0}, lr));
  polynomial = addCompensated(polynomial, multiplyCompensated(CompensatedScalar{3.0, 0.0}, p2));
  polynomial = addCompensated(polynomial, multiplyCompensated(CompensatedScalar{3.0, 0.0}, pr));
  polynomial = addCompensated(polynomial, r2);
  return multiplyCompensated(divideCompensated(scale, CompensatedScalar{3.0, 0.0}), polynomial);
}

Scalar computeBinomialCoefficient(const UnsignedInteger n, const UnsignedInteger k)
{
  if (k > n) return 0.0;
  const UnsignedInteger m = std::min(k, n - k);
  Scalar coefficient = 1.0;
  for (UnsignedInteger i = 1; i <= m; ++i)
    coefficient *= (1.0 * (n - m + i)) / (1.0 * i);
  return coefficient;
}

// Raw moment of the local trapezoidal density on [0, leftLength + plateauLength + rightLength].
Scalar computeTrapezoidalRawMoment(const Scalar leftLength,
                                   const Scalar plateauLength,
                                   const Scalar rightLength,
                                   const Scalar height,
                                   const UnsignedInteger order)
{
  Scalar moment = 0.0;
  if (leftLength > 0.0)
    moment += height * std::pow(leftLength, 1.0 * (order + 1)) / (1.0 * (order + 2));
  if (plateauLength > 0.0)
  {
    Scalar plateauMoment = 0.0;
    for (UnsignedInteger j = 0; j <= order; ++j)
      plateauMoment += computeBinomialCoefficient(order + 1, j)
                       * std::pow(leftLength, 1.0 * j)
                       * std::pow(plateauLength, 1.0 * (order + 1 - j));
    moment += height * plateauMoment / (1.0 * (order + 1));
  }
  if (rightLength > 0.0)
  {
    const Scalar width = leftLength + plateauLength + rightLength;
    Scalar rampMoment = 0.0;
    for (UnsignedInteger j = 0; j <= order; ++j)
    {
      const Scalar term = computeBinomialCoefficient(order, j)
                          * std::pow(width, 1.0 * (order - j))
                          * std::pow(rightLength, 1.0 * (j + 1))
                          / (1.0 * (j + 2));
      rampMoment += ((j % 2) == 0) ? term : -term;
    }
    moment += height * rampMoment;
  }
  return moment;
}

// Log-characteristic-function Taylor expansion for |u| times the support width
// small enough that the real part -variance*u^2/2 is lost when adding it to 1.
Complex computeTrapezoidalSmallArgumentLogValue(const Scalar leftLength,
                                                const Scalar plateauLength,
                                                const Scalar rightLength,
                                                const Scalar height,
                                                const Scalar u)
{
  const Scalar width = leftLength + plateauLength + rightLength;
  if (!(width > 0.0)) return Complex(0.0);
  // Work in reduced coordinates y = x / width so that high moments of wide
  // supports neither overflow nor underflow.  The density height becomes
  // height * width, and the expansion argument becomes u * width.
  const Scalar scaledLeft = leftLength / width;
  const Scalar scaledPlateau = plateauLength / width;
  const Scalar scaledRight = rightLength / width;
  const Scalar scaledHeight = height * width;
  const Scalar rawMoment1 = computeTrapezoidalRawMoment(scaledLeft, scaledPlateau, scaledRight, scaledHeight, 1);
  const Scalar rawMoment2 = computeTrapezoidalRawMoment(scaledLeft, scaledPlateau, scaledRight, scaledHeight, 2);
  const Scalar rawMoment3 = computeTrapezoidalRawMoment(scaledLeft, scaledPlateau, scaledRight, scaledHeight, 3);
  const Scalar rawMoment4 = computeTrapezoidalRawMoment(scaledLeft, scaledPlateau, scaledRight, scaledHeight, 4);
  const Scalar meanSquared = rawMoment1 * rawMoment1;
  const Scalar meanCubed = meanSquared * rawMoment1;
  const Scalar meanFourth = meanSquared * meanSquared;
  const Scalar centralMoment2 = rawMoment2 - meanSquared;
  const Scalar centralMoment3 = rawMoment3 - 3.0 * rawMoment1 * rawMoment2
                                + 3.0 * meanSquared * rawMoment1 - meanCubed;
  const Scalar centralMoment4 = rawMoment4 - 4.0 * rawMoment1 * rawMoment3
                                + 6.0 * meanSquared * rawMoment2
                                - 4.0 * meanCubed * rawMoment1 + meanFourth;
  const Scalar scaledArgument = u * width;
  const Scalar square = scaledArgument * scaledArgument;
  const Scalar fourth = square * square;
  const Scalar logReal = -0.5 * centralMoment2 * square
                         + (centralMoment4 / 24.0 - centralMoment2 * centralMoment2 / 8.0) * fourth;
  const Scalar logImaginary = -centralMoment3 * square * scaledArgument / 6.0;
  return Complex(logReal, logImaginary);
}
} // anonymous namespace

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex Trapezoidal::computeCharacteristicFunction(const Scalar u) const
{
  if (u == 0.0) return Complex(1.0);
  // Restore the location phase separately so that a large location keeps its
  // phase instead of losing it in an unwrapped logarithm.
  const CompensatedScalar leftLength = subtractExact(b_, a_);
  const CompensatedScalar plateauLength = subtractExact(c_, b_);
  const CompensatedScalar rightLength = subtractExact(d_, c_);
  const Complex normalizedValue = computeTrapezoidalShiftedValue(leftLength, plateauLength, rightLength, h_, u);
  return normalizedValue * computeExactProductPhase(a_, u);
}

/* Get the logarithm of the characteristic function of the distribution */
Complex Trapezoidal::computeLogCharacteristicFunction(const Scalar u) const
{
  if (u == 0.0) return Complex(0.0);
  // Work with lengths and local midpoints relative to a, then restore the
  // location phase exp(i a u) to avoid cancellation for shifted supports.
  const CompensatedScalar leftLength = subtractExact(b_, a_);
  const CompensatedScalar plateauLength = subtractExact(c_, b_);
  const CompensatedScalar rightLength = subtractExact(d_, c_);
  const CompensatedScalar width = addCompensated(addCompensated(leftLength, plateauLength), rightLength);
  // Center the phase on the mean so that no multiple of 2*pi is picked up
  // in shifted local coordinates.
  const CompensatedScalar meanOffset = computeTrapezoidalMeanOffset(leftLength, plateauLength, rightLength);
  const Scalar mean = a_ + (meanOffset.high + meanOffset.low);
  const Scalar localWidth = width.high + width.low;
  const Complex offsetDirection = computeExactProductPhase(meanOffset, u);
  Complex logCentered;
  if (std::abs(u) * localWidth < 1.0e-4)
    logCentered = computeTrapezoidalSmallArgumentLogValue(leftLength.high, plateauLength.high, rightLength.high, h_, u);
  else
  {
    const Complex normalizedValue = computeTrapezoidalShiftedValue(leftLength, plateauLength, rightLength, h_, u);
    const Complex centeredValue = normalizedValue * std::conj(offsetDirection);
    if ((centeredValue.imag() == 0.0) && (centeredValue.real() < 0.0))
      logCentered = Complex(std::log(-centeredValue.real()), (u < 0.0 ? -M_PI : M_PI));
    else logCentered = std::log(centeredValue);
  }
  Scalar phase = mean * u + logCentered.imag();
  // Detect a local mean offset rounded away from a and use the principal
  // phase of the separately multiplied factors.
  const Complex direction = computeExactProductPhase(a_, u)
                            * offsetDirection
                            * std::exp(Complex(0.0, logCentered.imag()));
  if (!std::isfinite(phase)
      || (std::abs(std::exp(Complex(0.0, phase)) - direction) > 1.0e-8))
    phase = std::atan2(direction.imag(), direction.real());
  return Complex(logCentered.real(), phase);
}
/* Get the PDFGradient of the distribution */
Point Trapezoidal::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  if ((a_ == b_) || (b_ == c_) || (c_ == d_)) throw NotDefinedException(HERE) << "Error: cannot compute the PDF gradient of a Trapezoidal distribution when a=b or b=c or c=d, here a=" << a_ << ", b=" << b_ << ", c=" << c_ << " and d=" << d_;
  const Scalar x = point[0];
  Point pdfGradient(4, 0.0);
  if ((a_ < x) && (x < b_))
  {
    pdfGradient[0] = -(d_ * b_ - d_ * x - a_ * a_ + 2.0 * a_ * x - b_ * b_ + b_ * c_ - c_ * x) * h_ * h_ / (2.0 * (a_ - b_) * (a_ - b_));
    pdfGradient[1] = (2.0 * b_ - d_ - c_) * (x - a_) * h_ * h_ / (2.0 * (a_ - b_) * (a_ - b_));
    pdfGradient[2] = 0.5 * (x - a_) * h_ * h_ / (a_ - b_);
    pdfGradient[3] = 0.5 * (x - a_) * h_ * h_ / (a_ - b_);
  }
  else if ((b_ <= x) && (x <= c_))
  {
    pdfGradient[0] =  h_ * h_ / 2.0;
    pdfGradient[1] =  h_ * h_ / 2.0;
    pdfGradient[2] = -h_ * h_ / 2.0;
    pdfGradient[3] = -h_ * h_ / 2.0;
  }
  else if ((c_ < x) && (x < d_))
  {
    pdfGradient[0] = 0.5 * (d_ - x) * h_ * h_ / (d_ - c_);
    pdfGradient[1] = 0.5 * (d_ - x) * h_ * h_ / (d_ - c_);
    pdfGradient[2] = 0.5 * (2.0 * c_ - b_ - a_) * (d_ - x) * h_ * h_ / ((d_ - c_) * (d_ - c_));
    pdfGradient[3] = 0.5 * (b_ * c_ - b_ * x - c_ * c_ + c_ * a_ - d_ * d_ + 2.0 * d_ * x - a_ * x) * h_ * h_ / ((c_ - d_) * (c_ - d_));
  }
  return pdfGradient;
}

/* Get the logPDFGradient of the distribution */
Point Trapezoidal::computeLogPDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  if ((a_ == b_) || (b_ == c_) || (c_ == d_)) throw NotDefinedException(HERE) << "Error: cannot compute the log PDF gradient of a Trapezoidal distribution when a=b or b=c or c=d, here a=" << a_ << ", b=" << b_ << ", c=" << c_ << " and d=" << d_;
  const Scalar x = point[0];
  Point logPdfGradient(4, 0.0);
  if ((a_ < x) && (x < b_))
  {
    logPdfGradient[0] = h_ / 2.0 - 1.0 / (x - a_) + 1.0 / (b_ - a_);
    logPdfGradient[1] = h_ / 2.0 - 1.0 / (b_ - a_);
    logPdfGradient[2] = -h_ / 2.0;
    logPdfGradient[3] = -h_ / 2.0;
  }
  else if ((b_ <= x) && (x <= c_))
  {
    logPdfGradient[0] =  h_ / 2.0;
    logPdfGradient[1] =  h_ / 2.0;
    logPdfGradient[2] = -h_ / 2.0;
    logPdfGradient[3] = -h_ / 2.0;
  }
  else if ((c_ < x) && (x < d_))
  {
    logPdfGradient[0] = h_ / 2.0;
    logPdfGradient[1] = h_ / 2.0;
    logPdfGradient[2] = -h_ / 2.0 + 1.0 / (d_ - c_);
    logPdfGradient[3] = -h_ / 2.0 + 1.0 / (d_ - x) - 1.0 / (d_ - c_);
  }
  return logPdfGradient;
}


/* Get the CDFGradient of the distribution */
Point Trapezoidal::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  if ((a_ == b_) || (b_ == c_) || (c_ == d_)) throw NotDefinedException(HERE) << "Error: cannot compute the CDF gradient of a Trapezoidal distribution when a=b or b=c or c=d, here a=" << a_ << ", b=" << b_ << ", c=" << c_ << " and d=" << d_;
  const Scalar x = point[0];
  Point cdfGradient(4, 0.0);
  if ((a_ < x) && (x < b_))
  {
    cdfGradient[0] =  0.25 * (x - a_) * (c_ * a_ - 2.0 * c_ * b_ + c_ * x - 2.0 * a_ * x + a_ * d_ + 2.0 * b_ * b_ - 2.0 * b_ * d_ + x * d_) * h_ * h_ / ((a_ - b_) * (a_ - b_));
    cdfGradient[1] = -0.25 * (a_ - x) * (a_ - x) * (c_ + d_ - 2.0 * b_) * h_ * h_ / ((a_ - b_) * (a_ - b_));
    cdfGradient[2] =  0.25 * (a_ - x) * (a_ - x) * h_ * h_ / (a_ - b_);
    cdfGradient[3] =  0.25 * (a_ - x) * (a_ - x) * h_ * h_ / (a_ - b_);
  }
  else if ((b_ <= x) && (x <= c_))
  {
    cdfGradient[0] = 0.25 * (-c_ - d_ + 2.0 * x) * h_ * h_;
    cdfGradient[1] = 0.25 * (-c_ - d_ + 2.0 * x) * h_ * h_;
    cdfGradient[2] = 0.25 * (a_ + b_ - 2.0 * x) * h_ * h_;
    cdfGradient[3] = 0.25 * (a_ + b_ - 2.0 * x) * h_ * h_;
  }
  else if ((c_ < x) && (x < d_))
  {
    cdfGradient[0] = -0.25 * (d_ - x) * (d_ - x) * h_ * h_ / (d_ - c_);
    cdfGradient[1] = -0.25 * (d_ - x) * (d_ - x) * h_ * h_ / (d_ - c_);
    cdfGradient[2] =  0.25 * (d_ - x) * (d_ - x) * (a_ + b_ - 2.0 * c_) * h_ * h_ / ((d_ - c_) * (d_ - c_));
    cdfGradient[3] = ((d_ - c_) * h_ * ((d_ - x) * (d_ - x) * h_ - 4.0 * (d_ - x)) + 2.0 * (d_ - x) * (d_ - x) * h_) / (4.0 * (d_ - c_) * (d_ - c_));
  }
  return cdfGradient;
}

/* Get the quantile of the distribution */
Scalar Trapezoidal::computeScalarQuantile(const Scalar prob,
    const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  const Scalar c1 = 0.5 * (b_ - a_) * h_;
  const Scalar c2 = c1 + (c_ - b_) * h_;
  const Scalar q = tail ? 1.0 - prob : prob;
  // q in (0, c1)
  if (q <= c1) return a_ + std::sqrt(2.0 * (b_ - a_) * q / h_);
  // q in (c1, c2)
  if (q <= c2) return b_ + (q - c1) / h_;
  // q in (c2, 1)
  return d_ - std::sqrt(2.0 * (d_ - c_) * (1.0 - q) / h_);
}

Scalar Trapezoidal::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "computeProbability expected an interval of dimension=" << dimension_ << ", got dimension=" << interval.getDimension();
  return computeProbabilityGeneral1D(interval);
}

/* Compute the entropy of the distribution */
Scalar Trapezoidal::computeEntropy() const
{
  return 0.25 * h_ * ((b_ - a_) + (d_ - c_)) - std::log(h_);
}

/* Get the roughness, i.e. the L2-norm of the PDF */
Scalar Trapezoidal::getRoughness() const
{
  return -(a_ + 2.0 * b_ - 2.0 * c_ - d_) * h_ * h_ / 3.0;
}

/* Compute the mean of the distribution */
void Trapezoidal::computeMean() const
{
  mean_ = Point(1, (-b_ * b_ - b_ * a_ - a_ * a_ + c_ * c_ + c_ * d_ + d_ * d_) * h_ / 6.0);
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point Trapezoidal::getStandardDeviation() const
{
  return Point(1, getSigma());
}

/* Get the skewness of the distribution */
Point Trapezoidal::getSkewness() const
{
  const Scalar a2 = a_ * a_;
  const Scalar a3 = a2 * a_;
  const Scalar a4 = a3 * a_;

  const Scalar b2 = b_ * b_;
  const Scalar b3 = b2 * b_;
  const Scalar b4 = b3 * b_;

  const Scalar c2 = c_ * c_;
  const Scalar c3 = c2 * c_;
  const Scalar c4 = c3 * c_;

  const Scalar d2 = d_ * d_;
  const Scalar d3 = d2 * d_;
  const Scalar d4 = d3 * d_;

  Scalar thirdMoment = (d_ - c_ - b_ + a_) * (d_ - c_ + b_ - a_) * (2 * d4 + 10 * c_ * d3 - 9 * b_ * d3 - 9 * a_ * d3 + 21 * c2 * d2 - 36 * b_ * c_ * d2 - 36 * a_ * c_ * d2 + 14 * b2 * d2 + 35 * a_ * b_ * d2 + 14 * a2 * d2 + 10 * c3 * d_ - 36 * b_ * c2 * d_ - 36 * a_ * c2 * d_ + 35 * b2 * c_ * d_ + 74 * a_ * b_ * c_ * d_ + 35 * a2 * c_ * d_ - 9 * b3 * d_ - 36 * a_ * b2 * d_ - 36 * a2 * b_ * d_ - 9 * a3 * d_ + 2 * c4 - 9 * b_ * c3 - 9 * a_ * c3 + 14 * b2 * c2 + 35 * a_ * b_ * c2 + 14 * a2 * c2 - 9 * b3 * c_ - 36 * a_ * b2 * c_ - 36 * a2 * b_ * c_ - 9 * a3 * c_ + 2 * b4 + 10 * a_ * b3 + 21 * a2 * b2 + 10 * a3 * b_ + 2 * a4) * h_ * h_ * h_ / 2160.0;

  // retrieve sigma^3
  Scalar standardDeviation3 = getSigma();
  standardDeviation3 = standardDeviation3 * standardDeviation3 * standardDeviation3;

  return Point(1, thirdMoment / standardDeviation3);
}

/* Get the kurtosis of the distribution */
Point Trapezoidal::getKurtosis() const
{
  const Scalar a2 = a_ * a_;
  const Scalar a3 = a2 * a_;
  const Scalar a4 = a3 * a_;

  const Scalar b2 = b_ * b_;
  const Scalar b3 = b2 * b_;
  const Scalar b4 = b3 * b_;

  const Scalar c2 = c_ * c_;
  const Scalar c3 = c2 * c_;
  const Scalar c4 = c3 * c_;

  const Scalar d2 = d_ * d_;
  const Scalar d3 = d2 * d_;
  const Scalar d4 = d3 * d_;

  const Scalar h2 = h_ * h_;

  Scalar fourthMoment = (d2 + c_ * d_ - 2 * b_ * d_ - a_ * d_ + c2 - b_ * c_ - 2 * a_ * c_ + b2 + a_ * b_ + a2) * (d2 + c_ * d_ - b_ * d_ - 2 * a_ * d_ + c2 - 2 * b_ * c_ - a_ * c_ + b2 + a_ * b_ + a2) * (d4 + 2 * c_ * d3 - 3 * b_ * d3 - 3 * a_ * d3 - 3 * c2 * d2 + 4 * b2 * d2 + a_ * b_ * d2 + 4 * a2 * d2 + 2 * c3 * d_ + b2 * c_ * d_ - 2 * a_ * b_ * c_ * d_ + a2 * c_ * d_ - 3 * b3 * d_ - 3 * a3 * d_ + c4 - 3 * b_ * c3 - 3 * a_ * c3 + 4 * b2 * c2 + a_ * b_ * c2 + 4 * a2 * c2 - 3 * b3 * c_ - 3 * a3 * c_ + b4 + 2 * a_ * b3 - 3 * a2 * b2 + 2 * a3 * b_ + a4) * h2 * h2 / 2160.0;

  // retrieve sigma^4
  Scalar standardDeviation4 = getSigma();
  standardDeviation4 *= standardDeviation4;
  standardDeviation4 *= standardDeviation4;

  return Point(1, fourthMoment / standardDeviation4);
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution Trapezoidal::getStandardRepresentative() const
{
  Trapezoidal standard(-1.0, 1.0 - 2.0 * (d_ - b_) / (d_ - a_), 1.0 - 2.0 * (d_ - c_) / (d_ - a_), 1.0);
  standard.setDescription(getDescription());
  return standard;
}

/* Compute the covariance of the distribution */
void Trapezoidal::computeCovariance() const
{
  covariance_ = CovarianceMatrix(1);
  Scalar standardDeviation = getSigma();
  covariance_(0, 0) = standardDeviation * standardDeviation;
  isAlreadyComputedCovariance_ = true;
}

/* Parameters value accessor */
Point Trapezoidal::getParameter() const
{
  Point point(4);
  point[0] = a_;
  point[1] = b_;
  point[2] = c_;
  point[3] = d_;
  return point;
}

void Trapezoidal::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 4) throw InvalidArgumentException(HERE) << "Error: expected 4 values, got " << parameter.getSize();
  *this = Trapezoidal(parameter[0], parameter[1], parameter[2], parameter[3]);
}

/* Parameters description accessor */
Description Trapezoidal::getParameterDescription() const
{
  Description description(4);
  description[0] = "a";
  description[1] = "b";
  description[2] = "c";
  description[3] = "d";
  return description;
}

/* Check if the distribution is elliptical */
Bool Trapezoidal::isElliptical() const
{
  return std::abs(b_ - a_ - (d_ - c_)) < ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
}

/* Sigma accessor */
Scalar Trapezoidal::getSigma() const
{
  const Scalar a2 = a_ * a_;
  const Scalar a3 = a2 * a_;
  const Scalar a4 = a3 * a_;

  const Scalar b2 = b_ * b_;
  const Scalar b3 = b2 * b_;
  const Scalar b4 = b3 * b_;

  const Scalar c2 = c_ * c_;
  const Scalar c3 = c2 * c_;
  const Scalar c4 = c3 * c_;

  const Scalar d2 = d_ * d_;
  const Scalar d3 = d2 * d_;
  const Scalar d4 = d3 * d_;

  Scalar SecondMoment = (d4 + 2 * c_ * d3 - 3 * b_ * d3 - 3 * a_ * d3 - 3 * b_ * c_ * d2 - 3 * a_ * c_ * d2 + 4 * b2 * d2 + 4 * a_ * b_ * d2 + 4 * a2 * d2 + 2 * c3 * d_ - 3 * b_ * c2 * d_ - 3 * a_ * c2 * d_ + 4 * b2 * c_ * d_ + 4 * a_ * b_ * c_ * d_ + 4 * a2 * c_ * d_ - 3 * b3 * d_ - 3 * a_ * b2 * d_ - 3 * a2 * b_ * d_ - 3 * a3 * d_ + c4 - 3 * b_ * c3 - 3 * a_ * c3 + 4 * b2 * c2 + 4 * a_ * b_ * c2 + 4 * a2 * c2 - 3 * b3 * c_ - 3 * a_ * b2 * c_ - 3 * a2 * b_ * c_ - 3 * a3 * c_ + b4 + 2 * a_ * b3 + 2 * a3 * b_ + a4) * h_ * h_ / 72.0;

  return std::sqrt(SecondMoment);
}

/* A accessor */
void Trapezoidal::setA(const Scalar a)
{
  if (a != a_)
  {
    a_ = a;
    update();
  }
}

Scalar Trapezoidal::getA() const
{
  return a_;
}


/* B accessor */
void Trapezoidal::setB(const Scalar b)
{
  if (b != b_)
  {
    b_ = b;
    update();
  }
}

Scalar Trapezoidal::getB() const
{
  return b_;
}

/* C accessor */
void Trapezoidal::setC(const Scalar c)
{
  if (c != c_)
  {
    c_ = c;
    update();
  }
}

Scalar Trapezoidal::getC() const
{
  return c_;
}

/* D accessor */
void Trapezoidal::setD(const Scalar d)
{
  if (d != d_)
  {
    d_ = d;
    update();
  }
}

Scalar Trapezoidal::getD() const
{
  return d_;
}

/* Update attributes */
void Trapezoidal::update()
{
  setDimension(1);
  if (!(d_ > a_)) throw InvalidArgumentException(HERE) << " in Trapezoidal : distribution parameter d must be greater than argument a, here a=" << a_ << " d=" << d_;
  if (!(b_ >= a_)) throw InvalidArgumentException(HERE) << " in Trapezoidal : distribution parameter b must be greater or equal to argument a, here a=" << a_ << " b=" << b_;
  if (!(c_ >= b_)) throw InvalidArgumentException(HERE) << " in Trapezoidal : distribution parameter c must be greater than argument b, here b=" << b_ << " c=" << c_;
  if (!(d_ >= c_)) throw InvalidArgumentException(HERE) << " in Trapezoidal : distribution parameter d must be greater or equal to argument c, here c=" << c_ << " d=" << d_;
  h_ = 2. / (c_ - a_ + d_ - b_);
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  computeRange();
}

/* Get the PDF singularities inside of the range - 1D only */
Point Trapezoidal::getSingularities() const
{
  Point singularities(0);
  if (a_ < b_ && b_ < d_) singularities.add(b_);
  if (b_ < c_ && c_ < d_) singularities.add(c_);
  return singularities;
}

/* Method save() stores the object through the StorageManager */
void Trapezoidal::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("a_", a_);
  adv.saveAttribute("b_", b_);
  adv.saveAttribute("c_", c_);
  adv.saveAttribute("d_", d_);
}

/* Method load() reloads the object from the StorageManager */
void Trapezoidal::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("a_", a_);
  adv.loadAttribute("b_", b_);
  adv.loadAttribute("c_", c_);
  adv.loadAttribute("d_", d_);
  update();
}

END_NAMESPACE_OPENTURNS
