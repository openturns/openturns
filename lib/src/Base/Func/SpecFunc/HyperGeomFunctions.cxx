//                                               -*- C++ -*-
/**
 *  @brief Hypergeometric functions and related functions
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
#include <complex>
#include <limits>

#include "openturns/SpecFunc.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/ResourceMap.hxx"

#ifdef OPENTURNS_HAVE_BOOST

#ifdef OPENTURNS_HAVE_MPC
#include <boost/multiprecision/mpc.hpp>
#endif

#ifdef OPENTURNS_HAVE_MPFR
#include <boost/multiprecision/mpfr.hpp>
#endif

#endif

BEGIN_NAMESPACE_OPENTURNS

namespace
{
struct SignedLogGamma
{
  Scalar logAbs;
  Scalar sign;
  Bool pole;
  Bool valid;
};

SignedLogGamma computeSignedLogGamma(const Scalar x)
{
  if (x > 0.0)
  {
    const Scalar logAbs = SpecFunc::LogGamma(x);
    return {logAbs, 1.0, false, std::isfinite(logAbs)};
  }
  // Poles at nonpositive integers
  if (x == std::floor(x))
    return {0.0, 0.0, true, true};
  const Scalar logAbs = SpecFunc::LogGamma(x);
  const Scalar reduced = std::remainder(x, 2.0);
  const Scalar sinValue = std::sin(M_PI * reduced);
  if (!std::isfinite(logAbs) || sinValue == 0.0)
    return {0.0, 0.0, false, false};
  // Reflection formula: Gamma(x) Gamma(1-x) = pi / sin(pi x)
  return {logAbs, sinValue > 0.0 ? 1.0 : -1.0, false, true};
}

// Gamma(second - first) from the exact difference second - first.  When the
// rounded difference is a non-positive integer but the exact difference is
// not, the reflection formula keeps the nearby pole residue instead of
// classifying the parameter as an exact pole.
SignedLogGamma computeSignedLogGammaDifference(const Scalar first,
                                             const Scalar second)
{
  const Scalar difference = second - first;
  const Scalar negatedFirst = -first;
  const Scalar sum = second + negatedFirst;
  const Scalar virtualNegatedFirst = sum - second;
  const Scalar virtualSecond = sum - virtualNegatedFirst;
  const Scalar rounding = (second - virtualSecond) + (negatedFirst - virtualNegatedFirst);
  if ((rounding == 0.0) || !std::isfinite(difference) || (difference > 0.0)
      || (difference != std::floor(difference)))
    return computeSignedLogGamma(difference);
  // The exact difference is -n + rounding with rounding != 0.  The reflection
  // formula is reliable only while the sine argument remains well resolved.
  const Scalar absoluteRounding = std::abs(rounding);
  if (!(absoluteRounding < 0.25))
    return {0.0, 0.0, false, false};
  const Scalar reflectedArgument = 1.0 - difference - rounding;
  const Scalar logAbs = std::log(M_PI) - std::log(std::sin(M_PI * absoluteRounding))
                        - SpecFunc::LogGamma(reflectedArgument);
  const Scalar parity = std::fmod(-difference, 2.0);
  const Bool evenPole = (parity == 0.0);
  const Scalar sign = ((rounding > 0.0) == evenPole) ? 1.0 : -1.0;
  return {logAbs, sign, false, std::isfinite(logAbs)};
}

// logGamma(base + delta) - logGamma(base) from the Stirling expansion when
// both arguments are at least 16.  The shift is used directly rather than
// through base + delta, so a unit shift at 1e16 keeps its exact value; each
// inverse-power difference is evaluated as power * expm1(-p log(1 + delta/base))
// to avoid cancelling two nearly equal powers.
Bool computeStirlingLogGammaDifference(const Scalar delta,
                                       const Scalar base,
                                       Scalar & result)
{
  const Scalar shifted = base + delta;
  if (!std::isfinite(delta) || !std::isfinite(base) || !std::isfinite(shifted)
      || !(base >= 16.0) || !(shifted >= 16.0))
    return false;
  const Scalar log1pRatio = std::log1p(delta / base);
  Scalar difference = delta * (std::log(base) - 1.0)
                      + (base - 0.5 + delta) * log1pRatio;
  static const Scalar bernoulliNumerators[12] = {
    1.0, -1.0, 1.0, -1.0, 1.0, -691.0,
    1.0, -3617.0, 43867.0, -174611.0, 854513.0, -236364091.0
  };
  static const Scalar bernoulliDenominators[12] = {
    12.0, 360.0, 1260.0, 1680.0, 1188.0, 360360.0,
    156.0, 122400.0, 244188.0, 125400.0, 63756.0, 1506960.0
  };
  const Scalar inverseBase = 1.0 / base;
  const Scalar inverseBaseSquared = inverseBase * inverseBase;
  Scalar power = inverseBase;
  for (UnsignedInteger n = 0; n < 12; ++n)
  {
    const Scalar coefficient = bernoulliNumerators[n] / bernoulliDenominators[n];
    const Scalar powerDifference = power * std::expm1(-1.0 * (2 * n + 1) * log1pRatio);
    difference += coefficient * powerDifference;
    if (n + 1 < 12) power *= inverseBaseSquared;
  }
  if (!std::isfinite(difference)) return false;
  result = difference;
  return true;
}

// Stable log Gamma(second)/Gamma(second - first) for large positive
// arguments.  Passing delta = -first and base = second keeps the shift exact
// even when second - first rounds, as for second = 1e16 and first = 1.
Bool computeStirlingLogGammaDifferenceRatio(const Scalar first,
                                            const Scalar second,
                                            Scalar & result)
{
  if (!(second >= 16.0) || !std::isfinite(first) || !std::isfinite(second))
    return false;
  const Scalar shifted = second - first;
  if (!std::isfinite(shifted) || !(shifted >= 16.0))
    return false;
  Scalar reverseDifference = 0.0;
  if (!computeStirlingLogGammaDifference(-first, second, reverseDifference))
    return false;
  result = -reverseDifference;
  return true;
}

// Stable log Gamma(second)/Gamma(first) when both positive arguments are at
// least 16, using the exact smaller argument as the expansion base.
Bool computeStirlingLogGammaPositiveRatio(const Scalar first,
                                          const Scalar second,
                                          Scalar & result)
{
  if (!(first >= 16.0) || !(second >= 16.0))
    return false;
  if (second >= first)
    return computeStirlingLogGammaDifference(second - first, first, result);
  Scalar reverseDifference = 0.0;
  if (!computeStirlingLogGammaDifference(first - second, second, reverseDifference))
    return false;
  result = -reverseDifference;
  return true;
}

Bool isTerminatingPolynomial(const Scalar firstParameter)
{
  return (firstParameter <= 0.0) && (firstParameter == std::floor(firstParameter));
}

// Two-part representation of a difference of parameters, so that q - p keeps
// its exact low-order part even when p and q have widely different magnitudes.
struct TwoPart
{
  Scalar high;
  Scalar low;
};

TwoPart twoSum(const Scalar first, const Scalar second)
{
  const Scalar sum = first + second;
  const Scalar virtualSecond = sum - first;
  const Scalar virtualFirst = sum - virtualSecond;
  return {sum, (first - virtualFirst) + (second - virtualSecond)};
}

TwoPart addTwoPart(const TwoPart & first, const TwoPart & second)
{
  const TwoPart high = twoSum(first.high, second.high);
  const TwoPart low = twoSum(first.low, second.low);
  const TwoPart combined = twoSum(high.high, high.low + low.high);
  return twoSum(combined.high, combined.low + low.low);
}

TwoPart subtractTwoPart(const TwoPart & first, const TwoPart & second)
{
  return addTwoPart(first, {-second.high, -second.low});
}

Bool isTerminatingPolynomialDifference(const Scalar high,
                                       const Scalar low)
{
  return (low == 0.0) && isTerminatingPolynomial(high);
}

// Evaluate exp(i * pi * coefficient) after reducing the coefficient modulo 2.
// Exact rotations by multiples of pi/2 are returned exactly, which avoids the
// nonzero rounding of cos(pi/2) when opposite asymptotic phases cancel.
Complex complexExpPiMultiple(const Scalar coefficient)
{
  const Scalar reduced = std::remainder(coefficient, 2.0);
  const Scalar twiceReduced = 2.0 * reduced;
  if (twiceReduced == std::floor(twiceReduced))
  {
    const SignedInteger quarterTurns = static_cast<SignedInteger>(twiceReduced);
    switch (((quarterTurns % 4) + 4) % 4)
    {
      case 0:
        return Complex(1.0, 0.0);
      case 1:
        return Complex(0.0, 1.0);
      case 2:
        return Complex(-1.0, 0.0);
      default:
        return Complex(0.0, -1.0);
    }
  }
  return std::exp(Complex(0.0, M_PI * reduced));
}

// exp(i * coefficient * arg(value)) with the dominant axis treated as an
// exact multiple of pi/2, so that a large coefficient does not multiply the
// rounded value of pi/2.
Complex complexExpOrderArgumentPhase(const Complex & value,
                                     const Scalar coefficient)
{
  const Scalar real = value.real();
  const Scalar imaginary = value.imag();
  if ((real == 0.0) && (imaginary != 0.0))
  {
    const Scalar imaginarySign = (imaginary > 0.0) ? 1.0 : -1.0;
    return complexExpPiMultiple(coefficient * imaginarySign / 2.0);
  }
  if (imaginary == 0.0)
  {
    if (real > 0.0)
      return Complex(1.0, 0.0);
    return complexExpPiMultiple(coefficient);
  }
  const Scalar absoluteReal = std::abs(real);
  const Scalar absoluteImaginary = std::abs(imaginary);
  const Scalar imaginarySign = (imaginary > 0.0) ? 1.0 : -1.0;
  Scalar baseCoefficient = 0.0;
  Scalar residual = 0.0;
  if (absoluteImaginary >= absoluteReal)
  {
    baseCoefficient = 0.5 * imaginarySign;
    residual = std::atan2(-real * imaginarySign, absoluteImaginary);
  }
  else if (real > 0.0)
    residual = std::atan2(imaginary, real);
  else
  {
    baseCoefficient = imaginarySign;
    residual = std::atan2(-imaginary, -real);
  }
  return complexExpPiMultiple(coefficient * baseCoefficient)
         * std::exp(Complex(0.0, coefficient * residual));
}

struct ComplexSeriesResult
{
  Complex sum;
  Bool converged;
};

// Truncated asymptotic series sum_{k>=0} (p)_k (q)_k / k! * inverseArgument^k
ComplexSeriesResult computeComplexAsymptoticSeries(const Scalar firstPochhammer,
                                                   const Scalar secondPochhammer,
                                                   const Complex & inverseArgument)
{
  Complex term(1.0);
  Complex sum(1.0);
  Scalar previousModulus = 1.0;
  Bool converged = false;
  for (UnsignedInteger k = 1; k <= SpecFunc::MaximumIteration; ++k)
  {
    const Scalar kScalar = 1.0 * k;
    const Scalar offset = kScalar - 1.0;
    term *= (firstPochhammer + offset) * (secondPochhammer + offset) / kScalar * inverseArgument;
    const Scalar modulus = std::abs(term);
    if (!std::isfinite(modulus))
      break;
    // Optimal truncation occurs before the first growing term
    if (modulus > previousModulus)
      break;
    sum += term;
    if ((modulus == 0.0) || (modulus <= SpecFunc::Precision * std::max(std::abs(sum), SpecFunc::MinScalar)))
    {
      converged = true;
      break;
    }
    previousModulus = modulus;
  }
  return {sum, converged};
}

struct ComplexAsymptoticTerm
{
  Scalar logMagnitude;
  Complex unit;
  Bool active;
};

struct ComplexAsymptoticTerms
{
  ComplexAsymptoticTerm first;
  ComplexAsymptoticTerm second;
};

// DLMF 13.7.2 large-|z| asymptotic expansion of 1F1(a; b; z) = Gamma(b) M(a; b; z):
//   Gamma(b)/Gamma(b-a) (-z)^(-a) sum_k (a)_k (1+a-b)_k / (k! (-z)^k)
// + Gamma(b)/Gamma(a) exp(z) z^(a-b) sum_k (b-a)_k (1-a)_k / (k! z^k)
// Each sum is truncated at its smallest term.  The two terms are returned with
// their log-magnitude and unit phase so that callers can combine them either
// directly or in the log domain.  Returns false when either series does not
// reach SpecFunc::Precision before terms start growing, so that the caller can
// fall back to the direct series.
Bool computeHyperGeom1F1AsymptoticTerms(const Scalar firstParameter,
                                        const Scalar secondParameter,
                                        const Complex & argument,
                                        ComplexAsymptoticTerms & terms)
{
  terms.first.active = false;
  terms.second.active = false;
  // The expansion assumes finite Kummer parameters and a positive second
  // parameter. Negative non-integer first parameters are allowed: the signed
  // log-gamma factor keeps their algebraic term meaningful, whereas the Kummer
  // transform would cancel its logarithmic correction against the exponential.
  if (!std::isfinite(firstParameter) || !std::isfinite(secondParameter)
      || !(secondParameter > 0.0) || (firstParameter == 0.0)
      || ((firstParameter < 0.0) && (firstParameter == std::floor(firstParameter))))
    return false;
  const Scalar modulusArgument = std::abs(argument);
  if (!(modulusArgument > 0.0) || !std::isfinite(modulusArgument))
    return false;
  const Complex inverseArgument = 1.0 / argument;
  const ComplexSeriesResult firstSeries = computeComplexAsymptoticSeries(firstParameter, 1.0 + firstParameter - secondParameter, -inverseArgument);
  const ComplexSeriesResult secondSeries = computeComplexAsymptoticSeries(secondParameter - firstParameter, 1.0 - firstParameter, inverseArgument);
  if (!firstSeries.converged || !secondSeries.converged)
    return false;
  const SignedLogGamma logGammaA = computeSignedLogGamma(firstParameter);
  const SignedLogGamma logGammaB = computeSignedLogGamma(secondParameter);
  const SignedLogGamma logGammaBA = computeSignedLogGammaDifference(firstParameter, secondParameter);
  if (!logGammaA.valid || !logGammaB.valid || !logGammaBA.valid || logGammaB.pole)
    return false;
  const Scalar logModulus = std::log(modulusArgument);
  // Derive the relative magnitude of the two asymptotic terms from the single
  // direct difference logGamma(a) - logGamma(b - a), rather than subtracting
  // two independently rounded absolute gamma ratios.
  Bool hasSharedPositiveRatios = false;
  Scalar sharedFirstRatio = 0.0;
  Scalar sharedSecondRatio = 0.0;
  if ((firstParameter > 0.0) && (secondParameter > firstParameter))
  {
    Scalar stableSecondRatio = 0.0;
    Scalar stableDirectDifference = 0.0;
    if (computeStirlingLogGammaPositiveRatio(firstParameter, secondParameter, stableSecondRatio)
        && computeStirlingLogGammaPositiveRatio(firstParameter, secondParameter - firstParameter, stableDirectDifference))
    {
      sharedSecondRatio = stableSecondRatio;
      sharedFirstRatio = stableSecondRatio - stableDirectDifference;
      hasSharedPositiveRatios = std::isfinite(sharedFirstRatio) && std::isfinite(sharedSecondRatio);
    }
  }
  const Scalar firstModulus = std::abs(firstSeries.sum);
  if (!logGammaBA.pole && firstModulus > 0.0)
  {
    Scalar stableDifference = 0.0;
    const Bool hasStableDifference = computeStirlingLogGammaDifferenceRatio(firstParameter, secondParameter, stableDifference);
    const Scalar logRatio = hasSharedPositiveRatios
                            ? sharedFirstRatio
                            : (hasStableDifference ? stableDifference : logGammaB.logAbs - logGammaBA.logAbs);
    const Scalar logMagnitude = logRatio - firstParameter * logModulus + std::log(firstModulus);
    if (!std::isfinite(logMagnitude))
      return false;
    const Scalar sign = (hasSharedPositiveRatios || hasStableDifference)
                        ? 1.0
                        : logGammaB.sign * logGammaBA.sign;
    const Complex firstPhase = complexExpOrderArgumentPhase(-argument, -firstParameter);
    terms.first.logMagnitude = logMagnitude;
    terms.first.unit = (sign * firstSeries.sum / firstModulus) * firstPhase;
    terms.first.active = true;
  }
  const Scalar secondModulus = std::abs(secondSeries.sum);
  if (!logGammaA.pole && secondModulus > 0.0)
  {
    Scalar stablePositiveRatio = 0.0;
    const Bool hasStablePositiveRatio = computeStirlingLogGammaPositiveRatio(firstParameter, secondParameter, stablePositiveRatio);
    const Scalar logRatio = hasSharedPositiveRatios
                            ? sharedSecondRatio
                            : (hasStablePositiveRatio ? stablePositiveRatio : logGammaB.logAbs - logGammaA.logAbs);
    const Scalar logMagnitude = logRatio + argument.real() + (firstParameter - secondParameter) * logModulus + std::log(secondModulus);
    if (!std::isfinite(logMagnitude))
      return false;
    const Scalar sign = (hasSharedPositiveRatios || hasStablePositiveRatio)
                        ? 1.0
                        : logGammaB.sign * logGammaA.sign;
    terms.second.logMagnitude = logMagnitude;
    // Keep the large argument-phase factor separate from the order-dependent
    // phase: adding a phase of order one to Im(z) ~ 1e100 would be lost in
    // double precision before the trigonometric reduction.
    const Scalar parameterDifference = firstParameter - secondParameter;
    const Complex orderPhase = complexExpOrderArgumentPhase(argument, parameterDifference);
    const Complex imaginaryArgumentPhase = (argument.imag() == 0.0)
                                           ? Complex(1.0, 0.0)
                                           : std::exp(Complex(0.0, argument.imag()));
    terms.second.unit = (sign * secondSeries.sum / secondModulus)
                        * orderPhase
                        * imaginaryArgumentPhase;
    terms.second.active = true;
  }
  return terms.first.active || terms.second.active;
}

// Evaluate the asymptotic expansion in the double range.  Returns false when
// a term would overflow or when the expansion is not usable.
Bool computeHyperGeom1F1Asymptotic(const Scalar firstParameter,
                                   const Scalar secondParameter,
                                   const Complex & argument,
                                   Complex & result)
{
  ComplexAsymptoticTerms terms;
  if (!computeHyperGeom1F1AsymptoticTerms(firstParameter, secondParameter, argument, terms))
    return false;
  Complex value(0.0);
  if (terms.first.active)
  {
    if (terms.first.logMagnitude > SpecFunc::LogMaxScalar)
      return false;
    // Let std::exp retain representable subnormal magnitudes.
    const Scalar magnitude = std::exp(terms.first.logMagnitude);
    value += magnitude * terms.first.unit;
  }
  if (terms.second.active)
  {
    if (terms.second.logMagnitude > SpecFunc::LogMaxScalar)
      return false;
    const Scalar magnitude = std::exp(terms.second.logMagnitude);
    value += magnitude * terms.second.unit;
  }
  result = value;
  return std::isfinite(value.real()) && std::isfinite(value.imag());
}

// Evaluate the logarithm of the asymptotic expansion.  The largest term is
// factored out before summing, so the log-magnitude remains finite even when
// the function itself underflows or overflows.
Bool computeHyperGeom1F1LogAsymptotic(const Scalar firstParameter,
                                      const Scalar secondParameter,
                                      const Complex & argument,
                                      Complex & result)
{
  ComplexAsymptoticTerms terms;
  if (!computeHyperGeom1F1AsymptoticTerms(firstParameter, secondParameter, argument, terms))
    return false;
  Scalar maxLogMagnitude = -SpecFunc::Infinity;
  if (terms.first.active)
    maxLogMagnitude = std::max(maxLogMagnitude, terms.first.logMagnitude);
  if (terms.second.active)
    maxLogMagnitude = std::max(maxLogMagnitude, terms.second.logMagnitude);
  if (!std::isfinite(maxLogMagnitude))
    return false;
  Complex scaled(0.0);
  if (terms.first.active)
    scaled += std::exp(terms.first.logMagnitude - maxLogMagnitude) * terms.first.unit;
  if (terms.second.active)
    scaled += std::exp(terms.second.logMagnitude - maxLogMagnitude) * terms.second.unit;
  if (scaled == Complex(0.0))
  {
    result = Complex(-SpecFunc::Infinity, 0.0);
    return true;
  }
  result = Complex(maxLogMagnitude, 0.0) + std::log(scaled);
  return std::isfinite(result.real()) && std::isfinite(result.imag());
}

struct ComplexLogSeriesResult
{
  Complex logValue;
  Complex value;
  Bool hasValue;
  Bool valid;
};

#ifndef OPENTURNS_HAVE_MPC
ComplexLogSeriesResult computeExtendedComplexLogSeriesResult(const std::complex<long double> & sum,
                                                             const long double logScale)
{
  if (sum == std::complex<long double>(0.0L))
    return {Complex(-SpecFunc::Infinity, 0.0), Complex(0.0), false, true};
  const std::complex<long double> logSum = std::log(sum);
  const Scalar logReal = static_cast<Scalar>(logSum.real() + logScale);
  const Scalar logImag = static_cast<Scalar>(logSum.imag());
  ComplexLogSeriesResult result{Complex(logReal, logImag), Complex(0.0), false, true};
  if (!std::isfinite(logReal) || !std::isfinite(logImag)
      || (logReal > SpecFunc::LogMaxScalar))
    return result;
  // Multiply the scaled complex sum directly whenever the rescaling factor is
  // representable: this keeps every component, including a real part that is
  // negligible compared with the imaginary part.
  const long double logScaleLimit = std::log(std::numeric_limits<long double>::max());
  if (logScale <= logScaleLimit)
  {
    const std::complex<long double> directSum = sum * std::exp(logScale);
    const Scalar valueReal = static_cast<Scalar>(directSum.real());
    const Scalar valueImag = static_cast<Scalar>(directSum.imag());
    if (std::isfinite(valueReal) && std::isfinite(valueImag))
    {
      result.value = Complex(valueReal, valueImag);
      result.hasValue = true;
    }
    return result;
  }
  const long double sumModulus = std::abs(sum);
  if (!(sumModulus > 0.0L))
    return result;
  const Scalar magnitude = std::exp(logReal);
  const Scalar valueReal = magnitude * static_cast<Scalar>(sum.real() / sumModulus);
  const Scalar valueImag = magnitude * static_cast<Scalar>(sum.imag() / sumModulus);
  if (std::isfinite(valueReal) && std::isfinite(valueImag))
  {
    result.value = Complex(valueReal, valueImag);
    result.hasValue = true;
  }
  return result;
}
#endif

// Direct 1F1 series returning its complex logarithm so that large intermediate
// terms neither overflow nor underflow, together with the directly scaled
// complex sum when it is representable in the scalar range.
ComplexLogSeriesResult computeComplexHyperGeom1F1Series(const Scalar firstParameter,
                                                         const Scalar firstParameterLow,
                                                         const Scalar secondParameter,
                                                         const Complex & argument,
                                                         const UnsignedInteger maximumIteration)
{
  if (!std::isfinite(firstParameter) || !std::isfinite(secondParameter)
      || !std::isfinite(argument.real()) || !std::isfinite(argument.imag()))
    return {Complex(0.0), Complex(0.0), false, false};
#ifdef OPENTURNS_HAVE_MPC
  boost::multiprecision::mpc_complex_500 pochhammerP1(firstParameter);
  if (firstParameterLow != 0.0)
    pochhammerP1 += boost::multiprecision::mpc_complex_500(firstParameterLow);
  boost::multiprecision::mpc_complex_500 pochhammerQ1(secondParameter);
  boost::multiprecision::mpc_complex_500 factorial{1.0, 0.0};
  boost::multiprecision::mpc_complex_500 term{1.0, 0.0};
  boost::multiprecision::mpc_complex_500 sum(term);
  boost::multiprecision::mpc_complex_500 eps{1.0, 0.0};
  boost::multiprecision::mpc_complex_500 z(argument);
  Bool absEps = abs(eps) > SpecFunc::Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * z / (pochhammerQ1 * factorial);
    pochhammerP1 += 1.0;
    pochhammerQ1 += 1.0;
    factorial += 1.0;
    sum += term;
    // A non-positive integer first parameter terminates the series exactly;
    // stop before the vanishing next numerator leaves a 0/0 ratio.
    if (pochhammerP1 == 0)
    {
      absEps = false;
      absEpsPrec = false;
      break;
    }
    eps = term / sum;
    absEps = abs(eps) > SpecFunc::Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) return {Complex(0.0), Complex(0.0), false, false};
  if (sum == 0) return {Complex(-SpecFunc::Infinity, 0.0), Complex(0.0), false, true};
  const boost::multiprecision::mpc_complex_500 logSum = boost::multiprecision::log(sum);
  const Scalar logReal = logSum.real().convert_to<Scalar>();
  const Scalar logImag = logSum.imag().convert_to<Scalar>();
  Complex directValue(0.0);
  Bool hasDirectValue = false;
  if (std::isfinite(logReal) && std::isfinite(logImag) && (logReal <= SpecFunc::LogMaxScalar))
  {
    const Scalar realPart = sum.real().convert_to<Scalar>();
    const Scalar imagPart = sum.imag().convert_to<Scalar>();
    if (std::isfinite(realPart) && std::isfinite(imagPart))
    {
      directValue = Complex(realPart, imagPart);
      hasDirectValue = true;
    }
  }
  return {Complex(logReal, logImag), directValue, hasDirectValue, true};
#else
  // Extended precision is needed when a terminating polynomial cancels many
  // orders of magnitude, as the double-precision phase may lose several digits.
  using ExtendedFloat = long double;
  using ExtendedComplex = std::complex<ExtendedFloat>;
  const ExtendedComplex extendedArgument(argument.real(), argument.imag());
  const ExtendedFloat extendedFirstParameterHigh = firstParameter;
  const ExtendedFloat extendedFirstParameterLow = firstParameterLow;
  const ExtendedFloat extendedSecondParameter = secondParameter;
  const Bool terminatingPolynomial = isTerminatingPolynomialDifference(firstParameter, firstParameterLow);
  const ExtendedFloat precision = SpecFunc::Precision;
  const ExtendedFloat naturalLogOfTen = std::log(10.0L);
  ExtendedComplex sum(1.0L);
  ExtendedFloat logScale = 0.0L;
  ExtendedFloat termLogMagnitude = 0.0L;
  ExtendedComplex termUnit(1.0L);
  ExtendedFloat previousRatio = std::numeric_limits<ExtendedFloat>::infinity();
  Bool converged = false;
  const ExtendedFloat logLimit = 100.0L * naturalLogOfTen;
  const ExtendedFloat logLowerLimit = -100.0L * naturalLogOfTen;
  for (UnsignedInteger k = 1; k <= maximumIteration; ++k)
  {
    const ExtendedFloat kScalar = 1.0L * k;
    const ExtendedFloat offset = kScalar - 1.0L;
    const ExtendedFloat numeratorFactor = (extendedFirstParameterHigh + offset) + extendedFirstParameterLow;
    const ExtendedFloat denominatorParameter = extendedSecondParameter + offset;
    if (denominatorParameter == 0.0L)
      return {Complex(0.0), Complex(0.0), false, false};
    if (numeratorFactor == 0.0L)
    {
      if (terminatingPolynomial)
        return computeExtendedComplexLogSeriesResult(sum, logScale);
      return {Complex(0.0), Complex(0.0), false, false};
    }
    const ExtendedFloat argumentAbs = std::abs(extendedArgument);
    if (!(argumentAbs > 0.0L) || !std::isfinite(argumentAbs))
      return {Complex(0.0), Complex(0.0), false, false};
    const ExtendedFloat numeratorSign = (numeratorFactor > 0.0L) ? 1.0L : -1.0L;
    const ExtendedFloat denominatorSign = (denominatorParameter > 0.0L) ? 1.0L : -1.0L;
    const ExtendedComplex ratioUnit = (extendedArgument / argumentAbs) * (numeratorSign * denominatorSign);
    // Track magnitude and phase separately so that a huge ratio cannot
    // overflow before the rescaling step.
    termLogMagnitude += std::log(std::abs(numeratorFactor))
                        + std::log(argumentAbs)
                        - std::log(std::abs(denominatorParameter))
                        - std::log(kScalar);
    termUnit *= ratioUnit;
    const ExtendedFloat termUnitModulus = std::abs(termUnit);
    if (termUnitModulus > 0.0L) termUnit /= termUnitModulus;
    const ExtendedFloat sumModulusBefore = std::abs(sum);
    ExtendedFloat logSumMagnitude = (sumModulusBefore > 0.0L) ? std::log(sumModulusBefore) : -SpecFunc::Infinity;
    ExtendedFloat largestLog = std::max(termLogMagnitude, logSumMagnitude);
    while (largestLog > logLimit)
    {
      const ExtendedFloat decimalExponent = std::min(100.0L, std::ceil((largestLog - logLimit) / naturalLogOfTen));
      const ExtendedFloat scale = std::pow(10.0L, -decimalExponent);
      sum *= scale;
      logScale += decimalExponent * naturalLogOfTen;
      termLogMagnitude -= decimalExponent * naturalLogOfTen;
      if (std::isfinite(logSumMagnitude)) logSumMagnitude -= decimalExponent * naturalLogOfTen;
      largestLog -= decimalExponent * naturalLogOfTen;
    }
    while (largestLog < logLowerLimit)
    {
      const ExtendedFloat decimalExponent = std::min(100.0L, std::ceil((logLowerLimit - largestLog) / naturalLogOfTen));
      const ExtendedFloat scale = std::pow(10.0L, decimalExponent);
      sum *= scale;
      logScale -= decimalExponent * naturalLogOfTen;
      termLogMagnitude += decimalExponent * naturalLogOfTen;
      if (std::isfinite(logSumMagnitude)) logSumMagnitude += decimalExponent * naturalLogOfTen;
      largestLog += decimalExponent * naturalLogOfTen;
    }
    const ExtendedComplex term = std::exp(termLogMagnitude) * termUnit;
    sum += term;
    // A non-positive integer first parameter terminates the series exactly;
    // the sum can vanish identically without being a non-convergent series.
    if (terminatingPolynomial && (numeratorFactor == 0.0L))
      return computeExtendedComplexLogSeriesResult(sum, logScale);
    const ExtendedFloat magnitude = std::max(std::abs(term), std::abs(sum));
    if (!std::isfinite(magnitude))
      return {Complex(0.0), Complex(0.0), false, false};
    const ExtendedFloat sumModulus = std::abs(sum);
    if (sumModulus > 0.0L)
    {
      const ExtendedFloat termRatio = std::abs(term) / sumModulus;
      if ((termRatio <= precision) && (previousRatio <= precision))
      {
        converged = true;
        break;
      }
      previousRatio = termRatio;
    }
  }
  if (!converged || (sum == ExtendedComplex(0.0L)))
    return {Complex(0.0), Complex(0.0), false, false};
  return computeExtendedComplexLogSeriesResult(sum, logScale);
#endif
}

// Complex logarithm of 1F1(p; q; x), carrying the low-order part of p so that
// a transformed parameter q - p keeps its exact value near an integer.
Complex logHyperGeom1_1Complex(const Scalar firstParameter,
                               const Scalar firstParameterLow,
                               const Scalar secondParameter,
                               const Complex & argument)
{
  if ((firstParameterLow == 0.0) && (secondParameter == firstParameter))
  {
    // 1F1(p; p; x) = exp(x); return its principal logarithm without
    // forming exp(x), which may overflow or underflow.
    // exp(x) = exp(i y) has principal phase atan2(sin y, cos y), whose
    // trigonometric argument reduction is accurate for huge y; remainder
    // with the rounded 2*pi loses the phase for large imaginary parts.
    const Scalar imaginary = std::atan2(std::sin(argument.imag()), std::cos(argument.imag()));
    return Complex(argument.real(), (imaginary == -M_PI) ? M_PI : imaginary);
  }
  if (argument == Complex(0.0)) return Complex(0.0);
  const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
  if (isTerminatingPolynomialDifference(firstParameter, firstParameterLow))
  {
    const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(firstParameter, firstParameterLow, secondParameter, argument, maximumIteration);
    if (!series.valid)
      throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1(" << firstParameter << "; " << secondParameter << "; " << argument << ") did not converge";
    return series.logValue;
  }
  if (std::abs(argument) >= 50.0)
  {
    Complex asymptoticLog;
    if (computeHyperGeom1F1LogAsymptotic(firstParameter, secondParameter, argument, asymptoticLog))
      return asymptoticLog;
  }
  // Exact Kummer transform for a negative real part, kept in the log domain
  // so that a large negative real part does not underflow to zero.  Combine
  // the phases through trigonometric reduction so that the result keeps the
  // principal phase even for a large imaginary part of x.
  if (argument.real() < 0.0)
  {
    const TwoPart difference = subtractTwoPart({secondParameter, 0.0}, {firstParameter, firstParameterLow});
    const Complex transformed = logHyperGeom1_1Complex(difference.high, difference.low, secondParameter, -argument);
    const Scalar cosX = std::cos(argument.imag());
    const Scalar sinX = std::sin(argument.imag());
    const Scalar cosTheta = std::cos(transformed.imag());
    const Scalar sinTheta = std::sin(transformed.imag());
    const Scalar imaginary = std::atan2(sinX * cosTheta + cosX * sinTheta,
                                        cosX * cosTheta - sinX * sinTheta);
    return Complex(argument.real() + transformed.real(), (imaginary == -M_PI) ? M_PI : imaginary);
  }
  const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(firstParameter, firstParameterLow, secondParameter, argument, maximumIteration);
  if (!series.valid)
    throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1(" << firstParameter << "; " << secondParameter << "; " << argument << ") did not converge";
  return series.logValue;
}

} // anonymous namespace

// Hypergeometric functions (moved from SpecFunc.cxx)
// The series below are bounded by SpecFunc::MaximumIteration; when the
// tolerance is not reached within the bound, an InternalException is
// thrown instead of silently returning a truncated sum.
// Hypergeometric function of type (1,1): HyperGeom_1_1(p1, q1, x) = \sum_{n=0}^{\infty} [\prod_{k=0}^{n-1} (p1 + k) / (q1 + k)] * x^n / n!
Scalar SpecFunc::HyperGeom_1_1(const Scalar p1,
                               const Scalar q1,
                               const Scalar x)
{
  const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
  if (q1 == p1) return std::exp(x);
  if (x == 0) return 1.0;
  // Large negative argument: the direct alternating series suffers
  // catastrophic cancellation.  The asymptotic expansion is accurate once
  // the truncated series terms decrease well before reaching the minimum.
  if (x <= -50.0)
  {
    Complex asymptotic;
    if (computeHyperGeom1F1Asymptotic(p1, q1, Complex(x, 0.0), asymptotic)
        && (std::abs(asymptotic.imag()) <= SpecFunc::Precision * std::abs(asymptotic.real())))
      return asymptotic.real();
  }
#ifdef OPENTURNS_HAVE_MPFR
  boost::multiprecision::mpfr_float_500 pochhammerP1(p1);
  boost::multiprecision::mpfr_float_500 pochhammerQ1(q1);
  boost::multiprecision::mpfr_float_500 factorial(1.0);
  boost::multiprecision::mpfr_float_500 term(1.0);
  boost::multiprecision::mpfr_float_500 sum(term);
  boost::multiprecision::mpfr_float_500 eps(1.0);
  boost::multiprecision::mpfr_float_500 z(x);
  Bool absEps = abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * z / (pochhammerQ1 * factorial);
    pochhammerP1 += 1.0;
    pochhammerQ1 += 1.0;
    factorial += 1.0;
    sum += term;
    eps = term / sum;
    absEps = abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_1_1(" << p1 << ", " << q1 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum.convert_to<Scalar>();

#else
  if (x < 0.0)
  {
    // A terminating polynomial is evaluated directly so its exact degree is
    // preserved instead of being transformed into an infinite series.
    if (isTerminatingPolynomial(p1))
    {
      const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(p1, 0.0, q1, Complex(x, 0.0), maximumIteration);
      if (!series.valid)
        throw InternalException(HERE) << "Error: HyperGeom_1_1(" << p1 << ", " << q1 << ", " << x << ") did not converge";
      if (series.logValue.real() == -SpecFunc::Infinity) return 0.0;
      const Scalar sign = (std::cos(series.logValue.imag()) < 0.0) ? -1.0 : 1.0;
      if (series.logValue.real() > SpecFunc::LogMaxScalar) return sign * SpecFunc::Infinity;
      return sign * std::exp(series.logValue.real());
    }
    // Apply the exact Kummer transform and keep exp(x) as a logarithm so that
    // it cannot underflow before the positive-argument series compensates it.
    // The transformed series is evaluated by the shared helper, which handles
    // rescaling and the signed result in the log domain.
    const TwoPart transformedParameter = subtractTwoPart({q1, 0.0}, {p1, 0.0});
    const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(transformedParameter.high, transformedParameter.low, q1, Complex(-x, 0.0), maximumIteration);
    if (!series.valid)
      throw InternalException(HERE) << "Error: HyperGeom_1_1(" << p1 << ", " << q1 << ", " << x << ") did not converge";
    if (series.logValue.real() == -SpecFunc::Infinity) return 0.0;
    const Scalar logMagnitude = x + series.logValue.real();
    const Scalar sign = (std::cos(series.logValue.imag()) < 0.0) ? -1.0 : 1.0;
    if (logMagnitude > SpecFunc::LogMaxScalar) return sign * SpecFunc::Infinity;
    return sign * std::exp(logMagnitude);
  }
  Scalar term = 1.0;
  Scalar t = x;
  Scalar pochhammerP1 = p1;
  Scalar pochhammerQ1 = q1;
  Scalar factorial = 1.0;
  Scalar sum = term;
  Scalar eps = 1.0;
  Bool absEps = std::abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * t / (pochhammerQ1 * factorial);
    ++pochhammerP1;
    ++pochhammerQ1;
    ++factorial;
    sum += term;
    eps = term / sum;
    absEps = std::abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_1_1(" << p1 << ", " << q1 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum;
#endif
}


// Complex hypergeometric function of type (1,1): HyperGeom_1_1(p1, q1, x) = \sum_{n=0}^{\infty} [\prod_{k=0}^{n-1} (p1 + k) / (q1 + k)] * x^n / n!
Complex SpecFunc::HyperGeom_1_1(const Scalar p1,
                                const Scalar q1,
                                const Complex & x)
{
  if (q1 == p1) return std::exp(x);
  if (x == Complex(0.0)) return Complex(1.0);
  const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
  // Terminating polynomials are finite sums; evaluating them directly avoids
  // the Kummer transform cancelling the logarithmic correction and keeps the
  // exact sum for huge arguments in the log domain.
  if (isTerminatingPolynomial(p1))
  {
    const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(p1, 0.0, q1, x, maximumIteration);
    if (!series.valid)
      throw InvalidArgumentException(HERE) << "Error: HyperGeom_1_1(" << p1 << "; " << q1 << "; " << x << ") did not converge";
    if (series.logValue.real() == -SpecFunc::Infinity) return Complex(0.0);
    if (series.hasValue) return series.value;
    return std::exp(series.logValue);
  }
  if (std::abs(x) >= 50.0)
  {
    Complex asymptotic;
    if (computeHyperGeom1F1Asymptotic(p1, q1, x, asymptotic))
      return asymptotic;
  }
  // Exact Kummer transform for a negative real part:
  // 1F1(p; q; x) = exp(x) 1F1(q-p; q; -x).  The exponential is combined in
  // log-magnitude form so that a strongly negative real part does not
  // underflow before compensating the transformed value.
  if (x.real() < 0.0)
  {
    const TwoPart transformedParameter = subtractTwoPart({q1, 0.0}, {p1, 0.0});
    const Complex transformed = logHyperGeom1_1Complex(transformedParameter.high, transformedParameter.low, q1, -x);
    const Scalar logMagnitude = x.real() + transformed.real();
    if (logMagnitude > SpecFunc::LogMaxScalar) return Complex(SpecFunc::Infinity, 0.0);
    // Add the exponential phases separately: adding Im(x) ~ 1e20 to
    // transformed.imag() would discard the bounded phase of the latter.
    const Scalar cosX = std::cos(x.imag());
    const Scalar sinX = std::sin(x.imag());
    const Scalar cosTheta = std::cos(transformed.imag());
    const Scalar sinTheta = std::sin(transformed.imag());
    const Scalar imaginary = std::atan2(sinX * cosTheta + cosX * sinTheta,
                                        cosX * cosTheta - sinX * sinTheta);
    return std::exp(Complex(logMagnitude, imaginary));
  }
  const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(p1, 0.0, q1, x, maximumIteration);
  if (!series.valid)
    throw InvalidArgumentException(HERE) << "Error: HyperGeom_1_1(" << p1 << "; " << q1 << "; " << x << ") did not converge";
  if (series.hasValue) return series.value;
  return std::exp(series.logValue);
}

// Hypergeometric function of type (2,1): HyperGeom_2_1(p1, p2, q1, x) = sum_{n=0}^{\infty} [prod_{k=0}^{n-1} (p1 + k) . (p2 + k) / (q1 + k)] * x^n / n!
Scalar SpecFunc::HyperGeom_2_1(const Scalar p1,
                               const Scalar p2,
                               const Scalar q1,
                               const Scalar x)
{
  const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
#ifdef OPENTURNS_HAVE_MPFR
  boost::multiprecision::mpfr_float_500 pochhammerP1(p1);
  boost::multiprecision::mpfr_float_500 pochhammerP2(p2);
  boost::multiprecision::mpfr_float_500 pochhammerQ1(q1);
  boost::multiprecision::mpfr_float_500 factorial(1.0);
  boost::multiprecision::mpfr_float_500 z(x);
  boost::multiprecision::mpfr_float_500 term(1.0);
  boost::multiprecision::mpfr_float_500 sum(term);
  boost::multiprecision::mpfr_float_500 eps(1.0);
  Bool absEps = abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * pochhammerP2 * z / (pochhammerQ1 * factorial);
    ++pochhammerP1;
    ++pochhammerP2;
    ++pochhammerQ1;
    ++factorial;
    sum += term;
    eps = abs(term / sum);
    absEps = abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_2_1(" << p1 << ", " << p2 << ", " << q1 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum.convert_to<Scalar>();
#else
  Scalar pochhammerP1 = p1;
  Scalar pochhammerP2 = p2;
  Scalar pochhammerQ1 = q1;
  Scalar factorial = 1.0;
  Scalar term = 1.0;
  Scalar sum = term;
  Scalar eps = 1.0;
  Bool absEps = std::abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * pochhammerP2 * x / (pochhammerQ1 * factorial);
    ++pochhammerP1;
    ++pochhammerP2;
    ++pochhammerQ1;
    ++factorial;
    sum += term;
    eps = std::abs(term / sum);
    absEps = std::abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_2_1(" << p1 << ", " << p2 << ", " << q1 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum;
#endif
}

// Hypergeometric function of type (2,2): HyperGeom_2_1(p1, p2, q1, q2, x) = sum_{n=0}^{\infty} [prod_{k=0}^{n-1} (p1 + k) . (p2 + k) / (q1 + k) / (q2 + k)] * x^n / n!
Scalar SpecFunc::HyperGeom_2_2(const Scalar p1,
                               const Scalar p2,
                               const Scalar q1,
                               const Scalar q2,
                               const Scalar x)
{
  const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
  if (x == 0.0) return 1.0;
  // Poles of the series: a non-positive integer q makes a denominator
  // factor vanish. Validate here so both branches below behave alike
  // (the MPFR branch multiplies factors directly, the fallback sums
  // their log-magnitudes with a separately tracked sign).
  if (((q1 <= 0.0) && (q1 == std::round(q1))) || ((q2 <= 0.0) && (q2 == std::round(q2))))
    throw InvalidArgumentException(HERE) << "Error: HyperGeom_2_2 q parameters must not be non-positive integers, got q1=" << q1 << ", q2=" << q2;
#ifdef OPENTURNS_HAVE_MPFR
  boost::multiprecision::mpfr_float_500 pochhammerP1(p1);
  boost::multiprecision::mpfr_float_500 pochhammerP2(p2);
  boost::multiprecision::mpfr_float_500 pochhammerQ1(q1);
  boost::multiprecision::mpfr_float_500 pochhammerQ2(q2);
  boost::multiprecision::mpfr_float_500 factorial(1.0);
  boost::multiprecision::mpfr_float_500 z(x);
  boost::multiprecision::mpfr_float_500 term(1.0);
  boost::multiprecision::mpfr_float_500 sum(term);
  boost::multiprecision::mpfr_float_500 eps(1.0);
  Bool absEps = abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term *= pochhammerP1 * pochhammerP2 * z / (pochhammerQ1 * pochhammerQ2 * factorial);
    ++pochhammerP1;
    ++pochhammerP2;
    ++pochhammerQ1;
    ++pochhammerQ2;
    ++factorial;
    sum += term;
    eps = abs(term / sum);
    absEps = abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_2_2(" << p1 << ", " << p2 << ", " << q1 << ", " << q2 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum.convert_to<Scalar>();
#else
  Scalar pochhammerP1 = p1;
  Scalar pochhammerP2 = p2;
  Scalar pochhammerQ1 = q1;
  Scalar pochhammerQ2 = q2;
  Scalar factorial = 1.0;
  Scalar term = 0.0; // log|a_0|
  Scalar sum = 1.0; // a_0
  Scalar eps = 1.0;
  Bool absEps = std::abs(eps) > Precision;
  Bool absEpsPrec = absEps;
  const Scalar logX = std::log(std::abs(x));
  Scalar signX = x > 0.0 ? 1.0 : -1.0;
  Scalar signTerm = 1.0;
  UnsignedInteger iteration = 0;
  do
  {
    absEpsPrec = absEps;
    term += std::log(std::abs(pochhammerP1)) + std::log(std::abs(pochhammerP2)) + logX - std::log(std::abs(pochhammerQ1)) - std::log(std::abs(pochhammerQ2)) - std::log(factorial);
    signTerm *= signX * (pochhammerP1 < 0.0 ? -1.0 : 1.0) * (pochhammerP2 < 0.0 ? -1.0 : 1.0) * (pochhammerQ1 < 0.0 ? -1.0 : 1.0) * (pochhammerQ2 < 0.0 ? -1.0 : 1.0); // sign of a_n ratio, a_0 = 1 included in sum above
    ++pochhammerP1;
    ++pochhammerP2;
    ++pochhammerQ1;
    ++pochhammerQ2;
    ++factorial;
    sum += signTerm * std::exp(term);
    eps = std::abs(std::exp(term) / sum);
    absEps = std::abs(eps) > Precision;
    ++iteration;
  }
  while ((absEps || absEpsPrec) && (iteration < maximumIteration));
  if (absEps || absEpsPrec) throw InternalException(HERE) << "Error: HyperGeom_2_2(" << p1 << ", " << p2 << ", " << q1 << ", " << q2 << ", " << x << ") did not converge after " << iteration << " iterations";
  return sum;
#endif
}

namespace
{

/* Normalize a vector by its largest component and update a log-scale. */
Bool Normalize(Point & values,
               Scalar & logScale)
{
  Scalar maximum = 0.0;
  for (const Scalar value : values) maximum = std::max(maximum, std::abs(value));
  if (!(maximum > 0.0) || !std::isfinite(maximum)) return false;
  for (Scalar & value : values) value /= maximum;
  logScale += std::log(maximum);
  return true;
}

} /* anonymous namespace */

// Lauricella hypergeometric function F_A, evaluated through an exponential
// generating function to avoid computing large multinomial coefficients.
// The F_A series is defined in:
//   G. Lauricella, Sulle funzioni ipergeometriche a piu variabili,
//   Rendiconti del Circolo Matematico di Palermo, 7, 111-158, 1893.
// The exponential generating function used below is described in:
//   H. Exton, Multiple Hypergeometric Functions and Applications,
//   Ellis Horwood, Chichester, 1976.
// Returns the natural logarithm of its absolute value together with its sign
// and an estimate of the cancellation level. Returns false when the series
// cannot be evaluated.
Bool SpecFunc::LogLauricellaF_A(const Scalar a,
                                const Point & b,
                                const Point & c,
                                const Point & x,
                                Scalar & logValue,
                                Scalar & cancellation,
                                Scalar & sign)
{
  const UnsignedInteger n = x.getSize();
  if ((b.getSize() != n) || (c.getSize() != n))
    throw InvalidArgumentException(HERE) << "Error: expected b, c and x of the same dimension, got b dimension=" << b.getSize() << ", c dimension=" << c.getSize() << " and x dimension=" << n;
  if (n == 0)
  {
    logValue = 0.0;
    cancellation = 1.0;
    sign = 1.0;
    return true;
  }

  Scalar sumAbsX = 0.0;
  for (UnsignedInteger i = 0; i < n; ++i)
  {
    // Also rejects NaN.
    if (!(std::abs(x[i]) < SpecFunc::Infinity)) return false;
    if (!(c[i] > 0.0)) return false;
    sumAbsX += std::abs(x[i]);
  }
  // The series converges for sum_i |x_i| < 1.
  if (!(sumAbsX < 1.0)) return false;

  if (a == 0.0)
  {
    logValue = 0.0;
    cancellation = 1.0;
    sign = 1.0;
    return true;
  }

  const Scalar tolerance = ResourceMap::GetAsScalar("SpecFunc-LauricellaTolerance");
  // Also rejects NaN.
  if (!((tolerance > 0.0) && (tolerance < 1.0)))
    throw InvalidArgumentException(HERE) << "Error: SpecFunc-LauricellaTolerance must be in (0, 1), here tolerance=" << tolerance;
  /* The convolution is done in O(n degree) operations, but the number of
     non-zero coefficients still grows with the dimension. From eight
     variables, halve the maximum degree to keep the cost bounded. */
  UnsignedInteger maxDegree = ResourceMap::GetAsUnsignedInteger("SpecFunc-LauricellaMaximumDegree");
  if (n >= 8) maxDegree = std::max<UnsignedInteger>(64, maxDegree / 2);
  /* The series terms decay like |x|^q for a > 0, requiring about
     -log(tolerance) / (1 - sum|x|) terms; the factor 4 and the minimum of
     64 provide a safety margin. For a <= 0 the binomial factor (a)_q / q!
     grows like q^(-a-1), so the required degree increases with |a|. */
  /* Floor the convergence gap to avoid an unbounded degree estimate when
     sum|x| is within roundoff of the convergence radius. */
  const Scalar gap = std::max(1.0 - sumAbsX, 1.0e-16);
  const Scalar maximumEstimate = std::min((1.0 * maxDegree), std::ldexp(1.0, std::numeric_limits<UnsignedInteger>::digits - 1));
  Scalar estimate = 64.0;
  if (a > 0.0)
    estimate = std::max(64.0, 4.0 * (-std::log(tolerance)) / gap);
  else
    estimate = std::max(64.0, 2.0 * (std::abs(a) + 10.0) / gap);
  /* Clamp before the cast: a tiny tolerance or a tiny gap can push the
     estimate beyond the UnsignedInteger range. */
  UnsignedInteger degree = std::min(maxDegree, static_cast<UnsignedInteger>(std::min(maximumEstimate, estimate)));

  while (true)
  {
    Point d(degree + 1, 0.0);
    Point factor(degree + 1, 0.0);
    Point next(degree + 1, 0.0);
    d[0] = 1.0;
    Scalar logScale = 0.0;
    Bool underflow = false;
    for (UnsignedInteger i = 0; i < n; ++i)
    {
      factor[0] = 1.0;
      for (UnsignedInteger k = 1; k <= degree; ++k)
        factor[k] = factor[k - 1] * x[i] * (b[i] + k - 1.0) / (c[i] + k - 1.0);
      std::fill(next.begin(), next.end(), 0.0);
      for (UnsignedInteger q = 0; q <= degree; ++q)
      {
        Scalar sum = 0.0;
        Scalar binomial = 1.0;
        for (UnsignedInteger j = 0; j <= q; ++j)
        {
          sum += binomial * d[j] * factor[q - j];
          if (j < q) binomial *= (1.0 * (q - j)) / (1.0 * (j + 1));
        }
        next[q] = sum;
      }
      if (!Normalize(next, logScale))
      {
        underflow = true;
        break;
      }
      std::swap(d, next);
    }
    if (underflow) return false;

    Scalar total = 0.0;
    Scalar maxAbs = 0.0;
    Scalar ratio = 1.0;
    Bool converged = false;
    /* A single accidental zero or small term is not sufficient: symmetric
       variables cancel all odd-degree terms while the even-degree tail is
       still significant, so require two consecutive small terms. */
    Bool previousTermSmall = false;
    for (UnsignedInteger q = 0; q <= degree; ++q)
    {
      if (q > 0) ratio *= (a + (1.0 * q) - 1.0) / (1.0 * q);
      const Scalar term = ratio * d[q];
      total += term;
      maxAbs = std::max(maxAbs, std::abs(term));
      /* Do not test convergence before 20 terms, where the alternating
         part of the series may still produce an accidentally small term. */
      const Bool termSmall = (q > 20)
        && (std::abs(term) <= tolerance * std::max(std::abs(total), SpecFunc::MinScalar));
      if (termSmall && previousTermSmall)
      {
        converged = true;
        break;
      }
      previousTermSmall = termSmall;
    }
    if (!std::isfinite(total) || (total == 0.0))
    {
      if (degree >= maxDegree) return false;
      degree = std::min(maxDegree, 2 * degree);
      continue;
    }
    cancellation = maxAbs / std::abs(total);
    logValue = logScale + std::log(std::abs(total));
    sign = (total < 0.0 ? -1.0 : 1.0);
    /* A series stopped at its degree limit without meeting the tolerance
       has not produced a reliable value: report the failure so that the
       caller can use its fallback instead of accepting a biased result. */
    if (converged) return true;
    if (degree >= maxDegree) return false;
    degree = std::min(maxDegree, 2 * degree);
  }
}

// Lauricella hypergeometric function F_A:
// F_A(a; b_1, ..., b_n; c_1, ..., c_n; x_1, ..., x_n) =
// sum_{m_1, ..., m_n >= 0} (a)_{m_1 + ... + m_n}
//   prod_i (b_i)_{m_i} / (c_i)_{m_i} x_i^{m_i} / m_i!
Scalar SpecFunc::LauricellaF_A(const Scalar a,
                               const Point & b,
                               const Point & c,
                               const Point & x)
{
  Scalar logValue = 0.0;
  Scalar cancellation = 1.0;
  Scalar sign = 1.0;
  if (!LogLauricellaF_A(a, b, c, x, logValue, cancellation, sign)) return std::numeric_limits<Scalar>::quiet_NaN();
  if (logValue > SpecFunc::LogMaxScalar) return sign * SpecFunc::MaxScalar;
  if (logValue < std::log(std::numeric_limits<Scalar>::denorm_min())) return 0.0;
  return sign * std::exp(logValue);
}

namespace
{

// Optimally-truncated asymptotic expansion sum_{k>=0} c_k with c_0 = 1 and
// c_k = c_{k-1} (rising1 + k - 1) (rising2 + k - 1) / (k t). The loop stops
// when the terms start growing (optimal truncation) or when they become
// negligible with a fast-decreasing tail. minModulus returns the smallest
// term encountered, which estimates the formal truncation error; it does
// not account for exponentially-small Stokes contributions, checked by
// the caller.
Scalar AsymptoticExpansion(const Scalar rising1,
                           const Scalar rising2,
                           const Scalar t,
                           Scalar & minModulus)
{
  Scalar term = 1.0;
  Scalar sum = term;
  Scalar previousModulus = 1.0;
  minModulus = 1.0;
  for (UnsignedInteger k = 1; ; ++k)
  {
    term *= (rising1 + (1.0 * k) - 1.0) * (rising2 + (1.0 * k) - 1.0) / ((1.0 * k) * t);
    const Scalar modulus = std::abs(term);
    if (!std::isfinite(modulus))
    {
      // Overflow of the expansion coefficients: not usable
      break;
    }
    if (modulus == 0.0)
    {
      // Exactly vanishing term: the formal series terminates here
      minModulus = 0.0;
      break;
    }
    if (modulus > previousModulus)
    {
      // Optimal truncation reached
      break;
    }
    const Scalar decreaseRatio = modulus / previousModulus;
    previousModulus = modulus;
    minModulus = std::min(minModulus, modulus);
    sum += term;
    if ((modulus <= SpecFunc::Precision) && (decreaseRatio <= 0.5))
    {
      // Negligible term with a fast-decreasing tail
      break;
    }
  }
  return sum;
}

} // anonymous namespace

// Natural logarithm of the hypergeometric function of type (1,1). For large
// |x| the DLMF 13.7.1 (positive x) and DLMF 13.7.2 (large |z|) asymptotic
// expansions are used, optimally truncated:
// 1F1(p;q;x) ~ Gamma(q)/Gamma(p) exp(x) x^{p-q} sum_{k>=0} (q-p)_k (1-p)_k / (k! x^k)
// for x -> +infinity and, through the exact Kummer transform,
// 1F1(p;q;x) ~ Gamma(q)/Gamma(q-p) (-x)^{-p} sum_{k>=0} (p)_k (p-q+1)_k / (k! (-x)^k)
// for x -> -infinity. Otherwise the value falls back to the logarithm of the
// direct evaluation, which is overflow-free in the remaining range.
Scalar SpecFunc::LogHyperGeom_1_1(const Scalar p1,
                                  const Scalar q1,
                                  const Scalar x)
{
  if (x == 0.0) return 0.0;
  if (q1 == p1) return x;
  if (isTerminatingPolynomial(p1))
  {
    const UnsignedInteger maximumIteration = ResourceMap::GetAsUnsignedInteger("SpecFunc-MaximumIteration");
    const ComplexLogSeriesResult series = computeComplexHyperGeom1F1Series(p1, 0.0, q1, Complex(x, 0.0), maximumIteration);
    if (!series.valid)
      throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1(" << p1 << "; " << q1 << "; " << x << ") did not converge";
    // The real logarithm requires a positive value: a negative polynomial has
    // a principal complex logarithm with imaginary part pi.
    if (series.logValue.real() == -SpecFunc::Infinity || (std::abs(series.logValue.imag()) > SpecFunc::Precision))
      throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1 requires a positive 1F1 value, got 1F1(" << p1 << ";" << q1 << ";" << x << ")";
    return series.logValue.real();
  }
  if (x > 0.0)
  {
    const Scalar logPrefactor = LogGamma(q1) - LogGamma(p1);
    // lgamma returns log|Gamma|: the asymptotic form is only valid in
    // log-space when Gamma(q1) / Gamma(p1) > 0
    const Bool positivePrefactor = (std::tgamma(q1) > 0.0) == (std::tgamma(p1) > 0.0);
    Scalar minModulus = 1.0;
    const Scalar expansion = AsymptoticExpansion(q1 - p1, 1.0 - p1, x, minModulus);
    // Beyond-all-orders Stokes contribution, of relative order
    // exp(-x) x^{2p-q} Gamma(p)/Gamma(q-p): the expansion is only accepted
    // when both the formal error and this contribution are negligible
    const Scalar logStokes = -x + (2.0 * p1 - q1) * std::log(x) + LogGamma(p1) - LogGamma(q1 - p1);
    if (positivePrefactor && std::isfinite(logPrefactor) && (expansion > 0.0) && (minModulus <= Precision) && (logStokes <= std::log(Precision)))
      return x + (p1 - q1) * std::log(x) + logPrefactor + std::log(expansion);
    const Scalar value = HyperGeom_1_1(p1, q1, x);
    if (!(value > 0.0)) throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1 requires a positive 1F1 value, got 1F1(" << p1 << ";" << q1 << ";" << x << ")=" << value;
    return std::log(value);
  }
  // Large negative argument: evaluate the signed asymptotic expansion before
  // the Kummer transform, which would lose a bounded correction when added to
  // the linear exponential term.
  if (x <= -50.0)
  {
    Complex asymptoticLog;
    if (computeHyperGeom1F1LogAsymptotic(p1, q1, Complex(x, 0.0), asymptoticLog)
        && (std::abs(asymptoticLog.imag()) <= Precision))
      return asymptoticLog.real();
  }
  // Kummer transform, exact: 1F1(p;q;x) = exp(x) 1F1(q-p;q;-x), evaluated in
  // the log domain with the exact two-part transformed parameter.
  const TwoPart transformedParameter = subtractTwoPart({q1, 0.0}, {p1, 0.0});
  const Complex transformed = logHyperGeom1_1Complex(transformedParameter.high, transformedParameter.low, q1, Complex(-x, 0.0));
  if (std::abs(transformed.imag()) > Precision || transformed.real() == -SpecFunc::Infinity)
    throw InvalidArgumentException(HERE) << "Error: LogHyperGeom_1_1 requires a positive 1F1 value, got 1F1(" << p1 << ";" << q1 << ";" << x << ")";
  return x + transformed.real();
}

// Complex natural logarithm of the hypergeometric function of type (1,1).
// For large |x| the two-term DLMF 13.7.2 asymptotic expansion is combined in
// the log domain, so that the result remains finite even when 1F1 itself
// underflows or overflows.  Otherwise the logarithm of the direct evaluation
// is returned.
Complex SpecFunc::LogHyperGeom_1_1(const Scalar p1,
                                  const Scalar q1,
                                  const Complex & x)
{
  return logHyperGeom1_1Complex(p1, 0.0, q1, x);
}

namespace HyperGeomFunctions
{
Bool isHyperGeom1F1AsymptoticAvailable(const Scalar p1,
                                       const Scalar q1,
                                       const Complex & x)
{
  ComplexAsymptoticTerms terms;
  return computeHyperGeom1F1AsymptoticTerms(p1, q1, x, terms);
}
} // namespace HyperGeomFunctions

END_NAMESPACE_OPENTURNS
