//                                               -*- C++ -*-
/**
 *  @brief Genz algorithm to compute rectangular probabilities of multivariate
 *         Normal and Student distributions, and moments of truncated
 *         multivariate Normal distributions.
 *
 *  The quasi-Monte Carlo estimator follows:
 *    A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
 *    Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
 *    DOI: 10.1080/10618600.1992.10477010.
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
#include <algorithm>
#include <limits>

#include "openturns/Genz.hxx"
#include "openturns/Exception.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/LowDiscrepancySequence.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/HaltonSequence.hxx"
#include "openturns/ReverseHaltonSequence.hxx"
#include "openturns/FaureSequence.hxx"
#include "openturns/HaselgroveSequence.hxx"
#include "openturns/TBBImplementation.hxx"
#include "openturns/TriangularMatrix.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace
{

/* Neumaier compensated summation: the weighted estimates add millions of
   terms of very different magnitudes, and the naive sum loses the small ones */
struct CompensatedSum
{
  Scalar total = 0.0;
  Scalar correction = 0.0;

  void add(const Scalar value)
  {
    const Scalar newTotal = total + value;
    if (std::abs(total) >= std::abs(value))
      correction += (total - newTotal) + value;
    else
      correction += (value - newTotal) + total;
    total = newTotal;
  }

  Scalar getValue() const
  {
    return total + correction;
  }

  void join(const CompensatedSum & other)
  {
    add(other.getValue());
  }
};

/* Finite value represented as mantissa * 2^exponent with a normalized
   mantissa. Delaying a rescaling until after the standardized moments have
   been combined avoids underflowing a moment that is representable once the
   marginal deviation is applied */
struct ScaledValue
{
  Scalar mantissa_ = 0.0;
  SignedInteger exponent_ = 0;
};

ScaledValue scaleValue(const Scalar value)
{
  if (value == 0.0) return {};
  // The int exponent is required by std::frexp
  int exponent = 0;
  const Scalar mantissa = std::frexp(value, &exponent);
  return {mantissa, static_cast<SignedInteger>(exponent)};
}

ScaledValue multiplyScaledValues(const ScaledValue & first,
                                 const ScaledValue & second)
{
  if ((first.mantissa_ == 0.0) || (second.mantissa_ == 0.0)) return {};
  int exponent = 0;
  const Scalar mantissa = std::frexp(first.mantissa_ * second.mantissa_, &exponent);
  return {mantissa, first.exponent_ + second.exponent_ + static_cast<SignedInteger>(exponent)};
}

ScaledValue divideScaledValues(const ScaledValue & numerator,
                               const ScaledValue & denominator)
{
  if ((numerator.mantissa_ == 0.0) || (denominator.mantissa_ == 0.0)) return {};
  int exponent = 0;
  const Scalar mantissa = std::frexp(numerator.mantissa_ / denominator.mantissa_, &exponent);
  return {mantissa, numerator.exponent_ - denominator.exponent_ + static_cast<SignedInteger>(exponent)};
}

ScaledValue subtractScaledValues(const ScaledValue & first,
                                 const ScaledValue & second)
{
  if (first.mantissa_ == 0.0) return {-second.mantissa_, second.exponent_};
  if (second.mantissa_ == 0.0) return first;
  const SignedInteger exponent = std::max(first.exponent_, second.exponent_);
  const SignedInteger firstShift = first.exponent_ - exponent;
  const SignedInteger secondShift = second.exponent_ - exponent;
  // A mantissa shifted down by more than the double precision cannot change
  // the difference
  const SignedInteger largestEffectiveShift = std::numeric_limits<Scalar>::digits + 1;
  Scalar mantissa = 0.0;
  if (firstShift >= -largestEffectiveShift)
    mantissa += std::ldexp(first.mantissa_, static_cast<int>(firstShift));
  if (secondShift >= -largestEffectiveShift)
    mantissa -= std::ldexp(second.mantissa_, static_cast<int>(secondShift));
  if (mantissa == 0.0) return {};
  int normalizationExponent = 0;
  const Scalar normalizedMantissa = std::frexp(mantissa, &normalizationExponent);
  return {normalizedMantissa, exponent + static_cast<SignedInteger>(normalizationExponent)};
}

Scalar getScalarValue(const ScaledValue & value)
{
  if (value.mantissa_ == 0.0) return 0.0;
  if (value.exponent_ > std::numeric_limits<int>::max())
    return std::copysign(std::numeric_limits<Scalar>::infinity(), value.mantissa_);
  if (value.exponent_ < std::numeric_limits<int>::min())
    return std::copysign(0.0, value.mantissa_);
  return std::ldexp(value.mantissa_, static_cast<int>(value.exponent_));
}

/* Binary scaled representation of exp(logValue), without forming the
   exponential itself: a tail weight whose exponential underflows as a double
   keeps a finite mantissa and exponent, so it is not discarded before the
   moments are normalized by the total weight */
ScaledValue getExpScaledValue(const Scalar logValue)
{
  if (!std::isfinite(logValue)) return {};
  const Scalar scaledLog = logValue / M_LN2;
  const Scalar exponentScalar = std::floor(scaledLog);
  // The binary exponent is stored as a SignedInteger; leave a margin so that
  // the later additions of factor exponents cannot overflow the integer
  const Scalar maximumExponent = std::ldexp(1.0, std::numeric_limits<SignedInteger>::digits - 1);
  if (!(std::abs(exponentScalar) < 0.5 * maximumExponent)) return {};
  const Scalar fractional = scaledLog - exponentScalar;
  return {std::exp(fractional * M_LN2), static_cast<SignedInteger>(exponentScalar)};
}

/* Compensated sum with a binary exponent: the accumulated quantity is
   getValue() * 2^exponent_. Keeping the exponent separate makes a weighted
   moment representable even when a single term, such as a tiny weight times a
   tiny squared standardized deviation, would underflow a double. The exponent
   is carried through the parallel reduction so that the reducers can be joined
   without losing the scale of the terms */
struct ScaledCompensatedSum
{
  CompensatedSum value_;
  SignedInteger exponent_ = 0;
  Bool isEmpty_ = true;

  /* Add mantissa * 2^exponent */
  void addScaled(const Scalar mantissa,
                 const SignedInteger exponent)
  {
    if (!(mantissa != 0.0)) return;
    // The int exponent is required by std::frexp
    int mantissaExponent = 0;
    const Scalar normalizedMantissa = std::frexp(mantissa, &mantissaExponent);
    const SignedInteger termExponent = exponent + mantissaExponent;
    if (isEmpty_)
    {
      value_.total = normalizedMantissa;
      value_.correction = 0.0;
      exponent_ = termExponent;
      isEmpty_ = false;
      return;
    }
    if (termExponent > exponent_)
    {
      const SignedInteger shift = termExponent - exponent_;
      if (shift > maximumExponentShift_)
      {
        value_.total = 0.0;
        value_.correction = 0.0;
      }
      else
      {
        value_.total = std::ldexp(value_.total, -static_cast<int>(shift));
        value_.correction = std::ldexp(value_.correction, -static_cast<int>(shift));
      }
      exponent_ = termExponent;
    }
    const SignedInteger shift = exponent_ - termExponent;
    if (shift > maximumExponentShift_) return;
    value_.add(std::ldexp(normalizedMantissa, -static_cast<int>(shift)));
  }

  void add(const Scalar value)
  {
    addScaled(value, 0);
  }

  /* Add the product of two or three finite factors without forming the
     product first, which could underflow or overflow */
  void addProduct(const Scalar first,
                  const Scalar second)
  {
    // The int exponents are required by std::frexp
    int firstExponent = 0;
    int secondExponent = 0;
    const Scalar firstMantissa = std::frexp(first, &firstExponent);
    const Scalar secondMantissa = std::frexp(second, &secondExponent);
    addScaled(firstMantissa * secondMantissa,
              static_cast<SignedInteger>(firstExponent) + secondExponent);
  }

  void addProduct(const Scalar first,
                  const Scalar second,
                  const Scalar third)
  {
    // The int exponents are required by std::frexp
    int firstExponent = 0;
    int secondExponent = 0;
    int thirdExponent = 0;
    const Scalar firstMantissa = std::frexp(first, &firstExponent);
    const Scalar secondMantissa = std::frexp(second, &secondExponent);
    const Scalar thirdMantissa = std::frexp(third, &thirdExponent);
    addScaled(firstMantissa * secondMantissa * thirdMantissa,
              static_cast<SignedInteger>(firstExponent) + secondExponent + thirdExponent);
  }

  void addScaledValue(const ScaledValue & value)
  {
    addScaled(value.mantissa_, value.exponent_);
  }

  /* Add value * factor or value * first * second, keeping the binary scale of
     the weight together with the factors instead of forming their product */
  void addScaledProduct(const ScaledValue & value,
                        const Scalar factor)
  {
    if ((value.mantissa_ == 0.0) || !(factor != 0.0)) return;
    // The int exponent is required by std::frexp
    int factorExponent = 0;
    const Scalar factorMantissa = std::frexp(factor, &factorExponent);
    addScaled(value.mantissa_ * factorMantissa, value.exponent_ + factorExponent);
  }

  void addScaledProduct(const ScaledValue & value,
                        const Scalar first,
                        const Scalar second)
  {
    if ((value.mantissa_ == 0.0) || !(first != 0.0) || !(second != 0.0)) return;
    // The int exponents are required by std::frexp
    int firstExponent = 0;
    int secondExponent = 0;
    const Scalar firstMantissa = std::frexp(first, &firstExponent);
    const Scalar secondMantissa = std::frexp(second, &secondExponent);
    addScaled(value.mantissa_ * firstMantissa * secondMantissa,
              value.exponent_ + firstExponent + secondExponent);
  }

  Scalar getValue() const
  {
    if (isEmpty_) return 0.0;
    return getScalarValue(getScaledValue());
  }

  /* Logarithm of the accumulated positive value, without forming it */
  Scalar getLogValue() const
  {
    if (isEmpty_) return SpecFunc::LowestScalar;
    const Scalar value = value_.getValue();
    if (!(value > 0.0)) return SpecFunc::LowestScalar;
    return std::log(value) + 1.0 * exponent_ * M_LN2;
  }

  ScaledValue getScaledValue() const
  {
    if (isEmpty_) return {};
    const Scalar value = value_.getValue();
    if (value == 0.0) return {};
    // The int exponent is required by std::frexp
    int mantissaExponent = 0;
    const Scalar mantissa = std::frexp(value, &mantissaExponent);
    return {mantissa, exponent_ + static_cast<SignedInteger>(mantissaExponent)};
  }

  /* Ratio numerator / denominator, kept in scaled form so that it can be
     rescaled before being rounded even when both sums would underflow as
     doubles */
  ScaledValue divideByScaled(const ScaledCompensatedSum & denominator) const
  {
    return divideScaledValues(getScaledValue(), denominator.getScaledValue());
  }

  void join(const ScaledCompensatedSum & other)
  {
    if (other.isEmpty_) return;
    if (isEmpty_)
    {
      *this = other;
      return;
    }
    if (other.exponent_ > exponent_)
    {
      const SignedInteger shift = other.exponent_ - exponent_;
      if (shift > maximumExponentShift_)
      {
        value_.total = 0.0;
        value_.correction = 0.0;
      }
      else
      {
        value_.total = std::ldexp(value_.total, -static_cast<int>(shift));
        value_.correction = std::ldexp(value_.correction, -static_cast<int>(shift));
      }
      exponent_ = other.exponent_;
    }
    const SignedInteger shift = exponent_ - other.exponent_;
    if (shift > maximumExponentShift_) return;
    value_.add(std::ldexp(other.value_.getValue(), -static_cast<int>(shift)));
  }

private:
  // Largest exponent shift that can still produce a subnormal double
  static constexpr SignedInteger maximumExponentShift_ = std::numeric_limits<Scalar>::digits - std::numeric_limits<Scalar>::min_exponent;
};

/* Narrow interval [alpha, beta] of the standard normal distribution: the
   closed forms for the probability and the moments subtract nearly equal
   densities or CDF values, which loses the interval width. Expand instead the
   density around the midpoint m = (alpha + beta) / 2,
     phi(m + h t) = phi(m) exp(A t + B t^2),
     A = -m h, B = -h^2 / 2, h = (beta - alpha) / 2,
   and integrate the power series of exp(A t + B t^2) term by term. The
   expansion converges rapidly when |m| h + h^2 <= 2, which covers the narrow
   intervals where the closed forms cancel, including far tails. Returns false
   outside this regime, and returns the dimensionless variance on t in
   [-1, 1] so that the half-width can be combined with the deviation before
   squaring. */
Bool computeNarrowStandardNormalInterval(const Scalar alpha,
                                         const Scalar beta,
                                         Scalar & logProbability,
                                         Scalar & mean,
                                         Scalar & varianceFactor)
{
  if (!std::isfinite(alpha) || !std::isfinite(beta)) return false;
  const Scalar halfWidth = 0.5 * (beta - alpha);
  if (!(halfWidth > 0.0)) return false;
  const Scalar midpoint = alpha + halfWidth;
  if (!(std::abs(midpoint) * halfWidth + halfWidth * halfWidth <= 2.0)) return false;
  const Scalar linearCoefficient = -midpoint * halfWidth;
  const Scalar quadraticCoefficient = -0.5 * halfWidth * halfWidth;
  Scalar previousCoefficient = 0.0;
  Scalar coefficient = 1.0;
  Scalar evenIntegral = 0.0;
  Scalar oddMoment = 0.0;
  Scalar evenSecondMoment = 0.0;
  const UnsignedInteger maximumTerms = 60;
  for (UnsignedInteger k = 0; k < maximumTerms; ++k)
  {
    if (k % 2 == 0)
    {
      evenIntegral += coefficient / (1.0 * (k + 1));
      evenSecondMoment += coefficient / (1.0 * (k + 3));
    }
    else
    {
      oddMoment += coefficient / (1.0 * (k + 2));
    }
    const Scalar nextCoefficient = (linearCoefficient * coefficient + 2.0 * quadraticCoefficient * previousCoefficient) / (1.0 * (k + 1));
    previousCoefficient = coefficient;
    coefficient = nextCoefficient;
  }
  if (!(evenIntegral > 0.0)) return false;
  const Scalar centeredMean = oddMoment / evenIntegral;
  logProbability = std::log(2.0 * halfWidth) - 0.5 * midpoint * midpoint - SpecFunc::LOGSQRT2PI + std::log(evenIntegral);
  mean = midpoint + halfWidth * centeredMean;
  varianceFactor = std::max(0.0, evenSecondMoment / evenIntegral - centeredMean * centeredMean);
  return true;
}

/* Integral over s in [0, upperBound] of exp(linear * s + quadratic * s^2),
   evaluated from the Taylor coefficients of the exponential. This is the
   endpoint-anchored expansion of a narrow standard normal interval,
     phi(alpha + width s) = phi(alpha) exp(-alpha width s - width^2 s^2 / 2),
   for s in [0, 1], which avoids both the rounded endpoint CDF/erf differences
   and the cancellation of a squared midpoint when alpha is large */
Scalar getNarrowIntervalSeriesIntegral(const Scalar linear,
                                       const Scalar quadratic,
                                       const Scalar upperBound)
{
  Scalar previousCoefficient = 0.0;
  Scalar coefficient = 1.0;
  Scalar power = upperBound;
  Scalar integral = 0.0;
  const UnsignedInteger maximumTerms = 60;
  for (UnsignedInteger k = 0; k < maximumTerms; ++k)
  {
    const Scalar term = coefficient * power / (1.0 * (k + 1));
    integral += term;
    if ((k >= 10) && (std::abs(term) <= SpecFunc::Precision * std::max(1.0, std::abs(integral)))) break;
    const Scalar nextCoefficient = (linear * coefficient + 2.0 * quadratic * previousCoefficient) / (1.0 * (k + 1));
    previousCoefficient = coefficient;
    coefficient = nextCoefficient;
    power *= upperBound;
  }
  return integral;
}

/* Quantile of the standard normal distribution restricted to a narrow
   interval [alpha, beta], using the endpoint-anchored density expansion. The
   conditional CDF is inverted by safeguarded Newton iterations so that the
   result stays in [alpha, beta] even when the endpoint probabilities have
   rounded to the same value or to zero */
Scalar getNarrowStandardNormalIntervalQuantile(const Scalar alpha,
                                               const Scalar beta,
                                               const Scalar uniform)
{
  if (uniform <= 0.0) return alpha;
  if (uniform >= 1.0) return beta;
  const Scalar width = beta - alpha;
  if (!(width > 0.0)) return alpha;
  const Scalar linear = -alpha * width;
  const Scalar quadratic = -0.5 * width * width;
  const Scalar totalIntegral = getNarrowIntervalSeriesIntegral(linear, quadratic, 1.0);
  if (!(totalIntegral > 0.0) || !std::isfinite(totalIntegral))
    return alpha + uniform * width;
  Scalar lower = 0.0;
  Scalar upper = 1.0;
  Scalar position = uniform;
  for (UnsignedInteger iteration = 0; iteration < 20; ++iteration)
  {
    const Scalar cumulative = getNarrowIntervalSeriesIntegral(linear, quadratic, position) / totalIntegral;
    const Scalar residual = cumulative - uniform;
    if (std::abs(residual) <= 16.0 * SpecFunc::Precision) break;
    if (residual > 0.0) upper = position;
    else lower = position;
    const Scalar logDensity = linear * position + quadratic * position * position - std::log(totalIntegral);
    const Scalar density = std::exp(logDensity);
    Scalar candidate = position;
    if ((density > 0.0) && std::isfinite(density)) candidate = position - residual / density;
    if (!((candidate > lower) && (candidate < upper))) candidate = 0.5 * (lower + upper);
    if (candidate == position) break;
    position = candidate;
  }
  position = std::min(1.0, std::max(0.0, position));
  return std::min(beta, std::max(alpha, alpha + width * position));
}

/* Invert log Phi(z) = logTarget (tail false) or log Q(z) = logTarget (tail
   true) inside the bracket [lower, upper], using a Newton iteration
   safeguarded by the monotonic bracket. The initial guess is the scalar
   normal quantile when the target is representable and an asymptotic
   inversion otherwise, so subnormal targets keep their deep-tail quantile */
Scalar invertStandardNormalLogProbability(const Scalar lower,
                                          const Scalar upper,
                                          const Scalar logTarget,
                                          const Bool tail)
{
  if (!(upper > lower)) return lower;
  Scalar guess = 0.0;
  const Scalar logMinimum = std::log(std::numeric_limits<Scalar>::min());
  if (logTarget > logMinimum)
  {
    if (tail)
    {
      if (logTarget < -M_LN2) guess = DistFunc::qNormal(std::exp(logTarget), true);
      else guess = DistFunc::qNormal(-std::expm1(logTarget), false);
    }
    else
    {
      if (logTarget < -M_LN2) guess = DistFunc::qNormal(std::exp(logTarget), false);
      else guess = DistFunc::qNormal(-std::expm1(logTarget), true);
    }
  }
  else
  {
    // Asymptotic inversion of log Phi(z) ~ -z^2/2 - log(|z| sqrt(2 pi))
    Scalar estimate = std::sqrt(-2.0 * logTarget);
    const Scalar logSqrt2Pi = 0.5 * std::log(2.0 * M_PI);
    for (UnsignedInteger iteration = 0; iteration < 4; ++iteration)
    {
      const Scalar argument = -2.0 * (logTarget + logSqrt2Pi + std::log(estimate));
      if (!(argument > 0.0)) break;
      estimate = std::sqrt(argument);
    }
    guess = tail ? estimate : -estimate;
  }
  Scalar z = std::min(upper, std::max(lower, guess));
  Scalar low = lower;
  Scalar high = upper;
  const Scalar tolerance = 8.0 * SpecFunc::Precision * std::max(1.0, std::abs(logTarget));
  for (UnsignedInteger iteration = 0; iteration < 64; ++iteration)
  {
    const Scalar logValue = tail ? DistFunc::logpNormal(z, true) : DistFunc::logpNormal(z);
    const Scalar residual = logValue - logTarget;
    if (std::isfinite(residual) && (std::abs(residual) <= tolerance)) break;
    if (residual > 0.0)
    {
      if (tail) low = z;
      else high = z;
    }
    else
    {
      if (tail) high = z;
      else low = z;
    }
    Scalar derivative = 0.0;
    if (std::isfinite(logValue))
    {
      const Scalar logDensity = DistFunc::logdNormal(z);
      if (std::isfinite(logDensity))
      {
        const Scalar densityOverProbability = std::exp(logDensity - logValue);
        derivative = tail ? -densityOverProbability : densityOverProbability;
      }
    }
    Scalar candidate = z;
    if ((derivative != 0.0) && std::isfinite(derivative))
      candidate = z - residual / derivative;
    if (!((candidate > low) && (candidate < high)))
      candidate = 0.5 * (low + high);
    if (candidate == z) break;
    z = candidate;
  }
  return std::min(upper, std::max(lower, z));
}

/* Quantile of the standard normal distribution restricted to [alpha, beta]
   from its survival probability, in log domain. The survival value
   Q(z) = (1 - u) Q(alpha) + u Q(beta) is formed with LogSumExp so that
   subnormal or underflowing endpoint probabilities do not collapse to a
   rounded zero; the inversion is bracketed by [alpha, beta] and therefore
   cannot return a quantile outside the conditional interval */
Scalar getStandardNormalLogTailQuantile(const Scalar alpha,
                                        const Scalar beta,
                                        const Scalar uniform)
{
  if (uniform <= 0.0) return alpha;
  if (uniform >= 1.0) return beta;
  const Scalar logTailAlpha = DistFunc::logpNormal(alpha, true);
  const Scalar logTailBeta = DistFunc::logpNormal(beta, true);
  const Scalar logTarget = SpecFunc::LogSumExp(std::log1p(-uniform) + logTailAlpha,
                                               std::log(uniform) + logTailBeta);
  if (!(logTarget > SpecFunc::LowestScalar))
    return alpha + uniform * (beta - alpha);
  return invertStandardNormalLogProbability(alpha, beta, logTarget, true);
}

/* Same as getStandardNormalLogTailQuantile for the cumulative probability
   Phi(z) = (1 - u) Phi(alpha) + u Phi(beta) */
Scalar getStandardNormalLogCDFQuantile(const Scalar alpha,
                                       const Scalar beta,
                                       const Scalar uniform)
{
  if (uniform <= 0.0) return alpha;
  if (uniform >= 1.0) return beta;
  const Scalar logCDFAlpha = DistFunc::logpNormal(alpha);
  const Scalar logCDFBeta = DistFunc::logpNormal(beta);
  const Scalar logTarget = SpecFunc::LogSumExp(std::log1p(-uniform) + logCDFAlpha,
                                               std::log(uniform) + logCDFBeta);
  if (!(logTarget > SpecFunc::LowestScalar))
    return alpha + uniform * (beta - alpha);
  return invertStandardNormalLogProbability(alpha, beta, logTarget, false);
}

/* Logarithm of the probability of the interval [alpha, beta] of a standard
   normal variable. The narrow-interval expansion is used first when it
   converges, avoiding the cancellation of rounded erf or CDF values.
   Otherwise the dominant tail is used, with the difference of the two
   logarithms of the same tail computed by log1p so that deep tails stay
   representable even when the scalar probabilities underflow */
Scalar getStandardNormalIntervalLogProbability(const Scalar alpha,
                                               const Scalar beta)
{
  if (!(beta > alpha)) return SpecFunc::LowestScalar;
  Scalar logProbability = 0.0;
  Scalar mean = 0.0;
  Scalar varianceFactor = 0.0;
  if (computeNarrowStandardNormalInterval(alpha, beta, logProbability, mean, varianceFactor))
    return logProbability;
  if ((beta < 0.0) || (std::abs(alpha) >= std::abs(beta)))
  {
    const Scalar logCDFAlpha = DistFunc::logpNormal(alpha);
    const Scalar logCDFBeta = DistFunc::logpNormal(beta);
    if (!(logCDFBeta > SpecFunc::LowestScalar)) return logCDFBeta;
    return logCDFBeta + std::log1p(-std::exp(logCDFAlpha - logCDFBeta));
  }
  const Scalar logTailAlpha = DistFunc::logpNormal(alpha, true);
  const Scalar logTailBeta = DistFunc::logpNormal(beta, true);
  if (!(logTailAlpha > SpecFunc::LowestScalar)) return logTailAlpha;
  return logTailAlpha + std::log1p(-std::exp(logTailBeta - logTailAlpha));
}

/* Probability of the interval [alpha, beta] of a standard normal variable */
Scalar getStandardNormalIntervalProbability(const Scalar alpha,
                                           const Scalar beta)
{
  const Scalar logProbability = getStandardNormalIntervalLogProbability(alpha, beta);
  if (!(logProbability > SpecFunc::LowestScalar)) return 0.0;
  return SpecFunc::Clip01(std::exp(logProbability));
}

/* Map a probability to a standard normal quantile. The endpoints 0 and 1 are
   mapped to finite quantiles by DistFunc::qNormal, so a representable interior
   probability is inverted as is: raising it to a floor of the order of the
   machine precision would lift a deep tail coordinate out of the conditional
   interval it belongs to. The guards below only keep a value rounded outside
   [0, 1] from reaching the inverse CDF, so that a semi-infinite conditional
   interval cannot produce an infinite coordinate */
Scalar getGenzQuantile(const Scalar probability)
{
  return DistFunc::qNormal(std::min(1.0, std::max(0.0, probability)));
}

/* Same as getGenzQuantile for a survival probability: the returned quantile z
   satisfies 1 - Phi(z) = probability */
Scalar getGenzSurvivalQuantile(const Scalar survivalProbability)
{
  return DistFunc::qNormal(std::min(1.0, std::max(0.0, survivalProbability)), true);
}

/* Check the arguments shared by the rectangular probability, moment and
   sampling routines */
void checkGenzArguments(const Point & a,
                        const Point & b,
                        const Point & mu,
                        const TriangularMatrix & L)
{
  const UnsignedInteger d = L.getDimension();
  if (d == 0) throw InvalidDimensionException(HERE) << "Error: the dimension must be at least 1, here d=" << d;
  if (a.getDimension() != d) throw InvalidDimensionException(HERE) << "Error: the lower bound a must have dimension=" << d << ", here dimension=" << a.getDimension();
  if (b.getDimension() != d) throw InvalidDimensionException(HERE) << "Error: the upper bound b must have dimension=" << d << ", here dimension=" << b.getDimension();
  if (mu.getDimension() != d) throw InvalidDimensionException(HERE) << "Error: the mean mu must have dimension=" << d << ", here dimension=" << mu.getDimension();
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    if (!(a[i] <= b[i])) throw InvalidArgumentException(HERE) << "Error: the lower bound a must be less or equal to the upper bound b, here a[" << i << "]=" << a[i] << " > b[" << i << "]=" << b[i];
  }
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    if (!(L(i, i) > 0.0)) throw InvalidArgumentException(HERE) << "Error: the diagonal of the Cholesky factor must be strictly positive, here L(" << i << "," << i << ")=" << L(i, i);
  }
}

/* Replace the infinite bounds by finite values of the same effect. The sign is
   kept: a lower bound equal to +inf, or an upper bound equal to -inf, defines
   an empty interval and must not be turned into a whole line. */
void getFiniteGenzBounds(const Point & a,
                         const Point & b,
                         Point & lower,
                         Point & upper)
{
  lower = a;
  upper = b;
  const Scalar maxScalar = SpecFunc::MaxScalar;
  for (UnsignedInteger i = 0; i < a.getDimension(); ++i)
  {
    if (std::isinf(lower[i])) lower[i] = (lower[i] > 0.0) ? maxScalar : -maxScalar;
    if (std::isinf(upper[i])) upper[i] = (upper[i] > 0.0) ? maxScalar : -maxScalar;
  }
}

/* Center of the second-moment accumulation: the projection of the mean onto
   the box. Centering there instead of at the mean keeps the sampled
   deviations of the order of the box size when the box lies far from the
   mean, which avoids the cancellation in E[X X^T] - E[X] E[X]^T */
Point getMomentCenter(const Point & mu,
                      const Point & lower,
                      const Point & upper)
{
  const UnsignedInteger d = mu.getDimension();
  Point center(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    center[i] = std::min(upper[i], std::max(lower[i], mu[i]));
  return center;
}

/* Sequential Genz decomposition shared by the rectangular probability and the
   moment entry points, for a normal distribution N(mu, L L^T) and a box [a, b].
   Given the uniform point u, the coordinates of z = L^{-1} (x - mu) are drawn
   in turn from their conditional truncated standard normal distribution,

     z_i = Phi^{-1}(e_i + u_i (f_i - e_i)),
     e_i = Phi((a_i - y_i) / L_ii),  f_i = Phi((b_i - y_i) / L_ii),
     y_j <- y_j + L_ji z_i,

   and p = prod_i (f_i - e_i) is the conditional probability of the box, so that
   P(box) = E[p] and, for any function g,

     E[g(X) 1_box] = E[p g(X)].

   The sequential transformation above is the Genz algorithm, see A. Genz,
   "Numerical computation of multivariate normal probabilities", Journal of
   Computational and Graphical Statistics 1(2), 141-149 (1992), and A. Genz and
   F. Bretz, "Computation of Multivariate Normal and t Probabilities", Springer
   (2009). The accumulation of the first and second moment of the truncated law
   in the same pass is not part of these works: it follows from the identity
   above applied to g(x) = x and g(x) = x x^T, see W. C. Horrace, "Some results
   on the multivariate truncated normal distribution", Journal of Multivariate
   Analysis 94(1), 209-221 (2005).

   The logarithm of the conditional probability is returned, and SpecFunc::
   LowestScalar when it is zero: the weights of a low probability box span many
   orders of magnitude, and both the product of the conditional widths and the
   sum of their squares underflow. The callers sum them in log space with
   SpecFunc::LogSumExp, which is associative and commutative, so that a parallel
   reduction does not depend on the order in which the threads are combined.

   When WithPoint is true the difference x - mu of the proposal point is stored
   in meanDeviation and the last coordinate is drawn as well. The point is a
   weighted proposal, not a draw from the truncated law: its own density is
   prod_i phi(z_i) 1_box / prod_i (f_i - e_i), and only the pair of a point and
   its weight is distributed as the truncated law. */
template <Bool WithPoint>
Scalar mvn_genz(
  const Point & a,
  const Point & b,
  const TriangularMatrix & L,
  const Sample & sobol,
  const UnsignedInteger k,
  const UnsignedInteger offset,
  const UnsignedInteger d,
  Point & meanDeviation)
{
  Scalar logProbability = 0.0;
  Point y(d, 0.0);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    // Degenerate dimension: the calling code should have marginalized it
    if (!(L(i, i) > 0.0)) return SpecFunc::LowestScalar;
    const Scalar ai = (a[i] - y[i]) / L(i, i);
    const Scalar bi = (b[i] - y[i]) / L(i, i);
    const Bool drawPoint = WithPoint || (i < d - 1);
    const Scalar uniform = drawPoint ? sobol(k, i + offset) : 0.0;
    Scalar zi = 0.0;
    Scalar logWidth = SpecFunc::LowestScalar;
    if (!std::isfinite(ai) || !std::isfinite(bi))
    {
      /* Infinite bounds keep the scalar direct inversion: the tail probability
         at the infinite endpoint is exactly zero or one */
      if (ai >= 0.0)
      {
        const Scalar qa = DistFunc::pNormal(ai, true);
        const Scalar qb = DistFunc::pNormal(bi, true);
        const Scalar width = qa - qb;
        if (!(width > 0.0)) return SpecFunc::LowestScalar;
        logWidth = std::log(width);
        if (drawPoint)
          zi = getGenzSurvivalQuantile(qa - uniform * width);
      }
      else if (bi <= 0.0)
      {
        const Scalar ea = DistFunc::pNormal(ai);
        const Scalar fb = DistFunc::pNormal(bi);
        const Scalar width = fb - ea;
        if (!(width > 0.0)) return SpecFunc::LowestScalar;
        logWidth = std::log(width);
        if (drawPoint)
          zi = getGenzQuantile(ea + uniform * width);
      }
      else
      {
        const Scalar qa = DistFunc::pNormal(ai, true);
        const Scalar qb = DistFunc::pNormal(bi, true);
        const Scalar width = qa - qb;
        if (!(width > 0.0)) return SpecFunc::LowestScalar;
        logWidth = std::log(width);
        if (drawPoint)
          zi = getGenzSurvivalQuantile(qa - uniform * width);
      }
    }
    else
    {
      Scalar narrowMean = 0.0;
      Scalar narrowVarianceFactor = 0.0;
      if (computeNarrowStandardNormalInterval(ai, bi, logWidth, narrowMean, narrowVarianceFactor))
      {
        /* The narrow-interval expansion replaces both the rounded erf/CDF
           difference that defines the conditional width and the quantile
           inversion, which then stays inside the conditional interval even
           when its endpoints share the same probability */
        if (drawPoint)
          zi = getNarrowStandardNormalIntervalQuantile(ai, bi, uniform);
      }
      else
      {
        logWidth = getStandardNormalIntervalLogProbability(ai, bi);
        if (!(logWidth > SpecFunc::LowestScalar)) return SpecFunc::LowestScalar;
        if (drawPoint)
        {
          if ((bi < 0.0) || (std::abs(ai) >= std::abs(bi)))
            zi = getStandardNormalLogCDFQuantile(ai, bi, uniform);
          else
            zi = getStandardNormalLogTailQuantile(ai, bi, uniform);
        }
      }
    }
    if (!(logWidth > SpecFunc::LowestScalar)) return SpecFunc::LowestScalar;
    logProbability += logWidth;
    if (WithPoint)
    {
      meanDeviation[i] = y[i] + L(i, i) * zi;
    }
    for (UnsignedInteger j = i + 1; j < d; ++j)
    {
      y[j] += L(j, i) * zi;
    }
  }
  return logProbability;
}

} // anonymous namespace

namespace
{
LowDiscrepancySequence GetGenzSequence(const UnsignedInteger dimension)
{
  const String name(ResourceMap::GetAsString("Genz-LowDiscrepancySequence"));
  if (name == "HaltonSequence") return HaltonSequence(dimension);
  if (name == "ReverseHaltonSequence") return ReverseHaltonSequence(dimension);
  if (name == "FaureSequence") return FaureSequence(dimension);
  if (name == "HaselgroveSequence") return HaselgroveSequence(dimension);
  // default: SobolSequence, also handles "SobolSequence", with HaltonSequence as a fallback if the dimension is too large for SobolSequence
  if (dimension <= SobolSequence::MaximumDimension)
    return SobolSequence(dimension, "MULTIDIGIT");
  return HaltonSequence(dimension, "RANDOM");
}
} // anonymous namespace

/* Rectangular probability of a multivariate normal distribution by the
   quasi-Monte Carlo algorithm of:
     A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
     Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
     DOI: 10.1080/10618600.1992.10477010. */
Scalar mvn_rectangular_probability(
  const Point & a,
  const Point & b,
  const Point & mu,
  const TriangularMatrix & L,
  const UnsignedInteger n)
{
  const UnsignedInteger d = L.getDimension();

  checkGenzArguments(a, b, mu, L);
  if (n < 1) throw InvalidArgumentException(HERE) << "Error: the sample size n must be positive, here n=" << n;

  const Point a0(a - mu);
  const Point b0(b - mu);

  if (d == 1)
  {
    const Scalar alpha = a0[0] / L(0, 0);
    const Scalar beta = b0[0] / L(0, 0);
    return SpecFunc::Clip01(getStandardNormalIntervalProbability(alpha, beta));
  }

  const LowDiscrepancySequence seq(GetGenzSequence(d - 1));
  const Sample sobolPoints(seq.generate(n));

  struct Reduce
  {
    const Sample & sobolPoints_;
    const Point & a0_;
    const Point & b0_;
    const TriangularMatrix & L_;
    const UnsignedInteger d_;
    Point unusedPoint_;
    Scalar logSum_;

    Reduce(const Sample & sp,
           const Point & a0,
           const Point & b0,
           const TriangularMatrix & L,
           const UnsignedInteger d)
      : sobolPoints_(sp)
      , a0_(a0)
      , b0_(b0)
      , L_(L)
      , d_(d)
      , logSum_(SpecFunc::LowestScalar)
    {
      // Nothing to do
    }

    Reduce(const Reduce & other,
           TBBImplementation::Split)
      : sobolPoints_(other.sobolPoints_)
      , a0_(other.a0_)
      , b0_(other.b0_)
      , L_(other.L_)
      , d_(other.d_)
      , logSum_(SpecFunc::LowestScalar)
    {
      // Nothing to do
    }

    void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r)
    {
      for (UnsignedInteger k = r.begin(); k != r.end(); ++k)
      {
        logSum_ = SpecFunc::LogSumExp(logSum_,
                                      mvn_genz<false>(a0_, b0_, L_, sobolPoints_, k, 0, d_, unusedPoint_));
      }
    }

    void join(const Reduce& other)
    {
      logSum_ = SpecFunc::LogSumExp(logSum_, other.logSum_);
    }
  };

  Reduce body(sobolPoints, a0, b0, L, d);
  TBBImplementation::ParallelReduce(0, n, body);
  return SpecFunc::Clip01(std::exp(body.logSum_ - std::log(static_cast<Scalar>(n))));
}

Scalar mvn_rectangular_probability(
  const Point & a,
  const Point & b,
  const TriangularMatrix & L,
  const UnsignedInteger n)
{
  const UnsignedInteger d = L.getDimension();
  return mvn_rectangular_probability(a, b, Point(d, 0.0), L, n);
}

GenzMoments mvn_rectangular_moments(
  const Point & a,
  const Point & b,
  const Point & mu,
  const TriangularMatrix & L,
  const UnsignedInteger n)
{
  const UnsignedInteger d = L.getDimension();

  checkGenzArguments(a, b, mu, L);
  if (n < 1) throw InvalidArgumentException(HERE) << "Error: the sample size n must be positive, here n=" << n;

  Point lower;
  Point upper;
  getFiniteGenzBounds(a, b, lower, upper);
  const Point a0(lower - mu);
  const Point b0(upper - mu);

  GenzMoments moments;
  moments.probability = 1.0;
  moments.mean = mu;
  moments.covariance = CovarianceMatrix(d);
  moments.effectiveSampleSize = 1.0 * n;

  // Exact one-dimensional formulas: phi and Phi denote the standard normal
  // pdf and cdf, and for a < Z < b
  // E[Z] = (phi(a) - phi(b)) / (Phi(b) - Phi(a)),
  // E[Z^2] = 1 + (a phi(a) - b phi(b)) / (Phi(b) - Phi(a)).
  if (d == 1)
  {
    const Scalar sigma = L(0, 0);
    const Scalar alpha = a0[0] / sigma;
    const Scalar beta = b0[0] / sigma;
    Scalar standardMean = 0.0;
    Scalar varianceFactor = 0.0;
    Scalar logNarrowProbability = 0.0;
    if (computeNarrowStandardNormalInterval(alpha, beta, logNarrowProbability, standardMean, varianceFactor))
    {
      const Scalar halfWidth = 0.5 * (beta - alpha);
      const Scalar scaledDeviation = sigma * halfWidth * std::sqrt(varianceFactor);
      moments.probability = SpecFunc::Clip01(std::exp(logNarrowProbability));
      moments.mean = Point(1, mu[0] + sigma * standardMean);
      moments.covariance(0, 0) = scaledDeviation * scaledDeviation;
      return moments;
    }
    const Scalar probability = getStandardNormalIntervalProbability(alpha, beta);
    if (!(probability > 0.0))
      throw InvalidArgumentException(HERE) << "Error: the rectangular probability is zero, the moments are undefined";
    const Scalar alphaPDF = std::isfinite(alpha) ? alpha * DistFunc::dNormal(alpha) : 0.0;
    const Scalar betaPDF = std::isfinite(beta) ? beta * DistFunc::dNormal(beta) : 0.0;
    standardMean = (DistFunc::dNormal(alpha) - DistFunc::dNormal(beta)) / probability;
    const Scalar standardSecondMoment = 1.0 + (alphaPDF - betaPDF) / probability;
    const Scalar standardVariance = std::max(0.0, standardSecondMoment - standardMean * standardMean);
    const Scalar standardDeviation = std::sqrt(standardVariance);
    moments.probability = SpecFunc::Clip01(probability);
    moments.mean = Point(1, mu[0] + sigma * standardMean);
    moments.covariance(0, 0) = (sigma * standardDeviation) * (sigma * standardDeviation);
    return moments;
  }

  const LowDiscrepancySequence seq(GetGenzSequence(d));
  const Sample sobolPoints(seq.generate(n));

  const Point center(getMomentCenter(mu, lower, upper));
  const Point shift(mu - center);
  // Marginal standard deviations of N(mu, L L^T): the i-th row of L is the
  // projection of coordinate i onto the independent standard normal factors,
  // so sigma_i is the Euclidean norm of that row. The sampled deviations are
  // standardized by sigma_i before accumulating the moments, which keeps the
  // squared deviations representable when the coordinates have widely
  // different scales; the covariance is rescaled after normalization
  Point marginalSigma(d);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    Scalar rowNorm = 0.0;
    for (UnsignedInteger j = 0; j <= i; ++j)
      rowNorm = std::hypot(rowNorm, L(i, j));
    marginalSigma[i] = rowNorm;
  }

  struct MomentsReduce
  {
    const Sample & sobolPoints_;
    const Point & a0_;
    const Point & b0_;
    const Point & shift_;
    const TriangularMatrix & L_;
    const Point & marginalSigma_;
    const UnsignedInteger d_;
    ScaledCompensatedSum probability_;
    /* The logarithm of the sum of the squared weights: the squared weights of
       a deep tail box underflow when they are summed as numbers, and the
       effective sample size is a ratio of two such sums. SpecFunc::LogSumExp
       is associative and commutative, so the parallel reduction does not depend
       on the order in which the threads are combined */
    Scalar logSumSquaredProbability_;
    Collection<ScaledCompensatedSum> firstMoment_;
    Collection<ScaledCompensatedSum> secondMoment_;
    Point meanDeviation_;
    Point centerDeviation_;

    MomentsReduce(const Sample & sp,
                  const Point & a0,
                  const Point & b0,
                  const Point & shift,
                  const TriangularMatrix & L,
                  const Point & marginalSigma,
                  const UnsignedInteger d)
      : sobolPoints_(sp)
      , a0_(a0)
      , b0_(b0)
      , shift_(shift)
      , L_(L)
      , marginalSigma_(marginalSigma)
      , d_(d)
      , logSumSquaredProbability_(SpecFunc::LowestScalar)
      , firstMoment_(d)
      , secondMoment_(d * (d + 1) / 2)
      , meanDeviation_(d, 0.0)
      , centerDeviation_(d, 0.0)
    {
      // Nothing to do
    }

    MomentsReduce(const MomentsReduce & other,
                  TBBImplementation::Split)
      : sobolPoints_(other.sobolPoints_)
      , a0_(other.a0_)
      , b0_(other.b0_)
      , shift_(other.shift_)
      , L_(other.L_)
      , marginalSigma_(other.marginalSigma_)
      , d_(other.d_)
      , logSumSquaredProbability_(SpecFunc::LowestScalar)
      , firstMoment_(other.d_)
      , secondMoment_(other.d_ * (other.d_ + 1) / 2)
      , meanDeviation_(other.d_, 0.0)
      , centerDeviation_(other.d_, 0.0)
    {
      // Nothing to do
    }

    void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r)
    {
      for (UnsignedInteger k = r.begin(); k != r.end(); ++k)
      {
        const Scalar logWeight = mvn_genz<true>(a0_, b0_, L_, sobolPoints_, k, 0, d_, meanDeviation_);
        // A point with a zero weight carries no information, and may come
        // with an undetermined coordinate
        if (!(std::isfinite(logWeight))) continue;
        // Keep the weight as a binary scaled value instead of forming its
        // exponential: a positive weight below the smallest subnormal still
        // contributes to the conditional moments once normalized by the total
        const ScaledValue weight = getExpScaledValue(logWeight);
        if (weight.mantissa_ == 0.0) continue;
        // Both effective-sample-size sums use the same retained samples, with
        // the weight kept in log space
        logSumSquaredProbability_ = SpecFunc::LogSumExp(logSumSquaredProbability_, 2.0 * logWeight);
        probability_.addScaledValue(weight);
        for (UnsignedInteger i = 0; i < d_; ++i)
          centerDeviation_[i] = (shift_[i] + meanDeviation_[i]) / marginalSigma_[i];
        for (UnsignedInteger i = 0; i < d_; ++i)
        {
          firstMoment_[i].addScaledProduct(weight, centerDeviation_[i]);
          for (UnsignedInteger j = 0; j <= i; ++j)
            secondMoment_[i * (i + 1) / 2 + j].addScaledProduct(weight, centerDeviation_[i], centerDeviation_[j]);
        }
      }
    }

    void join(const MomentsReduce & other)
    {
      probability_.join(other.probability_);
      logSumSquaredProbability_ = SpecFunc::LogSumExp(logSumSquaredProbability_, other.logSumSquaredProbability_);
      for (UnsignedInteger i = 0; i < d_; ++i)
        firstMoment_[i].join(other.firstMoment_[i]);
      for (UnsignedInteger i = 0; i < secondMoment_.getSize(); ++i)
        secondMoment_[i].join(other.secondMoment_[i]);
    }
  };

  MomentsReduce body(sobolPoints, a0, b0, shift, L, marginalSigma, d);
  TBBImplementation::ParallelReduce(0, n, body);

  // The truncated moments are undefined when the box has a zero probability:
  // after the binary scaling, an empty sum is the only zero-mass case, since
  // an underflowing individual weight leaves a nonzero scaled accumulator
  const Scalar logSumProbability = body.probability_.getLogValue();
  if (body.probability_.isEmpty_ || !(logSumProbability > SpecFunc::LowestScalar))
    throw InvalidArgumentException(HERE) << "Error: the rectangular probability is zero, the moments are undefined; increase Genz-DefaultSampleSize";
  moments.probability = SpecFunc::Clip01(std::exp(logSumProbability - std::log(1.0 * n)));
  // (sum p)^2 / sum p^2, computed in logarithmic space: the squared weights
  // of a deep tail box underflow when they are summed as numbers
  moments.effectiveSampleSize = std::exp(2.0 * logSumProbability - body.logSumSquaredProbability_);
  Collection<ScaledValue> centeredMean(d);
  for (UnsignedInteger i = 0; i < d; ++i)
    centeredMean[i] = body.firstMoment_[i].divideByScaled(body.probability_);
  moments.mean = Point(d);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    const ScaledValue scaledMean = multiplyScaledValues(centeredMean[i], scaleValue(marginalSigma[i]));
    moments.mean[i] = center[i] + getScalarValue(scaledMean);
  }
  SymmetricMatrix covariance(d);
  for (UnsignedInteger i = 0; i < d; ++i)
  {
    const ScaledValue sigmaI = scaleValue(marginalSigma[i]);
    for (UnsignedInteger j = 0; j <= i; ++j)
    {
      const ScaledValue standardizedSecondMoment = body.secondMoment_[i * (i + 1) / 2 + j].divideByScaled(body.probability_);
      const ScaledValue centeredProduct = multiplyScaledValues(centeredMean[i], centeredMean[j]);
      const ScaledValue centeredSecondMoment = subtractScaledValues(standardizedSecondMoment, centeredProduct);
      const ScaledValue sigmaProduct = multiplyScaledValues(sigmaI, scaleValue(marginalSigma[j]));
      ScaledValue scaledCovariance = multiplyScaledValues(centeredSecondMoment, sigmaProduct);
      // A round-off negative variance is meaningless
      if ((i == j) && (scaledCovariance.mantissa_ < 0.0)) scaledCovariance = {};
      covariance(i, j) = getScalarValue(scaledCovariance);
    }
  }
  moments.covariance = CovarianceMatrix(covariance);
  return moments;
}

/* Rectangular probability of a multivariate Student distribution by the
   quasi-Monte Carlo algorithm of:
     A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
     Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
     DOI: 10.1080/10618600.1992.10477010,
   applied to each chi-square-scaled normal rectangular probability. */
Scalar mvt_rectangular_probability(
  const Point & a,
  const Point & b,
  const Point & mu,
  const TriangularMatrix & L,
  const Scalar nu,
  const UnsignedInteger n)
{
  const UnsignedInteger d = L.getDimension();

  checkGenzArguments(a, b, mu, L);
  if (n < 1) throw InvalidArgumentException(HERE) << "Error: the sample size n must be positive, here n=" << n;
  if (!(nu > 0.0)) throw InvalidArgumentException(HERE) << "Error: the degrees of freedom nu must be positive, here nu=" << nu;

  const Point a0(a - mu);
  const Point b0(b - mu);

  const LowDiscrepancySequence seq(GetGenzSequence(d));
  const Sample sobolPoints(seq.generate(n));

  struct Reduce
  {
    const Sample & sobolPoints_;
    const Point & a0_;
    const Point & b0_;
    const TriangularMatrix & L_;
    const UnsignedInteger d_;
    const Scalar nu_;
    const Scalar isqrtnu_;
    Point unusedPoint_;
    Scalar logSum_;

    Reduce(const Sample & sp,
           const Point & a0,
           const Point & b0,
           const TriangularMatrix & L,
           const UnsignedInteger d,
           const Scalar nu)
      : sobolPoints_(sp)
      , a0_(a0)
      , b0_(b0)
      , L_(L)
      , d_(d)
      , nu_(nu)
      , isqrtnu_(1.0 / std::sqrt(nu))
      , logSum_(SpecFunc::LowestScalar)
    {
      // Nothing to do
    }

    Reduce(const Reduce & other,
           TBBImplementation::Split)
      : sobolPoints_(other.sobolPoints_)
      , a0_(other.a0_)
      , b0_(other.b0_)
      , L_(other.L_)
      , d_(other.d_)
      , nu_(other.nu_)
      , isqrtnu_(other.isqrtnu_)
      , logSum_(SpecFunc::LowestScalar)
    {
      // Nothing to do
    }

    void operator()(const TBBImplementation::BlockedRange<UnsignedInteger> & r)
    {
      for (UnsignedInteger k = r.begin(); k != r.end(); ++k)
      {
        const Scalar s = DistFunc::qChi(nu_, sobolPoints_(k, 0)) * isqrtnu_;
        logSum_ = SpecFunc::LogSumExp(logSum_,
                                      mvn_genz<false>(a0_ * s, b0_ * s, L_, sobolPoints_, k, 1, d_, unusedPoint_));
      }
    }

    void join(const Reduce& other)
    {
      logSum_ = SpecFunc::LogSumExp(logSum_, other.logSum_);
    }
  };

  Reduce body(sobolPoints, a0, b0, L, d, nu);
  TBBImplementation::ParallelReduce(0, n, body);
  return SpecFunc::Clip01(std::exp(body.logSum_ - std::log(static_cast<Scalar>(n))));
}

Scalar mvt_rectangular_probability(
  const Point & a,
  const Point & b,
  const TriangularMatrix & L,
  const Scalar nu,
  const UnsignedInteger n)
{
  const UnsignedInteger d = L.getDimension();
  return mvt_rectangular_probability(a, b, Point(d, 0.0), L, nu, n);
}

END_NAMESPACE_OPENTURNS
