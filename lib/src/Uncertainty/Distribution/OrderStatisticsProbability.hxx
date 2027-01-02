//                                               -*- C++ -*-
/**
 *  @brief Shared scaled probability arithmetic for order-statistics recursions
 *
 *  This private header provides the floating-point arithmetic shared by the
 *  CDF and rectangular-probability recursions of the uniform order-statistics
 *  distributions. Probabilities are stored as a normal mantissa in [0.5, 1)
 *  together with a binary exponent, so intermediate products and binomial
 *  seeds never lose precision in the subnormal range and the final sum is
 *  rounded to a Scalar only once.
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
#ifndef OPENTURNS_ORDERSTATISTICSPROBABILITY_HXX
#define OPENTURNS_ORDERSTATISTICSPROBABILITY_HXX

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

#include "openturns/OTtypes.hxx"
#include "openturns/Collection.hxx"
#include "openturns/DistFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace OrderStatisticsProbability
{

// Non-negative value written as mantissa * 2^exponent, with either a zero
// mantissa or a normal mantissa in [0.5, 1).
struct ScaledProbability
{
  Scalar mantissa_ = 0.0;
  SignedInteger exponent_ = 0;

  Bool isZero() const
  {
    return mantissa_ == 0.0;
  }
};

inline ScaledProbability fromScalar(const Scalar value)
{
  ScaledProbability result;
  if (!(value > 0.0)) return result;
  int binaryExponent = 0; // std::frexp requires an int
  result.mantissa_ = std::frexp(value, &binaryExponent);
  result.exponent_ = binaryExponent;
  return result;
}

inline ScaledProbability fromLog(const Scalar logValue)
{
  ScaledProbability result;
  // exp(-1e6) is far below the Scalar range and would only overflow the
  // integer exponent; such a probability cannot contribute to a representable
  // sum for any practical sample size.
  if (!(logValue > -1.0e6)) return result;
  const Scalar log2Value = logValue * M_LOG2E;
  const Scalar floorLog2 = std::floor(log2Value);
  result.exponent_ = static_cast<SignedInteger>(floorLog2);
  int binaryExponent = 0; // std::frexp requires an int
  result.mantissa_ = std::frexp(std::exp2(log2Value - floorLog2), &binaryExponent);
  result.exponent_ += binaryExponent;
  return result;
}

inline ScaledProbability multiply(const ScaledProbability & left,
                                  const ScaledProbability & right)
{
  ScaledProbability result;
  if (left.isZero() || right.isZero()) return result;
  int binaryExponent = 0; // std::frexp requires an int
  result.mantissa_ = std::frexp(left.mantissa_ * right.mantissa_, &binaryExponent);
  result.exponent_ = left.exponent_ + right.exponent_ + binaryExponent;
  return result;
}

inline ScaledProbability divide(const ScaledProbability & numerator,
                                const ScaledProbability & denominator)
{
  ScaledProbability result;
  if (numerator.isZero() || denominator.isZero()) return result;
  int binaryExponent = 0; // std::frexp requires an int
  result.mantissa_ = std::frexp(numerator.mantissa_ / denominator.mantissa_, &binaryExponent);
  result.exponent_ = numerator.exponent_ - denominator.exponent_ + binaryExponent;
  return result;
}

inline ScaledProbability multiplyByScalar(const ScaledProbability & value,
    const Scalar factor)
{
  return multiply(value, fromScalar(factor));
}

inline ScaledProbability divideByScalar(const ScaledProbability & value,
                                        const Scalar divisor)
{
  return divide(value, fromScalar(divisor));
}

inline void addTo(ScaledProbability & sum,
                  const ScaledProbability & term)
{
  if (term.isZero()) return;
  if (sum.isZero())
  {
    sum = term;
    return;
  }
  ScaledProbability smaller(term);
  if (sum.exponent_ < smaller.exponent_)
  {
    std::swap(sum, smaller);
  }
  const SignedInteger exponentGap = smaller.exponent_ - sum.exponent_;
  // A term below 2^-64 of the current sum cannot change any of its 53 bits.
  if (exponentGap < -64) return;
  const Scalar mantissa = sum.mantissa_ + std::ldexp(smaller.mantissa_, static_cast<int>(exponentGap));
  int binaryExponent = 0; // std::frexp requires an int
  sum.mantissa_ = std::frexp(mantissa, &binaryExponent);
  sum.exponent_ += binaryExponent;
}

inline Scalar toScalar(const ScaledProbability & value)
{
  if (value.isZero()) return 0.0;
  if (value.exponent_ > 1024) return std::numeric_limits<Scalar>::infinity();
  if (value.exponent_ < -1074) return 0.0;
  return std::ldexp(value.mantissa_, static_cast<int>(value.exponent_));
}

// Fill the scaled probabilities of a Binomial(trialCount, probability)
// distribution for successCount in [minimumSuccess, trialCount]. The mode is
// used as the seed and the neighbouring probabilities are obtained by the
// first-order recurrence in scaled arithmetic, so a seed or a term in the
// subnormal range keeps its full relative precision.
inline void fillBinomial(Collection<ScaledProbability> & probabilities,
                         const UnsignedInteger trialCount,
                         const Scalar probability,
                         const UnsignedInteger minimumSuccess)
{
  if (minimumSuccess > trialCount) return;
  if (probability <= 0.0)
  {
    for (UnsignedInteger k = minimumSuccess; k <= trialCount; ++k)
      probabilities[k] = ScaledProbability();
    if (minimumSuccess == 0) probabilities[0] = fromScalar(1.0);
    return;
  }
  if (probability >= 1.0)
  {
    for (UnsignedInteger k = minimumSuccess; k <= trialCount; ++k)
      probabilities[k] = ScaledProbability();
    probabilities[trialCount] = fromScalar(1.0);
    return;
  }
  const UnsignedInteger mode = std::min(trialCount,
                                        static_cast<UnsignedInteger>(std::floor((1.0 * trialCount + 1.0) * probability)));
  if (minimumSuccess <= mode)
  {
    ScaledProbability value(fromLog(DistFunc::logdBinomial(trialCount, probability, mode)));
    probabilities[mode] = value;
    for (UnsignedInteger k = mode; k > minimumSuccess; )
    {
      --k;
      value = multiplyByScalar(value, 1.0 * (k + 1));
      value = divideByScalar(value, 1.0 * (trialCount - k));
      value = multiplyByScalar(value, 1.0 - probability);
      value = divideByScalar(value, probability);
      probabilities[k] = value;
    }
    value = probabilities[mode];
    for (UnsignedInteger k = mode; k < trialCount; )
    {
      value = multiplyByScalar(value, 1.0 * (trialCount - k));
      value = divideByScalar(value, 1.0 * (k + 1));
      value = multiplyByScalar(value, probability);
      value = divideByScalar(value, 1.0 - probability);
      ++k;
      probabilities[k] = value;
    }
  }
  else
  {
    ScaledProbability value(fromLog(DistFunc::logdBinomial(trialCount, probability, minimumSuccess)));
    probabilities[minimumSuccess] = value;
    for (UnsignedInteger k = minimumSuccess; k < trialCount; )
    {
      value = multiplyByScalar(value, 1.0 * (trialCount - k));
      value = divideByScalar(value, 1.0 * (k + 1));
      value = multiplyByScalar(value, probability);
      value = divideByScalar(value, 1.0 - probability);
      ++k;
      probabilities[k] = value;
    }
  }
}

// Propagate the distribution of the number of underlying variables below a
// threshold to the next threshold, requiring the final count to be at least
// minimumCount. The conditional probability is taken through the failure
// probability when success is near one, so that a small tail is not rounded
// away by 1 - failure.
inline void propagateBinomial(Collection<ScaledProbability> & state,
                              const UnsignedInteger sampleSize,
                              const Scalar previousThreshold,
                              const Scalar currentThreshold,
                              const UnsignedInteger minimumCount)
{
  Collection<ScaledProbability> nextState(sampleSize + 1);
  Collection<ScaledProbability> binomial(sampleSize + 1);
  const Scalar remainingInterval = 1.0 - previousThreshold;
  const Scalar failureProbability = (remainingInterval > 0.0) ? (1.0 - currentThreshold) / remainingInterval : 0.0;
  if (failureProbability < 0.5)
  {
    if (failureProbability <= 0.0)
    {
      ScaledProbability total;
      for (UnsignedInteger previousCount = 0; previousCount <= sampleSize; ++previousCount)
        addTo(total, state[previousCount]);
      if (sampleSize >= minimumCount) nextState[sampleSize] = total;
      state = nextState;
      return;
    }
    for (UnsignedInteger previousCount = 0; previousCount <= sampleSize; ++previousCount)
    {
      const ScaledProbability & previousProbability = state[previousCount];
      if (previousProbability.isZero()) continue;
      const UnsignedInteger remainingCount = sampleSize - previousCount;
      const UnsignedInteger minimumIncrement = (minimumCount > previousCount) ? minimumCount - previousCount : 0;
      if (minimumIncrement > remainingCount) continue;
      fillBinomial(binomial, remainingCount, failureProbability, 0);
      const UnsignedInteger maximumFailure = remainingCount - minimumIncrement;
      for (UnsignedInteger failureCount = 0; failureCount <= maximumFailure; ++failureCount)
      {
        const ScaledProbability contribution = multiply(previousProbability, binomial[failureCount]);
        if (!contribution.isZero())
          addTo(nextState[sampleSize - failureCount], contribution);
      }
    }
    state = nextState;
    return;
  }
  const Scalar successProbability = (currentThreshold - previousThreshold) / remainingInterval;
  if (successProbability <= 0.0)
  {
    for (UnsignedInteger previousCount = 0; previousCount <= sampleSize; ++previousCount)
      if (previousCount >= minimumCount) nextState[previousCount] = state[previousCount];
    state = nextState;
    return;
  }
  for (UnsignedInteger previousCount = 0; previousCount <= sampleSize; ++previousCount)
  {
    const ScaledProbability & previousProbability = state[previousCount];
    if (previousProbability.isZero()) continue;
    const UnsignedInteger remainingCount = sampleSize - previousCount;
    const UnsignedInteger minimumIncrement = (minimumCount > previousCount) ? minimumCount - previousCount : 0;
    if (minimumIncrement > remainingCount) continue;
    fillBinomial(binomial, remainingCount, successProbability, minimumIncrement);
    for (UnsignedInteger increment = minimumIncrement; increment <= remainingCount; ++increment)
    {
      const ScaledProbability contribution = multiply(previousProbability, binomial[increment]);
      if (!contribution.isZero())
        addTo(nextState[previousCount + increment], contribution);
    }
  }
  state = nextState;
}

} // namespace OrderStatisticsProbability

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_ORDERSTATISTICSPROBABILITY_HXX */
