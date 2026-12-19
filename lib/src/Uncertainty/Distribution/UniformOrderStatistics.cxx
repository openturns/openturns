//                                               -*- C++ -*-
/**
 *  @brief The UniformOrderStatistics distribution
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
#include "openturns/Indices.hxx"
#include "openturns/UniformOrderStatistics.hxx"
#include "openturns/MarginalUniformOrderStatistics.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/Beta.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Distribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(UniformOrderStatistics)

static const Factory<UniformOrderStatistics> Factory_UniformOrderStatistics;


/* Parameters constructor */
UniformOrderStatistics::UniformOrderStatistics(const UnsignedInteger dimension)
  : DistributionImplementation()
{
  setName("UniformOrderStatistics");
  setDimension(dimension);
  computeRange();
  logNormalization_ = SpecFunc::LogGamma(dimension + 1);
  vertices_ = Sample(dimension + 1, dimension);
  for (UnsignedInteger i = 0; i <= dimension; ++i)
    for (UnsignedInteger j = i; j < dimension; ++j)
      vertices_(i, j) = 1.0;
  IndicesCollection simplices(1, dimension + 1);
  for (UnsignedInteger i = 0; i <= dimension; ++i)
    simplices(0, i) = i;
  simplex_ = MeshDomain(Mesh(vertices_, simplices));
}

/* Comparison operator */
Bool UniformOrderStatistics::operator ==(const UniformOrderStatistics & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && vertices_ == other.vertices_;
}

Bool UniformOrderStatistics::equals(const DistributionImplementation & other) const
{
  const UniformOrderStatistics* p_other = dynamic_cast<const UniformOrderStatistics*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String UniformOrderStatistics::__repr__() const
{
  OSS oss(true);
  oss << "class=" << UniformOrderStatistics::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " simplex=" << simplex_;
  return oss;
}

String UniformOrderStatistics::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(dimension = " << dimension_ << ")";
  return oss;
}

/* Virtual constructor */
UniformOrderStatistics * UniformOrderStatistics::clone() const
{
  return new UniformOrderStatistics(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void UniformOrderStatistics::computeRange()
{
  setRange(Interval(dimension_));
}

/* Get one realization of the distribution. */
Point UniformOrderStatistics::getRealization() const
{
  return DistFunc::rUniformSimplex(vertices_);
}

/* Get the PDF of the distribution */
Scalar UniformOrderStatistics::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  if (!simplex_.contains(point))
    return 0.0;
  return std::exp(logNormalization_);
}

Scalar UniformOrderStatistics::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  if (!simplex_.contains(point))
    return SpecFunc::LowestScalar;
  return logNormalization_;
}

namespace
{
// The free functions are embedded into an anonymous namespace and are prefixed by the class name,
// see Mesh.cxx
//
// Fill the probabilities of a Binomial(trialCount, probability) distribution
// for successCount in [minimumSuccess, trialCount]. The mode value is the
// starting point and the neighbouring probabilities are obtained by the
// first-order recurrence, so all terms stay non-negative and no factorial
// overflows.
void UniformOrderStatistics_fillBinomial(Point & probabilities,
    const UnsignedInteger trialCount,
    const Scalar probability,
    const UnsignedInteger minimumSuccess)
{
  if (minimumSuccess > trialCount) return;
  if (probability <= 0.0)
  {
    for (UnsignedInteger k = minimumSuccess; k <= trialCount; ++k)
      probabilities[k] = 0.0;
    if (minimumSuccess == 0) probabilities[0] = 1.0;
    return;
  }
  if (probability >= 1.0)
  {
    for (UnsignedInteger k = minimumSuccess; k <= trialCount; ++k)
      probabilities[k] = 0.0;
    probabilities[trialCount] = 1.0;
    return;
  }
  const UnsignedInteger mode = std::min(trialCount,
                                        static_cast<UnsignedInteger>(std::floor((1.0 * trialCount + 1.0) * probability)));
  if (minimumSuccess <= mode)
  {
    const Scalar modeProbability = DistFunc::dBinomial(trialCount, probability, mode);
    probabilities[mode] = modeProbability;
    Scalar value = modeProbability;
    for (UnsignedInteger k = mode; k > minimumSuccess; )
    {
      --k;
      value *= ((1.0 * (k + 1)) / (1.0 * (trialCount - k))) * ((1.0 - probability) / probability);
      probabilities[k] = value;
    }
    value = modeProbability;
    for (UnsignedInteger k = mode; k < trialCount; )
    {
      value *= ((1.0 * (trialCount - k)) / (1.0 * (k + 1))) * (probability / (1.0 - probability));
      ++k;
      probabilities[k] = value;
    }
  }
  else
  {
    Scalar value = DistFunc::dBinomial(trialCount, probability, minimumSuccess);
    probabilities[minimumSuccess] = value;
    for (UnsignedInteger k = minimumSuccess; k < trialCount; )
    {
      value *= ((1.0 * (trialCount - k)) / (1.0 * (k + 1))) * (probability / (1.0 - probability));
      ++k;
      probabilities[k] = value;
    }
  }
}

// Add a non-negative contribution to a sum with Kahan compensated summation.
void UniformOrderStatistics_addCompensated(Point & sum,
    Point & compensation,
    const UnsignedInteger index,
    const Scalar value)
{
  const Scalar corrected = value - compensation[index];
  const Scalar updated = sum[index] + corrected;
  compensation[index] = (updated - sum[index]) - corrected;
  sum[index] = updated;
}
} // Anonymous namespace

namespace
{
// Binomial-difference dynamic programming used as a fallback when the binomial
// coefficients of Noe's recursion do not fit in a Scalar (dimension > 1029).
Scalar UniformOrderStatistics_computeCDFFallback(const Point & thresholds,
    const UnsignedInteger dimension,
    const UnsignedInteger effectiveDimension)
{
  // Let C_m be the number of underlying variables below thresholds[m]. The
  // event is C_m >= m + 1 for each m. Propagate the distribution of C_m by a
  // non-negative dynamic programming recursion: given C_m, the number of
  // additional variables below thresholds[m + 1] is binomial.
  Point state(dimension + 1, 0.0);
  UniformOrderStatistics_fillBinomial(state, dimension, thresholds[0], 1);
  Point probabilities(dimension + 1, 0.0);
  for (UnsignedInteger m = 1; m < effectiveDimension; ++m)
  {
    const Scalar previousThreshold = thresholds[m - 1];
    const Scalar currentThreshold = thresholds[m];
    const Scalar conditionalProbability = std::min(1.0, (currentThreshold - previousThreshold) / (1.0 - previousThreshold));
    const UnsignedInteger previousRank = m;
    const UnsignedInteger currentRank = m + 1;
    Point nextState(dimension + 1, 0.0);
    Point compensation(dimension + 1, 0.0);
    if (conditionalProbability <= 0.0)
    {
      for (UnsignedInteger count = currentRank; count <= dimension; ++count)
        nextState[count] = state[count];
    }
    else
    {
      for (UnsignedInteger previousCount = previousRank; previousCount <= dimension; ++previousCount)
      {
        const Scalar previousProbability = state[previousCount];
        if (previousProbability <= 0.0) continue;
        const UnsignedInteger remainingCount = dimension - previousCount;
        const UnsignedInteger minimumIncrement = (currentRank > previousCount) ? currentRank - previousCount : 0;
        if (minimumIncrement > remainingCount) continue;
        UniformOrderStatistics_fillBinomial(probabilities, remainingCount, conditionalProbability, minimumIncrement);
        for (UnsignedInteger increment = minimumIncrement; increment <= remainingCount; ++increment)
        {
          const Scalar contribution = previousProbability * probabilities[increment];
          if (contribution > 0.0)
            UniformOrderStatistics_addCompensated(nextState, compensation, previousCount + increment, contribution);
        }
      }
    }
    state = nextState;
  }
  Scalar probability = 0.0;
  Scalar compensation = 0.0;
  for (UnsignedInteger count = effectiveDimension; count <= dimension; ++count)
  {
    const Scalar corrected = state[count] - compensation;
    const Scalar updated = probability + corrected;
    compensation = (updated - probability) - corrected;
    probability = updated;
  }
  return SpecFunc::Clip01(probability);
}
} // Anonymous namespace

/* Get the CDF of the distribution.
   The recursion is the one of:
     R. Noe, "The calculation of distributions of two-sided Kolmogorov-Smirnov
     type statistics", The Annals of Mathematical Statistics, 43(1), 58-64,
     1972, DOI: 10.1214/aoms/1177692700.
   See also:
     J. von Schroeder and T. Dickhaus, "Efficient calculation of the joint
     distribution of order statistics", Computational Statistics & Data
     Analysis, 144, 106899, 2020, DOI: 10.1016/j.csda.2019.106899. */
Scalar UniformOrderStatistics::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (std::isnan(point[i])) return std::numeric_limits<Scalar>::quiet_NaN();
  // Special case in dimension 1
  if (dimension == 1)
  {
    if (point[0] <= 0.0) return 0.0;
    if (point[0] >= 1.0) return 1.0;
    return point[0];
  }
  // The constraints X_(i) <= x_i are equivalent to X_(i) <= min_{j >= i} x_j,
  // with nondecreasing thresholds.
  Point thresholds(point);
  for (UnsignedInteger i = dimension - 1; i > 0; --i)
    thresholds[i - 1] = std::min(thresholds[i - 1], thresholds[i]);
  if (thresholds[0] <= 0.0) return 0.0;
  if (thresholds[0] >= 1.0) return 1.0;
  // Constraints with a threshold at or above 1 are automatically satisfied.
  UnsignedInteger effectiveDimension = dimension;
  while ((effectiveDimension > 0) && (thresholds[effectiveDimension - 1] >= 1.0))
    --effectiveDimension;
  // C(dimension, floor(dimension / 2)) exceeds the Scalar range starting at
  // dimension = 1030: its value needs 1025 binary digits while a Scalar has a
  // 1024-bit significand.
  const UnsignedInteger maximumNoeDimension = 1029;
  if (dimension > maximumNoeDimension)
    return UniformOrderStatistics_computeCDFFallback(thresholds, dimension, effectiveDimension);
  // Noe's recursion in its direct double-precision form (Noe 1972; von
  // Schroeder and Dickhaus 2020, Lemma 3.3, full references at computeCDF):
  // with b_0 = 0, b_m the nondecreasing
  // thresholds clamped to 1 and delta_m = b_m - b_{m-1}, the coefficients
  // Q_i(m) satisfy
  //   Q_i(1) = b_1^i,
  //   Q_i(m) = sum_{k=m-1}^{i} C(i, k) delta_m^{i-k} Q_k(m-1),
  // and the CDF is Q_n(n). The binomial coefficients are built once by Pascal's
  // recursion and all the summands are non-negative, so no cancellation occurs.
  // The other recursions from the same paper were benchmarked and rejected:
  // Bolshev's and Steck's recursions in double precision suffer catastrophic
  // cancellation (NaN or up to 1e11-1e15 ulp on small thresholds), their
  // exact-rational versions agree bit-for-bit but are 22-38 times slower, and
  // Noe's recursion in double-double is faithfully rounded (0.3-0.5 ulp)
  // but about 10 times slower for a 2-17 ulp error in plain double precision.
  const UnsignedInteger stride = dimension + 1;
  Point binomial(stride * stride, 0.0);
  binomial[0] = 1.0;
  for (UnsignedInteger i = 1; i <= dimension; ++i)
  {
    const UnsignedInteger row = i * stride;
    const UnsignedInteger previousRow = (i - 1) * stride;
    binomial[row] = 1.0;
    for (UnsignedInteger k = 1; k < i; ++k)
      binomial[row + k] = binomial[previousRow + k - 1] + binomial[previousRow + k];
    binomial[row + i] = 1.0;
  }
  Point state(stride, 0.0);
  Point nextState(stride, 0.0);
  Point powers(stride, 1.0);
  // Point::operator[] is virtual: the inner loops of the recursion go through
  // the underlying storage to remain at the speed of the plain paper-form
  // implementation.
  const Scalar *binomialData = &binomial[0];
  Scalar *stateData = &state[0];
  Scalar *nextData = &nextState[0];
  Scalar *powersData = &powers[0];
  stateData[0] = 1.0;
  // Once a threshold reaches 1, the following deltas are zero and Q_i(m)
  // propagates unchanged, so the last useful step is the one that clamps the
  // first vacuous constraint to 1.
  const UnsignedInteger lastStep = (effectiveDimension < dimension) ? effectiveDimension + 1 : dimension;
  // A delta below one raised to a large power underflows before the binomial
  // coefficient that multiplies it can bring the term back into the Scalar
  // range: with 170 thresholds at 0.01 in dimension 200, 0.01^170 is below the
  // smallest subnormal number although C(200, 170) * 0.01^170 is a normal
  // number, and the direct recursion would return zero. Record any such
  // underflow and fall back to the binomial-difference recursion if the final
  // probability is itself not normal: a normal probability reached without the
  // lost terms is accurate to the recursion precision, whereas a zero or
  // subnormal one may be the trace of the underflow.
  Bool underflow = false;
  const Scalar minimumNormal = std::numeric_limits<Scalar>::min();
  for (UnsignedInteger m = 1; m <= lastStep; ++m)
  {
    const Scalar previousThreshold = (m == 1) ? 0.0 : thresholds[m - 2];
    const Scalar currentThreshold = (m <= effectiveDimension) ? thresholds[m - 1] : 1.0;
    const Scalar delta = currentThreshold - previousThreshold;
    powersData[0] = 1.0;
    for (UnsignedInteger j = 1; j <= dimension; ++j)
    {
      powersData[j] = powersData[j - 1] * delta;
      if ((delta > 0.0) && (delta < 1.0) && (powersData[j] < minimumNormal))
        underflow = true;
    }
    for (UnsignedInteger i = m; i <= dimension; ++i)
    {
      const Scalar *row = binomialData + i * stride;
      Scalar sum = 0.0;
      for (UnsignedInteger k = m - 1; k <= i; ++k)
        sum += row[k] * powersData[i - k] * stateData[k];
      nextData[i] = sum;
      if ((delta > 0.0) && (sum < minimumNormal))
        underflow = true;
    }
    for (UnsignedInteger i = 0; i < m; ++i)
      nextData[i] = 0.0;
    std::swap(stateData, nextData);
  }
  const Scalar probability = SpecFunc::Clip01(stateData[dimension]);
  if (underflow && (probability < minimumNormal))
    return UniformOrderStatistics_computeCDFFallback(thresholds, dimension, effectiveDimension);
  return probability;
}

/* Get the probability content of an interval.
   The count propagation is the binomial dynamic programming recursion behind
   Noe's CDF algorithm:
     R. Noe, "The calculation of distributions of two-sided Kolmogorov-Smirnov
     type statistics", The Annals of Mathematical Statistics, 43(1), 58-64,
     1972, DOI: 10.1214/aoms/1177692700.
   See also:
     J. von Schroeder and T. Dickhaus, "Efficient calculation of the joint
     distribution of order statistics", Computational Statistics & Data
     Analysis, 144, 106899, 2020, DOI: 10.1016/j.csda.2019.106899. */
Scalar UniformOrderStatistics::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  const Interval reducedInterval(interval.intersect(range_));
  Point lowerBounds(reducedInterval.getLowerBound());
  Point upperBounds(reducedInterval.getUpperBound());
  // A NaN bound is not a bound. The clipping below would replace it by 0 or 1
  // through the comparisons of std::min and std::max, which are all false for
  // a NaN, and the probability of an undefined event would then be returned as
  // if the bound were finite. computeCDF propagates a NaN coordinate the same
  // way.
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (std::isnan(lowerBounds[i]) || std::isnan(upperBounds[i]))
      return std::numeric_limits<Scalar>::quiet_NaN();
  if (reducedInterval.isEmpty()) return 0.0;
  if (reducedInterval == range_) return 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    lowerBounds[i] = std::min(1.0, std::max(0.0, lowerBounds[i]));
    upperBounds[i] = std::min(1.0, std::max(0.0, upperBounds[i]));
  }
  // The constraints U_(i) >= a_i and U_(i) <= b_i are constraints on the
  // number of underlying variables below each bound: N(a_i) <= i - 1 and
  // N(b_i) >= i for a one-based rank i. Propagate the distribution of N(t)
  // across the sorted bounds by the same non-negative binomial dynamic
  // programming recursion as the CDF, restricting the possible counts at each
  // bound.
  Point thresholds;
  thresholds.add(0.0);
  thresholds.add(1.0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    thresholds.add(lowerBounds[i]);
    thresholds.add(upperBounds[i]);
  }
  std::sort(thresholds.begin(), thresholds.end());
  thresholds.erase(std::unique(thresholds.begin(), thresholds.end()), thresholds.end());
  Point state(dimension + 1, 0.0);
  state[0] = 1.0;
  Point probabilities(dimension + 1, 0.0);
  Scalar previousThreshold = 0.0;
  for (UnsignedInteger thresholdIndex = 0; thresholdIndex < thresholds.getSize(); ++thresholdIndex)
  {
    const Scalar currentThreshold = thresholds[thresholdIndex];
    if (currentThreshold > previousThreshold)
    {
      const Scalar conditionalProbability = std::min(1.0, (currentThreshold - previousThreshold) / (1.0 - previousThreshold));
      Point nextState(dimension + 1, 0.0);
      Point compensation(dimension + 1, 0.0);
      for (UnsignedInteger previousCount = 0; previousCount <= dimension; ++previousCount)
      {
        const Scalar previousProbability = state[previousCount];
        if (previousProbability <= 0.0) continue;
        const UnsignedInteger remainingCount = dimension - previousCount;
        UniformOrderStatistics_fillBinomial(probabilities, remainingCount, conditionalProbability, 0);
        for (UnsignedInteger increment = 0; increment <= remainingCount; ++increment)
        {
          const Scalar contribution = previousProbability * probabilities[increment];
          if (contribution > 0.0)
            UniformOrderStatistics_addCompensated(nextState, compensation, previousCount + increment, contribution);
        }
      }
      state = nextState;
      previousThreshold = currentThreshold;
    }
    UnsignedInteger minimumCount = 0;
    UnsignedInteger maximumCount = dimension;
    for (UnsignedInteger index = 0; index < dimension; ++index)
    {
      if (lowerBounds[index] == currentThreshold)
        maximumCount = std::min(maximumCount, index);
      if (upperBounds[index] == currentThreshold)
        minimumCount = std::max(minimumCount, index + 1);
    }
    if (minimumCount > maximumCount) return 0.0;
    for (UnsignedInteger count = 0; count < minimumCount; ++count)
      state[count] = 0.0;
    for (UnsignedInteger count = maximumCount + 1; count <= dimension; ++count)
      state[count] = 0.0;
  }
  Scalar probability = 0.0;
  Scalar compensation = 0.0;
  for (UnsignedInteger count = 0; count <= dimension; ++count)
  {
    const Scalar corrected = state[count] - compensation;
    const Scalar updated = probability + corrected;
    compensation = (updated - probability) - corrected;
    probability = updated;
  }
  return SpecFunc::Clip01(probability);
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar UniformOrderStatistics::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (xj < 0.0) return 0.0;
  if (xj >= 1.0) return 0.0;
  if (conditioningDimension == 0) return std::pow(1.0 - xj, dimension_ - 1.0) / dimension_;
  // The conditioning values must be in nondecreasing order
  if (!xcond.isNonDecreasing()) return 0.0;
  const UnsignedInteger k = xcond.getDimension();
  const Scalar xKm1 = xcond[k - 1];
  if (xj < xKm1) return 0.0;
  return (dimension_ - k) * std::pow((1.0 - xj) / (1.0 - xKm1), dimension_ - k - 1.0) / (1.0 - xKm1);
}

Point UniformOrderStatistics::computeSequentialConditionalPDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional PDF at a point of dimension=" << x.getDimension() << " not equal to the distribution dimension=" << dimension_;
  Point result(dimension_);
  if (!((x[0] >= 0.0) && (x[0] < 1.0))) return result;
  result[0] = std::pow(1.0 - x[0], dimension_ - 1.0) / dimension_;
  for (UnsignedInteger k = 1; k < dimension_; ++k)
  {
    // If at one step the components of x are not in nondecreasing order, all the subsequent conditional PDF
    // will be zero
    const Scalar xKm1 = x[k - 1];
    if (!((x[k] >= xKm1) && (x[k] < 1.0))) return result;
    result[k] = (dimension_ - k) * std::pow((1.0 - x[k]) / (1.0 - xKm1), dimension_ - k - 1.0) / (1.0 - xKm1);
  }
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar UniformOrderStatistics::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!(xj > 0.0)) return 0.0;
  if (conditioningDimension == 0) return (!(xj < 1.0) ? 1.0 : 1.0 - std::pow(1.0 - xj, dimension_));
  // The conditioning values must be in nondecreasing order
  if (!xcond.isNonDecreasing()) return 0.0;
  const UnsignedInteger k = xcond.getDimension();
  const Scalar xKm1 = xcond[k - 1];
  if (!(xj > xKm1)) return 0.0;
  if (!(xj < 1.0)) return 1.0;
  return 1.0 - std::pow((1.0 - xj) / (1.0 - xKm1), dimension_ - k);
}

Point UniformOrderStatistics::computeSequentialConditionalCDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional CDF at a point of dimension=" << x.getDimension() << " not equal to the distribution dimension=" << dimension_;
  Point result(dimension_);
  if (!(x[0] > 0)) return result;
  result[0] = 1.0 - std::pow(1.0 - x[0], dimension_);
  for (UnsignedInteger k = 1; k < dimension_; ++k)
  {
    // If at one step the components of x are not in nondecreasing order, all the subsequent conditional PDF
    // will be zero
    const Scalar xKm1 = x[k - 1];
    if (!(x[k] > xKm1)) return result;
    if (!(x[k] < 1.0)) result[k] = 1.0;
    else result[k] = 1.0 - std::pow((1.0 - x[k]) / (1.0 - xKm1), dimension_ - k);
  }
  return result;
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
Scalar UniformOrderStatistics::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q=" << p << " outside of [0, 1]";
  if (conditioningDimension == 0) return 1.0 - std::pow(1.0 - p, 1.0 / dimension_);
  // The conditioning values must be in nondecreasing order
  if (!xcond.isNonDecreasing()) return 0.0;
  const UnsignedInteger k = xcond.getDimension();
  const Scalar yKm1 = xcond[k - 1];
  if (!((yKm1 >= 0.0) && (yKm1 <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning point outside of the conditioning distribution range";
  return SpecFunc::Clip01(1.0 - (1.0 - yKm1) * std::pow(1.0 - p, 1.0 / (dimension_ - k)));
}

Point UniformOrderStatistics::computeSequentialConditionalQuantile(const Point & q) const
{
  if (q.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional PDF at a quantile level vector of dimension=" << q.getDimension() << " not equal to the distribution dimension=" << dimension_;
  if (!((q[0] >= 0.0) && (q[0] <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[0]=" << q[0] << " outside of [0, 1]";
  Point result(dimension_);
  result[0] = SpecFunc::Clip01(1.0 - std::pow(1.0 - q[0], 1.0 / dimension_));
  for (UnsignedInteger k = 1; k < dimension_; ++k)
  {
    if (!((q[k] >= 0.0) && (q[k] <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[" << k << "]=" << q[k] << " outside of [0, 1]";
    result[k] = SpecFunc::Clip01(1.0 - (1.0 - result[k - 1]) * std::pow(1.0 - q[k], 1.0 / (dimension_ - k)));
  }
  return result;
}

/* Compute the mean of the distribution */
void UniformOrderStatistics::computeMean() const
{
  mean_ = Point(dimension_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    mean_[i] =  (i + 1.0) / (dimension_ + 1.0);
  isAlreadyComputedMean_ = true;
}

/* Compute the entropy of the distribution */
Scalar UniformOrderStatistics::computeEntropy() const
{
  return -SpecFunc::LogGamma(dimension_ + 1.0);
}

/* Get the standard deviation of the distribution */
Point UniformOrderStatistics::getStandardDeviation() const
{
  Point sigma(dimension_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    sigma[i] = 1.0 / (dimension_ + 1.0) * std::sqrt((i + 1.0) * (dimension_ - i) / (dimension_ + 2.0));
  return sigma;
}

/* Get the skewness of the distribution */
Point UniformOrderStatistics::getSkewness() const
{
  Point skewness(dimension_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    skewness[i] = 2.0 * (dimension_ - 1.0 - 2.0 * i) / (dimension_ + 3.0) * std::sqrt((dimension_ + 2.0) / ((i + 1.0) * (dimension_ - i)));
  return skewness;
}

/* Get the kurtosis of the distribution */
Point UniformOrderStatistics::getKurtosis() const
{
  Point kurtosis(dimension_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    kurtosis[i] = 3.0 * (dimension_ + 2.0) * (2.0 * (dimension_ + 1.0) * (dimension_ + 1.0) + (i + 1.0) * ((dimension_ + 1.0) - 6.0) * (dimension_ - i)) / ((i + 1.0) * (dimension_ - i) * (3.0 + (dimension_ + 1.0)) * (2.0 + (dimension_ + 1.0)));
  return kurtosis;
}

/* Compute the covariance of the distribution */
void UniformOrderStatistics::computeCovariance() const
{
  covariance_ = CovarianceMatrix(dimension_);
  for (UnsignedInteger j = 0; j < dimension_; ++j)
    for (UnsignedInteger i = 0; i <= j; ++i)
      covariance_(i, j) = (i + 1.0) * (dimension_ - j) / ((dimension_ + 1.0) * (dimension_ + 1.0) * (dimension_ + 2.0));
  isAlreadyComputedCovariance_ = true;
}

/* Get the quantile of the distribution */
Scalar UniformOrderStatistics::computeScalarQuantile(const Scalar prob,
    const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  if (tail) return 1.0 - prob;
  return prob;
}

/* Get the i-th marginal distribution */
Distribution UniformOrderStatistics::getMarginal(const UnsignedInteger i) const
{
  if (i >= dimension_) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  return getMarginal(Indices(1, i));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution UniformOrderStatistics::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  if (dimension == 1) return clone();
  if (indices.getSize() == 1)
  {
    const UnsignedInteger i = indices[0];
    Beta marginal(i + 1.0, dimension_ - i, 0.0, 1.0);
    marginal.setDescription(Description(1, getDescription()[i]));
    return marginal;
  }
  // The MarginalUniformOrderStatistics needs increasing indices
  if (indices.isStrictlyIncreasing())
    return MarginalUniformOrderStatistics(dimension_, indices);
  else
    return DistributionImplementation::getMarginal(indices);
} // getMarginal(Indices)

/* Tell if the distribution has independent marginals */
Bool UniformOrderStatistics::hasIndependentCopula() const
{
  return getDimension() == 1;
}

/* Tell if the distribution has an elliptical copula */
Bool UniformOrderStatistics::hasEllipticalCopula() const
{
  return hasIndependentCopula();
}

/* Get the Spearman correlation of the distribution */
CorrelationMatrix UniformOrderStatistics::getSpearmanCorrelation() const
{
  return DistributionImplementation::getSpearmanCorrelation();
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix UniformOrderStatistics::getKendallTau() const
{
  return DistributionImplementation::getKendallTau();
}

Point UniformOrderStatistics::getParameter() const
{
  return Point();
}

Description UniformOrderStatistics::getParameterDescription() const
{
  return Description();
}

/* Method save() stores the object through the StorageManager */
void UniformOrderStatistics::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "logNormalization_", logNormalization_ );
  adv.saveAttribute( "vertices_", vertices_ );
  adv.saveAttribute( "simplex_", simplex_ );
}

/* Method load() reloads the object from the StorageManager */
void UniformOrderStatistics::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "logNormalization_", logNormalization_ );
  adv.loadAttribute( "vertices_", vertices_ );
  adv.loadAttribute( "simplex_", simplex_ );
  computeRange();
}

END_NAMESPACE_OPENTURNS
