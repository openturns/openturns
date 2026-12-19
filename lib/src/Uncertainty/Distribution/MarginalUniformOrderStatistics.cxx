//                                               -*- C++ -*-
/**
 *  @brief The MarginalUniformOrderStatistics distribution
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

#include "openturns/MarginalUniformOrderStatistics.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/IntervalMesher.hxx"
#include "openturns/UniformOrderStatistics.hxx"
#include "openturns/DistFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MarginalUniformOrderStatistics)

static const Factory<MarginalUniformOrderStatistics> Factory_MarginalUniformOrderStatistics;

namespace
{
// Fill the probabilities of a Binomial(trialCount, probability) distribution
// for successCount in [minimumSuccess, trialCount]. The mode value is the
// starting point and the neighbouring probabilities are obtained by the
// first-order recurrence, so all terms stay non-negative and no factorial
// overflows.
void MarginalUniformOrderStatistics_fillBinomial(Point & probabilities,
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
void MarginalUniformOrderStatistics_addCompensated(Point & sum,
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


/* Default constructor */
MarginalUniformOrderStatistics::MarginalUniformOrderStatistics()
  : MarginalDistribution(UniformOrderStatistics(1),
{
  0
})
{
  setName("MarginalUniformOrderStatistics");
}

/* Parameters constructor */
MarginalUniformOrderStatistics::MarginalUniformOrderStatistics(const UnsignedInteger n,
    const Indices & indices)
  : MarginalDistribution(UniformOrderStatistics(n), indices)
{
  setName("MarginalUniformOrderStatistics");
  // compute the log-PDF normalization factor
  const UnsignedInteger m = indices.getSize();
  if (m == 0) throw InvalidArgumentException(HERE) << "Error: cannot build a MarginalUniformOrderStatistics based on an empty Indice";
  if (!indices.isStrictlyIncreasing()) throw InvalidArgumentException(HERE) << "Error: expected an increasing list of marginal indices, here indices=" << indices;
  logNormalizationFactor_ = SpecFunc::LogGamma(n + 1) - SpecFunc::LogGamma(indices[0] + 1);
  for (UnsignedInteger i = 1; i < m; ++i)
    logNormalizationFactor_ -= SpecFunc::LogGamma(indices[i] - indices[i - 1]);
  logNormalizationFactor_ -= SpecFunc::LogGamma(n - indices[indices.getSize() - 1]);
  simplex_ = IntervalMesher(Indices(m, 1)).build(Interval(m));
}

/* Comparison operator */
Bool MarginalUniformOrderStatistics::operator ==(const MarginalUniformOrderStatistics & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (getN() == other.getN()) && (indices_ == other.indices_);
}

Bool MarginalUniformOrderStatistics::equals(const DistributionImplementation & other) const
{
  const MarginalUniformOrderStatistics* p_other = dynamic_cast<const MarginalUniformOrderStatistics*>(&other);
  if (p_other) return (*this == *p_other);
  return MarginalDistribution::equals(other);
}

/* Virtual constructor */
MarginalUniformOrderStatistics * MarginalUniformOrderStatistics::clone() const
{
  return new MarginalUniformOrderStatistics(*this);
}

/* Get the PDF of the distribution */
Scalar MarginalUniformOrderStatistics::computePDF(const Point & point) const
{
  const Scalar logPDF = computeLogPDF(point);
  return std::exp(logPDF);
}

Scalar MarginalUniformOrderStatistics::computeLogPDF(const Point & point) const
{
  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << getDimension() << ", here dimension=" << point.getDimension();
  if (!point.isIncreasing()) return SpecFunc::LowestScalar;
  // Now, we know that the components of point are in increasing order
  if ((point[0] <= 0.0) || (point[dimension_ - 1] >= 1.0)) return SpecFunc::LowestScalar;
  // First term, only u_{i0}
  Scalar logPDF = logNormalizationFactor_ + indices_[0] * std::log(point[0]);
  // Central terms, functions of (u_{i_j}-u_{i_{j-1}})
  for (UnsignedInteger j = 1; j < dimension_; ++j)
    logPDF += (indices_[j] - indices_[j - 1] - 1.0) * std::log(point[j] - point[j - 1]);
  // Last term, function of u_{i_{n-1}}
  logPDF += (getN() - indices_[dimension_ - 1] - 1.0) * std::log1p(-point[dimension_ - 1]);
  return logPDF;
}

/* Get the CDF of the distribution.
   The count propagation is the binomial dynamic programming recursion behind
   Noe's CDF algorithm:
     R. Noe, "The calculation of distributions of two-sided Kolmogorov-Smirnov
     type statistics", The Annals of Mathematical Statistics, 43(1), 58-64,
     1972, DOI: 10.1214/aoms/1177692700.
   See also:
     J. von Schroeder and T. Dickhaus, "Efficient calculation of the joint
     distribution of order statistics", Computational Statistics & Data
     Analysis, 144, 106899, 2020, DOI: 10.1016/j.csda.2019.106899. */
Scalar MarginalUniformOrderStatistics::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (std::isnan(point[i])) return std::numeric_limits<Scalar>::quiet_NaN();
  // 1D case is trivial
  if (dimension == 1)
  {
    const Scalar x = point[0];
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    return DistFunc::pBeta(1.0 * indices_[0] + 1.0, 1.0 * (getN() - indices_[0]), x);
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
  // Let C_m be the number of underlying variables below thresholds[m]. The
  // event is C_m >= indices_[m] + 1 for each m. Propagate the distribution of
  // C_m by a non-negative dynamic programming recursion (Noe, 1972): given C_m,
  // the number of additional variables below thresholds[m + 1] is binomial.
  const UnsignedInteger sampleSize = getN();
  Point state(sampleSize + 1, 0.0);
  MarginalUniformOrderStatistics_fillBinomial(state, sampleSize, thresholds[0], indices_[0] + 1);
  Point probabilities(sampleSize + 1, 0.0);
  for (UnsignedInteger m = 1; m < effectiveDimension; ++m)
  {
    const Scalar previousThreshold = thresholds[m - 1];
    const Scalar currentThreshold = thresholds[m];
    const Scalar conditionalProbability = std::min(1.0, (currentThreshold - previousThreshold) / (1.0 - previousThreshold));
    const UnsignedInteger previousRank = indices_[m - 1] + 1;
    const UnsignedInteger currentRank = indices_[m] + 1;
    Point nextState(sampleSize + 1, 0.0);
    Point compensation(sampleSize + 1, 0.0);
    if (conditionalProbability <= 0.0)
    {
      for (UnsignedInteger count = currentRank; count <= sampleSize; ++count)
        nextState[count] = state[count];
    }
    else
    {
      for (UnsignedInteger previousCount = previousRank; previousCount <= sampleSize; ++previousCount)
      {
        const Scalar previousProbability = state[previousCount];
        if (previousProbability <= 0.0) continue;
        const UnsignedInteger remainingCount = sampleSize - previousCount;
        const UnsignedInteger minimumIncrement = (currentRank > previousCount) ? currentRank - previousCount : 0;
        if (minimumIncrement > remainingCount) continue;
        MarginalUniformOrderStatistics_fillBinomial(probabilities, remainingCount, conditionalProbability, minimumIncrement);
        for (UnsignedInteger increment = minimumIncrement; increment <= remainingCount; ++increment)
        {
          const Scalar contribution = previousProbability * probabilities[increment];
          if (contribution > 0.0)
            MarginalUniformOrderStatistics_addCompensated(nextState, compensation, previousCount + increment, contribution);
        }
      }
    }
    state = nextState;
  }
  Scalar probability = 0.0;
  Scalar compensation = 0.0;
  const UnsignedInteger lastRank = indices_[effectiveDimension - 1] + 1;
  for (UnsignedInteger count = lastRank; count <= sampleSize; ++count)
  {
    const Scalar corrected = state[count] - compensation;
    const Scalar updated = probability + corrected;
    compensation = (updated - probability) - corrected;
    probability = updated;
  }
  return SpecFunc::Clip01(probability);
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution MarginalUniformOrderStatistics::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  if (dimension == 1) return clone();
  // Build the indices associated to the marginal of the marginal
  const UnsignedInteger outputDimension = indices.getSize();
  Indices marginalIndices(outputDimension);
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
    marginalIndices[i] = indices_[indices[i]];
  MarginalUniformOrderStatistics marginal(getN(), marginalIndices);
  return marginal.clone();
} // getMarginal(Indices)

/* N accessor */
UnsignedInteger MarginalUniformOrderStatistics::getN() const
{
  return distribution_.getDimension();
}

/* String converter */
String MarginalUniformOrderStatistics::__repr__() const
{
  OSS oss(true);
  oss << "class=" << MarginalUniformOrderStatistics::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " n=" << getN()
      << " indices=" << indices_
      << " simplex=" << simplex_;
  return oss;
}

String MarginalUniformOrderStatistics::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(n = " << getN() << ", indices = " << indices_ << ")";
  return oss;
}

/* Method save() stores the object through the StorageManager */
void MarginalUniformOrderStatistics::save(Advocate & adv) const
{
  MarginalDistribution::save(adv);
  adv.saveAttribute("logNormalizationFactor_", logNormalizationFactor_);
  adv.saveAttribute("simplex_", simplex_);
}

/* Method load() reloads the object from the StorageManager */
void MarginalUniformOrderStatistics::load(Advocate & adv)
{
  MarginalDistribution::load(adv);
  adv.loadAttribute("logNormalizationFactor_", logNormalizationFactor_);
  adv.loadAttribute("simplex_", simplex_);
}


END_NAMESPACE_OPENTURNS
