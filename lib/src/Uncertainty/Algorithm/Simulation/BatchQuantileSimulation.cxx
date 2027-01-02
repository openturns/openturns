//                                               -*- C++ -*-
/**
 *  @brief Batch quantile simulation
 *
 *  Copyright 2005-2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#include <set>

#include "openturns/BatchQuantileSimulation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/MonteCarloExperiment.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/ResourceMap.hxx"

#include "QuantileRank.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(BatchQuantileSimulation)

static const Factory<BatchQuantileSimulation> Factory_BatchQuantileSimulation;

/*
 * The batch estimator is a batch-means estimator in the spirit of the
 * batching and sectioning constructions of:
 *
 * H. Dong and M. K. Nakayama.
 * Constructing confidence intervals for a quantile using batching and
 * sectioning when applying Latin hypercube sampling.
 * In Proceedings of the Winter Simulation Conference 2014, pages
 * 640-651, 2014.
 *
 * H. Dong and M. K. Nakayama.
 * Quantile estimation with Latin hypercube sampling.
 * Operations Research, 65(6):1678-1695, 2017.
 *
 * The sample is split into B independent blocks of length b.  One block
 * quantile is computed per block, and the block quantiles are combined
 * by a mean, a median or a trimmed mean.  The block length b is a
 * statistical parameter, distinct from SimulationAlgorithm::blockSize,
 * which is reported in the result but does not split the block
 * evaluation.
 */

namespace
{

/** Compensated Neumaier sum. */
struct BatchCompensatedSum
{
  Scalar sum = 0.0;
  Scalar correction = 0.0;

  void reset()
  {
    sum = 0.0;
    correction = 0.0;
  }

  void add(const Scalar value)
  {
    const Scalar next = sum + value;
    if (std::abs(sum) >= std::abs(value))
      correction += (sum - next) + value;
    else
      correction += (value - next) + sum;
    sum = next;
  }

  Scalar value() const
  {
    return sum + correction;
  }
};

/** Moments accumulated relative to a reference value, keeping large offsets
    out of the summation.  The deviations are normalized by their largest
    magnitude so that their squares neither overflow nor underflow before
    the standard deviation is restored. */
struct BatchCenteredMoments
{
  Scalar reference = 0.0;
  Scalar scale = 0.0;
  Scalar meanScaled = 0.0;
  Scalar sumSquareScaled = 0.0;
  UnsignedInteger count = 0;

  void add(const Scalar value)
  {
    if (count == 0)
    {
      reference = value;
      count = 1;
      return;
    }
    const Scalar delta = value - reference;
    const Scalar absoluteDelta = std::abs(delta);
    if (absoluteDelta > scale)
    {
      const Scalar ratio = (scale == 0.0) ? 0.0 : scale / absoluteDelta;
      meanScaled *= ratio;
      sumSquareScaled *= ratio * ratio;
      scale = absoluteDelta;
    }
    const Scalar scaledDelta = (scale > 0.0) ? delta / scale : 0.0;
    ++count;
    const Scalar countScalar = 1.0 * count;
    const Scalar previousMeanScaled = meanScaled;
    meanScaled += (scaledDelta - previousMeanScaled) / countScalar;
    sumSquareScaled += (scaledDelta - previousMeanScaled) * (scaledDelta - meanScaled);
  }

  Scalar mean() const
  {
    return reference + scale * meanScaled;
  }

  Scalar standardDeviation() const
  {
    if (count < 2)
      return 0.0;
    const Scalar varianceScaled = std::max(0.0, sumSquareScaled) / (1.0 * (count - 1));
    return scale * std::sqrt(varianceScaled);
  }
};

Scalar computeBatchMeanRange(const Point & values,
                        const UnsignedInteger first,
                        const UnsignedInteger last)
{
  if (last <= first)
    return 0.0;
  const Scalar reference = values[first];
  BatchCompensatedSum sumDelta;
  for (UnsignedInteger i = first; i < last; ++i)
    sumDelta.add(values[i] - reference);
  return reference + sumDelta.value() / (1.0 * (last - first));
}

Scalar computeBatchMean(const Point & values)
{
  return computeBatchMeanRange(values, 0, values.getSize());
}

Scalar computeBatchStandardDeviation(const Point & values)
{
  const UnsignedInteger size = values.getSize();
  if (size < 2)
    return 0.0;
  // Keep deviations relative to a reference value: adding the mean back
  // before subtracting would round the mean to the spacing of the offset
  // and lose the variance of values that differ below that spacing.
  BatchCenteredMoments moments;
  for (UnsignedInteger i = 0; i < size; ++i)
    moments.add(values[i]);
  return moments.standardDeviation();
}

Scalar computeBatchPercentile(const Point & sortedValues, const Scalar probability)
{
  const UnsignedInteger size = sortedValues.getSize();
  if (size == 0)
    return 0.0;
  if (size == 1)
    return sortedValues[0];
  if (!(probability > 0.0))
    return sortedValues[0];
  if (probability >= 1.0)
    return sortedValues[size - 1];
  const Scalar position = probability * (1.0 * (size - 1));
  const UnsignedInteger index = static_cast<UnsignedInteger>(std::floor(position));
  const Scalar fraction = position - 1.0 * index;
  if (index >= size - 1)
    return sortedValues[size - 1];
  return (1.0 - fraction) * sortedValues[index] + fraction * sortedValues[index + 1];
}

/** Upper percentile evaluated from its complementary tail probability.
    Computing 1 - tail rounds to one when tail is below half an ulp. */
Scalar computeBatchUpperPercentile(const Point & sortedValues, const Scalar tailProbability)
{
  const UnsignedInteger size = sortedValues.getSize();
  if (size == 0)
    return 0.0;
  if (size == 1)
    return sortedValues[0];
  if (!(tailProbability > 0.0))
    return sortedValues[size - 1];
  if (tailProbability >= 1.0)
    return sortedValues[0];
  const Scalar offset = tailProbability * (1.0 * (size - 1));
  if (offset >= 1.0 * (size - 1))
    return sortedValues[0];
  const UnsignedInteger index = static_cast<UnsignedInteger>(std::floor(offset));
  const Scalar fraction = offset - 1.0 * index;
  return fraction * sortedValues[size - 2 - index]
         + (1.0 - fraction) * sortedValues[size - 1 - index];
}

UnsignedInteger computeAsymptoticBlockLength(const UnsignedInteger sampleSize)
{
  // The mean of the block quantiles has variance of order 1/N and bias of
  // order 1/b.  The exponent 2/3 makes the bias o(N^(-1/2)), hence
  // negligible relative to the standard error.  The memory-optimal sqrt(N)
  // length only balances the two terms and does not support a coverage
  // statement.
  return static_cast<UnsignedInteger>(std::ceil(std::pow(1.0 * sampleSize, 2.0 / 3.0)));
}

UnsignedInteger computePrefixBlockFactor(
    const QuantileSimulationResultImplementation::CombinationType combinationType)
{
  return ((combinationType == QuantileSimulationResultImplementation::MEDIAN)
          || (combinationType == QuantileSimulationResultImplementation::TRIMMED_MEAN)) ? 1 : 0;
}

UnsignedInteger computePeakMemory(const UnsignedInteger inputDimension,
                                  const UnsignedInteger blockLength,
                                  const UnsignedInteger blockCount,
                                  const UnsignedInteger bootstrapSize,
                                  const QuantileSimulationResultImplementation::CombinationType combinationType)
{
  // The median and trimmed-mean prefix statistics retain one additional
  // value per block beside the block quantiles and history.
  const UnsignedInteger prefixFactor = computePrefixBlockFactor(combinationType);
  const UnsignedInteger blockPhase =
      (inputDimension + 2) * blockLength + (5 + prefixFactor) * blockCount;
  // The combination and interval workspace is live beside the block
  // quantiles, the four-column history and the prefix statistics: one sorted
  // copy for the median and trimmed mean, plus a second winsorized copy for
  // the trimmed-mean standard error.  The mean needs no extra vector.
  const UnsignedInteger combinationScratch =
      (combinationType == QuantileSimulationResultImplementation::MEAN) ? 0 : 1;
  const UnsignedInteger combinationPhase =
      (5 + prefixFactor + combinationScratch
       + ((combinationType == QuantileSimulationResultImplementation::TRIMMED_MEAN) ? 1 : 0)) * blockCount;
  const UnsignedInteger noBootstrapPhase = std::max(blockPhase, combinationPhase);
  if (bootstrapSize == 0)
    return noBootstrapPhase;
  // During the percentile bootstrap, the block quantiles and the
  // convergence history remain live while the resampled block vector, a
  // bootstrap-estimate vector and, for the median and trimmed mean, the
  // sorted copy made by combine() are allocated.  After the resampling
  // loop, the bootstrap estimates are sorted into a second vector.
  const UnsignedInteger bootstrapLoopPhase =
      (6 + combinationScratch) * blockCount + bootstrapSize;
  const UnsignedInteger bootstrapSortPhase = 6 * blockCount + 2 * bootstrapSize;
  return std::max(noBootstrapPhase, std::max(bootstrapLoopPhase, bootstrapSortPhase));
}

class BlockPrefixStatistics
{
public:
  BlockPrefixStatistics(const QuantileSimulationResultImplementation::CombinationType type,
                        const Scalar trimmingFraction)
    : type_(type),
      trimmingFraction_(trimmingFraction),
      size_(0),
      hasReference_(false),
      reference_(0.0),
      middleCount_(0)
  {
    // Nothing to do
  }

  void add(const Scalar value, Scalar & estimate, Scalar & standardError)
  {
    ++size_;
    estimate = 0.0;
    standardError = 0.0;
    if ((type_ == QuantileSimulationResultImplementation::MEAN)
        || (type_ == QuantileSimulationResultImplementation::MEDIAN))
    {
      moments_.add(value);
      if (type_ == QuantileSimulationResultImplementation::MEAN)
      {
        estimate = moments_.mean();
        if (size_ >= 2)
          standardError = moments_.standardDeviation() / std::sqrt(1.0 * size_);
        return;
      }
      if (lowerMedian_.empty() || (value <= *std::prev(lowerMedian_.end())))
        lowerMedian_.insert(value);
      else
        upperMedian_.insert(value);
      while (lowerMedian_.size() > upperMedian_.size())
      {
        const std::multiset<Scalar>::iterator it = std::prev(lowerMedian_.end());
        const Scalar moved = *it;
        lowerMedian_.erase(it);
        upperMedian_.insert(moved);
      }
      while (lowerMedian_.size() + 1 < upperMedian_.size())
      {
        const std::multiset<Scalar>::iterator it = upperMedian_.begin();
        const Scalar moved = *it;
        upperMedian_.erase(it);
        lowerMedian_.insert(moved);
      }
      if (size_ % 2 == 0)
        estimate = 0.5 * *std::prev(lowerMedian_.end())
                   + 0.5 * *upperMedian_.begin();
      else
        estimate = *upperMedian_.begin();
      if (size_ >= 2)
        standardError = std::sqrt(0.5 * M_PI) * moments_.standardDeviation() / std::sqrt(1.0 * size_);
      return;
    }
    if (!hasReference_)
    {
      reference_ = value;
      hasReference_ = true;
    }
    middleTrimmed_.insert(value);
    addMiddle(value);
    while (!lowerTrimmed_.empty() && (*middleTrimmed_.begin() < *std::prev(lowerTrimmed_.end())))
    {
      const std::multiset<Scalar>::iterator itLower = std::prev(lowerTrimmed_.end());
      const Scalar lowerValue = *itLower;
      const std::multiset<Scalar>::iterator itMiddle = middleTrimmed_.begin();
      const Scalar middleValue = *itMiddle;
      lowerTrimmed_.erase(itLower);
      middleTrimmed_.erase(itMiddle);
      lowerTrimmed_.insert(middleValue);
      middleTrimmed_.insert(lowerValue);
      removeMiddle(middleValue);
      addMiddle(lowerValue);
    }
    while (!upperTrimmed_.empty() && (*std::prev(middleTrimmed_.end()) > *upperTrimmed_.begin()))
    {
      const std::multiset<Scalar>::iterator itMiddle = std::prev(middleTrimmed_.end());
      const Scalar middleValue = *itMiddle;
      const std::multiset<Scalar>::iterator itUpper = upperTrimmed_.begin();
      const Scalar upperValue = *itUpper;
      middleTrimmed_.erase(itMiddle);
      upperTrimmed_.erase(itUpper);
      middleTrimmed_.insert(upperValue);
      upperTrimmed_.insert(middleValue);
      removeMiddle(middleValue);
      addMiddle(upperValue);
    }
    const UnsignedInteger trimmed = static_cast<UnsignedInteger>(std::floor(trimmingFraction_ * (1.0 * size_)));
    while (lowerTrimmed_.size() < trimmed)
    {
      const std::multiset<Scalar>::iterator it = middleTrimmed_.begin();
      const Scalar moved = *it;
      middleTrimmed_.erase(it);
      lowerTrimmed_.insert(moved);
      removeMiddle(moved);
    }
    while (upperTrimmed_.size() < trimmed)
    {
      const std::multiset<Scalar>::iterator it = std::prev(middleTrimmed_.end());
      const Scalar moved = *it;
      middleTrimmed_.erase(it);
      upperTrimmed_.insert(moved);
      removeMiddle(moved);
    }
    Scalar middleMeanDelta = middleSum_.value() / (1.0 * middleCount_);
    Scalar middleSquare = middleSquareSum_.value();
    Scalar middleCenteredSquare =
        middleSquare - middleMeanDelta * middleMeanDelta * (1.0 * middleCount_);
    // With a reference far from the middle values, the difference between
    // the sum of squares and the squared mean loses digits.  Recentring on
    // the current middle mean keeps at least eight significant digits of the
    // double precision mantissa.
    if ((middleSquare > 0.0)
        && (!(middleCenteredSquare > 0.0)
            || (middleSquare > 1.0e8 * middleCenteredSquare)))
    {
      const Scalar newReference = reference_ + middleScale_ * middleMeanDelta;
      if (std::isfinite(newReference))
      {
        recenterMiddle(newReference);
        middleMeanDelta = middleSum_.value() / (1.0 * middleCount_);
        middleSquare = middleSquareSum_.value();
        middleCenteredSquare =
            middleSquare - middleMeanDelta * middleMeanDelta * (1.0 * middleCount_);
      }
    }
    estimate = reference_ + middleScale_ * middleMeanDelta;
    if (size_ >= 2)
    {
      const Scalar lowerBound = *middleTrimmed_.begin();
      const Scalar upperBound = *std::prev(middleTrimmed_.end());
      const Scalar lowerDeviation = (middleScale_ > 0.0)
          ? (lowerBound - reference_) / middleScale_ - middleMeanDelta
          : 0.0;
      const Scalar upperDeviation = (middleScale_ > 0.0)
          ? (upperBound - reference_) / middleScale_ - middleMeanDelta
          : 0.0;
      const Scalar trimmedCount = 1.0 * trimmed;
      const Scalar totalDeviation = trimmedCount * (lowerDeviation + upperDeviation);
      const Scalar centeredSquareSum =
          std::max(0.0, middleCenteredSquare)
          + trimmedCount * (lowerDeviation * lowerDeviation + upperDeviation * upperDeviation);
      const Scalar winsorizedSquareSum =
          centeredSquareSum - totalDeviation * totalDeviation / (1.0 * size_);
      const Scalar retainedFraction = 1.0 * middleTrimmed_.size() / (1.0 * size_);
      standardError =
          middleScale_ * std::sqrt(std::max(0.0, winsorizedSquareSum / (1.0 * (size_ - 1))))
          / (retainedFraction * std::sqrt(1.0 * size_));
    }
  }

private:
  void rescaleMiddle(const Scalar newScale)
  {
    if (middleScale_ == 0.0)
    {
      middleSum_.reset();
      middleSquareSum_.reset();
    }
    else
    {
      const Scalar ratio = middleScale_ / newScale;
      const Scalar squareRatio = ratio * ratio;
      middleSum_.sum *= ratio;
      middleSum_.correction *= ratio;
      middleSquareSum_.sum *= squareRatio;
      middleSquareSum_.correction *= squareRatio;
    }
    middleScale_ = newScale;
  }

  void addMiddle(const Scalar value)
  {
    const Scalar delta = value - reference_;
    const Scalar absoluteDelta = std::abs(delta);
    if (absoluteDelta > middleScale_)
      rescaleMiddle(absoluteDelta);
    const Scalar scaledDelta = (middleScale_ > 0.0) ? delta / middleScale_ : 0.0;
    middleSum_.add(scaledDelta);
    middleSquareSum_.add(scaledDelta * scaledDelta);
    ++middleCount_;
  }

  void removeMiddle(const Scalar value)
  {
    const Scalar delta = value - reference_;
    const Scalar scaledDelta = (middleScale_ > 0.0) ? delta / middleScale_ : 0.0;
    middleSum_.add(-scaledDelta);
    middleSquareSum_.add(-scaledDelta * scaledDelta);
    --middleCount_;
  }

  void recenterMiddle(const Scalar newReference)
  {
    reference_ = newReference;
    middleScale_ = 0.0;
    middleSum_.reset();
    middleSquareSum_.reset();
    middleCount_ = 0;
    for (std::multiset<Scalar>::const_iterator it = middleTrimmed_.begin();
         it != middleTrimmed_.end(); ++it)
      addMiddle(*it);
  }

  QuantileSimulationResultImplementation::CombinationType type_;
  Scalar trimmingFraction_;
  UnsignedInteger size_;
  BatchCenteredMoments moments_;
  Bool hasReference_;
  Scalar reference_;
  Scalar middleScale_ = 0.0;
  BatchCompensatedSum middleSum_;
  BatchCompensatedSum middleSquareSum_;
  UnsignedInteger middleCount_;
  std::multiset<Scalar> lowerMedian_;
  std::multiset<Scalar> upperMedian_;
  std::multiset<Scalar> lowerTrimmed_;
  std::multiset<Scalar> middleTrimmed_;
  std::multiset<Scalar> upperTrimmed_;
};

Scalar computeCombinationStandardError(const Point & values,
                                       const QuantileSimulationResultImplementation::CombinationType type,
                                       const Scalar trimmingFraction)
{
  const UnsignedInteger size = values.getSize();
  if (size < 2)
    return 0.0;
  Scalar standardError = computeBatchStandardDeviation(values) / std::sqrt(1.0 * size);
  if (type == QuantileSimulationResultImplementation::MEDIAN)
    standardError *= std::sqrt(0.5 * M_PI);
  else if (type == QuantileSimulationResultImplementation::TRIMMED_MEAN)
  {
    const UnsignedInteger trimmed = static_cast<UnsignedInteger>(std::floor(trimmingFraction * (1.0 * size)));
    Point sortedValues(values);
    std::sort(sortedValues.begin(), sortedValues.end());
    // Tukey, J. W. and McLaughlin, D. H., Less vulnerable confidence and
    // significance procedures for location based on a single sample:
    // trimming/winsorization 1, Sankhya A, 25(3):331-352, 1963: the
    // standard error of the trimmed mean is the standard deviation of the
    // winsorized block quantiles divided by the retained fraction and the
    // square root of the full block count.
    Point winsorized(sortedValues);
    for (UnsignedInteger i = 0; i < trimmed; ++i)
    {
      winsorized[i] = sortedValues[trimmed];
      winsorized[size - 1 - i] = sortedValues[size - 1 - trimmed];
    }
    const Scalar retainedFraction = 1.0 * (size - 2 * trimmed) / (1.0 * size);
    standardError = computeBatchStandardDeviation(winsorized) / (retainedFraction * std::sqrt(1.0 * size));
  }
  return standardError;
}

String computeCombinationDescription(const QuantileSimulationResultImplementation::CombinationType type,
                                     const Scalar trimmingFraction)
{
  switch (type)
  {
    case QuantileSimulationResultImplementation::MEAN:
      return "Mean";
    case QuantileSimulationResultImplementation::MEDIAN:
      return "Median";
    case QuantileSimulationResultImplementation::TRIMMED_MEAN:
      return OSS() << "Trimmed mean (gamma=" << trimmingFraction << ")";
    default:
      break;
  }
  return "Unknown";
}

} // anonymous namespace

/* Default constructor */
BatchQuantileSimulation::BatchQuantileSimulation()
  : QuantileSimulationImplementation()
{
  // Nothing to do
}

/* Constructor with parameters */
BatchQuantileSimulation::BatchQuantileSimulation(const RandomVector & output,
                                                 const Scalar alpha,
                                                 const Scalar beta)
  : QuantileSimulationImplementation(output, alpha, beta)
{
  // Nothing to do
}

/* Constructor with parameters and experiment */
BatchQuantileSimulation::BatchQuantileSimulation(const RandomVector & output,
                                                 const WeightedExperiment & experiment,
                                                 const Scalar alpha,
                                                 const Scalar beta)
  : QuantileSimulationImplementation(output, alpha, beta)
{
  setExperiment(experiment);
}

/* Virtual constructor */
BatchQuantileSimulation * BatchQuantileSimulation::clone() const
{
  return new BatchQuantileSimulation(*this);
}

/* Default block-length policy from the ResourceMap */
BatchQuantileSimulation::BlockLengthPolicy BatchQuantileSimulation::getDefaultBlockLengthPolicy()
{
  const String policy = ResourceMap::GetAsString("BatchQuantileSimulation-DefaultBlockLengthPolicy");
  if (policy == "FIXED")
    return FIXED;
  if (policy == "SQRT_N")
    return SQRT_N;
  if (policy == "ASYMPTOTIC")
    return ASYMPTOTIC;
  if (policy == "BIAS_TARGET")
    return BIAS_TARGET;
  if (policy == "MEMORY_BOUND")
    return MEMORY_BOUND;
  if (policy == "ADAPTIVE")
    return ADAPTIVE;
  throw InvalidArgumentException(HERE)
      << "Unknown block-length policy " << policy
      << " in the ResourceMap key BatchQuantileSimulation-DefaultBlockLengthPolicy";
}

/* Check the input parameters */
void BatchQuantileSimulation::checkInputs() const
{
  QuantileSimulationImplementation::checkInputs();
  if (!(trimmingFraction_ >= 0.0 && trimmingFraction_ < 0.5))
    throw InvalidArgumentException(HERE)
        << "The trimming fraction must be in [0, 0.5), but gamma = " << trimmingFraction_
        << " (ResourceMap key QuantileSimulation-DefaultTrimmingFraction)";
  if (minimumBlockCount_ < 2)
    throw InvalidArgumentException(HERE)
        << "The minimum block count must be at least 2, but minimumBlockCount = " << minimumBlockCount_
        << " (ResourceMap key QuantileSimulation-MinimumBlockCount)";
  // The policies that honour the minimum block count must reject an
  // unattainable request before evaluating the model.
  const UnsignedInteger blockCountFloor = std::max<UnsignedInteger>(2, minimumBlockCount_);
  if (((blockLengthPolicy_ == MEMORY_BOUND)
       || (blockLengthPolicy_ == BIAS_TARGET)
       || (blockLengthPolicy_ == ADAPTIVE))
      && (sampleSize_ < blockCountFloor))
    throw InvalidArgumentException(HERE)
        << "The sample size (" << sampleSize_ << ") cannot provide the minimum number of blocks ("
        << blockCountFloor << "). Increase the sample size or reduce the minimum block count.";
  if ((requiredCoverage_ == QuantileSimulationResultImplementation::COVERAGE_EXACT)
      || (requiredCoverage_ == QuantileSimulationResultImplementation::COVERAGE_ANYTIME_VALID))
    throw InvalidArgumentException(HERE)
        << "The block estimator cannot provide an exact or anytime-valid coverage";
  if (!(biasTolerance_ > 0.0) || !std::isfinite(biasTolerance_))
    throw InvalidArgumentException(HERE)
        << "The bias tolerance must be finite and positive, but tolerance = " << biasTolerance_
        << " (ResourceMap key BatchQuantileSimulation-DefaultBiasTolerance)";
  if ((bootstrapSize_ > 0) && (bootstrapSize_ < 2))
    throw InvalidArgumentException(HERE)
        << "The bootstrap size must be 0 (disabled) or at least 2, but bootstrapSize = " << bootstrapSize_
        << " (ResourceMap key BatchQuantileSimulation-DefaultBootstrapSize)";
}

/* Experiment accessor */
void BatchQuantileSimulation::setExperiment(const WeightedExperiment & experiment)
{
  experiment_ = experiment;
  isExperimentProvided_ = true;
  sampleSize_ = experiment_.getSize();
}

WeightedExperiment BatchQuantileSimulation::getExperiment() const
{
  return experiment_;
}

Bool BatchQuantileSimulation::hasExperiment() const
{
  return isExperimentProvided_;
}

/* Sample size accessor */
void BatchQuantileSimulation::setSampleSize(const UnsignedInteger sampleSize)
{
  QuantileSimulationImplementation::setSampleSize(sampleSize);
  if (isExperimentProvided_)
    experiment_.setSize(sampleSize);
}

/* Statistical block length accessor */
void BatchQuantileSimulation::setBlockLength(const UnsignedInteger blockLength)
{
  if (blockLength == 0)
    throw InvalidArgumentException(HERE) << "The block length must be positive";
  blockLength_ = blockLength;
  // An explicit length selects the fixed-length policy.
  blockLengthPolicy_ = FIXED;
}

UnsignedInteger BatchQuantileSimulation::getBlockLength() const
{
  return blockLength_;
}

/* Block-length policy accessor */
void BatchQuantileSimulation::setBlockLengthPolicy(const BlockLengthPolicy policy)
{
  if ((policy != FIXED) && (policy != SQRT_N) && (policy != ASYMPTOTIC)
      && (policy != BIAS_TARGET) && (policy != MEMORY_BOUND) && (policy != ADAPTIVE))
    throw InvalidArgumentException(HERE) << "Unknown block-length policy";
  blockLengthPolicy_ = policy;
}

BatchQuantileSimulation::BlockLengthPolicy BatchQuantileSimulation::getBlockLengthPolicy() const
{
  return blockLengthPolicy_;
}

/* Combination rule accessor */
void BatchQuantileSimulation::setCombinationType(const QuantileSimulationResultImplementation::CombinationType type)
{
  if ((type != QuantileSimulationResultImplementation::MEAN)
      && (type != QuantileSimulationResultImplementation::MEDIAN)
      && (type != QuantileSimulationResultImplementation::TRIMMED_MEAN))
    throw InvalidArgumentException(HERE) << "Unknown combination type";
  combinationType_ = type;
}

QuantileSimulationResultImplementation::CombinationType BatchQuantileSimulation::getCombinationType() const
{
  return combinationType_;
}

/* Trimming fraction accessor */
void BatchQuantileSimulation::setTrimmingFraction(const Scalar gamma)
{
  if (!(gamma >= 0.0 && gamma < 0.5))
    throw InvalidArgumentException(HERE)
        << "The trimming fraction must be in [0, 0.5), but gamma = " << gamma;
  trimmingFraction_ = gamma;
}

Scalar BatchQuantileSimulation::getTrimmingFraction() const
{
  return trimmingFraction_;
}

/* Minimum block count accessor */
void BatchQuantileSimulation::setMinimumBlockCount(const UnsignedInteger minimumBlockCount)
{
  if (minimumBlockCount < 2)
    throw InvalidArgumentException(HERE)
        << "The minimum block count must be at least 2, but minimumBlockCount = " << minimumBlockCount;
  minimumBlockCount_ = minimumBlockCount;
}

UnsignedInteger BatchQuantileSimulation::getMinimumBlockCount() const
{
  return minimumBlockCount_;
}

/* Memory budget accessor */
void BatchQuantileSimulation::setMemoryBudget(const UnsignedInteger memoryBudget)
{
  if (memoryBudget == 0)
    throw InvalidArgumentException(HERE) << "The memory budget must be positive";
  memoryBudget_ = memoryBudget;
}

UnsignedInteger BatchQuantileSimulation::getMemoryBudget() const
{
  return memoryBudget_;
}

/* Bias tolerance accessor */
void BatchQuantileSimulation::setBiasTolerance(const Scalar tolerance)
{
  if (!(tolerance > 0.0) || !std::isfinite(tolerance))
    throw InvalidArgumentException(HERE)
        << "The bias tolerance must be finite and positive, but tolerance = " << tolerance;
  biasTolerance_ = tolerance;
}

Scalar BatchQuantileSimulation::getBiasTolerance() const
{
  return biasTolerance_;
}

/* Bootstrap size accessor */
void BatchQuantileSimulation::setBootstrapSize(const UnsignedInteger bootstrapSize)
{
  if ((bootstrapSize > 0) && (bootstrapSize < 2))
    throw InvalidArgumentException(HERE)
        << "The bootstrap size must be 0 (disabled) or at least 2, but bootstrapSize = " << bootstrapSize;
  bootstrapSize_ = bootstrapSize;
}

UnsignedInteger BatchQuantileSimulation::getBootstrapSize() const
{
  return bootstrapSize_;
}

/* Resolve the experiment, building a Monte Carlo experiment when needed */
WeightedExperiment BatchQuantileSimulation::resolveExperiment() const
{
  if (isExperimentProvided_)
    return experiment_;

  Distribution distribution;
  try
  {
    if (output_.isComposite())
      distribution = output_.getAntecedent().getDistribution();
    else
      distribution = output_.getDistribution();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE)
        << "No experiment was provided and the distribution of the output random vector cannot be retrieved. "
        << "Provide a WeightedExperiment explicitly.";
  }
  return MonteCarloExperiment(distribution, sampleSize_);
}

/* Draw a block from the experiment */
Sample BatchQuantileSimulation::drawBlock(WeightedExperiment & experiment,
                                          const UnsignedInteger blockLength) const
{
  experiment.setSize(blockLength);
  Point weights;
  const Sample inputSample(experiment.generateWithWeights(weights));
  if (inputSample.getSize() != blockLength)
    throw InternalException(HERE)
        << "The experiment returned " << inputSample.getSize()
        << " points instead of the requested block length " << blockLength;
  const Sample outputSample(output_.getFrozenSample(inputSample));
  if (outputSample.getDimension() != 1)
    throw InvalidArgumentException(HERE)
        << "The block estimator requires a scalar output, but the output dimension is "
        << outputSample.getDimension();
  for (UnsignedInteger i = 0; i < outputSample.getSize(); ++i)
    if (std::isnan(outputSample(i, 0)))
      throw InvalidArgumentException(HERE)
          << "The block estimator cannot process a NaN output value";
  return outputSample;
}

/* Block quantile from one block */
Scalar BatchQuantileSimulation::blockQuantile(const Sample & block) const
{
  const UnsignedInteger size = block.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "The block must not be empty";
  Point values(size);
  for (UnsignedInteger i = 0; i < size; ++i)
    values[i] = block(i, 0);
  std::sort(values.begin(), values.end());

  if (estimatorType_ == QuantileSimulationResultImplementation::EMPIRICAL_INVERSE)
    return values[QuantileRank::UniformEmpiricalRank(size, alpha_)];

  // Type-5 interpolation, consistent with Sample::computeQuantile on
  // uniform weights.
  if (size == 1)
    return values[0];
  const Scalar scalarIndex = std::fma(alpha_, 1.0 * size, -0.5);
  if (scalarIndex <= 0.0)
    return values[0];
  if (scalarIndex >= 1.0 * (size - 1))
    return values[size - 1];
  const UnsignedInteger index = static_cast<UnsignedInteger>(std::floor(scalarIndex));
  const Scalar fraction = scalarIndex - 1.0 * index;
  if (fraction == 0.0)
    return values[index];
  if (fraction == 1.0)
    return values[index + 1];
  return (1.0 - fraction) * values[index] + fraction * values[index + 1];
}

/* Combine block quantiles */
Scalar BatchQuantileSimulation::combine(const Point & blockQuantiles) const
{
  const UnsignedInteger size = blockQuantiles.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "The block quantile sample must not be empty";

  if (combinationType_ == QuantileSimulationResultImplementation::MEAN)
    return computeBatchMean(blockQuantiles);

  Point sortedValues(blockQuantiles);
  std::sort(sortedValues.begin(), sortedValues.end());

  if (combinationType_ == QuantileSimulationResultImplementation::MEDIAN)
  {
    if (size % 2 == 1)
      return sortedValues[size / 2];
    return 0.5 * sortedValues[size / 2 - 1] + 0.5 * sortedValues[size / 2];
  }

  const UnsignedInteger trimmed = static_cast<UnsignedInteger>(std::floor(trimmingFraction_ * (1.0 * size)));
  const UnsignedInteger retained = size - 2 * trimmed;
  if (retained == 0)
    throw InvalidArgumentException(HERE)
        << "The trimming fraction " << trimmingFraction_
        << " leaves no block quantile for combination";
  return computeBatchMeanRange(sortedValues, trimmed, size - trimmed);
}

/* Estimate the bias constant from a pilot sample */
Scalar BatchQuantileSimulation::estimateBiasConstant(const UnsignedInteger sampleSize,
                                                     WeightedExperiment & experiment,
                                                     UnsignedInteger & pilotBlockLength,
                                                     Scalar & pilotDeviation,
                                                     UnsignedInteger & pilotEvaluationCount) const
{
  pilotBlockLength = 0;
  pilotDeviation = 0.0;
  pilotEvaluationCount = 0;
  const Scalar nan = std::numeric_limits<Scalar>::quiet_NaN();

  // A small pilot run is enough to estimate the O(1/b) bias constant.
  // It is capped so that very large sample sizes do not pay a large
  // pilot overhead.
  const UnsignedInteger minimumPilotSize = ResourceMap::GetAsUnsignedInteger("BatchQuantileSimulation-PilotMinimumSize");
  const UnsignedInteger maximumPilotSize = ResourceMap::GetAsUnsignedInteger("BatchQuantileSimulation-PilotMaximumSize");
  const Scalar pilotSizeFraction = ResourceMap::GetAsScalar("BatchQuantileSimulation-PilotSizeFraction");
  if (minimumPilotSize == 0)
    throw InvalidArgumentException(HERE)
        << "The ResourceMap key BatchQuantileSimulation-PilotMinimumSize must be positive";
  if (maximumPilotSize < minimumPilotSize)
    throw InvalidArgumentException(HERE)
        << "The ResourceMap key BatchQuantileSimulation-PilotMaximumSize ("
        << maximumPilotSize << ") must not be smaller than BatchQuantileSimulation-PilotMinimumSize ("
        << minimumPilotSize << ")";
  if (!(pilotSizeFraction >= 0.0) || !std::isfinite(pilotSizeFraction) || (pilotSizeFraction > 1.0))
    throw InvalidArgumentException(HERE)
        << "The ResourceMap key BatchQuantileSimulation-PilotSizeFraction must be in [0, 1], but its value is "
        << pilotSizeFraction;
  const UnsignedInteger scaledPilotSize = static_cast<UnsignedInteger>(std::floor(pilotSizeFraction * (1.0 * sampleSize)));
  const UnsignedInteger pilotSize = std::min<UnsignedInteger>(sampleSize,
      std::max<UnsignedInteger>(minimumPilotSize, std::min<UnsignedInteger>(scaledPilotSize, maximumPilotSize)));
  const UnsignedInteger firstHalfSize = pilotSize / 2;
  const UnsignedInteger secondHalfSize = pilotSize - firstHalfSize;
  // Each half must contain at least two blocks of the smallest admissible
  // pilot length 2, hence at least four observations.
  if ((firstHalfSize < 4) || (secondHalfSize < 4))
    return nan;

  // The smallest pilot block length is 2 so that b2 = 2 b1 and both pilot
  // runs contain at least two blocks.
  const UnsignedInteger firstBlockLength = std::max<UnsignedInteger>(2,
      static_cast<UnsignedInteger>(std::sqrt(1.0 * firstHalfSize)));
  const UnsignedInteger secondBlockLength = 2 * firstBlockLength;
  const UnsignedInteger firstBlockCount = firstHalfSize / firstBlockLength;
  const UnsignedInteger secondBlockCount = secondHalfSize / secondBlockLength;
  if ((firstBlockCount < 2) || (secondBlockCount < 2))
    return nan;

  // The two pilot runs use independent streams: the first half of the
  // pilot budget is used at b1, the second half at b2 = 2 b1.  These
  // evaluations are reported in the result in addition to the main run.
  pilotEvaluationCount = firstBlockCount * firstBlockLength + secondBlockCount * secondBlockLength;
  Point firstQuantiles(firstBlockCount);
  for (UnsignedInteger i = 0; i < firstBlockCount; ++i)
  {
    const Sample block(drawBlock(experiment, firstBlockLength));
    firstQuantiles[i] = blockQuantile(block);
  }
  Point secondQuantiles(secondBlockCount);
  for (UnsignedInteger i = 0; i < secondBlockCount; ++i)
  {
    const Sample block(drawBlock(experiment, secondBlockLength));
    secondQuantiles[i] = blockQuantile(block);
  }

  pilotBlockLength = firstBlockLength;
  pilotDeviation = computeBatchStandardDeviation(firstQuantiles);
  if (!(pilotDeviation > 0.0) || !std::isfinite(pilotDeviation))
    return nan;

  const Scalar firstMean = computeBatchMean(firstQuantiles);
  const Scalar secondMean = computeBatchMean(secondQuantiles);
  const Scalar denominator = 1.0 / (1.0 * firstBlockLength) - 1.0 / (1.0 * secondBlockLength);
  if (!(denominator > 0.0))
    return nan;
  const Scalar biasConstant = (firstMean - secondMean) / denominator;
  if (!std::isfinite(biasConstant))
    return nan;
  return biasConstant;
}

/* Compute the block length for a given policy */
UnsignedInteger BatchQuantileSimulation::computeBlockLength(const UnsignedInteger sampleSize,
                                                            const UnsignedInteger inputDimension,
                                                            WeightedExperiment & experiment,
                                                            Scalar & biasEstimate,
                                                            UnsignedInteger & pilotEvaluationCount) const
{
  biasEstimate = std::numeric_limits<Scalar>::quiet_NaN();
  pilotEvaluationCount = 0;
  const Scalar sqrtN = std::sqrt(1.0 * sampleSize);
  const UnsignedInteger asymptoticLength = computeAsymptoticBlockLength(sampleSize);
  // drawBlock keeps the input sample, the output sample and the weight
  // vector alive at the same time; the block quantiles and the four-column
  // convergence history accumulate while the blocks are drawn.
  const Scalar dimensionFactor = 2.0 + 1.0 * inputDimension;
  // The median and trimmed-mean prefix statistics retain one additional value
  // per block beside the block quantiles and the convergence history.
  const Scalar prefixFactor = 1.0 * computePrefixBlockFactor(combinationType_);
  const Scalar retainedFactor = 5.0 + prefixFactor;
  UnsignedInteger blockLength = 0;

  switch (blockLengthPolicy_)
  {
    case FIXED:
      if (blockLength_ == 0)
        throw InvalidArgumentException(HERE)
            << "The FIXED block-length policy requires a positive block length";
      blockLength = blockLength_;
      break;
    case SQRT_N:
      blockLength = std::max<UnsignedInteger>(1, static_cast<UnsignedInteger>(std::ceil(sqrtN)));
      break;
    case ASYMPTOTIC:
      blockLength = std::max<UnsignedInteger>(1, asymptoticLength);
      break;
    case MEMORY_BOUND:
    {
      if (memoryBudget_ == 0)
        throw InvalidArgumentException(HERE)
            << "The MEMORY_BOUND block-length policy requires a positive memory budget";
      const Scalar budget = 1.0 * memoryBudget_;
      const UnsignedInteger blockCountFloor = std::max<UnsignedInteger>(2, minimumBlockCount_);
      const UnsignedInteger maximumBlockLength = std::max<UnsignedInteger>(1, sampleSize / blockCountFloor);
      // The continuous model replaces floor(sampleSize / b) by the larger
      // sampleSize / b, so it overestimates the memory by less than
      // retainedFactor values.  An integer block length b can therefore fit
      // the budget only when
      //   (d + 2)*b + retainedFactor*sampleSize/b < budget + retainedFactor,
      // i.e. between the roots of the shifted continuous model, whether or
      // not the unshifted discriminant is positive.  Start from the larger
      // root and scan down to the first feasible integer, which is the
      // largest one.
      const Scalar shiftedBudget = budget + retainedFactor;
      const Scalar shiftedDiscriminant = shiftedBudget * shiftedBudget
                                         - 4.0 * dimensionFactor * retainedFactor * (1.0 * sampleSize);
      if (shiftedDiscriminant >= 0.0)
      {
        const Scalar root = std::sqrt(shiftedDiscriminant);
        const Scalar lowerCandidate = (shiftedBudget - root) / (2.0 * dimensionFactor);
        const Scalar upperCandidate = (shiftedBudget + root) / (2.0 * dimensionFactor);
        const Scalar boundedUpper = std::min<Scalar>(1.0 * maximumBlockLength, upperCandidate);
        if ((boundedUpper >= 1.0) && (lowerCandidate < 1.0 * maximumBlockLength))
        {
          UnsignedInteger candidateBlockLength = static_cast<UnsignedInteger>(std::floor(boundedUpper));
          if (candidateBlockLength > maximumBlockLength)
            candidateBlockLength = maximumBlockLength;
          const UnsignedInteger searchLower = (lowerCandidate <= 1.0)
                                              ? 1
                                              : static_cast<UnsignedInteger>(std::floor(lowerCandidate)) + 1;
          while (candidateBlockLength >= searchLower)
          {
            const UnsignedInteger candidateBlockCount = sampleSize / candidateBlockLength;
            if (dimensionFactor * candidateBlockLength
                + retainedFactor * (1.0 * candidateBlockCount) <= budget)
            {
              const UnsignedInteger candidatePeakMemory = computePeakMemory(
                  inputDimension, candidateBlockLength, candidateBlockCount,
                  bootstrapSize_, combinationType_);
              if (1.0 * candidatePeakMemory <= budget)
              {
                blockLength = candidateBlockLength;
                break;
              }
              // The block-drawing phase fits, but the combination or
              // bootstrap workspace does not.  Reducing the block length
              // increases the block count and therefore that workspace.
              break;
            }
            if (candidateBlockLength == 1)
              break;
            --candidateBlockLength;
          }
        }
      }
      if (blockLength == 0)
        throw InvalidArgumentException(HERE)
            << "The memory budget (" << memoryBudget_ << " values) is too small for a sample size of "
            << sampleSize << " and an input dimension of " << inputDimension
            << ": no integer block length fits the memory model (d + 2)*b + "
            << retainedFactor << "*floor(N/b), whose continuous minimum is 2*sqrt((d + 2)*"
            << retainedFactor << "*N) = "
            << 2.0 * std::sqrt(dimensionFactor * retainedFactor * (1.0 * sampleSize)) << " values";
      // Keep at least the minimum number of blocks requested by the user.
      if (blockLength > maximumBlockLength)
        blockLength = maximumBlockLength;
      // The clamp above can reduce the block length below the smaller root of
      // the drawing-phase model, in which case the budget is no longer respected.
      const UnsignedInteger blockCount = sampleSize / blockLength;
      const UnsignedInteger peakMemory = computePeakMemory(inputDimension, blockLength, blockCount, bootstrapSize_, combinationType_);
      if (1.0 * peakMemory > budget)
        throw InvalidArgumentException(HERE)
            << "The memory budget (" << memoryBudget_ << " values) cannot host the retained quantile workspace ("
            << peakMemory << " values) for " << blockCount << " blocks, "
            << computeCombinationDescription(combinationType_, trimmingFraction_)
            << " combination and bootstrap size " << bootstrapSize_
            << ". Increase the budget, reduce the bootstrap size or use fewer blocks.";
      break;
    }
    case BIAS_TARGET:
    case ADAPTIVE:
    {
      const Scalar tolerance = (blockLengthPolicy_ == BIAS_TARGET)
                               ? biasTolerance_
                               : ResourceMap::GetAsScalar("BatchQuantileSimulation-DefaultAdaptiveTolerance");
      if (!(tolerance > 0.0) || !std::isfinite(tolerance))
        throw InvalidArgumentException(HERE)
            << "The bias tolerance must be finite and positive, but tolerance = " << tolerance;
      UnsignedInteger pilotBlockLength = 0;
      Scalar pilotDeviation = 0.0;
      const Scalar biasConstant = estimateBiasConstant(sampleSize, experiment, pilotBlockLength, pilotDeviation, pilotEvaluationCount);
      if (std::isfinite(biasConstant) && (pilotDeviation > 0.0) && (pilotBlockLength > 0))
      {
        // sqrt(pi/2) is the asymptotic ratio between the standard error of
        // the median and that of the mean for normal block quantiles.
        const Scalar efficiencyFactor = (combinationType_ == QuantileSimulationResultImplementation::MEDIAN)
                                        ? std::sqrt(0.5 * M_PI) : 1.0;
        // The standard error of the combined estimator is
        // approximately independent of b to first order.
        const Scalar standardError = efficiencyFactor * pilotDeviation
                                     * std::sqrt((1.0 * pilotBlockLength) / (1.0 * sampleSize));
        if (standardError > 0.0)
        {
          const Scalar target = std::ceil(std::abs(biasConstant) / (tolerance * standardError));
          blockLength = std::max<UnsignedInteger>(1, static_cast<UnsignedInteger>(std::min(target, 1.0 * sampleSize)));
        }
      }
      if (blockLength == 0)
        blockLength = std::max<UnsignedInteger>(1, asymptoticLength);
      // Below sqrt(N) the memory grows and the interval is not valid.
      const UnsignedInteger minimumBlockLength = std::max<UnsignedInteger>(1, static_cast<UnsignedInteger>(std::ceil(sqrtN)));
      if (blockLength < minimumBlockLength)
        blockLength = minimumBlockLength;
      // Keep at least two blocks, as required by the t-interval.
      const UnsignedInteger blockCountFloor = std::max<UnsignedInteger>(2, minimumBlockCount_);
      const UnsignedInteger maximumBlockLength = std::max<UnsignedInteger>(1, sampleSize / blockCountFloor);
      if (blockLength > maximumBlockLength)
        blockLength = maximumBlockLength;
      if (std::isfinite(biasConstant))
        biasEstimate = biasConstant / (1.0 * blockLength);
      break;
    }
    default:
      throw InvalidArgumentException(HERE) << "Unknown block-length policy";
  }

  if (blockLength == 0)
    blockLength = 1;
  if (blockLength > sampleSize)
    blockLength = sampleSize;
  if (sampleSize / blockLength < 2)
    throw InvalidArgumentException(HERE)
        << "The block length " << blockLength << " leaves fewer than two blocks for a sample size of "
        << sampleSize << ". Reduce the block length or increase the sample size.";
  return blockLength;
}

/* Description of the block-length policy */
String BatchQuantileSimulation::getBlockLengthPolicyDescription() const
{
  switch (blockLengthPolicy_)
  {
    case FIXED:
      return OSS() << "Fixed (blockLength=" << blockLength_ << ")";
    case SQRT_N:
      return OSS() << "Square root (blockLength=" << lastBlockLength_ << ")";
    case ASYMPTOTIC:
      return OSS() << "Asymptotic (blockLength=" << lastBlockLength_ << ")";
    case BIAS_TARGET:
      return OSS() << "Bias target (blockLength=" << lastBlockLength_
                   << ", tolerance=" << biasTolerance_ << ")";
    case MEMORY_BOUND:
      return OSS() << "Memory bound (blockLength=" << lastBlockLength_
                   << ", budget=" << memoryBudget_ << ")";
    case ADAPTIVE:
      return OSS() << "Adaptive (blockLength=" << lastBlockLength_
                   << ", tolerance=" << ResourceMap::GetAsScalar("BatchQuantileSimulation-DefaultAdaptiveTolerance") << ")";
    default:
      break;
  }
  return "Unknown";
}

/* Bootstrap percentile interval */
Interval BatchQuantileSimulation::bootstrapInterval(const Point & blockQuantiles,
                                                    Scalar & estimate,
                                                    Scalar & standardError) const
{
  const UnsignedInteger blockCount = blockQuantiles.getSize();
  if (blockCount < 2)
    throw InvalidArgumentException(HERE)
        << "The bootstrap interval requires at least two block quantiles, but blockCount = " << blockCount;
  if (bootstrapSize_ < 2)
    throw InvalidArgumentException(HERE)
        << "The bootstrap size must be at least 2, but bootstrapSize = " << bootstrapSize_;

  Point bootstrapEstimates(bootstrapSize_);
  Point resampled(blockCount);
  for (UnsignedInteger i = 0; i < bootstrapSize_; ++i)
  {
    for (UnsignedInteger j = 0; j < blockCount; ++j)
      resampled[j] = blockQuantiles[RandomGenerator::IntegerGenerate(blockCount)];
    bootstrapEstimates[i] = combine(resampled);
  }

  const Scalar originalEstimate = combine(blockQuantiles);
  standardError = computeBatchStandardDeviation(bootstrapEstimates);

  Point sortedEstimates(bootstrapEstimates);
  std::sort(sortedEstimates.begin(), sortedEstimates.end());
  const Scalar tailProbability = 0.5 * (1.0 - beta_);
  Scalar lower = computeBatchPercentile(sortedEstimates, tailProbability);
  Scalar upper = computeBatchUpperPercentile(sortedEstimates, tailProbability);
  lower = std::min(lower, originalEstimate);
  upper = std::max(upper, originalEstimate);
  estimate = originalEstimate;
  return Interval(lower, upper);
}

/* Run a fixed-sample experiment */
QuantileSimulationResult BatchQuantileSimulation::runFixedSample()
{
  if (sampleSize_ == 0)
    throw InvalidArgumentException(HERE) << "The sample size must be set before running the algorithm";

  const UnsignedInteger requestedSize = sampleSize_;
  WeightedExperiment experiment(resolveExperiment());
  if (!experiment.isIID())
    throw InvalidArgumentException(HERE)
        << "The block estimator requires an i.i.d. experiment, but "
        << experiment.getClassName() << " is not i.i.d. "
        << "Use a MonteCarloExperiment, or another estimator for stratified designs.";
  if (!experiment.hasUniformWeights())
    throw InvalidArgumentException(HERE)
        << "The block estimator requires uniform weights, but "
        << experiment.getClassName() << " has non-uniform weights";

  const UnsignedInteger inputDimension = checkExperiment(experiment);

  Scalar biasEstimate = std::numeric_limits<Scalar>::quiet_NaN();
  UnsignedInteger pilotEvaluationCount = 0;
  const UnsignedInteger blockLength = computeBlockLength(requestedSize, inputDimension, experiment, biasEstimate, pilotEvaluationCount);
  lastBlockLength_ = blockLength;
  const UnsignedInteger blockCount = requestedSize / blockLength;
  const UnsignedInteger totalSize = blockCount * blockLength;

  Point blockQuantiles(blockCount);
  // Without bootstrap the history also reports Student bounds of the
  // configured combination estimator.  When a percentile bootstrap is
  // enabled, resampling each prefix separately would be quadratic in the
  // block count and would consume the bootstrap random stream, so the
  // history keeps the estimator alone and its final row matches the
  // reported percentile interval through the final estimate.
  const Bool bootstrapHistory = bootstrapSize_ > 0;
  Sample history(blockCount, bootstrapHistory ? 2 : 4);
  BlockPrefixStatistics prefixStatistics(combinationType_, trimmingFraction_);
  for (UnsignedInteger i = 0; i < blockCount; ++i)
  {
    const Sample block(drawBlock(experiment, blockLength));
    blockQuantiles[i] = blockQuantile(block);
    Scalar prefixEstimate = 0.0;
    Scalar prefixStandardError = 0.0;
    prefixStatistics.add(blockQuantiles[i], prefixEstimate, prefixStandardError);
    history(i, 0) = 1.0 * (i + 1) * blockLength;
    history(i, 1) = prefixEstimate;
    if (!bootstrapHistory)
    {
      if (i == 0)
      {
        history(i, 2) = prefixEstimate;
        history(i, 3) = prefixEstimate;
      }
      else
      {
        // Evaluate the upper tail directly: 0.5 * (1 + beta_) rounds to 1
        // when beta_ is close to 1.
        const Scalar t = DistFunc::qStudent(1.0 * i, 0.5 * (1.0 - beta_), true);
        history(i, 2) = prefixEstimate - t * prefixStandardError;
        history(i, 3) = prefixEstimate + t * prefixStandardError;
      }
    }
  }

  Scalar estimate = combine(blockQuantiles);
  Scalar standardError = 0.0;
  Interval interval;
  if (bootstrapSize_ > 0)
  {
    interval = bootstrapInterval(blockQuantiles, estimate, standardError);
  }
  else
  {
    standardError = computeCombinationStandardError(blockQuantiles, combinationType_, trimmingFraction_);
    // Evaluate the upper tail directly: 0.5 * (1 + beta_) rounds to 1 when
    // beta_ is close to 1.
    const Scalar t = DistFunc::qStudent(1.0 * (blockCount - 1), 0.5 * (1.0 - beta_), true);
    interval = Interval(estimate - t * standardError, estimate + t * standardError);
  }
  // Make the last history row exactly match the published result.
  history(blockCount - 1, 1) = estimate;
  if (!bootstrapHistory)
  {
    history(blockCount - 1, 2) = interval.getLowerBound()[0];
    history(blockCount - 1, 3) = interval.getUpperBound()[0];
  }

  // Coverage label.  The block interval is asymptotic in B and requires
  // b to grow faster than sqrt(N).  Only the ASYMPTOTIC sizing rule,
  // b ~ N^(2/3), guarantees that growth rate.  FIXED, SQRT_N,
  // MEMORY_BOUND, BIAS_TARGET and ADAPTIVE leave the bias uncontrolled at
  // that scale, so their interval is a diagnostic and they are reported
  // without coverage.  The label also assumes a smooth output
  // distribution with a positive density at the quantile; a known
  // discrete output distribution is reported with COVERAGE_NONE.  An
  // arbitrary atomic output cannot be detected from a finite sample.
  // The percentile bootstrap resamples the block quantiles, so it needs
  // enough blocks and enough resamples for its tails to be resolved.  Below
  // these floors the resampled distribution is too coarse: measured coverage
  // of the median for a normal output is 0.782 at 4 blocks and 0.400 with 2
  // resamples, against 0.90-0.95 from 20 blocks and 100 resamples.  The
  // interval remains available as a diagnostic, without the label.
  const UnsignedInteger minimumBootstrapBlockCount = 20;
  const UnsignedInteger minimumBootstrapSize = 100;
  const Bool bootstrapCoverageSupported =
      (bootstrapSize_ == 0)
      || ((blockCount >= minimumBootstrapBlockCount) && (bootstrapSize_ >= minimumBootstrapSize));
  Bool smoothOutput = true;
  if (!output_.isComposite())
  {
    try
    {
      smoothOutput = !output_.getDistribution().isDiscrete();
    }
    catch (const Exception &)
    {
      // Keep the smoothness assumption when the output distribution is
      // not available.
    }
  }
  QuantileSimulationResultImplementation::CoverageType coverageType
    = QuantileSimulationResultImplementation::COVERAGE_NONE;
  const Scalar asymptoticLength = computeAsymptoticBlockLength(totalSize);
  if (smoothOutput
      && bootstrapCoverageSupported
      && (blockLengthPolicy_ == ASYMPTOTIC)
      && (1.0 * blockLength >= asymptoticLength))
    coverageType = QuantileSimulationResultImplementation::COVERAGE_ASYMPTOTIC;

  QuantileSimulationResult result(new QuantileSimulationResultImplementation(output_, alpha_, beta_));
  result.setQuantileEstimate(estimate);
  result.setStandardError(standardError);
  result.setConfidenceInterval(interval);
  result.setEstimatorType(estimatorType_);
  result.setCoverageType(coverageType);
  result.setRequiredCoverage(requiredCoverage_);
  result.setEffectiveSampleSize(1.0 * totalSize);
  result.setSampleSize(totalSize + pilotEvaluationCount);
  result.setBlockLength(blockLength);
  result.setBlockCount(blockCount);
  result.setBlockQuantileSample(blockQuantiles);
  result.setCombinationType(combinationType_);
  result.setTrimmingFraction(trimmingFraction_);
  result.setBlockLengthPolicyDescription(getBlockLengthPolicyDescription());
  // Peak storage: the input sample, the output sample and the weight vector
  // of the block being drawn, plus the block quantiles and the four-column
  // convergence history, or the bootstrap workspace when it is larger.
  result.setPeakMemory(computePeakMemory(inputDimension, blockLength, blockCount, bootstrapSize_, combinationType_));
  if (std::isfinite(biasEstimate))
    result.setBiasEstimate(biasEstimate);
  result.setIsFixedSample(true);
  result.setOuterSampling(blockCount);
  result.setBlockSize(getBlockSize());
  result.setConvergenceHistory(history);
  return result;
}

/* String converter */
String BatchQuantileSimulation::__repr__() const
{
  OSS oss;
  oss << "class=" << BatchQuantileSimulation::GetClassName()
      << " output=" << output_
      << " alpha=" << alpha_
      << " beta=" << beta_
      << " sampleSize=" << sampleSize_
      << " estimator=" << estimatorType_
      << " requiredCoverage=" << requiredCoverage_
      << " blockLengthPolicy=" << blockLengthPolicy_ << " (" << getBlockLengthPolicyDescription() << ")"
      << " combination=" << computeCombinationDescription(combinationType_, trimmingFraction_)
      << " minimumBlockCount=" << minimumBlockCount_
      << " memoryBudget=" << memoryBudget_
      << " biasTolerance=" << biasTolerance_
      << " bootstrapSize=" << bootstrapSize_
      << " experimentProvided=" << isExperimentProvided_;
  if (isExperimentProvided_)
    oss << " experiment=" << experiment_;
  return oss;
}

/* Method save() stores the object through the StorageManager */
void BatchQuantileSimulation::save(Advocate & adv) const
{
  QuantileSimulationImplementation::save(adv);
  adv.saveAttribute("experiment_", experiment_);
  adv.saveAttribute("isExperimentProvided_", isExperimentProvided_);
  adv.saveAttribute("blockLength_", blockLength_);
  adv.saveAttribute("lastBlockLength_", lastBlockLength_);
  adv.saveAttribute("blockLengthPolicy_", static_cast<UnsignedInteger>(blockLengthPolicy_));
  adv.saveAttribute("combinationType_", static_cast<UnsignedInteger>(combinationType_));
  adv.saveAttribute("trimmingFraction_", trimmingFraction_);
  adv.saveAttribute("minimumBlockCount_", minimumBlockCount_);
  adv.saveAttribute("memoryBudget_", memoryBudget_);
  adv.saveAttribute("biasTolerance_", biasTolerance_);
  adv.saveAttribute("bootstrapSize_", bootstrapSize_);
}

/* Method load() reloads the object through the StorageManager */
void BatchQuantileSimulation::load(Advocate & adv)
{
  QuantileSimulationImplementation::load(adv);
  adv.loadAttribute("experiment_", experiment_);
  adv.loadAttribute("isExperimentProvided_", isExperimentProvided_);
  adv.loadAttribute("blockLength_", blockLength_);
  adv.loadAttribute("lastBlockLength_", lastBlockLength_);
  UnsignedInteger blockLengthPolicy = static_cast<UnsignedInteger>(blockLengthPolicy_);
  adv.loadAttribute("blockLengthPolicy_", blockLengthPolicy);
  blockLengthPolicy_ = static_cast<BlockLengthPolicy>(blockLengthPolicy);
  UnsignedInteger combinationType = static_cast<UnsignedInteger>(combinationType_);
  adv.loadAttribute("combinationType_", combinationType);
  combinationType_ = static_cast<QuantileSimulationResultImplementation::CombinationType>(combinationType);
  adv.loadAttribute("trimmingFraction_", trimmingFraction_);
  adv.loadAttribute("minimumBlockCount_", minimumBlockCount_);
  adv.loadAttribute("memoryBudget_", memoryBudget_);
  adv.loadAttribute("biasTolerance_", biasTolerance_);
  adv.loadAttribute("bootstrapSize_", bootstrapSize_);
}

END_NAMESPACE_OPENTURNS
