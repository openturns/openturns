//                                               -*- C++ -*-
/**
 *  @brief Base class for quantile simulation algorithms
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
#include <chrono>
#include <algorithm>

#include "openturns/QuantileSimulationImplementation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/TensorProductExperiment.hxx"
#include "openturns/BlockIndependentDistribution.hxx"
#include "openturns/Normal.hxx"
#include "openturns/CovarianceMatrix.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(QuantileSimulationImplementation)

static const Factory<QuantileSimulationImplementation> Factory_QuantileSimulationImplementation;

namespace
{
Bool isCoverageSatisfied(const QuantileSimulationResultImplementation::CoverageType required,
                         const QuantileSimulationResultImplementation::CoverageType achieved)
{
  if (required == QuantileSimulationResultImplementation::COVERAGE_NONE)
    return true;
  if (required == QuantileSimulationResultImplementation::COVERAGE_EXACT)
    return achieved == QuantileSimulationResultImplementation::COVERAGE_EXACT;
  if (required == QuantileSimulationResultImplementation::COVERAGE_ANYTIME_VALID)
    return achieved == QuantileSimulationResultImplementation::COVERAGE_ANYTIME_VALID;
  if (required == QuantileSimulationResultImplementation::COVERAGE_ASYMPTOTIC)
    return (achieved == QuantileSimulationResultImplementation::COVERAGE_ASYMPTOTIC)
           || (achieved == QuantileSimulationResultImplementation::COVERAGE_EXACT);
  return false;
}

String coverageDescription(const QuantileSimulationResultImplementation::CoverageType coverage)
{
  switch (coverage)
  {
    case QuantileSimulationResultImplementation::COVERAGE_EXACT:
      return "exact";
    case QuantileSimulationResultImplementation::COVERAGE_ASYMPTOTIC:
      return "asymptotic";
    case QuantileSimulationResultImplementation::COVERAGE_ANYTIME_VALID:
      return "anytime-valid";
    case QuantileSimulationResultImplementation::COVERAGE_NONE:
      return "none";
    default:
      break;
  }
  return "unknown";
}

/**
 * Check that a tensor product experiment samples the input distribution.
 *
 * A tensor product experiment samples the product of its marginal designs.
 * Its reported distribution is a BlockIndependentDistribution wrapper, so a
 * structural comparison with the input distribution fails whenever the input
 * is not itself a BlockIndependentDistribution, even when the laws agree.
 * The check therefore decomposes the wrapper: the dimensions must match, the
 * input marginal over every block must equal the corresponding marginal
 * design, and the input must be independent across the blocks.  The last
 * condition rejects a dependent target whose marginals coincide with the
 * designs, such as a correlated normal sampled by a tensor of independent
 * normal designs.
 */
Bool tensorProductSamplesDistribution(const TensorProductExperiment & experiment,
                                      const Distribution & inputDistribution)
{
  const TensorProductExperiment::WeightedExperimentCollection collection(
      experiment.getWeightedExperimentCollection());
  const UnsignedInteger numberOfBlocks = collection.getSize();
  if (numberOfBlocks == 0)
    return false;
  UnsignedInteger dimension = 0;
  Indices blockSizes(numberOfBlocks);
  for (UnsignedInteger blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    blockSizes[blockIndex] = collection[blockIndex].getDistribution().getDimension();
    dimension += blockSizes[blockIndex];
  }
  if (dimension != inputDistribution.getDimension())
    return false;
  // Marginal compatibility, block by block.
  Indices blockIndices;
  UnsignedInteger firstIndex = 0;
  for (UnsignedInteger blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    blockIndices = Indices(blockSizes[blockIndex]);
    for (UnsignedInteger localIndex = 0; localIndex < blockSizes[blockIndex]; ++localIndex)
      blockIndices[localIndex] = firstIndex + localIndex;
    if (!(inputDistribution.getMarginal(blockIndices) == collection[blockIndex].getDistribution()))
      return false;
    firstIndex += blockSizes[blockIndex];
  }
  // A single block spans the whole distribution: the marginal check above
  // already compares the complete law.  When the input is fully independent,
  // matching block marginals imply that the laws agree.  For a Gaussian
  // input, zero cross-block covariance entries make the blocks independent,
  // even when the full distribution is not stored as a
  // BlockIndependentDistribution.  Otherwise the input must itself be block
  // independent over the same blocks.
  if (numberOfBlocks == 1)
    return true;
  if (inputDistribution.hasIndependentCopula())
    return true;
  const Normal * inputNormal =
      dynamic_cast<const Normal *>(inputDistribution.getImplementation().get());
  if (inputNormal != nullptr)
  {
    const CovarianceMatrix covariance(inputNormal->getCovariance());
    UnsignedInteger firstBlockStart = 0;
    for (UnsignedInteger firstBlock = 0; firstBlock < numberOfBlocks; ++firstBlock)
    {
      const UnsignedInteger firstBlockEnd = firstBlockStart + blockSizes[firstBlock];
      UnsignedInteger secondBlockStart = firstBlockEnd;
      for (UnsignedInteger secondBlock = firstBlock + 1; secondBlock < numberOfBlocks; ++secondBlock)
      {
        const UnsignedInteger secondBlockEnd = secondBlockStart + blockSizes[secondBlock];
        for (UnsignedInteger i = firstBlockStart; i < firstBlockEnd; ++i)
          for (UnsignedInteger j = secondBlockStart; j < secondBlockEnd; ++j)
            if (covariance(i, j) != 0.0)
              return false;
        secondBlockStart = secondBlockEnd;
      }
      firstBlockStart = firstBlockEnd;
    }
    return true;
  }
  const BlockIndependentDistribution * inputBlocks =
      dynamic_cast<const BlockIndependentDistribution *>(inputDistribution.getImplementation().get());
  if (inputBlocks == nullptr)
    return false;
  const BlockIndependentDistribution::DistributionCollection inputCollection(inputBlocks->getDistributionCollection());
  if (inputCollection.getSize() != numberOfBlocks)
    return false;
  for (UnsignedInteger blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    if (!(inputCollection[blockIndex] == collection[blockIndex].getDistribution()))
      return false;
  return true;
}
}

/* Default constructor */
QuantileSimulationImplementation::QuantileSimulationImplementation()
  : SimulationAlgorithm()
  , output_(RandomVector(Uniform()))
  , result_()
{
  // Nothing to do
}

/* Standard constructor */
QuantileSimulationImplementation::QuantileSimulationImplementation(const RandomVector & output,
                                                                   const Scalar alpha,
                                                                   const Scalar beta)
  : SimulationAlgorithm()
  , result_()
{
  setOutput(output);
  setAlpha(alpha);
  setConfidenceLevel(beta);
}

/* Virtual constructor */
QuantileSimulationImplementation * QuantileSimulationImplementation::clone() const
{
  return new QuantileSimulationImplementation(*this);
}

/* Output random vector accessor */
void QuantileSimulationImplementation::setOutput(const RandomVector & output)
{
  UnsignedInteger dimension = 0;
  try
  {
    dimension = output.getDimension();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE) << "The output random vector must be scalar, but its dimension cannot be retrieved";
  }
  if (dimension != 1)
    throw InvalidArgumentException(HERE)
        << "The quantile simulation algorithm only supports a scalar output random vector, but the output dimension is "
        << dimension << ". Select a marginal with output.getMarginal(i), or define a scalar function h and "
        << "use CompositeRandomVector(h, output).";
  output_ = output;
}

RandomVector QuantileSimulationImplementation::getOutput() const
{
  return output_;
}

/* Quantile level accessor */
void QuantileSimulationImplementation::setAlpha(const Scalar alpha)
{
  if (!(alpha > 0.0 && alpha < 1.0))
    throw InvalidArgumentException(HERE)
        << "The quantile level must be in (0, 1), but alpha = " << alpha;
  alpha_ = alpha;
}

Scalar QuantileSimulationImplementation::getAlpha() const
{
  return alpha_;
}

/* Confidence level accessor */
void QuantileSimulationImplementation::setConfidenceLevel(const Scalar beta)
{
  if (!(beta > 0.0 && beta < 1.0))
    throw InvalidArgumentException(HERE)
        << "The confidence level must be in (0, 1), but beta = " << beta;
  beta_ = beta;
}

Scalar QuantileSimulationImplementation::getConfidenceLevel() const
{
  return beta_;
}

/* Sample size accessor */
void QuantileSimulationImplementation::setSampleSize(const UnsignedInteger sampleSize)
{
  if (sampleSize == 0)
    throw InvalidArgumentException(HERE) << "The sample size must be positive";
  sampleSize_ = sampleSize;
  const UnsignedInteger blockSize = std::max<UnsignedInteger>(1, getBlockSize());
  // The ceiling of sampleSize / blockSize stays representable without
  // the numerator overflow of (sampleSize + blockSize - 1).
  setMaximumOuterSampling(1 + (sampleSize - 1) / blockSize);
}

UnsignedInteger QuantileSimulationImplementation::getSampleSize() const
{
  return sampleSize_;
}

/* Estimator type accessor */
void QuantileSimulationImplementation::setEstimatorType(const EstimatorType type)
{
  if ((type != QuantileSimulationResultImplementation::EMPIRICAL_INVERSE)
      && (type != QuantileSimulationResultImplementation::INTERPOLATED))
    throw InvalidArgumentException(HERE) << "Unknown estimator type";
  estimatorType_ = type;
}

QuantileSimulationImplementation::EstimatorType QuantileSimulationImplementation::getEstimatorType() const
{
  return estimatorType_;
}

/* Required coverage accessor */
void QuantileSimulationImplementation::setRequiredCoverage(const CoverageType coverage)
{
  if ((coverage != QuantileSimulationResultImplementation::COVERAGE_EXACT)
      && (coverage != QuantileSimulationResultImplementation::COVERAGE_ASYMPTOTIC)
      && (coverage != QuantileSimulationResultImplementation::COVERAGE_ANYTIME_VALID)
      && (coverage != QuantileSimulationResultImplementation::COVERAGE_NONE))
    throw InvalidArgumentException(HERE) << "Unknown coverage type";
  requiredCoverage_ = coverage;
}

QuantileSimulationImplementation::CoverageType QuantileSimulationImplementation::getRequiredCoverage() const
{
  return requiredCoverage_;
}

/* Performs the actual computation */
void QuantileSimulationImplementation::run()
{
  checkInputs();
  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  QuantileSimulationResult result(runFixedSample());
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  result.setTimeDuration(std::chrono::duration<Scalar>(t1 - t0).count());
  checkCoverage(result);
  // Publish the result only after the coverage check: a failed run must
  // not replace the result of the previous successful run.  The sample
  // retained by the algorithm follows the same rule: it is published
  // only once the result is accepted, so a failed run leaves the retained
  // sample consistent with the published result.
  result_ = result;
  publishRetainedSample();
}

/* Run a fixed-sample experiment */
QuantileSimulationResult QuantileSimulationImplementation::runFixedSample()
{
  throw NotYetImplementedException(HERE) << "In QuantileSimulationImplementation::runFixedSample()";
}

/* Check the input parameters */
void QuantileSimulationImplementation::checkInputs() const
{
  UnsignedInteger dimension = 0;
  try
  {
    dimension = output_.getDimension();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE) << "The output random vector must be set before running the algorithm";
  }
  if (dimension != 1)
    throw InvalidArgumentException(HERE)
        << "The quantile simulation algorithm only supports a scalar output random vector, but the output dimension is "
        << dimension << ". Select a marginal with output.getMarginal(i), or define a scalar function h and "
        << "use CompositeRandomVector(h, output).";
  if (!(alpha_ > 0.0 && alpha_ < 1.0))
    throw InvalidArgumentException(HERE)
        << "The quantile level must be in (0, 1), but alpha = " << alpha_;
  if (!(beta_ > 0.0 && beta_ < 1.0))
    throw InvalidArgumentException(HERE)
        << "The confidence level must be in (0, 1), but beta = " << beta_;
  if (sampleSize_ == 0)
    throw InvalidArgumentException(HERE) << "The sample size must be set before running the algorithm";
}

/* Check the experiment against the output input distribution */
UnsignedInteger QuantileSimulationImplementation::checkExperiment(const WeightedExperiment & experiment) const
{
  UnsignedInteger inputDimension = 0;
  try
  {
    inputDimension = output_.isComposite()
                     ? output_.getAntecedent().getDimension()
                     : output_.getDimension();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE) << "The input dimension of the output random vector cannot be retrieved";
  }
  if (experiment.getDistribution().getDimension() != inputDimension)
    throw InvalidArgumentException(HERE)
        << "The experiment distribution dimension (" << experiment.getDistribution().getDimension()
        << ") does not match the input dimension (" << inputDimension << ")";
  // A stochastic experiment must sample from the input distribution of the
  // output.  Otherwise the estimate describes the experiment distribution
  // and the coverage label would be meaningless.  Fixed designs are
  // diagnostic and may carry arbitrary supplied values.
  // TensorProductExperiment reports a BlockIndependentDistribution wrapper,
  // so it is validated block by block instead of structurally.
  if (experiment.isRandom())
  {
    Distribution inputDistribution;
    Bool hasInputDistribution = true;
    try
    {
      inputDistribution = output_.isComposite()
                          ? output_.getAntecedent().getDistribution()
                          : output_.getDistribution();
    }
    catch (const Exception &)
    {
      hasInputDistribution = false;
    }
    if (hasInputDistribution)
    {
      Bool sameDistribution = true;
      const TensorProductExperiment * tensorExperiment =
          dynamic_cast<const TensorProductExperiment *>(experiment.getImplementation().get());
      if (tensorExperiment != nullptr)
        sameDistribution = tensorProductSamplesDistribution(*tensorExperiment, inputDistribution);
      else
      {
        try
        {
          sameDistribution = (experiment.getDistribution() == inputDistribution);
        }
        catch (const Exception &)
        {
          // Some distributions do not implement structural equality:
          // keep the dimension check as the fallback.
        }
      }
      if (!sameDistribution)
        throw InvalidArgumentException(HERE)
            << "The experiment distribution does not match the input distribution of the output random vector";
    }
  }
  return inputDimension;
}

/* Check the required coverage against the achieved coverage */
void QuantileSimulationImplementation::checkCoverage(const QuantileSimulationResult & result) const
{
  if (!isCoverageSatisfied(requiredCoverage_, result.getCoverageType()))
    throw InvalidArgumentException(HERE)
        << "The required coverage (" << coverageDescription(requiredCoverage_)
        << ") cannot be satisfied by the achieved coverage ("
        << coverageDescription(result.getCoverageType()) << ")";
}

/* Publish the sample retained by an accepted run */
void QuantileSimulationImplementation::publishRetainedSample()
{
  // Nothing to do
}

/* Result accessor */
QuantileSimulationResult QuantileSimulationImplementation::getResult() const
{
  return result_;
}

void QuantileSimulationImplementation::setResult(const QuantileSimulationResult & result)
{
  result_ = result;
}

/* String converter */
String QuantileSimulationImplementation::__repr__() const
{
  OSS oss;
  oss << "class=" << QuantileSimulationImplementation::GetClassName()
      << " output=" << output_
      << " alpha=" << alpha_
      << " beta=" << beta_
      << " sampleSize=" << sampleSize_
      << " estimator=" << estimatorType_
      << " requiredCoverage=" << requiredCoverage_
      << " maximumOuterSampling=" << getMaximumOuterSampling()
      << " blockSize=" << getBlockSize();
  return oss;
}

/* Method save() stores the object through the StorageManager */
void QuantileSimulationImplementation::save(Advocate & adv) const
{
  SimulationAlgorithm::save(adv);
  adv.saveAttribute("output_", output_);
  adv.saveAttribute("alpha_", alpha_);
  adv.saveAttribute("beta_", beta_);
  adv.saveAttribute("sampleSize_", sampleSize_);
  adv.saveAttribute("estimatorType_", static_cast<UnsignedInteger>(estimatorType_));
  adv.saveAttribute("requiredCoverage_", static_cast<UnsignedInteger>(requiredCoverage_));
  adv.saveAttribute("result_", result_);
}

/* Method load() reloads the object from the StorageManager */
void QuantileSimulationImplementation::load(Advocate & adv)
{
  SimulationAlgorithm::load(adv);
  adv.loadAttribute("output_", output_);
  adv.loadAttribute("alpha_", alpha_);
  adv.loadAttribute("beta_", beta_);
  adv.loadAttribute("sampleSize_", sampleSize_);
  UnsignedInteger estimatorType = static_cast<UnsignedInteger>(estimatorType_);
  adv.loadAttribute("estimatorType_", estimatorType);
  estimatorType_ = static_cast<EstimatorType>(estimatorType);
  UnsignedInteger requiredCoverage = static_cast<UnsignedInteger>(requiredCoverage_);
  adv.loadAttribute("requiredCoverage_", requiredCoverage);
  requiredCoverage_ = static_cast<CoverageType>(requiredCoverage);
  adv.loadAttribute("result_", result_);
}

END_NAMESPACE_OPENTURNS
