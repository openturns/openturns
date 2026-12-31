//                                               -*- C++ -*-
/**
 *  @brief Generic inverse-probability quantile estimator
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

#include "openturns/InverseProbabilityQuantile.hxx"
#include "openturns/QuantileRootSolver.hxx"
#include "QuantileRank.hxx"
#include "openturns/MonteCarloQuantileSimulation.hxx"
#include "openturns/ProbabilitySimulationAlgorithm.hxx"
#include "openturns/ProbabilitySimulationResult.hxx"
#include "openturns/MonteCarloExperiment.hxx"
#include "openturns/FixedExperiment.hxx"
#include "openturns/WeightedExperiment.hxx"
#include "openturns/PostAnalyticalImportanceSampling.hxx"
#include "openturns/PostAnalyticalControlledImportanceSampling.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ThresholdEvent.hxx"
#include "openturns/CompositeRandomVector.hxx"
#include "openturns/IdentityFunction.hxx"
#include "openturns/DistFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(InverseProbabilityQuantile)

static const Factory<InverseProbabilityQuantile> Factory_InverseProbabilityQuantile;

namespace
{
/** Empirical inverse at level alpha, using the same convention as the
    fixed-sample quantile estimators. */
Scalar inversionPilotQuantile(const Sample & sample, const Scalar alpha)
{
  const UnsignedInteger size = sample.getSize();
  if (size == 0)
    throw InvalidArgumentException(HERE) << "The pilot sample is empty";
  const Sample sortedSample(sample.sort());
  UnsignedInteger index = static_cast<UnsignedInteger>(std::ceil(alpha * size));
  if (index > 0)
    --index;
  if (index >= size)
    index = size - 1;
  return sortedSample(index, 0);
}

/** Robust scale of the pilot sample used as the first bracket step. */
Scalar inversionPilotScale(const Sample & sample)
{
  const Scalar standardDeviation = sample.computeStandardDeviation()[0];
  const Scalar interquartileRange = sample.computeQuantile(0.75)[0] - sample.computeQuantile(0.25)[0];
  Scalar scale = std::max(standardDeviation, interquartileRange);
  if (!std::isfinite(scale) || !(scale > 0.0))
    scale = 1.0;
  return scale;
}

/** Student t-interval from independent replicate estimates. */
Interval inversionReplicateInterval(const Point & estimates,
                                    const Scalar beta,
                                    Scalar & estimate,
                                    Scalar & standardError)
{
  const UnsignedInteger size = estimates.getSize();
  if (size < 2)
    throw InvalidArgumentException(HERE)
        << "At least two replicates are required for a replicate interval, but replicateCount = " << size;
  Scalar mean = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
    mean += estimates[i];
  mean /= size;
  Scalar variance = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar delta = estimates[i] - mean;
    variance += delta * delta;
  }
  variance /= (size - 1);
  standardError = std::sqrt(std::max(0.0, variance) / size);
  const Scalar t = DistFunc::qStudent(1.0 * (size - 1), 0.5 * (1.0 + beta));
  estimate = mean;
  const Scalar halfWidth = t * standardError;
  return Interval(Point(1, mean - halfWidth), Point(1, mean + halfWidth));
}

} // anonymous namespace

/* Default constructor */
InverseProbabilityQuantile::InverseProbabilityQuantile()
  : QuantileSimulationImplementation()
{
  // Nothing to do
}

/* Constructor with parameters */
InverseProbabilityQuantile::InverseProbabilityQuantile(const EventSimulation & algorithm,
                                                           const Scalar alpha,
                                                           const Scalar beta)
  : QuantileSimulationImplementation()
{
  setAlpha(alpha);
  setConfidenceLevel(beta);
  setAlgorithm(algorithm);
}

/* Virtual constructor */
InverseProbabilityQuantile * InverseProbabilityQuantile::clone() const
{
  return new InverseProbabilityQuantile(*this);
}

/* Wrapped algorithm accessor */
void InverseProbabilityQuantile::setAlgorithm(const EventSimulation & algorithm)
{
  // These engines cache a StandardEvent built from the original event.
  // Replacing the event on the clone does not rebuild that cached state,
  // so evaluating another threshold would still measure the original event.
  if ((dynamic_cast<const PostAnalyticalImportanceSampling *>(algorithm.getImplementation().get()) != nullptr)
      || (dynamic_cast<const PostAnalyticalControlledImportanceSampling *>(algorithm.getImplementation().get()) != nullptr))
    throw InvalidArgumentException(HERE)
        << "Post-analytical importance-sampling engines cannot be inverted: setting a new event does not rebuild their cached standard-space event";

  RandomVector event;
  try
  {
    event = algorithm.getEvent();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm has no event";
  }
  if (!event.isEvent())
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm event is not an event";
  if (!event.isComposite())
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm event must be a composed event on a scalar composite random vector";

  ComparisonOperator op;
  try
  {
    op = event.getOperator();
  }
  catch (const Exception &)
  {
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm event must be a threshold event with a comparison operator";
  }
  const String operatorName(op.getImplementation()->getClassName());
  Bool upperTail = false;
  if ((operatorName == "Greater") || (operatorName == "GreaterOrEqual"))
    upperTail = true;
  else if ((operatorName == "Less") || (operatorName == "LessOrEqual"))
    upperTail = false;
  else
    throw InvalidArgumentException(HERE)
        << "Unsupported event comparison operator " << operatorName
        << ", expected Greater, GreaterOrEqual, Less or LessOrEqual";

  // The event stores the input vector as its antecedent and the limit
  // state as its function.  Rebuild the scalar output random vector
  // g(X) from these two components.
  const RandomVector output(new CompositeRandomVector(event.getFunction(), event.getAntecedent()));
  if (output.getDimension() != 1)
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm event must be defined on a scalar random vector, but its output dimension is "
        << output.getDimension();

  checkExperimentWeights(algorithm);

  algorithm_ = algorithm;
  hasAlgorithm_ = true;
  thresholdOperator_ = op;
  upperTail_ = upperTail;
  output_ = output;

  // The base class requires a positive sample size.  For an inversion
  // the sample size is only a reporting quantity: the wrapped engine
  // decides how many points it draws for each probability evaluation.
  // Refresh the derived default when the engine changes, unless the
  // user explicitly called setSampleSize().
  if (!hasSampleSizeOverride_)
  {
    const UnsignedInteger blockSize = std::max<UnsignedInteger>(1, algorithm_.getBlockSize());
    const UnsignedInteger outerSampling = std::max<UnsignedInteger>(1, algorithm_.getMaximumOuterSampling());
    const UnsignedInteger maximumValue = std::numeric_limits<UnsignedInteger>::max() / blockSize;
    const UnsignedInteger nominalSize = (outerSampling > maximumValue) ? maximumValue : outerSampling * blockSize;
    QuantileSimulationImplementation::setSampleSize(std::max<UnsignedInteger>(2, nominalSize));
  }
}

/* Sample size accessor */
void InverseProbabilityQuantile::setSampleSize(const UnsignedInteger sampleSize)
{
  QuantileSimulationImplementation::setSampleSize(sampleSize);
  hasSampleSizeOverride_ = true;
}

/* Output random vector accessor: the event of the wrapped algorithm owns
   the output once an algorithm is installed. */
void InverseProbabilityQuantile::setOutput(const RandomVector & output)
{
  if (hasAlgorithm_)
    throw InvalidArgumentException(HERE)
        << "The output random vector is defined by the wrapped algorithm event "
        << "and cannot be changed independently once an algorithm is set";
  QuantileSimulationImplementation::setOutput(output);
}

EventSimulation InverseProbabilityQuantile::getAlgorithm() const
{
  return algorithm_;
}

Bool InverseProbabilityQuantile::hasAlgorithm() const
{
  return hasAlgorithm_;
}

/* Common-random-number request accessor */
void InverseProbabilityQuantile::setUseCommonRandomNumbers(const Bool useCommonRandomNumbers)
{
  useCommonRandomNumbers_ = useCommonRandomNumbers;
}

Bool InverseProbabilityQuantile::getUseCommonRandomNumbers() const
{
  return useCommonRandomNumbers_;
}

/* Root-finding tolerance accessor */
void InverseProbabilityQuantile::setRootTolerance(const Scalar tolerance)
{
  if (!std::isfinite(tolerance) || !(tolerance > 0.0))
    throw InvalidArgumentException(HERE)
        << "The root-finding tolerance must be finite and positive, but tolerance = "
        << tolerance;
  rootTolerance_ = tolerance;
}

Scalar InverseProbabilityQuantile::getRootTolerance() const
{
  return rootTolerance_;
}

/* Maximum root-finding iteration accessor */
void InverseProbabilityQuantile::setMaximumRootIteration(const UnsignedInteger maximumIteration)
{
  if (maximumIteration == 0)
    throw InvalidArgumentException(HERE)
        << "The maximum root-finding iteration count must be positive";
  maximumRootIteration_ = maximumIteration;
}

UnsignedInteger InverseProbabilityQuantile::getMaximumRootIteration() const
{
  return maximumRootIteration_;
}

/* Pilot sample size accessor */
void InverseProbabilityQuantile::setPilotSampleSize(const UnsignedInteger pilotSampleSize)
{
  if (pilotSampleSize == 0)
    throw InvalidArgumentException(HERE)
        << "The pilot sample size must be positive";
  pilotSampleSize_ = pilotSampleSize;
}

UnsignedInteger InverseProbabilityQuantile::getPilotSampleSize() const
{
  return pilotSampleSize_;
}

/* Replicate count accessor */
void InverseProbabilityQuantile::setReplicateCount(const UnsignedInteger replicateCount)
{
  if (replicateCount == 0)
    throw InvalidArgumentException(HERE)
        << "The replicate count must be positive";
  replicateCount_ = replicateCount;
}

UnsignedInteger InverseProbabilityQuantile::getReplicateCount() const
{
  return replicateCount_;
}

/* Whether the wrapped engine is a plain Monte Carlo simulation */
Bool InverseProbabilityQuantile::isPlainMonteCarlo() const
{
  if (!hasAlgorithm_)
    return false;
  const ProbabilitySimulationAlgorithm * p_algorithm =
      dynamic_cast<const ProbabilitySimulationAlgorithm *>(algorithm_.getImplementation().get());
  if (!p_algorithm)
    return false;
  const WeightedExperiment experiment(p_algorithm->getExperiment());
  const MonteCarloExperiment * p_experiment =
      dynamic_cast<const MonteCarloExperiment *>(experiment.getImplementation().get());
  return p_experiment && experiment.isIID() && experiment.hasUniformWeights();
}

/* Extract the outputs of a uniform FixedExperiment, if any */
Bool InverseProbabilityQuantile::getFixedOutputs(Sample & fixedOutputs) const
{
  const ProbabilitySimulationAlgorithm * p_algorithm =
      dynamic_cast<const ProbabilitySimulationAlgorithm *>(algorithm_.getImplementation().get());
  if (p_algorithm == nullptr)
    return false;
  const WeightedExperiment experiment(p_algorithm->getExperiment());
  if (dynamic_cast<const FixedExperiment *>(experiment.getImplementation().get()) == nullptr)
    return false;
  Point fixedWeights;
  const Sample fixedInputs(experiment.generateWithWeights(fixedWeights));
  if (fixedInputs.getSize() == 0)
    throw InvalidArgumentException(HERE) << "The wrapped FixedExperiment is empty";
  fixedOutputs = output_.getFrozenSample(fixedInputs);
  return true;
}

/* Reject an experiment whose weights are not uniform */
void InverseProbabilityQuantile::checkExperimentWeights(const EventSimulation & algorithm) const
{
  const ProbabilitySimulationAlgorithm * p_algorithm =
      dynamic_cast<const ProbabilitySimulationAlgorithm *>(algorithm.getImplementation().get());
  if (p_algorithm == nullptr)
    return;
  const WeightedExperiment experiment(p_algorithm->getExperiment());
  if (dynamic_cast<const FixedExperiment *>(experiment.getImplementation().get()) != nullptr)
  {
    // A fixed design is read directly, so a common positive weight scale
    // does not change the selected rank.  Reject unequal or invalid weights
    // instead of silently ignoring them.
    Point weights;
    const Sample fixedInputs(experiment.generateWithWeights(weights));
    if ((weights.getSize() != fixedInputs.getSize()) || (weights.getSize() == 0))
      throw InvalidArgumentException(HERE)
          << "The wrapped FixedExperiment must define one weight per fixed input";
    const Scalar firstWeight = weights[0];
    if (!std::isfinite(firstWeight) || !(firstWeight > 0.0))
      throw InvalidArgumentException(HERE)
          << "The wrapped FixedExperiment weights must be finite and positive, but weight[0] = "
          << firstWeight;
    for (UnsignedInteger i = 1; i < weights.getSize(); ++i)
      if (weights[i] != firstWeight)
        throw InvalidArgumentException(HERE)
            << "The wrapped FixedExperiment weights must all be equal: unequal weights cannot be ignored by the direct fixed extraction";
    return;
  }
  if (!experiment.hasUniformWeights())
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm experiment has non-uniform weights: the engine multiplies the indicators by those weights instead of averaging them, so sign bisection would invert a rescaled probability";
}

/* Nominal sample size of the wrapped engine */
UnsignedInteger InverseProbabilityQuantile::getNominalSampleSize() const
{
  return sampleSize_;
}

/* Evaluate the wrapped engine at the given threshold */
InverseProbabilityQuantile::Evaluation
InverseProbabilityQuantile::evaluate(const Scalar threshold) const
{
  Evaluation evaluation;
  // Clone the implementation: the user-provided engine is never modified.
  EventSimulation engine(*(algorithm_.getImplementation()));
  engine.setEvent(ThresholdEvent(output_, thresholdOperator_, threshold));
  // Count the actual calls to the model function during this run.  The
  // engine block count (outerSampling * blockSize) only counts block
  // entries: for instance one DirectionalSampling entry may solve a ray
  // with several model calls.  The calls-number counter is atomic and is
  // incremented by every evaluation of the output function.
  const Function model(output_.getFunction());
  const UnsignedInteger callsBefore = model.getEvaluationCallsNumber();
  engine.run();
  const UnsignedInteger callsAfter = model.getEvaluationCallsNumber();
  evaluation.modelEvaluationCount =
      (callsAfter >= callsBefore) ? callsAfter - callsBefore : 0;
  const ProbabilitySimulationResult engineResult(engine.getResult());
  evaluation.eventProbability = engineResult.getProbabilityEstimate();
  if (!std::isfinite(evaluation.eventProbability))
    throw NotDefinedException(HERE)
        << "The wrapped algorithm returned a non-finite probability estimate at threshold "
        << threshold;
  evaluation.tailProbability = upperTail_
                               ? evaluation.eventProbability
                               : 1.0 - evaluation.eventProbability;
  // A negative standard deviation is the convention for "not available".
  const Scalar standardDeviation = engineResult.getStandardDeviation();
  if (std::isfinite(standardDeviation) && (standardDeviation >= 0.0))
  {
    evaluation.standardDeviation = standardDeviation;
    evaluation.hasStandardDeviation = true;
  }
  return evaluation;
}

/* Invert the probability by confidence-bound bisection */
InverseProbabilityQuantile::Inversion
InverseProbabilityQuantile::invert(const Scalar start,
                                   const Scalar step) const
{
  Inversion inversion;
  inversion.history = Sample(0, 2);
  const Scalar target = 1.0 - alpha_;
  Bool lastHasStandardDeviation = false;
  Scalar lastStandardDeviation = 0.0;
  const QuantileRootSolver::FunctionType objective =
      [this, target, &inversion, &lastHasStandardDeviation,
       &lastStandardDeviation](const Scalar threshold) -> Scalar
  {
    const Evaluation evaluation = evaluate(threshold);
    ++inversion.probabilityEvaluationCount;
    if (inversion.modelEvaluationCount
        <= std::numeric_limits<UnsignedInteger>::max() - evaluation.modelEvaluationCount)
      inversion.modelEvaluationCount += evaluation.modelEvaluationCount;
    else
      inversion.modelEvaluationCount = std::numeric_limits<UnsignedInteger>::max();
    inversion.history.add(Point({1.0 * inversion.probabilityEvaluationCount, threshold}));
    lastHasStandardDeviation = evaluation.hasStandardDeviation;
    lastStandardDeviation = evaluation.standardDeviation;
    return evaluation.tailProbability - target;
  };

  // The wrapped engine may be stochastic and may not expose a stream
  // that can be reset.  The bracket is still built from point
  // estimates; the iteration below only discards an endpoint when the
  // whole confidence bound is on one side of the target.
  const QuantileRootSolver solver(rootTolerance_, maximumRootIteration_);
  Scalar lowerBound = 0.0;
  Scalar upperBound = 0.0;
  Scalar lowerValue = 0.0;
  Scalar upperValue = 0.0;
  solver.bracket(objective, start, lowerBound, upperBound, lowerValue, upperValue,
                 step, ResourceMap::GetAsUnsignedInteger("QuantileRootSolver-DefaultBracketExpansion"));

  const Scalar z = DistFunc::qNormal(0.5 * (1.0 + beta_));
  const Scalar initialWidth = upperBound - lowerBound;
  inversion.converged = false;
  while (inversion.iterationCount < maximumRootIteration_)
  {
    // Compare the normalized width so huge finite brackets cannot overflow,
    // keep small outputs relative to the initial bracket width and stop when
    // the midpoint reaches the floating-point resolution.
    if (QuantileRootSolver::isBracketResolved(lowerBound, upperBound, rootTolerance_, initialWidth))
    {
      inversion.converged = true;
      break;
    }
    const Scalar midpoint = QuantileRootSolver::midpoint(lowerBound, upperBound);
    const Scalar midpointValue = objective(midpoint);
    ++inversion.iterationCount;
    if (!std::isfinite(midpointValue))
      throw NotDefinedException(HERE)
          << "The wrapped algorithm returned a non-finite objective at threshold "
          << midpoint;
    if (lastHasStandardDeviation)
    {
      const Scalar lowerConfidence = midpointValue - z * lastStandardDeviation;
      const Scalar upperConfidence = midpointValue + z * lastStandardDeviation;
      if (lowerConfidence > 0.0)
      {
        lowerBound = midpoint;
        lowerValue = midpointValue;
      }
      else if (upperConfidence < 0.0)
      {
        upperBound = midpoint;
        upperValue = midpointValue;
      }
      else
      {
        // The confidence bound straddles the target: the sign of the
        // objective is undecided and the bracket cannot be narrowed.
        inversion.converged = false;
        break;
      }
    }
    else if (midpointValue >= 0.0)
    {
      lowerBound = midpoint;
      lowerValue = midpointValue;
    }
    else
    {
      upperBound = midpoint;
      upperValue = midpointValue;
    }
  }
  // The last permitted update may already have resolved the bracket;
  // classify it as converged without another probability probe.  A stall
  // caused by a straddling confidence bound leaves the bracket too wide
  // and keeps the stalled classification.
  if (!inversion.converged
      && QuantileRootSolver::isBracketResolved(lowerBound, upperBound, rootTolerance_, initialWidth))
    inversion.converged = true;

  inversion.estimate = QuantileRootSolver::midpoint(lowerBound, upperBound);
  inversion.bracket = Interval(lowerBound, upperBound);
  return inversion;
}

/* Delegate a plain Monte Carlo engine to direct extraction */
QuantileSimulationResult InverseProbabilityQuantile::runDelegated()
{
  const UnsignedInteger nominalSize = getNominalSampleSize();
  if (nominalSize < 2)
    throw InvalidArgumentException(HERE)
        << "The delegated MonteCarloQuantileSimulation requires at least two draws, but sampleSize = "
        << nominalSize;
  const Distribution inputDistribution(output_.getAntecedent().getDistribution());
  MonteCarloQuantileSimulation algorithm(output_,
                                        MonteCarloExperiment(inputDistribution, nominalSize),
                                        alpha_, beta_);
  algorithm.setRequiredCoverage(requiredCoverage_);
  algorithm.run();
  QuantileSimulationResult result(algorithm.getResult());
  result.setDelegatedToDirectExtraction(true);
  result.setWrappedAlgorithmDescription(algorithm_.__repr__());
  result.setCommonRandomNumbers(false);
  result.setRandomStreamCapability(false);
  result.setRootSolverType(QuantileSimulationResultImplementation::BISECTION);
  return result;
}

/* Check the input parameters */
void InverseProbabilityQuantile::checkInputs() const
{
  if (!hasAlgorithm_)
    throw InvalidArgumentException(HERE)
        << "The wrapped algorithm must be set before running the inversion";
  QuantileSimulationImplementation::checkInputs();
  if (replicateCount_ == 0)
    throw InvalidArgumentException(HERE)
        << "The replicate count must be positive";
  if (estimatorType_ != QuantileSimulationResultImplementation::EMPIRICAL_INVERSE)
    throw InvalidArgumentException(HERE)
        << "InverseProbabilityQuantile only supports the EMPIRICAL_INVERSE estimator";
  checkExperimentWeights(algorithm_);
}

/* Run the probability-inversion experiment */
QuantileSimulationResult InverseProbabilityQuantile::runFixedSample()
{
  if (isPlainMonteCarlo())
    return runDelegated();

  UnsignedInteger maximumValue = std::numeric_limits<UnsignedInteger>::max();
  const auto saturatedAdd = [maximumValue](const UnsignedInteger left, const UnsignedInteger right)
  {
    return (right > maximumValue - left) ? maximumValue : left + right;
  };

  Point replicateEstimates;
  Sample history(0, 2);
  UnsignedInteger totalProbabilityEvaluationCount = 0;
  UnsignedInteger totalIterationCount = 0;
  Scalar estimate = 0.0;
  Scalar standardError = 0.0;
  Interval interval;
  Interval bracket;
  Scalar effectiveSampleSize = 0.0;
  UnsignedInteger sampleSize = 0;

  Sample fixedOutputs;
  if (getFixedOutputs(fixedOutputs))
  {
    // For a uniform fixed sample the empirical inverse is the exact
    // order statistic at the shared rank.  No root search is needed and
    // no threshold probe adds an observation.
    const UnsignedInteger fixedSize = fixedOutputs.getSize();
    for (UnsignedInteger i = 0; i < fixedSize; ++i)
      if (!std::isfinite(fixedOutputs(i, 0)))
        throw NotDefinedException(HERE)
            << "The fixed experiment produced a non-finite output at index " << i;
    const UnsignedInteger fixedRank = QuantileRank::UniformEmpiricalRank(fixedSize, alpha_);
    const Sample sortedOutputs(fixedOutputs.sort());
    estimate = sortedOutputs(fixedRank, 0);
    // Repeating one fixed design only repeats the same exact order
    // statistic: keep it without averaging the copies, with zero standard
    // error and a point interval for every replicate count.
    replicateEstimates = Point(replicateCount_, estimate);
    standardError = 0.0;
    interval = Interval(Point(1, estimate), Point(1, estimate));
    bracket = Interval(Point(1, estimate), Point(1, estimate));
    sampleSize = fixedSize;
    effectiveSampleSize = 1.0 * fixedSize;
  }
  else
  {
    // Pilot sample used only to start and scale the bracket.
    const Sample pilotSample(output_.getSample(pilotSampleSize_));
    const Scalar start = inversionPilotQuantile(pilotSample, alpha_);
    const Scalar step = inversionPilotScale(pilotSample);

    replicateEstimates = Point(replicateCount_);
    UnsignedInteger totalModelEvaluationCount = 0;
    Scalar unionLower = std::numeric_limits<Scalar>::max();
    Scalar unionUpper = -std::numeric_limits<Scalar>::max();
    Bool allConverged = true;
    for (UnsignedInteger replicate = 0; replicate < replicateCount_; ++replicate)
    {
      const Inversion inversion = invert(start, step);
      replicateEstimates[replicate] = inversion.estimate;
      totalProbabilityEvaluationCount =
          saturatedAdd(totalProbabilityEvaluationCount, inversion.probabilityEvaluationCount);
      totalIterationCount = saturatedAdd(totalIterationCount, inversion.iterationCount);
      totalModelEvaluationCount =
          saturatedAdd(totalModelEvaluationCount, inversion.modelEvaluationCount);
      unionLower = std::min(unionLower, inversion.bracket.getLowerBound()[0]);
      unionUpper = std::max(unionUpper, inversion.bracket.getUpperBound()[0]);
      if (!inversion.converged)
        allConverged = false;
      if (replicate == 0)
        history = inversion.history;
      else
      {
        // Keep a single evaluation index across replicates.
        const UnsignedInteger historyOffset =
            totalProbabilityEvaluationCount - inversion.probabilityEvaluationCount;
        for (UnsignedInteger i = 0; i < inversion.history.getSize(); ++i)
          history.add(Point({1.0 * (historyOffset + i + 1),
                             inversion.history(i, 1)}));
      }
    }

    bracket = Interval(Point(1, unionLower), Point(1, unionUpper));
    estimate = replicateEstimates[0];
    interval = Interval(Point(1, estimate), Point(1, estimate));
    if (replicateCount_ >= 2)
      interval = inversionReplicateInterval(replicateEstimates, beta_, estimate, standardError);
    if (!allConverged)
    {
      // The confidence-bound bisection can stall when independent runs
      // of the wrapped engine are used for successive thresholds.  The
      // point estimate is still reported, but without any coverage
      // guarantee.
      estimate = QuantileRootSolver::midpoint(bracket.getLowerBound()[0],
                                              bracket.getUpperBound()[0]);
      standardError = 0.0;
      interval = Interval(Point(1, estimate), Point(1, estimate));
    }
    sampleSize = saturatedAdd(pilotSampleSize_, totalModelEvaluationCount);
    effectiveSampleSize = std::max(1.0, 1.0 * totalModelEvaluationCount);
  }

  // The generic adapter has no stream-injection capability in this
  // branch.  It therefore never claims more than COVERAGE_NONE, even
  // when independent replicates provide a Student interval.
  const QuantileSimulationResultImplementation::CoverageType coverage =
      QuantileSimulationResultImplementation::COVERAGE_NONE;

  QuantileSimulationResult result(new QuantileSimulationResultImplementation(output_, alpha_, beta_));
  result.setQuantileEstimate(estimate);
  result.setStandardError(standardError);
  result.setConfidenceInterval(interval);
  result.setEstimatorType(QuantileSimulationResultImplementation::EMPIRICAL_INVERSE);
  result.setCoverageType(coverage);
  result.setRequiredCoverage(requiredCoverage_);
  result.setEffectiveSampleSize(effectiveSampleSize);
  result.setSampleSize(sampleSize);
  result.setBlockLength(0);
  result.setIsFixedSample(true);
  result.setOuterSampling(std::max<UnsignedInteger>(1, totalProbabilityEvaluationCount));
  result.setBlockSize(std::max<UnsignedInteger>(1, algorithm_.getBlockSize()));
  result.setConvergenceHistory(history);
  result.setDirectionCount(0);
  result.setRootBracket(bracket);
  result.setRootIterationCount(totalIterationCount);
  result.setProbabilityEvaluationCount(totalProbabilityEvaluationCount);
  result.setRootSolverType(QuantileSimulationResultImplementation::BISECTION);
  result.setCommonRandomNumbers(false);
  result.setRandomStreamCapability(false);
  result.setDelegatedToDirectExtraction(false);
  result.setWrappedAlgorithmDescription(algorithm_.__repr__());
  result.setReplicateCount(replicateCount_);
  result.setReplicateEstimates(replicateEstimates);
  return result;
}

/* String converter */
String InverseProbabilityQuantile::__repr__() const
{
  OSS oss;
  oss << "class=" << InverseProbabilityQuantile::GetClassName()
      << " algorithm=" << algorithm_
      << " alpha=" << alpha_
      << " beta=" << beta_
      << " sampleSize=" << sampleSize_
      << " useCommonRandomNumbers=" << useCommonRandomNumbers_
      << " rootTolerance=" << rootTolerance_
      << " maximumRootIteration=" << maximumRootIteration_
      << " pilotSampleSize=" << pilotSampleSize_
      << " replicateCount=" << replicateCount_
      << " requiredCoverage=" << requiredCoverage_;
  return oss;
}

/* Method save() stores the object through the StorageManager */
void InverseProbabilityQuantile::save(Advocate & adv) const
{
  QuantileSimulationImplementation::save(adv);
  adv.saveAttribute("algorithm_", algorithm_);
  adv.saveAttribute("hasAlgorithm_", hasAlgorithm_);
  adv.saveAttribute("hasSampleSizeOverride_", hasSampleSizeOverride_);
  adv.saveAttribute("thresholdOperator_", thresholdOperator_);
  adv.saveAttribute("upperTail_", upperTail_);
  adv.saveAttribute("useCommonRandomNumbers_", useCommonRandomNumbers_);
  adv.saveAttribute("rootTolerance_", rootTolerance_);
  adv.saveAttribute("maximumRootIteration_", maximumRootIteration_);
  adv.saveAttribute("pilotSampleSize_", pilotSampleSize_);
  adv.saveAttribute("replicateCount_", replicateCount_);
}

/* Method load() reloads the object from the StorageManager */
void InverseProbabilityQuantile::load(Advocate & adv)
{
  QuantileSimulationImplementation::load(adv);
  adv.loadAttribute("algorithm_", algorithm_);
  adv.loadAttribute("hasAlgorithm_", hasAlgorithm_);
  adv.loadAttribute("hasSampleSizeOverride_", hasSampleSizeOverride_);
  adv.loadAttribute("thresholdOperator_", thresholdOperator_);
  adv.loadAttribute("upperTail_", upperTail_);
  adv.loadAttribute("useCommonRandomNumbers_", useCommonRandomNumbers_);
  adv.loadAttribute("rootTolerance_", rootTolerance_);
  adv.loadAttribute("maximumRootIteration_", maximumRootIteration_);
  adv.loadAttribute("pilotSampleSize_", pilotSampleSize_);
  adv.loadAttribute("replicateCount_", replicateCount_);
}

END_NAMESPACE_OPENTURNS
