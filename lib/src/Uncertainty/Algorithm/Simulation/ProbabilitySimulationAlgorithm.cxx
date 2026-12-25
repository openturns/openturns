//                                               -*- C++ -*-
/**
 *  @brief ProbabilitySimulationAlgorithm is a generic view of simulation methods for computing
 * probabilities and related quantities by sampling and estimation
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
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ProbabilitySimulationAlgorithm.hxx"
#include "openturns/Log.hxx"
#include "openturns/Curve.hxx"
#include "openturns/Point.hxx"
BEGIN_NAMESPACE_OPENTURNS

/*
 * @class ProbabilitySimulationAlgorithm
 */

CLASSNAMEINIT(ProbabilitySimulationAlgorithm)

static const Factory<ProbabilitySimulationAlgorithm> Factory_ProbabilitySimulationAlgorithm;

// Composite events may be rooted in a random vector that provides samples
// but no explicit distribution (e.g. a PythonRandomVector).
static Bool TryGetAntecedentDistribution(const RandomVector & event,
    Distribution & distribution)
{
  if (!event.isComposite()) return false;
  const RandomVector antecedent(event.getAntecedent());
  try
  {
    distribution = antecedent.getDistribution();
    return true;
  }
  catch (const NotYetImplementedException &)
  {
    return false;
  }
}

ProbabilitySimulationAlgorithm::ProbabilitySimulationAlgorithm(const HistoryStrategy & convergenceStrategy)
  : EventSimulationImplementation(convergenceStrategy)
{
  // Nothing to do
}

/* Constructor with parameters */
ProbabilitySimulationAlgorithm::ProbabilitySimulationAlgorithm(const RandomVector & event,
    const HistoryStrategy & convergenceStrategy)
  : EventSimulationImplementation(convergenceStrategy)
{
  setEvent(event);
}

/* Constructor with parameters */
ProbabilitySimulationAlgorithm::ProbabilitySimulationAlgorithm(const RandomVector & event,
    const WeightedExperiment & experiment,
    const HistoryStrategy & convergenceStrategy)
  : EventSimulationImplementation(event, convergenceStrategy)
{
  setExperiment(experiment);
}

/* Virtual constructor */
ProbabilitySimulationAlgorithm * ProbabilitySimulationAlgorithm::clone() const
{
  return new ProbabilitySimulationAlgorithm(*this);
}

/*  Event accessor */
void ProbabilitySimulationAlgorithm::setEvent(const RandomVector & event)
{
  Distribution distribution;
  const Bool canUseExperiment = event.isEvent() && TryGetAntecedentDistribution(event, distribution);
  WeightedExperiment experiment;
  if (canUseExperiment)
  {
    if (isExperimentProvided_) experiment = experiment_;
    experiment.setSize(blockSize_);
    experiment.setDistribution(distribution);
  }
  EventSimulationImplementation::setEvent(event);
  experiment_ = experiment;
  isExperimentProvided_ = canUseExperiment;
  if (keepSample_) setKeepSample(event.isComposite());
}

void ProbabilitySimulationAlgorithm::setExperiment(const WeightedExperiment & experiment)
{
  Distribution distribution;
  if (!TryGetAntecedentDistribution(getEvent(), distribution))
    throw InvalidArgumentException(HERE) << "ProbabilitySimulationAlgorithm requires a composite event with an antecedent distribution to use an experiment";
  WeightedExperiment configuredExperiment(experiment);
  configuredExperiment.setSize(blockSize_);
  configuredExperiment.setDistribution(distribution);
  experiment_ = configuredExperiment;
  isExperimentProvided_ = true;
}

WeightedExperiment ProbabilitySimulationAlgorithm::getExperiment() const
{
  return experiment_;
}

Sample ProbabilitySimulationAlgorithm::getInputSample() const
{
  return inputSample_;
}

Sample ProbabilitySimulationAlgorithm::getOutputSample() const
{
  return outputSample_;
}

/* String converter */
String ProbabilitySimulationAlgorithm::__repr__() const
{
  OSS oss;
  oss << "class=" << ProbabilitySimulationAlgorithm::GetClassName()
      << " experiment=" << experiment_
      << " derived from " << EventSimulationImplementation::__repr__();
  return oss;
}

/* Compute the block sample and the points that realized the event */
Sample ProbabilitySimulationAlgorithm::computeBlockSample()
{
  if (isExperimentProvided_ || (keepSample_ && event_.isComposite()))
    return computeBlockSampleComposite();
  return event_.getSample(blockSize_);
}

/* Keep event sample */
void ProbabilitySimulationAlgorithm::setKeepSample(const Bool keepSample)
{
  if ((!getEvent().isComposite()) && keepSample)
    throw InvalidArgumentException(HERE) << "ProbabilitySimulationAlgorithm::setKeepSample is only available for composite events";
  keepSample_ = keepSample;
  // Clear previous samples
  if (getEvent().isComposite())
  {
    inputSample_ = Sample(0, getEvent().getFunction().getInputDimension());
    outputSample_ = Sample(0, getEvent().getFunction().getOutputDimension());
  }
  else
  {
    inputSample_ = Sample();
    outputSample_ = Sample();
  }
}

Sample ProbabilitySimulationAlgorithm::computeBlockSampleComposite()
{
  Point weights;
  const Sample inputSample(isExperimentProvided_
                           ? experiment_.generateWithWeights(weights)
                           : getEvent().getAntecedent().getSample(blockSize_));
  Sample blockSample(getEvent().getFrozenSample(inputSample));
  if (isExperimentProvided_ && !experiment_.hasUniformWeights())
    for (UnsignedInteger i = 0; i < blockSize_; ++ i)
      blockSample(i, 0) *= weights[i];
  // Store output sample
  if(keepSample_)
  {
    inputSample_.add(inputSample);
    outputSample_.add(blockSample);
  }
  return blockSample;
}

/* Method save() stores the object through the StorageManager */
void ProbabilitySimulationAlgorithm::save(Advocate & adv) const
{
  EventSimulationImplementation::save(adv);
  adv.saveAttribute("experiment_", experiment_);
  adv.saveAttribute("isExperimentProvided_", isExperimentProvided_);
  adv.saveAttribute("keepSample_", keepSample_);
  adv.saveAttribute("inputSample_", inputSample_);
  adv.saveAttribute("outputSample_", outputSample_);
}

/* Method load() reloads the object from the StorageManager */
void ProbabilitySimulationAlgorithm::load(Advocate & adv)
{
  EventSimulationImplementation::load(adv);
  adv.loadAttribute("experiment_", experiment_);
  adv.loadAttribute("isExperimentProvided_", isExperimentProvided_);
  if (adv.hasAttribute("keepSample_")) // OT>=1.26
  {
    adv.loadAttribute("keepSample_", keepSample_);
    adv.loadAttribute("inputSample_", inputSample_);
    adv.loadAttribute("outputSample_", outputSample_);
  }
}

void ProbabilitySimulationAlgorithm::setBlockSize(const UnsignedInteger blockSize)
{
  EventSimulationImplementation::setBlockSize(blockSize);
  experiment_.setSize(blockSize);
}

END_NAMESPACE_OPENTURNS
