//                                               -*- C++ -*-
/**
 *  @brief Golden-section search for the extremum of a scalar function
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
#include <chrono>
#include <limits>

#include "openturns/GoldenSectionSearch.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Interval.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GoldenSectionSearch)

static const Factory<GoldenSectionSearch> Factory_GoldenSectionSearch;

/* Default constructor */
GoldenSectionSearch::GoldenSectionSearch()
  : OptimizationAlgorithmImplementation()
{
  // Nothing to do
}

/* Constructor with parameters */
GoldenSectionSearch::GoldenSectionSearch(const OptimizationProblem & problem)
  : OptimizationAlgorithmImplementation(problem)
{
  checkProblem(problem);
}

/* Virtual constructor */
GoldenSectionSearch * GoldenSectionSearch::clone() const
{
  return new GoldenSectionSearch(*this);
}

/* Check whether this problem can be solved by this solver */
void GoldenSectionSearch::checkProblem(const OptimizationProblem & problem) const
{
  const Function objective(problem.getObjective());
  if (objective.getInputDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " requires a function with input dimension 1, here input dimension=" << objective.getInputDimension();
  if (objective.getOutputDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " requires a function with output dimension 1, here output dimension=" << objective.getOutputDimension();
  if (problem.hasInequalityConstraint() || problem.hasEqualityConstraint())
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " does not support constraints";
  if (!problem.isContinuous())
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " does not support non continuous problems";
  if (!problem.hasBounds())
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " requires bounds: the search is done on a bounded interval";
  const Interval bounds(problem.getBounds());
  if (!bounds.getFiniteLowerBound()[0] || !bounds.getFiniteUpperBound()[0])
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " requires finite bounds, here bounds=" << bounds;
  if (!(bounds.getLowerBound()[0] < bounds.getUpperBound()[0]))
    throw InvalidArgumentException(HERE) << "Error: " << getClassName() << " requires a lower bound strictly less than the upper bound, here bounds=" << bounds;
}

/* Performs the actual computation */
void GoldenSectionSearch::run()
{
  checkProblem(getProblem());
  const Function objective(getProblem().getObjective());
  const Bool maximize = !getProblem().isMinimization();
  const Interval bounds(getProblem().getBounds());
  Scalar lowerAbscissa = bounds.getLowerBound()[0];
  Scalar upperAbscissa = bounds.getUpperBound()[0];
  result_ = OptimizationResult(getProblem());

  // The result is built from the evaluation history, so that the optimal point
  // is the best abscissa actually evaluated
  Sample inputHistory(0, 1);
  Sample outputHistory(0, 1);
  UnsignedInteger evaluationNumber = 0;
  UnsignedInteger failedEvaluationNumber = 0;
  // An abscissa where the objective cannot be evaluated is ranked after every
  // evaluated abscissa: it can never be retained as the optimum. A function
  // whose support does not contain the bounds of the problem is thus detected
  // from the status message rather than from an exception raised by the
  // objective in the middle of the search.
  const auto evaluateObjective = [&](const Scalar abscissa) -> Scalar
  {
    ++evaluationNumber;
    Scalar value = maximize ? -SpecFunc::Infinity : SpecFunc::Infinity;
    try
    {
      const Scalar evaluation = objective(Point(1, abscissa))[0];
      if (std::isfinite(evaluation))
      {
        value = evaluation;
        inputHistory.add(Point(1, abscissa));
        outputHistory.add(Point(1, evaluation));
      }
      else ++failedEvaluationNumber;
    }
    catch (...)
    {
      ++failedEvaluationNumber;
    }
    return value;
  };

  // The golden ratio conjugate is the fraction of the interval kept at each
  // iteration, so that the interval shrinks by this factor
  const Scalar reductionFactor = 0.5 * (std::sqrt(5.0) - 1.0);
  const Scalar initialWidth = upperAbscissa - lowerAbscissa;
  // The relative error is measured with respect to the width of the initial
  // interval: the criterion does not depend on where the interval lies, and a
  // zero relative error cannot prevent the search from stopping
  const Scalar tolerance = getMaximumAbsoluteError() + getMaximumRelativeError() * initialWidth;
  Scalar lowerInnerAbscissa = upperAbscissa - reductionFactor * initialWidth;
  Scalar upperInnerAbscissa = lowerAbscissa + reductionFactor * initialWidth;
  Scalar lowerInnerValue = evaluateObjective(lowerInnerAbscissa);
  Scalar upperInnerValue = evaluateObjective(upperInnerAbscissa);

  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  UnsignedInteger iterationNumber = 0;
  Bool converged = (initialWidth <= tolerance);
  Bool interrupted = false;
  Bool resolutionReached = false;
  while (!converged)
  {
    if (evaluationNumber >= getMaximumCallsNumber())
    {
      result_.setStatus(OptimizationResult::MAXIMUMCALLS);
      result_.setStatusMessage(OSS() << "GoldenSectionSearch reached the maximum calls number after " << evaluationNumber << " evaluations");
      break;
    }
    if (iterationNumber >= getMaximumIterationNumber())
    {
      result_.setStatus(OptimizationResult::FAILURE);
      result_.setStatusMessage(OSS() << "GoldenSectionSearch reached the maximum iteration number " << getMaximumIterationNumber() << " without meeting any stopping criterion");
      break;
    }
    if (stopCallback_.first && stopCallback_.first(stopCallback_.second))
    {
      interrupted = true;
      break;
    }
    if (progressCallback_.first)
      progressCallback_.first(100.0 * (1.0 - (upperAbscissa - lowerAbscissa) / initialWidth), progressCallback_.second);
    // The comparison of the two inner values is the only information telling
    // which half of the interval does not contain the extremum. Once these
    // values differ by less than their rounding error, the two halves cannot be
    // separated any more: the current interval is the best that can be
    // obtained, and continuing would only move it away from the extremum
    // because the comparison would then be decided by rounding noise. The
    // factor accounts for the rounding error of the two values and of their
    // difference, each within half the machine epsilon, so the threshold is
    // proportional to the magnitude of the values: an absolute threshold of a
    // few machine epsilons stops the search on the first comparison as soon as
    // the objective is scaled below one, as for 1e-20 * (x - 0.3)^2 on [0, 1].
    // An infinite value, used for an abscissa where the objective is not
    // defined, always loses against a finite one, and two such values carry no
    // information at all.
    const Bool isLowerFinite = std::isfinite(lowerInnerValue);
    const Bool isUpperFinite = std::isfinite(upperInnerValue);
    Bool isComparisonPossible = isLowerFinite || isUpperFinite;
    if (isLowerFinite && isUpperFinite)
    {
      const Scalar valueScale = std::abs(lowerInnerValue) + std::abs(upperInnerValue);
      const Scalar roundingTolerance = 4.0 * std::numeric_limits<Scalar>::epsilon() * valueScale;
      isComparisonPossible = std::abs(lowerInnerValue - upperInnerValue) > roundingTolerance;
    }
    if (!isComparisonPossible)
    {
      resolutionReached = true;
      converged = true;
      break;
    }
    // Only the inner point leading to the worst objective is discarded, the
    // other one is kept and becomes an inner point of the reduced interval
    const Bool keepLowerInner = maximize ? (lowerInnerValue >= upperInnerValue) : (lowerInnerValue <= upperInnerValue);
    const Scalar previousWidth = upperAbscissa - lowerAbscissa;
    if (keepLowerInner)
    {
      upperAbscissa = upperInnerAbscissa;
      upperInnerAbscissa = lowerInnerAbscissa;
      upperInnerValue = lowerInnerValue;
      lowerInnerAbscissa = upperAbscissa - reductionFactor * (upperAbscissa - lowerAbscissa);
      lowerInnerValue = evaluateObjective(lowerInnerAbscissa);
    }
    else
    {
      lowerAbscissa = lowerInnerAbscissa;
      lowerInnerAbscissa = upperInnerAbscissa;
      lowerInnerValue = upperInnerValue;
      upperInnerAbscissa = lowerAbscissa + reductionFactor * (upperAbscissa - lowerAbscissa);
      upperInnerValue = evaluateObjective(upperInnerAbscissa);
    }
    ++iterationNumber;
    // Below the floating point resolution around the abscissas the interval
    // stops shrinking: the search has reached the best abscissa it can
    // represent, and asking for more cannot improve the result
    const Scalar width = upperAbscissa - lowerAbscissa;
    const Bool stalled = !(width < previousWidth);
    converged = stalled || (width <= tolerance);
  }

  // The extremum is known to lie in the final interval: its midpoint is the
  // best estimate of its abscissa, the error on this estimate being bounded by
  // half the final width. The objective is evaluated once more there, so that
  // the optimal value of the result is the value at the optimal point. When the
  // objective is not defined at the midpoint, the best evaluated abscissa is
  // kept instead.
  const Scalar optimalAbscissa = 0.5 * (lowerAbscissa + upperAbscissa);
  Scalar optimalValue = 0.0;
  Bool isMidpointDefined = false;
  ++evaluationNumber;
  try
  {
    optimalValue = objective(Point(1, optimalAbscissa))[0];
    isMidpointDefined = std::isfinite(optimalValue);
  }
  catch (...)
  {
    isMidpointDefined = false;
  }
  if (inputHistory.getSize() > 0) setResultFromEvaluationHistory(inputHistory, outputHistory);
  else if (!isMidpointDefined) throw InvalidArgumentException(HERE) << "Error: the objective cannot be evaluated anywhere on the interval [" << lowerAbscissa << ", " << upperAbscissa << "]";
  if (isMidpointDefined)
  {
    result_.setOptimalPoint(Point(1, optimalAbscissa));
    result_.setOptimalValue(Point(1, optimalValue));
  }
  const Scalar finalWidth = upperAbscissa - lowerAbscissa;
  result_.setIterationNumber(iterationNumber);
  result_.setCallsNumber(evaluationNumber);
  result_.setAbsoluteError(finalWidth);
  result_.setRelativeError(finalWidth / initialWidth);
  result_.setResidualError(-1.0);
  result_.setConstraintError(0.0);

  // check for timeout
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const Scalar timeDuration = std::chrono::duration<Scalar>(t1 - t0).count();
  result_.setTimeDuration(timeDuration);
  if ((getMaximumTimeDuration() > 0.0) && (timeDuration > getMaximumTimeDuration()))
  {
    result_.setStatus(OptimizationResult::TIMEOUT);
    result_.setStatusMessage(OSS() << "GoldenSectionSearch optimization timeout after " << timeDuration << "s");
  }
  else if (interrupted)
  {
    result_.setStatus(OptimizationResult::INTERRUPTION);
    result_.setStatusMessage("GoldenSectionSearch was stopped by user");
  }
  else if (result_.getStatus() == OptimizationResult::SUCCESS)
  {
    OSS message;
    message << "GoldenSectionSearch stopped with an interval of width " << finalWidth << " after " << iterationNumber << " iterations";
    if (resolutionReached) message << ", the objective values of the two inner abscissas being equal at the floating point resolution";
    result_.setStatusMessage(message);
  }

  if (failedEvaluationNumber > 0)
  {
    OSS message;
    message << result_.getStatusMessage() << ", " << failedEvaluationNumber << " evaluations failed";
    result_.setStatusMessage(message);
  }
  if ((result_.getStatus() != OptimizationResult::SUCCESS) && (result_.getStatus() != OptimizationResult::INTERRUPTION))
  {
    if (getCheckStatus())
      throw InternalException(HERE) << "Solving problem by GoldenSectionSearch method failed (" << result_.getStatusMessage() << ")";
    else
      LOGWARN(OSS() << "GoldenSectionSearch algorithm failed. The error message is " << result_.getStatusMessage());
  }
  if (failedEvaluationNumber > 0)
    LOGWARN(OSS() << "GoldenSectionSearch found " << failedEvaluationNumber << " abscissas where the objective cannot be evaluated");
}

/* String converter */
String GoldenSectionSearch::__repr__() const
{
  OSS oss;
  oss << "class=" << GoldenSectionSearch::GetClassName()
      << " " << OptimizationAlgorithmImplementation::__repr__();
  return oss;
}

END_NAMESPACE_OPENTURNS
