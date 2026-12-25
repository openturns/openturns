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
  // The time duration is measured from before the first evaluation, so that
  // the evaluations themselves are accounted for: no evaluation is started
  // once the deadline is expired, and the result keeps the best abscissa
  // evaluated so far. An evaluation already in progress cannot be preempted.
  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  const auto isDeadlineReached = [&]() -> Bool
  {
    if (!(getMaximumTimeDuration() > 0.0)) return false;
    const Scalar elapsed = std::chrono::duration<Scalar>(std::chrono::steady_clock::now() - t0).count();
    return elapsed > getMaximumTimeDuration();
  };
  Bool deadlineReached = false;
  Bool budgetReached = false;
  Scalar lowerInnerAbscissa = upperAbscissa - reductionFactor * initialWidth;
  Scalar upperInnerAbscissa = lowerAbscissa + reductionFactor * initialWidth;
  Scalar lowerInnerValue = SpecFunc::Infinity;
  Scalar upperInnerValue = SpecFunc::Infinity;
  // The maximum calls number bounds the whole run, the initial evaluations
  // included: no evaluation is started once the budget is spent.
  if (isDeadlineReached()) deadlineReached = true;
  else if (evaluationNumber >= getMaximumCallsNumber()) budgetReached = true;
  else
  {
    lowerInnerValue = evaluateObjective(lowerInnerAbscissa);
    if (isDeadlineReached()) deadlineReached = true;
    else if (evaluationNumber >= getMaximumCallsNumber()) budgetReached = true;
    else upperInnerValue = evaluateObjective(upperInnerAbscissa);
  }
  if (!deadlineReached && (evaluationNumber >= getMaximumCallsNumber())) budgetReached = true;
  if (budgetReached && !deadlineReached)
  {
    result_.setStatus(OptimizationResult::MAXIMUMCALLS);
    result_.setStatusMessage(OSS() << "GoldenSectionSearch reached the maximum calls number after " << evaluationNumber << " evaluations");
  }

  UnsignedInteger iterationNumber = 0;
  Bool converged = (initialWidth <= tolerance);
  Bool interrupted = false;
  Bool resolutionReached = false;
  while (!converged && !deadlineReached)
  {
    if (isDeadlineReached())
    {
      deadlineReached = true;
      break;
    }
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
    if (isDeadlineReached())
    {
      deadlineReached = true;
      break;
    }
    // The comparison of the two inner values is the only information telling
    // which half of the interval does not contain the extremum. Discarding the
    // other half preserves the extremum when the objective is unimodal on the
    // current interval; on a non-unimodal interval the rule is a heuristic and
    // the retained interval need not contain a global extremum. A value is
    // infinite for an abscissa where the objective cannot be evaluated or is
    // not finite: it always loses against a finite one, so that such an
    // abscissa can never be retained as the optimum. Two failed evaluations
    // carry no information at all, and the interval is then the best that can
    // be obtained from the evaluations which succeeded, if any.
    //
    // Two finite values are compared whatever their difference: a small
    // difference is not a proof that the extremum lies at the midpoint of the
    // interval, and an objective scaled below one, or a pair of values which
    // coincide at their rounding level by accident, would otherwise stop the
    // search far from the extremum. The search therefore always discards one
    // half of the interval, until the width reaches the requested tolerance or
    // can no longer be reduced, which is measured below.
    if (!std::isfinite(lowerInnerValue) && !std::isfinite(upperInnerValue))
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
  // kept instead. No evaluation is started after the deadline, and none beyond
  // the maximum calls number: a search stopped on its budget reports a number
  // of calls equal to this budget, not one more.
  const Scalar optimalAbscissa = 0.5 * (lowerAbscissa + upperAbscissa);
  Scalar optimalValue = 0.0;
  Bool isMidpointDefined = false;
  if (!deadlineReached && isDeadlineReached()) deadlineReached = true;
  if (!deadlineReached && (evaluationNumber < getMaximumCallsNumber()))
  {
    ++evaluationNumber;
    try
    {
      const Scalar midpointValue = objective(Point(1, optimalAbscissa))[0];
      if (std::isfinite(midpointValue))
      {
        optimalValue = midpointValue;
        isMidpointDefined = true;
        inputHistory.add(Point(1, optimalAbscissa));
        outputHistory.add(Point(1, midpointValue));
      }
      else ++failedEvaluationNumber;
    }
    catch (...)
    {
      ++failedEvaluationNumber;
    }
  }
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const Scalar timeDuration = std::chrono::duration<Scalar>(t1 - t0).count();
  const Bool timedOut = (getMaximumTimeDuration() > 0.0) && (timeDuration > getMaximumTimeDuration());
  if (inputHistory.getSize() > 0) setResultFromEvaluationHistory(inputHistory, outputHistory);
  // A deadline expired before any successful evaluation is reported through the
  // status of the result, like a budget stop, rather than as a problem which
  // cannot be evaluated anywhere
  else if (!isMidpointDefined && !deadlineReached && !budgetReached && !timedOut) throw InvalidArgumentException(HERE) << "Error: the objective cannot be evaluated anywhere on the interval [" << lowerAbscissa << ", " << upperAbscissa << "]";
  // A timeout keeps the best finite value from the evaluation history; the
  // midpoint replaces it only when it is better. Ordinary convergence reports
  // the midpoint of the final interval, which brackets the extremum.
  if (isMidpointDefined && (!timedOut || !(result_.getOptimalPoint().getSize() > 0) || (maximize ? optimalValue > result_.getOptimalValue()[0] : optimalValue < result_.getOptimalValue()[0])))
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
  result_.setTimeDuration(timeDuration);
  if (timedOut)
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
    if (resolutionReached) message << ", no finite value could be evaluated at the two inner abscissas";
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
