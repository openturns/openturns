//                                               -*- C++ -*-
/**
 *  @brief Shared bisection solver for quantile root-finding algorithms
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

#include "openturns/QuantileRootSolver.hxx"
#include "openturns/Exception.hxx"
#include "openturns/OSS.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* Default constructor */
QuantileRootSolver::QuantileRootSolver()
{
  // Nothing to do
}

/* Constructor with parameters */
QuantileRootSolver::QuantileRootSolver(const Scalar tolerance,
                                       const UnsignedInteger maximumIteration)
{
  setTolerance(tolerance);
  setMaximumIteration(maximumIteration);
}

/* Tolerance accessor */
void QuantileRootSolver::setTolerance(const Scalar tolerance)
{
  if (!(tolerance > 0.0) || !std::isfinite(tolerance))
    throw InvalidArgumentException(HERE)
        << "The root-finding tolerance must be finite and positive, but tolerance = "
        << tolerance;
  tolerance_ = tolerance;
}

Scalar QuantileRootSolver::getTolerance() const
{
  return tolerance_;
}

/* Maximum iteration accessor */
void QuantileRootSolver::setMaximumIteration(const UnsignedInteger maximumIteration)
{
  if (maximumIteration == 0)
    throw InvalidArgumentException(HERE)
        << "The maximum iteration count must be positive";
  maximumIteration_ = maximumIteration;
}

UnsignedInteger QuantileRootSolver::getMaximumIteration() const
{
  return maximumIteration_;
}

/* Bracket h(t)=0 by geometric expansion around a start value */
void QuantileRootSolver::bracket(const FunctionType & function,
                                 const Scalar start,
                                 Scalar & lowerBound,
                                 Scalar & upperBound,
                                 Scalar & lowerValue,
                                 Scalar & upperValue,
                                 const Scalar initialStep,
                                 const UnsignedInteger maximumExpansion) const
{
  if (!function)
    throw InvalidArgumentException(HERE) << "The root-finding objective is not set";
  if (!std::isfinite(start))
    throw NotDefinedException(HERE)
        << "The root-finding start value must be finite, but start = " << start;

  Scalar step = (std::isfinite(initialStep) && (initialStep > 0.0)) ? initialStep : 1.0;
  const Scalar maxFinite = std::numeric_limits<Scalar>::max();
  const Scalar startValue = function(start);
  if (!std::isfinite(startValue))
    throw NotDefinedException(HERE)
        << "The root-finding objective is not finite at the start value " << start;

  // h is decreasing.  Keep the first crossing convention h(t) <= 0:
  // the bracket is valid with h > 0 on the lower side and h <= 0 on the
  // upper side, so equality belongs to the upper side.  Clip every
  // expansion to the largest finite scalar so the objective is never
  // invoked at infinity and never twice at the same endpoint.
  if (startValue > 0.0)
  {
    lowerBound = start;
    lowerValue = startValue;
    if (start >= maxFinite)
      throw NotDefinedException(HERE)
          << "Unable to bracket the quantile root above the start value " << start
          << " after " << maximumExpansion << " bracket expansions";
    Scalar upper = start;
    Scalar value = startValue;
    UnsignedInteger expansion = 0;
    while (true)
    {
      if (upper >= maxFinite)
        break;
      const Scalar candidate = (step > maxFinite - upper) ? maxFinite : upper + step;
      if (candidate == upper)
      {
        // The addition rounded back to the current endpoint: double the
        // step within the expansion budget instead of evaluating the
        // unchanged endpoint or giving up immediately.
        if (expansion >= maximumExpansion)
          break;
        step = (step > 0.5 * maxFinite) ? maxFinite : 2.0 * step;
        ++expansion;
        continue;
      }
      upper = candidate;
      value = function(upper);
      if (!(std::isfinite(value) && (value > 0.0)))
        break;
      if (expansion >= maximumExpansion)
        break;
      step = (step > 0.5 * maxFinite) ? maxFinite : 2.0 * step;
      ++expansion;
    }
    if ((upper == start) || !std::isfinite(upper) || !std::isfinite(value) || (value > 0.0))
      throw NotDefinedException(HERE)
          << "Unable to bracket the quantile root above the start value " << start
          << " after " << maximumExpansion << " bracket expansions";
    upperBound = upper;
    upperValue = value;
  }
  else
  {
    upperBound = start;
    upperValue = startValue;
    if (start <= -maxFinite)
      throw NotDefinedException(HERE)
          << "Unable to bracket the quantile root below the start value " << start
          << " after " << maximumExpansion << " bracket expansions";
    Scalar lower = start;
    Scalar value = startValue;
    UnsignedInteger expansion = 0;
    while (true)
    {
      if (lower <= -maxFinite)
        break;
      const Scalar candidate = ((lower < 0.0) && (step > maxFinite + lower))
                                   ? -maxFinite
                                   : lower - step;
      if (candidate == lower)
      {
        if (expansion >= maximumExpansion)
          break;
        step = (step > 0.5 * maxFinite) ? maxFinite : 2.0 * step;
        ++expansion;
        continue;
      }
      lower = candidate;
      value = function(lower);
      if (!(std::isfinite(value) && (value <= 0.0)))
        break;
      if (expansion >= maximumExpansion)
        break;
      step = (step > 0.5 * maxFinite) ? maxFinite : 2.0 * step;
      ++expansion;
    }
    if ((lower == start) || !std::isfinite(lower) || !std::isfinite(value) || (value <= 0.0))
      throw NotDefinedException(HERE)
          << "Unable to bracket the quantile root below the start value " << start
          << " after " << maximumExpansion << " bracket expansions";
    lowerBound = lower;
    lowerValue = value;
  }
}

/* Bisect a bracket where the function is positive at the lower bound
   and non-positive at the upper bound */
Scalar QuantileRootSolver::solveBisection(const FunctionType & function,
                                          Scalar lowerBound,
                                          Scalar upperBound,
                                          Scalar lowerValue,
                                          Scalar upperValue,
                                          Scalar & residual,
                                          Interval & bracket,
                                          UnsignedInteger & iterationCount,
                                          Bool & converged) const
{
  if (!function)
    throw InvalidArgumentException(HERE) << "The root-finding objective is not set";
  if (!(lowerBound <= upperBound))
    throw InvalidArgumentException(HERE)
        << "The root-finding bracket is not ordered: lower = " << lowerBound
        << ", upper = " << upperBound;
  if (!(lowerValue > 0.0))
    throw NotDefinedException(HERE)
        << "The root-finding objective must be positive at the lower bound, but h("
        << lowerBound << ") = " << lowerValue;
  if (!(upperValue <= 0.0))
    throw NotDefinedException(HERE)
        << "The root-finding objective must be non-positive at the upper bound, but h("
        << upperBound << ") = " << upperValue;

  iterationCount = 0;
  converged = false;
  const Scalar initialWidth = upperBound - lowerBound;
  Scalar lastEvaluatedMidpoint = 0.0;
  Scalar lastEvaluatedValue = 0.0;
  Bool hasLastEvaluatedValue = false;
  while (iterationCount < maximumIteration_)
  {
    // The relative width is compared after normalization by its scale so
    // neither the width nor the tolerance product can overflow.  The
    // midpoint equality also checks the floating-point resolution.
    if (isBracketResolved(lowerBound, upperBound, tolerance_, initialWidth))
    {
      converged = true;
      break;
    }
    const Scalar midpoint = QuantileRootSolver::midpoint(lowerBound, upperBound);
    const Scalar midpointValue = function(midpoint);
    lastEvaluatedMidpoint = midpoint;
    lastEvaluatedValue = midpointValue;
    hasLastEvaluatedValue = true;
    ++iterationCount;
    if (!std::isfinite(midpointValue))
      throw NotDefinedException(HERE)
          << "The root-finding objective is not finite at " << midpoint;
    if (midpointValue > 0.0)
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
  // The loop exits as soon as the iteration budget is exhausted, which
  // may happen on the midpoint update that first makes the bracket meet
  // the tolerance.  Recheck the final width before reporting convergence.
  if (!converged && isBracketResolved(lowerBound, upperBound, tolerance_, initialWidth))
    converged = true;
  const Scalar estimate = QuantileRootSolver::midpoint(lowerBound, upperBound);
  // Evaluate the residual at the returned estimate.  It is an extra
  // evaluation but it detects discontinuous probability surfaces, for
  // which the bracket converges to a jump instead of a root.  It is not
  // a bisection iteration.  Reuse the cached value only when the cached
  // midpoint is exactly the returned estimate.
  const Scalar residualValue =
      (hasLastEvaluatedValue && (lastEvaluatedMidpoint == estimate))
      ? lastEvaluatedValue
      : function(estimate);
  if (!std::isfinite(residualValue))
    throw NotDefinedException(HERE)
        << "The root-finding objective is not finite at the returned estimate " << estimate;
  residual = residualValue;
  bracket = Interval(lowerBound, upperBound);
  return estimate;
}

/* Overflow-safe midpoint of a finite bracket */
Scalar QuantileRootSolver::midpoint(const Scalar lowerBound, const Scalar upperBound)
{
  return 0.5 * lowerBound + 0.5 * upperBound;
}

/* Whether a finite bracket meets the relative tolerance or the
   floating-point resolution of its endpoints */
Bool QuantileRootSolver::isBracketResolved(const Scalar lowerBound,
                                           const Scalar upperBound,
                                           const Scalar tolerance)
{
  return isBracketResolved(lowerBound, upperBound, tolerance, upperBound - lowerBound);
}

Bool QuantileRootSolver::isBracketResolved(const Scalar lowerBound,
                                           const Scalar upperBound,
                                           const Scalar tolerance,
                                           const Scalar initialWidth)
{
  // Measure the width against the larger endpoint for order-one and large
  // outputs, and against the initial bracket width for small outputs so the
  // relative tolerance does not become an absolute one.
  const Scalar scale = std::max(std::max(std::abs(lowerBound), std::abs(upperBound)),
                                std::min(1.0, initialWidth));
  if (scale <= 0.0)
    return true;
  if (upperBound / scale - lowerBound / scale <= tolerance)
    return true;
  const Scalar midpoint = QuantileRootSolver::midpoint(lowerBound, upperBound);
  return (midpoint == lowerBound) || (midpoint == upperBound);
}

/* String converter */
String QuantileRootSolver::__repr__() const
{
  OSS oss;
  oss << "class=QuantileRootSolver"
      << " tolerance=" << tolerance_
      << " maximumIteration=" << maximumIteration_;
  return oss;
}

END_NAMESPACE_OPENTURNS
