//                                               -*- C++ -*-
/**
 *  @brief OptimizationResult stores the result of a OptimizationAlgorithmImplementation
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
#include "openturns/OptimizationResult.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Curve.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Compact.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(OptimizationResult)

static const Factory<OptimizationResult> Factory_OptimizationResult;

/* Default constructor */
OptimizationResult::OptimizationResult()
  : PersistentObject()
{

}

/* Default constructor */
OptimizationResult::OptimizationResult(const OptimizationProblem & problem)
  : PersistentObject()
  , inputHistory_(0, problem.getObjective().getInputDimension())
  , outputHistory_(0, problem.getObjective().getOutputDimension())
  , problem_(problem)
{

}

/* Virtual constructor */
OptimizationResult * OptimizationResult::clone() const
{
  return new OptimizationResult(*this);
}

/* Optimal point accessor */
Point OptimizationResult::getOptimalPoint() const
{
  if (getProblem().getObjective().getOutputDimension() > 1)
    throw InvalidArgumentException(HERE) << "No optimal point available for multi-objective";
  return optimalPoint_;
}

void OptimizationResult::setOptimalPoint(const Point & optimalPoint)
{
  optimalPoint_ = optimalPoint;
}

/* Optimal value accessor */
Point OptimizationResult::getOptimalValue() const
{
  if (getProblem().getObjective().getOutputDimension() > 1)
    throw InvalidArgumentException(HERE) << "No optimal value available for multi-objective";
  return optimalValue_;
}

void OptimizationResult::setOptimalValue(const Point & optimalValue)
{
  optimalValue_ = optimalValue;
}

/* Final points accessor */
Sample OptimizationResult::getFinalPoints() const
{
  if (!finalPoints_.getSize())
    return Sample(1, optimalPoint_);
  return finalPoints_;
}

void OptimizationResult::setFinalPoints(const Sample & finalPoints)
{
  finalPoints_ = finalPoints;
}

/* Final values accessor */
Sample OptimizationResult::getFinalValues() const
{
  if (!finalValues_.getSize())
    return Sample(1, optimalValue_);
  return finalValues_;
}

void OptimizationResult::setFinalValues(const Sample & finalValues)
{
  finalValues_ = finalValues;
}

/* Evaluation calls accessor */
UnsignedInteger OptimizationResult::getCallsNumber() const
{
  return callsNumber_;
}

void OptimizationResult::setCallsNumber(const UnsignedInteger callsNumber)
{
  callsNumber_ = callsNumber;
}

/* Gradient calls accessor */
UnsignedInteger OptimizationResult::getGradientCallsNumber() const
{
  return gradientCallsNumber_;
}

void OptimizationResult::setGradientCallsNumber(const UnsignedInteger gradientCallsNumber)
{
  gradientCallsNumber_ = gradientCallsNumber;
}

/* Hessian calls accessor */
UnsignedInteger OptimizationResult::getHessianCallsNumber() const
{
  return hessianCallsNumber_;
}

void OptimizationResult::setHessianCallsNumber(const UnsignedInteger hessianCallsNumber)
{
  hessianCallsNumber_ = hessianCallsNumber;
}

/* Iteration number accessor */
UnsignedInteger OptimizationResult::getIterationNumber() const
{
  return iterationNumber_;
}

void OptimizationResult::setIterationNumber(const UnsignedInteger iterationNumber)
{
  iterationNumber_ = iterationNumber;
}

/* Absolute error accessor */
Scalar OptimizationResult::getAbsoluteError() const
{
  return absoluteError_;
}

Sample OptimizationResult::getAbsoluteErrorHistory() const
{
  LOGWARN("OptimizationResult::getAbsoluteErrorHistory is deprecated, use getInputSample/getOutputSample");
  return absoluteErrorHistory_;
}

/* Absolute error accessor */
void OptimizationResult::setAbsoluteError(const Scalar absoluteError)
{
  absoluteError_ = absoluteError;
}

/* Relative error accessor */
Scalar OptimizationResult::getRelativeError() const
{
  return relativeError_;
}

Sample OptimizationResult::getRelativeErrorHistory() const
{
  LOGWARN("OptimizationResult::getRelativeErrorHistory is deprecated, use getInputSample/getOutputSample");
  return relativeErrorHistory_;
}

/* Relative error accessor */
void OptimizationResult::setRelativeError(const Scalar relativeError)
{
  relativeError_ = relativeError;
}

/* Residual error accessor */
Scalar OptimizationResult::getResidualError() const
{
  return residualError_;
}

Sample OptimizationResult::getResidualErrorHistory() const
{
  LOGWARN("OptimizationResult::getResidualErrorHistory is deprecated, use getInputSample/getOutputSample");
  return residualErrorHistory_;
}

/* Residual error accessor */
void OptimizationResult::setResidualError(const Scalar residualError)
{
  residualError_ = residualError;
}

/* Constraint error accessor */
Scalar OptimizationResult::getConstraintError() const
{
  return constraintError_;
}

Sample OptimizationResult::getConstraintErrorHistory() const
{
  LOGWARN("OptimizationResult::getConstraintErrorHistory is deprecated, use getInputSample/getOutputSample");
  return constraintErrorHistory_;
}

/* Constraint error accessor */
void OptimizationResult::setConstraintError(const Scalar constraintError)
{
  constraintError_ = constraintError;
}

Sample OptimizationResult::getInputSample() const
{
  return inputHistory_;
}

Sample OptimizationResult::getOutputSample() const
{
  return outputHistory_;
}

void OptimizationResult::setProblem(const OptimizationProblem & problem)
{
  problem_ = problem;
}

OptimizationProblem OptimizationResult::getProblem() const
{
  return problem_;
}

/* String converter */
String OptimizationResult::__repr__() const
{
  OSS oss;
  oss << "class=" << OptimizationResult::GetClassName()
      << " status=" << status_
      << " statusMessage=" << statusMessage_
      << " optimal point=" << optimalPoint_
      << " optimal value=" << optimalValue_
      << " callsNumber=" << callsNumber_
      << " gradientCallsNumber=" << gradientCallsNumber_
      << " hessianCallsNumber=" << hessianCallsNumber_
      << " iterationNumber=" << iterationNumber_
      << " absoluteError=" << getAbsoluteError()
      << " relativeError=" << getRelativeError()
      << " residualError=" << getResidualError()
      << " constraintError=" << getConstraintError()
      << " problem=" << problem_;
  return oss;
}

/* Method save() stores the object through the StorageManager */
void OptimizationResult::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute( "optimalPoint_", optimalPoint_ );
  adv.saveAttribute( "optimalValue_", optimalValue_ );
  adv.saveAttribute( "callsNumber_", callsNumber_ );
  adv.saveAttribute( "gradientCallsNumber_", gradientCallsNumber_ );
  adv.saveAttribute( "hessianCallsNumber_", hessianCallsNumber_ );
  adv.saveAttribute( "iterationNumber_", iterationNumber_ );
  adv.saveAttribute( "absoluteError_", absoluteError_ );
  adv.saveAttribute( "relativeError_", relativeError_ );
  adv.saveAttribute( "residualError_", residualError_ );
  adv.saveAttribute( "constraintError_", constraintError_ );

  adv.saveAttribute( "absoluteErrorHistory_S", absoluteErrorHistory_ );
  adv.saveAttribute( "relativeErrorHistory_S", relativeErrorHistory_ );
  adv.saveAttribute( "residualErrorHistory_S", residualErrorHistory_ );
  adv.saveAttribute( "constraintErrorHistory_S", constraintErrorHistory_ );

  adv.saveAttribute( "inputHistory_S", inputHistory_ );
  adv.saveAttribute( "outputHistory_S", outputHistory_ );

  adv.saveAttribute( "problem_", problem_ );
  adv.saveAttribute( "finalPoints_", finalPoints_ );
  adv.saveAttribute( "finalValues_", finalValues_ );
  adv.saveAttribute( "paretoFrontsIndices_", paretoFrontsIndices_ );
  adv.saveAttribute( "statusMessage_", statusMessage_ );
  adv.saveAttribute( "status_", status_ );
  adv.saveAttribute( "time_", time_ );
}

/* Method load() reloads the object from the StorageManager */
void OptimizationResult::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute( "optimalPoint_", optimalPoint_ );
  adv.loadAttribute( "optimalValue_", optimalValue_ );
  if (adv.hasAttribute("callsNumber_"))
    adv.loadAttribute( "callsNumber_", callsNumber_ );
  else
    adv.loadAttribute( "evaluationNumber_", callsNumber_ );
  if (adv.hasAttribute("gradientCallsNumber_"))
    adv.loadAttribute( "gradientCallsNumber_", gradientCallsNumber_ );
  if (adv.hasAttribute("hessianCallsNumber_"))
    adv.loadAttribute( "hessianCallsNumber_", hessianCallsNumber_ );
  adv.loadAttribute( "iterationNumber_", iterationNumber_ );
  adv.loadAttribute( "absoluteError_", absoluteError_ );
  adv.loadAttribute( "relativeError_", relativeError_ );
  adv.loadAttribute( "residualError_", residualError_ );
  adv.loadAttribute( "constraintError_", constraintError_ );

  if (adv.hasAttribute("inputHistory_S")) // Sample instead of Compact in 1.23
  {
    adv.loadAttribute( "absoluteErrorHistory_S", absoluteErrorHistory_ );
    adv.loadAttribute( "relativeErrorHistory_S", relativeErrorHistory_ );
    adv.loadAttribute( "residualErrorHistory_S", residualErrorHistory_ );
    adv.loadAttribute( "constraintErrorHistory_S", constraintErrorHistory_ );

    adv.loadAttribute( "inputHistory_S", inputHistory_ );
    adv.loadAttribute( "outputHistory_S", outputHistory_ );
  }
  else
  {
    Compact inputHistory;
    Compact outputHistory;
    Compact absoluteErrorHistory;
    Compact relativeErrorHistory;
    Compact residualErrorHistory;
    Compact constraintErrorHistory;
    adv.loadAttribute( "absoluteErrorHistory_", absoluteErrorHistory );
    adv.loadAttribute( "relativeErrorHistory_", relativeErrorHistory );
    adv.loadAttribute( "residualErrorHistory_", residualErrorHistory );
    adv.loadAttribute( "constraintErrorHistory_", constraintErrorHistory );
    adv.loadAttribute( "inputHistory_", inputHistory );
    adv.loadAttribute( "outputHistory_", outputHistory );
    inputHistory_ = inputHistory.getSample();
    outputHistory_ = outputHistory.getSample();
    absoluteErrorHistory_ = absoluteErrorHistory.getSample();
    relativeErrorHistory_ = relativeErrorHistory.getSample();
    residualErrorHistory_ = residualErrorHistory.getSample();
    constraintErrorHistory_ = constraintErrorHistory.getSample();
  }

  adv.loadAttribute( "problem_", problem_ );
  if (adv.hasAttribute("finalPoints_"))
  {
    adv.loadAttribute( "finalPoints_", finalPoints_ );
    adv.loadAttribute( "finalValues_", finalValues_ );
    adv.loadAttribute( "paretoFrontsIndices_", paretoFrontsIndices_ );
  }
  if (adv.hasAttribute("status_"))
  {
    adv.loadAttribute("statusMessage_", statusMessage_);
    adv.loadAttribute("status_", status_);
    adv.loadAttribute("time_", time_);
  }
}

/* Incremental history storage */
void OptimizationResult::store(const Point & x,
                               const Point & y,
                               const Scalar absoluteError,
                               const Scalar relativeError,
                               const Scalar residualError,
                               const Scalar constraintError,
                               const Scalar maximumConstraintError)
{
  // append values (and check dimensions)
  inputHistory_.add(x);
  outputHistory_.add(y);

  absoluteErrorHistory_.add(Point(1, absoluteError));
  relativeErrorHistory_.add(Point(1, relativeError));
  residualErrorHistory_.add(Point(1, residualError));
  constraintErrorHistory_.add(Point(1, constraintError));

  if (getProblem().getObjective().getOutputDimension() <= 1)
  {
    Bool isNormal = true;
    for (UnsignedInteger j = 0; j < x.getDimension(); ++ j)
      if (!std::isfinite(x[j]))
        isNormal = false;
    for (UnsignedInteger j = 0; j < y.getDimension(); ++ j)
      if (std::isnan(y[j]))
        isNormal = false;

    const Bool objectiveImproved = (!getOptimalValue().getDimension())
                                   || ((getProblem().isMinimization() && y[0] < getOptimalValue()[0]) || (!getProblem().isMinimization() && y[0] > getOptimalValue()[0]));

    const Bool insideBounds = (!getProblem().hasBounds()) || (getProblem().hasBounds() && getProblem().getBounds().contains(x));

    if (isNormal && objectiveImproved && insideBounds && (constraintError <= maximumConstraintError))
    {
      // update values
      absoluteError_ = absoluteError;
      relativeError_ = relativeError;
      residualError_ = residualError;
      constraintError_ = constraintError;

      setOptimalPoint(x);
      setOptimalValue(y);
    }
  }
}

Graph OptimizationResult::drawErrorHistory() const
{
  LOGWARN("OptimizationResult::drawErrorHistory is deprecated, use drawOptimalValueHistory");
  if (getProblem().getObjective().getOutputDimension() > 1)
    throw NotYetImplementedException(HERE) << "drawErrorHistory is not available for multi-objective";
  Graph result("Error history", iterationNumber_ > 0 ? "Iteration number" : "Evaluation number", "Error value");
  result.setLegendPosition("topright");
  result.setLogScale(GraphImplementation::LOGY);
  result.setGrid(true);
  result.setGridColor("black");
  // create a sample with the iteration number to be plotted as x data
  const UnsignedInteger size = absoluteErrorHistory_.getSize();
  {
    Sample data(absoluteErrorHistory_);
    for (UnsignedInteger i = 0; i < size; ++i) if (data(i, 0) <= 0.0) data(i, 0) = SpecFunc::ScalarEpsilon;
    Curve absoluteErrorCurve(data, "absolute error");
    absoluteErrorCurve.setLegend("absolute error");
    result.add( absoluteErrorCurve );
  }
  // Relative error
  {
    Sample data(relativeErrorHistory_);
    for (UnsignedInteger i = 0; i < size; ++i) if (data(i, 0) <= 0.0) data(i, 0) = SpecFunc::ScalarEpsilon;
    Curve relativeErrorCurve(data, "relative error");
    relativeErrorCurve.setLegend("relative error");
    result.add( relativeErrorCurve );
  }
  // Residual error
  {
    Sample data(residualErrorHistory_);
    for (UnsignedInteger i = 0; i < size; ++i) if (data(i, 0) <= 0.0) data(i, 0) = SpecFunc::ScalarEpsilon;
    Curve residualErrorCurve(data, "residual error");
    residualErrorCurve.setLegend("residual error");
    result.add( residualErrorCurve );
  }
  // Constraint error
  {
    Sample data(constraintErrorHistory_);
    for (UnsignedInteger i = 0; i < size; ++i) if (data(i, 0) <= 0.0) data(i, 0) = SpecFunc::ScalarEpsilon;
    Curve constraintErrorCurve(data, "constraint error");
    constraintErrorCurve.setLegend("constraint error");
    result.add(constraintErrorCurve);
  }
  result.setYMargin(0.0);// tighten the Y axis
  return result;
}

/* Draw optimal value graph */
Graph OptimizationResult::drawOptimalValueHistory() const
{
  if (getProblem().getObjective().getOutputDimension() > 1)
    throw NotYetImplementedException(HERE) << "drawOptimalValueHistory is not available for multi-objective";
  if (!getOptimalPoint().getDimension())
    throw InvalidDimensionException(HERE) << "drawOptimalValueHistory cannot be called without feasible point";
  Graph result("Optimal value history", iterationNumber_ > 0 ? "Iteration number" : "Evaluation number", "Optimal value");
  result.setLegendPosition("topright");
  result.setGrid(true);
  result.setGridColor("black");
  const Sample dataX(getInputSample());
  Sample dataY(getOutputSample().getMarginal(0));
  const UnsignedInteger size = dataY.getSize();
  Scalar bestY = getProblem().isMinimization() ? SpecFunc::Infinity : -SpecFunc::Infinity;
  UnsignedInteger firstFeasibleIndex = size;
  const Scalar maximumConstraintError = ResourceMap::GetAsScalar("OptimizationAlgorithm-DefaultMaximumConstraintError");
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    const Scalar y = dataY(i, 0);
    const Point x(dataX[i]);
    const Bool insideBounds = (!getProblem().hasBounds()) || (getProblem().hasBounds() && getProblem().getBounds().contains(x));
    const Bool objectiveImproved = ((getProblem().isMinimization() && y < bestY) || (!getProblem().isMinimization() && y > bestY));
    if (!std::isnan(y) && insideBounds && objectiveImproved && (constraintErrorHistory_(i, 0) < maximumConstraintError))
    {
      bestY = y;
      // store first feasible index
      if (firstFeasibleIndex >= size)
        firstFeasibleIndex = i;
    }
    else
      dataY(i, 0) = bestY;
  }

  // iteration index and optimal value
  Sample data(size, 1);
  for (UnsignedInteger i = 0; i < size; ++ i)
    data(i, 0) = i;
  data.stack(dataY);

  // ignore values before first feasible point
  data = data.split(firstFeasibleIndex);

  Curve optimalValueCurve(data, "optimal value");
  optimalValueCurve.setLegend("optimal value");
  result.add(optimalValueCurve);
  result.setIntegerXTick(true);
  return result;
}

/* Computes the Lagrange multipliers associated with the constraints as a post-processing of the optimal point. */
/* L(x, l_eq, l_lower_bound, l_upper_bound, l_ineq) = J(x) + l_eq * C_eq(x) + l_lower_bound * (x-lb)^+ + l_upper_bound * (ub-x)^+ + l_ineq * C_ineq^+(x)
   d/dx(L = d/dx(J) + l_eq * d/dx(C_eq) + l_lower_bound * d/dx(x-lb)^+ + l_upper_bound * d/dx(ub - x)^+ + l_ineq * d/dx(C_ineq^+)

   The Lagrange multipliers are stored as [l_eq, l_lower_bounds, l_upper_bounds, l_ineq], where:
   * l_eq is of dimension 0 if no equality constraint, else of dimension the number of scalar equality constraints
   * l_lower_bounds and l_upper_bounds are of dimension 0 if no bound constraint, else of dimension dim(x) for both of them
   * l_ineq is of dimension 0 if no inequality constraint, else of dimension the number of scalar inequality constraints

   so if there is no constraint of any kind, the Lagrange multipliers are of dimension 0.
 */
Point OptimizationResult::computeLagrangeMultipliers(const Point & x) const
{
  if (getProblem().getObjective().getOutputDimension() > 1)
    throw NotYetImplementedException(HERE) << "computeLagrangeMultipliers is not available for multi-objective";
  const Scalar maximumConstraintError = ResourceMap::GetAsScalar("OptimizationAlgorithm-DefaultMaximumConstraintError");
  const UnsignedInteger equalityDimension = problem_.getEqualityConstraint().getOutputDimension();
  const UnsignedInteger inequalityDimension = problem_.getInequalityConstraint().getOutputDimension();
  const UnsignedInteger boundDimension = problem_.getBounds().getDimension();
  // If no constraint
  if (equalityDimension + inequalityDimension + boundDimension == 0) return Point(0);
  // Here we have to compute the Lagrange multipliers as the solution of a linear problem with rhs=[d/dx(C_eq) | d/dx(x-lb)^+ | d/dx(ub - x)^+ | d/dx(C_ineq^+)] and lhs=-d/dx(J)
  const UnsignedInteger inputDimension = x.getDimension();
  // Get the lhs as a Point
  const Matrix objectiveGradient(problem_.getObjective().gradient(x));
  const Point lhs(Point(objectiveGradient.getImplementation()->begin(), objectiveGradient.getImplementation()->end()) * (-1.0));
  // In order to ease the construction of the rhs matrix, we use its internal storage representation as a Point in column-major storage.
  Point rhs(0);
  // First, the equality constraints. Each scalar equality constraint gives a column in the rhs
  if (equalityDimension > 0)
    {
      const Matrix eq_gradient(problem_.getEqualityConstraint().gradient(x));
      const MatrixImplementation & eq_impl(*eq_gradient.getImplementation());
      rhs.add(Point(eq_impl.begin(), eq_impl.end()));
    }
  // Second, the bounds
  if (boundDimension > 0)
  {
    // First the lower bounds
    const Point lowerBounds(problem_.getBounds().getLowerBound());
    for (UnsignedInteger i = 0; i < boundDimension; ++i)
    {
      Point boundGradient(inputDimension);
      // Check if the current lower bound is active up to the tolerance
      if (std::abs(x[i] - lowerBounds[i]) <= maximumConstraintError)
        boundGradient[i] = 1.0;
      rhs.add(boundGradient);
    } // Lower bounds
    // Second the upper bounds
    const Point upperBounds(problem_.getBounds().getUpperBound());
    for (UnsignedInteger i = 0; i < boundDimension; ++i)
    {
      Point boundGradient(inputDimension);
      // Check if the current lower bound is active up to the tolerance
      if (std::abs(upperBounds[i] - x[i]) <= maximumConstraintError)
        boundGradient[i] = -1.0;
      rhs.add(boundGradient);
    } // Upper bounds
  } // boundDimension > 0
  // Third, the inequality constraints
  if (inequalityDimension > 0)
  {
    Point inequality(problem_.getInequalityConstraint()(x));
    Matrix gradientInequality(problem_.getInequalityConstraint().gradient(x));
    for (UnsignedInteger i = 0; i < inequalityDimension; ++i)
    {
      // Check if the current inequality constraint is active up to the tolerance
      if (std::abs(inequality[i]) <= maximumConstraintError)
        {
          const MatrixImplementation & col_impl(*gradientInequality.getColumn(i).getImplementation());
          rhs.add(Point(col_impl.begin(), col_impl.end()));
        }
      else
        rhs.add(Point(inputDimension));
    }
  } // Inequality constraints
  return Matrix(inputDimension, rhs.getDimension() / inputDimension, rhs).solveLinearSystemInPlace(lhs);
}


Point OptimizationResult::computeLagrangeMultipliers() const
{
  return computeLagrangeMultipliers(getOptimalPoint());
}

/* Pareto fronts accessor */
void OptimizationResult::setParetoFrontsIndices(const IndicesCollection & indices)
{
  paretoFrontsIndices_ = indices;
}

IndicesCollection OptimizationResult::getParetoFrontsIndices() const
{
  if (getProblem().getObjective().getOutputDimension() <= 1)
    throw InvalidArgumentException(HERE) << "No pareto fronts available for mono-objective";
  return paretoFrontsIndices_;
}

/* Status message accessor */
void OptimizationResult::setStatusMessage(const String & statusMessage)
{
  statusMessage_ = statusMessage;
}

String OptimizationResult::getStatusMessage() const
{
  return statusMessage_;
}

void OptimizationResult::setStatus(const UnsignedInteger status)
{
  status_ = status;
}

UnsignedInteger OptimizationResult::getStatus() const
{
  return status_;
}

/* Elapsed time accessor */
void OptimizationResult::setTimeDuration(const Scalar time)
{
  time_ = time;
}

Scalar OptimizationResult::getTimeDuration() const
{
  return time_;
}

END_NAMESPACE_OPENTURNS

