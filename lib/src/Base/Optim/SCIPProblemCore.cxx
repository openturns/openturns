//                                               -*- C++ -*-
/**
 *  @brief SCIPProblemCore implements the internal bookkeeping of the
 * SCIPProblem adapter.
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
#include "openturns/SCIPProblemCore.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* Constructor with parameters */
SCIPProblemCore::SCIPProblemCore(const OptimizationProblem & problem,
                                 const Point & startingPoint,
                                 const UnsignedInteger maximumCallsNumber,
                                 const Scalar maximumTimeDuration,
                                 const std::chrono::steady_clock::time_point & t0)
  : problem_(problem)
  , startingPoint_(startingPoint)
  , evaluationInputHistory_(0, problem.getDimension())
  , evaluationOutputHistory_(0, 1)
  , maximumCallsNumber_(maximumCallsNumber)
  , maximumTimeDuration_(maximumTimeDuration)
  , t0_(t0)
  , progressCallback_(std::make_pair<OptimizationAlgorithmImplementation::ProgressCallback, void *>(0, 0))
  , stopCallback_(std::make_pair<OptimizationAlgorithmImplementation::StopCallback, void *>(0, 0))
{
  initializeConstraints();
}

/* Problem description */
UnsignedInteger SCIPProblemCore::getDimension() const
{
  return problem_.getDimension();
}

const OptimizationProblem & SCIPProblemCore::getProblem() const
{
  return problem_;
}

const Point & SCIPProblemCore::getStartingPoint() const
{
  return startingPoint_;
}

/* Build the normalized constraint dimensions */
void SCIPProblemCore::initializeConstraints()
{
  if (!problem_.isLinear())
  {
    hasEqualityConstraint_ = problem_.hasEqualityConstraint();
    if (hasEqualityConstraint_)
      equalityDimension_ = problem_.getEqualityConstraint().getOutputDimension();
    hasInequalityConstraint_ = problem_.hasInequalityConstraint();
    if (hasInequalityConstraint_)
      inequalityDimension_ = problem_.getInequalityConstraint().getOutputDimension();
    return;
  }

  // A structured linear problem stores its constraints as L <= A.x <= U: the
  // normalized dimensions follow from the bounds alone, so no coefficient
  // matrix is materialized here.
  const Interval bounds(problem_.getLinearConstraintBounds());
  const UnsignedInteger nbRows(getSparseLinearConstraintCoefficients().getNbRows());
  if (nbRows != bounds.getDimension())
    throw InvalidDimensionException(HERE) << "The linear constraint matrix has "
        << nbRows << " rows but the constraint bounds have dimension "
        << bounds.getDimension();

  // Count the normalized constraints: a row with equal finite bounds is an
  // equality, otherwise each finite bound gives one inequality h(x) >= 0
  UnsignedInteger equalityDimension = 0;
  UnsignedInteger inequalityDimension = 0;
  for (UnsignedInteger i = 0; i < nbRows; ++ i)
  {
    const Bool finiteLower = bounds.getFiniteLowerBound()[i];
    const Bool finiteUpper = bounds.getFiniteUpperBound()[i];
    if (finiteLower && finiteUpper && (bounds.getLowerBound()[i] == bounds.getUpperBound()[i]))
      ++ equalityDimension;
    else
    {
      if (finiteLower)
        ++ inequalityDimension;
      if (finiteUpper)
        ++ inequalityDimension;
    }
  }
  hasEqualityConstraint_ = (equalityDimension > 0);
  equalityDimension_ = equalityDimension;
  hasInequalityConstraint_ = (inequalityDimension > 0);
  inequalityDimension_ = inequalityDimension;
}

/* Build the generic constraint functions of the normalized view on demand */
void SCIPProblemCore::buildNormalizedConstraints() const
{
  if (normalizedConstraintsBuilt_)
    return;
  normalizedConstraintsBuilt_ = true;

  if (!problem_.isLinear())
  {
    if (hasEqualityConstraint_)
      equalityConstraint_ = problem_.getEqualityConstraint();
    if (hasInequalityConstraint_)
      inequalityConstraint_ = problem_.getInequalityConstraint();
    return;
  }

  // LinearFunction has no sparse form, so the dense coefficient matrix is
  // materialized here, and only when the generic API is used: a solver with a
  // structured fast path, like SCIP, never reaches this method.
  const Matrix coefficients(problem_.getLinearConstraintCoefficients());
  const Interval bounds(problem_.getLinearConstraintBounds());
  const UnsignedInteger dimension = problem_.getDimension();
  const UnsignedInteger nbRows = coefficients.getNbRows();

  if (equalityDimension_ > 0)
  {
    Point constant(equalityDimension_);
    Matrix linear(equalityDimension_, dimension);
    UnsignedInteger row = 0;
    for (UnsignedInteger i = 0; i < nbRows; ++ i)
    {
      const Bool finiteLower = bounds.getFiniteLowerBound()[i];
      const Bool finiteUpper = bounds.getFiniteUpperBound()[i];
      if (finiteLower && finiteUpper && (bounds.getLowerBound()[i] == bounds.getUpperBound()[i]))
      {
        constant[row] = -bounds.getLowerBound()[i];
        for (UnsignedInteger j = 0; j < dimension; ++ j)
          linear(row, j) = coefficients(i, j);
        ++ row;
      }
    }
    equalityConstraint_ = LinearFunction(Point(dimension), constant, linear);
  }

  if (inequalityDimension_ > 0)
  {
    Point constant(inequalityDimension_);
    Matrix linear(inequalityDimension_, dimension);
    UnsignedInteger row = 0;
    for (UnsignedInteger i = 0; i < nbRows; ++ i)
    {
      const Bool finiteLower = bounds.getFiniteLowerBound()[i];
      const Bool finiteUpper = bounds.getFiniteUpperBound()[i];
      if (finiteLower && finiteUpper && (bounds.getLowerBound()[i] == bounds.getUpperBound()[i]))
        continue;
      if (finiteLower)
      {
        // A.x - L >= 0
        constant[row] = -bounds.getLowerBound()[i];
        for (UnsignedInteger j = 0; j < dimension; ++ j)
          linear(row, j) = coefficients(i, j);
        ++ row;
      }
      if (finiteUpper)
      {
        // U - A.x >= 0
        constant[row] = bounds.getUpperBound()[i];
        for (UnsignedInteger j = 0; j < dimension; ++ j)
          linear(row, j) = -coefficients(i, j);
        ++ row;
      }
    }
    inequalityConstraint_ = LinearFunction(Point(dimension), constant, linear);
  }
}

Bool SCIPProblemCore::hasEqualityConstraint() const
{
  return hasEqualityConstraint_;
}

Bool SCIPProblemCore::hasInequalityConstraint() const
{
  return hasInequalityConstraint_;
}

UnsignedInteger SCIPProblemCore::getEqualityDimension() const
{
  return equalityDimension_;
}

UnsignedInteger SCIPProblemCore::getInequalityDimension() const
{
  return inequalityDimension_;
}

Function SCIPProblemCore::getEqualityConstraint() const
{
  return getNormalizedEqualityConstraint();
}

Function SCIPProblemCore::getInequalityConstraint() const
{
  return getNormalizedInequalityConstraint();
}

const Function & SCIPProblemCore::getNormalizedEqualityConstraint() const
{
  buildNormalizedConstraints();
  return equalityConstraint_;
}

const Function & SCIPProblemCore::getNormalizedInequalityConstraint() const
{
  buildNormalizedConstraints();
  return inequalityConstraint_;
}

OptimizationProblem SCIPProblemCore::getNormalizedProblem() const
{
  if (!problem_.isLinear())
    return problem_;
  buildNormalizedConstraints();

  OptimizationProblem normalized(problem_.getObjective());
  if (hasEqualityConstraint_)
    normalized.setEqualityConstraint(equalityConstraint_);
  if (hasInequalityConstraint_)
    normalized.setInequalityConstraint(inequalityConstraint_);
  if (problem_.hasBounds())
    normalized.setBounds(problem_.getBounds());
  for (UnsignedInteger i = 0; i < problem_.getObjective().getOutputDimension(); ++ i)
    normalized.setMinimization(problem_.isMinimization(i), i);
  normalized.setVariablesType(problem_.getVariablesType());
  return normalized;
}

/* Structured accessors */
Bool SCIPProblemCore::isLinear() const
{
  return problem_.isLinear();
}

Point SCIPProblemCore::getLinearCost() const
{
  return problem_.getLinearCost();
}

Matrix SCIPProblemCore::getLinearConstraintCoefficients() const
{
  return problem_.getLinearConstraintCoefficients();
}

SparseMatrix SCIPProblemCore::getSparseLinearConstraintCoefficients() const
{
  return problem_.getImplementation()->getSparseLinearConstraintCoefficients();
}

Interval SCIPProblemCore::getLinearConstraintBounds() const
{
  return problem_.getLinearConstraintBounds();
}

/* Record an evaluation failure */
Bool SCIPProblemCore::evaluationFailed(const Point & x, const String & message)
{
  lastErrorMessage_ = message;
  LOGINFO(OSS() << "SCIP solver went to an abnormal point x=" << x.__str__() << " msg=" << message);
  return false;
}

/* Check the time limit, the callbacks and the call budget */
Bool SCIPProblemCore::checkTermination()
{
  // Enforce the time limit even before the solver time limit can be taken into account
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const Scalar timeDuration = std::chrono::duration<Scalar>(t1 - t0_).count();
  if ((maximumTimeDuration_ > 0.0) && (timeDuration > maximumTimeDuration_))
  {
    timeOut_ = true;
    return false;
  }

  // Check callbacks
  if (progressCallback_.first && (maximumCallsNumber_ > 0))
    progressCallback_.first(100.0 * evaluationInputHistory_.getSize() / maximumCallsNumber_, progressCallback_.second);
  if (stopCallback_.first && stopCallback_.first(stopCallback_.second))
  {
    stopped_ = true;
    return false;
  }

  if (evaluationInputHistory_.getSize() > maximumCallsNumber_)
  {
    callLimitReached_ = true;
    return false;
  }
  return true;
}

Bool SCIPProblemCore::evaluateObjective(const Point & x, Scalar & value)
{
  objectiveEvaluationFailed_ = false;
  try
  {
    const Point y(problem_.getObjective()(x));
    evaluationInputHistory_.add(x);
    evaluationOutputHistory_.add(y);
    value = y[0];
  }
  catch (const std::exception & exc)
  {
    objectiveEvaluationFailed_ = true;
    return evaluationFailed(x, exc.what());
  }
  return checkTermination();
}

Bool SCIPProblemCore::hasObjectiveEvaluationFailed() const
{
  return objectiveEvaluationFailed_;
}

Bool SCIPProblemCore::evaluateEqualityConstraint(const Point & x, Point & values)
{
  try
  {
    values = hasEqualityConstraint_ ? getNormalizedEqualityConstraint()(x) : Point(0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateInequalityConstraint(const Point & x, Point & values)
{
  try
  {
    values = hasInequalityConstraint_ ? getNormalizedInequalityConstraint()(x) : Point(0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateConstraintMarginal(const UnsignedInteger marginalIndex,
                                              const Point & x, Scalar & value)
{
  if (marginalIndex < equalityDimension_)
  {
    try
    {
      value = getNormalizedEqualityConstraint().getMarginal(marginalIndex)(x)[0];
    }
    catch (const std::exception & exc)
    {
      return evaluationFailed(x, exc.what());
    }
    return true;
  }
  if (marginalIndex < equalityDimension_ + inequalityDimension_)
  {
    try
    {
      value = getNormalizedInequalityConstraint().getMarginal(marginalIndex - equalityDimension_)(x)[0];
    }
    catch (const std::exception & exc)
    {
      return evaluationFailed(x, exc.what());
    }
    return true;
  }
  throw InvalidArgumentException(HERE) << "Constraint marginal index (" << marginalIndex
                                       << ") is out of range, equality dimension=" << equalityDimension_
                                       << ", inequality dimension=" << inequalityDimension_;
}

Bool SCIPProblemCore::evaluateObjectiveGradient(const Point & x, Matrix & gradient)
{
  try
  {
    gradient = problem_.getObjective().gradient(x);
    ++ gradientCallsNumber_;
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateEqualityConstraintGradient(const Point & x, Matrix & jacobian)
{
  try
  {
    jacobian = hasEqualityConstraint_ ? getNormalizedEqualityConstraint().gradient(x) : Matrix(problem_.getDimension(), 0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateInequalityConstraintGradient(const Point & x, Matrix & jacobian)
{
  try
  {
    jacobian = hasInequalityConstraint_ ? getNormalizedInequalityConstraint().gradient(x) : Matrix(problem_.getDimension(), 0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateConstraintMarginalGradient(const UnsignedInteger marginalIndex,
                                                      const Point & x, Matrix & gradient)
{
  if (marginalIndex < equalityDimension_)
  {
    try
    {
      gradient = getNormalizedEqualityConstraint().getMarginal(marginalIndex).gradient(x);
    }
    catch (const std::exception & exc)
    {
      return evaluationFailed(x, exc.what());
    }
    return true;
  }
  if (marginalIndex < equalityDimension_ + inequalityDimension_)
  {
    try
    {
      gradient = getNormalizedInequalityConstraint().getMarginal(marginalIndex - equalityDimension_).gradient(x);
    }
    catch (const std::exception & exc)
    {
      return evaluationFailed(x, exc.what());
    }
    return true;
  }
  throw InvalidArgumentException(HERE) << "Constraint marginal index (" << marginalIndex
                                       << ") is out of range, equality dimension=" << equalityDimension_
                                       << ", inequality dimension=" << inequalityDimension_;
}

Bool SCIPProblemCore::evaluateObjectiveHessian(const Point & x, SymmetricMatrix & hessian)
{
  try
  {
    hessian = problem_.getObjective().hessian(x).getSheet(0);
    ++ hessianCallsNumber_;
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateEqualityConstraintHessian(const Point & x, SymmetricTensor & hessian)
{
  try
  {
    hessian = hasEqualityConstraint_ ? getNormalizedEqualityConstraint().hessian(x)
              : SymmetricTensor(problem_.getDimension(), 0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::evaluateInequalityConstraintHessian(const Point & x, SymmetricTensor & hessian)
{
  try
  {
    hessian = hasInequalityConstraint_ ? getNormalizedInequalityConstraint().hessian(x)
              : SymmetricTensor(problem_.getDimension(), 0);
  }
  catch (const std::exception & exc)
  {
    return evaluationFailed(x, exc.what());
  }
  return true;
}

Bool SCIPProblemCore::checkBudget() const
{
  if (timeOut_ || callLimitReached_ || stopped_)
    return false;
  return evaluationInputHistory_.getSize() < maximumCallsNumber_;
}

/* Callbacks */
void SCIPProblemCore::setProgressCallback(OptimizationAlgorithmImplementation::ProgressCallback callBack,
                                       void * state)
{
  progressCallback_ = std::pair<OptimizationAlgorithmImplementation::ProgressCallback, void *>(callBack, state);
}

void SCIPProblemCore::setStopCallback(OptimizationAlgorithmImplementation::StopCallback callBack,
                                   void * state)
{
  stopCallback_ = std::pair<OptimizationAlgorithmImplementation::StopCallback, void *>(callBack, state);
}

/* Termination diagnostics */
Bool SCIPProblemCore::isTimeOut() const
{
  return timeOut_;
}

Bool SCIPProblemCore::isCallLimitReached() const
{
  return callLimitReached_;
}

Bool SCIPProblemCore::isStopped() const
{
  return stopped_;
}

const String & SCIPProblemCore::getLastErrorMessage() const
{
  return lastErrorMessage_;
}

/* History and counters */
Sample SCIPProblemCore::getInputHistory() const
{
  return evaluationInputHistory_;
}

Sample SCIPProblemCore::getOutputHistory() const
{
  return evaluationOutputHistory_;
}

UnsignedInteger SCIPProblemCore::getGradientCallsNumber() const
{
  return gradientCallsNumber_;
}

UnsignedInteger SCIPProblemCore::getHessianCallsNumber() const
{
  return hessianCallsNumber_;
}

END_NAMESPACE_OPENTURNS
