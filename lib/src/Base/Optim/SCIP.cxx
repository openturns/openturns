//                                               -*- C++ -*-
/**
 *  @brief SCIP allows one to describe a MINLP optimization algorithm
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
#include "openturns/SCIP.hxx"
#include "openturns/OTconfig.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "openturns/PersistentObjectFactory.hxx"

#ifdef OPENTURNS_HAVE_SCIP
#include "openturns/OTprivate.hxx"
#include "openturns/OptimizationProblem.hxx"
#include "openturns/OptimizationResult.hxx"
#include "openturns/OptimizationAlgorithmImplementation.hxx"
#include "openturns/Sample.hxx"
#include "openturns/Point.hxx"
#include "openturns/Matrix.hxx"
#include "openturns/SymmetricMatrix.hxx"
#include "openturns/SymmetricTensor.hxx"
#include "openturns/Function.hxx"
#include "openturns/Interval.hxx"
#include "openturns/SparseMatrix.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/Exception.hxx"
#include "openturns/SpecFunc.hxx"
#include <scip/scip.h>
#include <scip/scipdefplugins.h>
#include <scip/scip_nlpi.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>
#endif

BEGIN_NAMESPACE_OPENTURNS

#ifdef OPENTURNS_HAVE_SCIP

/**
 * @class SCIPProblemCore
 *
 * Internal helper of SCIPProblem: it owns the problem, the starting point,
 * the evaluation history, the time and evaluation budgets, the progress and
 * stop callbacks and the gradient/Hessian counters.  SCIPProblem translates
 * the SCIP callbacks to the methods below.
 *
 * The constraint view is normalized: when the problem is a structured
 * LinearProgrammingProblem, its matrix form L <= A.x <= U is exposed as generic
 * equality and inequality functions, so that solvers relying on the generic
 * constraint API do not silently ignore it.
 */
class SCIPProblemCore
{
public:

  /** Constructor with parameters */
  SCIPProblemCore(const OptimizationProblem & problem,
                  const Point & startingPoint,
                  const UnsignedInteger maximumCallsNumber,
                  const Scalar maximumTimeDuration,
                  const std::chrono::steady_clock::time_point & t0);

  /** Problem description */
  UnsignedInteger getDimension() const;
  const OptimizationProblem & getProblem() const;
  const Point & getStartingPoint() const;

  /** Normalized constraint accessors */
  Bool hasEqualityConstraint() const;
  Bool hasInequalityConstraint() const;
  UnsignedInteger getEqualityDimension() const;
  UnsignedInteger getInequalityDimension() const;
  Function getEqualityConstraint() const;
  Function getInequalityConstraint() const;

  /**
   * Problem with the normalized constraints materialized as functions.
   * It is equal to getProblem() when the problem is not a structured
   * linear problem, and is used to compute the constraint errors of the
   * result.
   */
  OptimizationProblem getNormalizedProblem() const;

  /** Structured accessors, only valid when the problem is linear */
  Bool isLinear() const;
  Point getLinearCost() const;
  Matrix getLinearConstraintCoefficients() const;
  /**
   * Constraint coefficients in compressed sparse column form. It avoids the
   * dense materialization of getLinearConstraintCoefficients(), which stores
   * rows by columns entries even when most coefficients are zero.
   */
  SparseMatrix getSparseLinearConstraintCoefficients() const;
  Interval getLinearConstraintBounds() const;

  /**
   * Constraint error of every evaluation of a structured linear problem,
   * computed directly from the sparse matrix and the constraint bounds.
   */
  Sample computeConstraintErrorHistory(const Sample & inputHistory) const;

  /**
   * Objective evaluation with history and budget. Returns false when the value
   * could not be computed, and also when a cooperative limit was reached right
   * after a successful evaluation: in the latter case value holds the recorded
   * value and hasObjectiveEvaluationFailed() is false.
   */
  Bool evaluateObjective(const Point & x, Scalar & value);

  /** Whether the last evaluateObjective() call failed in the user objective */
  Bool hasObjectiveEvaluationFailed() const;
  Bool evaluateEqualityConstraint(const Point & x, Point & values);
  Bool evaluateInequalityConstraint(const Point & x, Point & values);
  Bool evaluateConstraintMarginal(const UnsignedInteger marginalIndex,
                                  const Point & x, Scalar & value);

  /** Gradient and Hessian evaluations, they increment their call counters */
  Bool evaluateObjectiveGradient(const Point & x, Matrix & gradient);
  Bool evaluateEqualityConstraintGradient(const Point & x, Matrix & jacobian);
  Bool evaluateInequalityConstraintGradient(const Point & x, Matrix & jacobian);
  Bool evaluateConstraintMarginalGradient(const UnsignedInteger marginalIndex,
                                          const Point & x, Matrix & gradient);
  Bool evaluateObjectiveHessian(const Point & x, SymmetricMatrix & hessian);
  Bool evaluateEqualityConstraintHessian(const Point & x, SymmetricTensor & hessian);
  Bool evaluateInequalityConstraintHessian(const Point & x, SymmetricTensor & hessian);

  /** Whether the budget is still available */
  Bool checkBudget() const;

  /** Callbacks */
  void setProgressCallback(OptimizationAlgorithmImplementation::ProgressCallback callBack,
                           void * state = nullptr);
  void setStopCallback(OptimizationAlgorithmImplementation::StopCallback callBack,
                       void * state = nullptr);

  /** Check the time limit, the callbacks and the call budget */
  Bool checkTermination();

  /** Termination diagnostics */
  Bool isTimeOut() const;
  Bool isCallLimitReached() const;
  Bool isStopped() const;
  const String & getLastErrorMessage() const;

  /** Objective evaluation history and counters */
  Sample getInputHistory() const;
  Sample getOutputHistory() const;
  UnsignedInteger getGradientCallsNumber() const;
  UnsignedInteger getHessianCallsNumber() const;

private:

  /** Build the normalized constraint dimensions */
  void initializeConstraints();

  /**
   * Build the generic constraint functions of the normalized view. They are
   * created on demand: the structured linear form needs no generic function to
   * be handed to a solver, and LinearFunction has no sparse form, so the dense
   * coefficient matrix is materialized only when the generic API is used.
   */
  void buildNormalizedConstraints() const;

  /** Generic equality constraint of the normalized view, built on demand */
  const Function & getNormalizedEqualityConstraint() const;

  /** Generic inequality constraint of the normalized view, built on demand */
  const Function & getNormalizedInequalityConstraint() const;

  /** Record an evaluation failure */
  Bool evaluationFailed(const Point & x, const String & message);

  const OptimizationProblem problem_;
  const Point startingPoint_;

  // Normalized constraint view
  Bool hasEqualityConstraint_ = false;
  Bool hasInequalityConstraint_ = false;
  UnsignedInteger equalityDimension_ = 0;
  UnsignedInteger inequalityDimension_ = 0;
  mutable Bool normalizedConstraintsBuilt_ = false;
  mutable Function equalityConstraint_;
  mutable Function inequalityConstraint_;

  // Objective evaluation history
  Sample evaluationInputHistory_;
  Sample evaluationOutputHistory_;

  // Budget
  UnsignedInteger maximumCallsNumber_ = 0;
  Scalar maximumTimeDuration_ = 0.0;
  Bool timeOut_ = false;
  Bool callLimitReached_ = false;
  Bool stopped_ = false;
  std::chrono::steady_clock::time_point t0_;

  // Callbacks
  std::pair< OptimizationAlgorithmImplementation::ProgressCallback, void *> progressCallback_;
  std::pair< OptimizationAlgorithmImplementation::StopCallback, void *> stopCallback_;

  // gradient/hessian calls performed through this adapter
  UnsignedInteger gradientCallsNumber_ = 0;
  UnsignedInteger hessianCallsNumber_ = 0;

  // Last evaluation error
  String lastErrorMessage_;
  Bool objectiveEvaluationFailed_ = false;
};

/**
 * @class SCIPProblem
 *
 * Translation layer between an OpenTURNS optimization problem and the
 * SCIP C API.  It owns the SCIP instance, creates the variables, the
 * constraints and the objective, runs the solver and reports the raw
 * status.  The bookkeeping (evaluation history, call and time budgets,
 * progress and stop callbacks) is delegated to the internal SCIPProblemCore
 * helper.
 */
class SCIPProblem
{
public:

  /** Constructor with parameters */
  SCIPProblem(const OptimizationProblem & optimProblem,
              const Point & startingPoint,
              const UnsignedInteger maximumCallsNumber,
              const Scalar maximumTimeDuration,
              const UnsignedInteger maximumIterationNumber,
              const Scalar maximumConstraintError,
              const std::chrono::steady_clock::time_point & t0);

  /** Destructor */
  ~SCIPProblem();

  /** Solve the problem, the result is available through the accessors below */
  void run();

  /** Retrieving objective function input/output history */
  Sample getInputHistory() const;
  Sample getOutputHistory() const;

  /** Number of gradient/Hessian calls performed through this wrapper */
  UnsignedInteger getGradientCallsNumber() const;
  UnsignedInteger getHessianCallsNumber() const;

  /** Normalized constraint view */
  Bool isLinear() const;
  Bool hasEqualityConstraint() const;
  Bool hasInequalityConstraint() const;
  Function getEqualityConstraint() const;
  Function getInequalityConstraint() const;
  OptimizationProblem getNormalizedProblem() const;
  Sample computeConstraintErrorHistory(const Sample & inputHistory) const;

  /** Termination diagnostics */
  Bool getTimeOut() const;
  Bool getCallLimitReached() const;
  Bool getStopped() const;

  /** Solution and statistics */
  Bool hasSolution() const;
  Point getOptimalPoint() const;
  Scalar getOptimalValue() const;
  UnsignedInteger getIterationNumber() const;
  OptimizationResult::Status getStatus() const;
  const String & getStatusMessage() const;

  /** Callbacks */
  void setProgressCallback(OptimizationAlgorithmImplementation::ProgressCallback callBack,
                           void * state = nullptr);
  void setStopCallback(OptimizationAlgorithmImplementation::StopCallback callBack,
                       void * state = nullptr);

private:

  /** Kind of function evaluated by the expression handler */
  enum class FunctionKind {OBJECTIVE, EQUALITY, INEQUALITY};

  /** Data attached to a black-box expression */
  struct FunctionData
  {
    Function function;
    SCIPProblem * owner = nullptr;
    FunctionKind kind = FunctionKind::OBJECTIVE;

    // For a constraint, index in the normalized constraint list (equality
    // constraints first, then inequality constraints) used to report
    // evaluation failures through SCIPProblemCore.
    UnsignedInteger marginalIndex = 0;
  };

  /** Expression handler callbacks */
  static SCIP_RETCODE evalExpr(::SCIP * scip, SCIP_EXPR * expr, SCIP_Real * value, SCIP_SOL * sol);
  static SCIP_RETCODE bwdiffExpr(::SCIP * scip, SCIP_EXPR * expr, int childIndex, SCIP_Real * value);
  static SCIP_RETCODE fwdiffExpr(::SCIP * scip, SCIP_EXPR * expr, SCIP_Real * dot, SCIP_SOL * direction);
  static SCIP_RETCODE bwfwdiffExpr(::SCIP * scip, SCIP_EXPR * expr, int childIndex, SCIP_Real * bardot,
                                   SCIP_SOL * direction);
  static SCIP_RETCODE copyData(::SCIP * targetSCIP, SCIP_EXPRHDLR * targetExprhdlr,
                               SCIP_EXPRDATA ** targetData,
                               ::SCIP * sourceSCIP, SCIP_EXPR * sourceExpr);
  static SCIP_RETCODE freeData(::SCIP * scip, SCIP_EXPR * expr);

  /** Node event handler polling the stop callback and the time budget */
  static SCIP_RETCODE stopEventInit(::SCIP * scip, SCIP_EVENTHDLR * eventhdlr);
  static SCIP_RETCODE stopEventExec(::SCIP * scip, SCIP_EVENTHDLR * eventhdlr,
                                    SCIP_EVENT * event, SCIP_EVENTDATA * eventdata);

  /** Lifecycle helpers */
  void createSCIP();
  void setParameters();
  void includeExpressionHandler();
  void createVariables();
  void createLinearConstraints();
  void createExpressionConstraint(const Function & constraint,
                                  const UnsignedInteger marginalIndex,
                                  const FunctionKind kind,
                                  const String & name,
                                  const Scalar lhs,
                                  const Scalar rhs);
  void createExpressionObjective();
  void injectStartingPoint();
  void solve();
  void extractSolution();
  void release();

  OptimizationResult::Status computeStatus(const SCIP_STATUS scipStatus) const;
  String computeStatusMessage(const SCIP_STATUS scipStatus) const;

  /** Ask SCIP to stop when a limit is reached */
  Bool checkLimits();

  /** Values of the children of an expression */
  static Point getEvalPoint(SCIP_EXPR * expr, const Bool withObjectiveVariable);

  /** Record an evaluation error coming from a callback */
  void setEvaluationError(const String & message);

  // Solver independent part of the problem
  SCIPProblemCore core_;

  // Solver settings, kept for the callbacks
  Point startingPoint_;
  Scalar maximumTimeDuration_ = 0.0;
  UnsignedInteger maximumIterationNumber_ = 0;
  Scalar maximumConstraintError_ = 0.0;
  std::chrono::steady_clock::time_point t0_;

  // SCIP objects owned by this adapter
  ::SCIP * scip_ = nullptr;
  SCIP_EXPRHDLR * exprhdlr_ = nullptr;
  SCIP_EVENTHDLR * stopEventhdlr_ = nullptr;
  SCIP_VAR * objectiveVariable_ = nullptr;
  Collection<SCIP_VAR *> variables_;

  // SCIPcreateExpr takes a writable SCIP_EXPR ** array and Collection only
  // exposes a const data(), hence std::vector here.
  std::vector<SCIP_EXPR *> variableExpressions_;

  // Outcome of the last run
  Bool solved_ = false;
  Bool solveFailed_ = false;
  Bool hasSolution_ = false;
  Bool timeLimitReached_ = false;
  Bool callLimitReached_ = false;
  Point optimalPoint_;
  Scalar optimalValue_ = 0.0;
  UnsignedInteger iterationNumber_ = 0;
  OptimizationResult::Status status_ = OptimizationResult::FAILURE;
  String statusMessage_;
  String evaluationErrorMessage_;
};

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
  // Interval returns its vectors by value: cache them once for the row loop.
  const Point lowerBounds(bounds.getLowerBound());
  const Point upperBounds(bounds.getUpperBound());
  const Interval::BoolCollection finiteLowerBounds(bounds.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBounds(bounds.getFiniteUpperBound());

  // Count the normalized constraints: a row with equal finite bounds is an
  // equality, otherwise each finite bound gives one inequality h(x) >= 0
  UnsignedInteger equalityDimension = 0;
  UnsignedInteger inequalityDimension = 0;
  for (UnsignedInteger i = 0; i < nbRows; ++ i)
  {
    const Bool finiteLower = finiteLowerBounds[i];
    const Bool finiteUpper = finiteUpperBounds[i];
    if (finiteLower && finiteUpper && (lowerBounds[i] == upperBounds[i]))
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
  const Point lowerBounds(bounds.getLowerBound());
  const Point upperBounds(bounds.getUpperBound());
  const Interval::BoolCollection finiteLowerBounds(bounds.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBounds(bounds.getFiniteUpperBound());
  const UnsignedInteger dimension = problem_.getDimension();
  const UnsignedInteger nbRows = coefficients.getNbRows();

  if (equalityDimension_ > 0)
  {
    Point constant(equalityDimension_);
    Matrix linear(equalityDimension_, dimension);
    UnsignedInteger row = 0;
    for (UnsignedInteger i = 0; i < nbRows; ++ i)
    {
      const Bool finiteLower = finiteLowerBounds[i];
      const Bool finiteUpper = finiteUpperBounds[i];
      if (finiteLower && finiteUpper && (lowerBounds[i] == upperBounds[i]))
      {
        constant[row] = -lowerBounds[i];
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
      const Bool finiteLower = finiteLowerBounds[i];
      const Bool finiteUpper = finiteUpperBounds[i];
      if (finiteLower && finiteUpper && (lowerBounds[i] == upperBounds[i]))
        continue;
      if (finiteLower)
      {
        // A.x - L >= 0
        constant[row] = -lowerBounds[i];
        for (UnsignedInteger j = 0; j < dimension; ++ j)
          linear(row, j) = coefficients(i, j);
        ++ row;
      }
      if (finiteUpper)
      {
        // U - A.x >= 0
        constant[row] = upperBounds[i];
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

/* Constraint error of a structured linear problem evaluation history */
Sample SCIPProblemCore::computeConstraintErrorHistory(const Sample & inputHistory) const
{
  if (!problem_.isLinear())
    throw InvalidArgumentException(HERE) << "The sparse constraint error history is only available for a structured linear problem";

  const UnsignedInteger size = inputHistory.getSize();
  const UnsignedInteger dimension = problem_.getDimension();
  Sample result(size, 1);

  // Cache the variable domain once for the whole history.
  const Bool hasBounds = problem_.hasBounds();
  const Interval variableBounds(hasBounds ? problem_.getBounds() : Interval());
  const Point variableLowerBound(variableBounds.getLowerBound());
  const Point variableUpperBound(variableBounds.getUpperBound());
  const Interval::BoolCollection variableFiniteLowerBound(variableBounds.getFiniteLowerBound());
  const Interval::BoolCollection variableFiniteUpperBound(variableBounds.getFiniteUpperBound());
  const Bool isContinuous = problem_.isContinuous();
  const Indices variablesType(problem_.getVariablesType());

  // Read the structured constraints in compressed sparse column form and
  // cache their bounds once: result transfer must not densify the matrix.
  const SparseMatrix coefficients(getSparseLinearConstraintCoefficients());
  const Indices columnPointer(coefficients.getColumnPointer());
  const Indices rowIndices(coefficients.getRowIndices());
  const Point values(coefficients.getValues());
  const UnsignedInteger nbColumns(coefficients.getNbColumns());
  const UnsignedInteger nbRows(coefficients.getNbRows());
  const Interval constraintBounds(getLinearConstraintBounds());
  if (nbRows != constraintBounds.getDimension())
    throw InvalidDimensionException(HERE) << "The linear constraint matrix has "
        << nbRows << " rows but the constraint bounds have dimension "
        << constraintBounds.getDimension();
  const Point constraintLowerBound(constraintBounds.getLowerBound());
  const Point constraintUpperBound(constraintBounds.getUpperBound());
  const Interval::BoolCollection constraintFiniteLowerBound(constraintBounds.getFiniteLowerBound());
  const Interval::BoolCollection constraintFiniteUpperBound(constraintBounds.getFiniteUpperBound());

  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    const Point inputPoint(inputHistory[i]);
    Scalar constraintError = 0.0;
    if (hasBounds)
      for (UnsignedInteger j = 0; j < dimension; ++ j)
      {
        if (variableFiniteLowerBound[j])
          constraintError = std::max(constraintError, variableLowerBound[j] - inputPoint[j]);
        if (variableFiniteUpperBound[j])
          constraintError = std::max(constraintError, inputPoint[j] - variableUpperBound[j]);
      }

    // Evaluate A.x with the sparse matrix, then compare each row with its bounds.
    Point constraintValues(nbRows);
    for (UnsignedInteger column = 0; column < nbColumns; ++ column)
    {
      const Scalar columnValue(inputPoint[column]);
      for (UnsignedInteger entry = columnPointer[column]; entry < columnPointer[column + 1]; ++ entry)
        constraintValues[rowIndices[entry]] += values[entry] * columnValue;
    }
    for (UnsignedInteger row = 0; row < nbRows; ++ row)
    {
      const Bool finiteLower = constraintFiniteLowerBound[row];
      const Bool finiteUpper = constraintFiniteUpperBound[row];
      if (finiteLower && finiteUpper && (constraintLowerBound[row] == constraintUpperBound[row]))
        constraintError = std::max(constraintError, std::abs(constraintValues[row] - constraintLowerBound[row]));
      else
      {
        if (finiteLower)
          constraintError = std::max(constraintError, constraintLowerBound[row] - constraintValues[row]);
        if (finiteUpper)
          constraintError = std::max(constraintError, constraintValues[row] - constraintUpperBound[row]);
      }
    }

    if (!isContinuous)
    {
      for (UnsignedInteger j = 0; j < dimension; ++ j)
      {
        switch (variablesType[j])
        {
          case OptimizationProblemImplementation::CONTINUOUS:
            break;
          case OptimizationProblemImplementation::BINARY:
            constraintError = std::max(constraintError, std::abs(inputPoint[j] - SpecFunc::Clip01(std::round(inputPoint[j]))));
            break;
          case OptimizationProblemImplementation::INTEGER:
            constraintError = std::max(constraintError, std::abs(inputPoint[j] - std::round(inputPoint[j])));
            break;
        }
      }
    }
    result(i, 0) = constraintError;
  }
  return result;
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

namespace
{

// Throw an OpenTURNS exception when a SCIP function does not return SCIP_OKAY.
#define OT_SCIP_CALL(x) \
  do { \
    const SCIP_RETCODE otSCIPRetcode_ = (x); \
    if (otSCIPRetcode_ != SCIP_OKAY) \
      throw InternalException(HERE) << "SCIP error " << static_cast<int>(otSCIPRetcode_) << " in " #x; \
  } while (false)

// Conversion from the OpenTURNS variable type to the SCIP one.
SCIP_VARTYPE toSCIPType(const OptimizationProblemImplementation::VariableType type)
{
  switch (type)
  {
    case OptimizationProblemImplementation::BINARY:
      return SCIP_VARTYPE_BINARY;
    case OptimizationProblemImplementation::INTEGER:
      return SCIP_VARTYPE_INTEGER;
    default:
      return SCIP_VARTYPE_CONTINUOUS;
  }
}

} /* namespace */

/* Constructor with parameters */
SCIPProblem::SCIPProblem(const OptimizationProblem & optimProblem,
                         const Point & startingPoint,
                         const UnsignedInteger maximumCallsNumber,
                         const Scalar maximumTimeDuration,
                         const UnsignedInteger maximumIterationNumber,
                         const Scalar maximumConstraintError,
                         const std::chrono::steady_clock::time_point & t0)
  : core_(optimProblem, startingPoint, maximumCallsNumber, maximumTimeDuration, t0)
  , startingPoint_(startingPoint)
  , maximumTimeDuration_(maximumTimeDuration)
  , maximumIterationNumber_(maximumIterationNumber)
  , maximumConstraintError_(maximumConstraintError)
  , t0_(t0)
{
  // Nothing to do
}

/* Destructor */
SCIPProblem::~SCIPProblem()
{
  release();
}

/* Solve the problem */
void SCIPProblem::run()
{
  try
  {
    createSCIP();
    setParameters();
    includeExpressionHandler();
    createVariables();
    if (core_.isLinear())
    {
      createLinearConstraints();
      // The linear objective coefficients have been set with the variables,
      // only the constant part remains.
      Point zero(core_.getDimension());
      const Scalar offset = core_.getProblem().getObjective()(zero)[0];
      if (offset != 0.0)
        // SCIPaddObjoffset is reserved to the presolving stage, use the
        // original problem offset from the problem construction stage
        OT_SCIP_CALL(SCIPaddOrigObjoffset(scip_, offset));
    }
    else
    {
      if (core_.hasEqualityConstraint())
      {
        const Function equalityConstraint(core_.getEqualityConstraint());
        for (UnsignedInteger i = 0; i < core_.getEqualityDimension(); ++ i)
          createExpressionConstraint(equalityConstraint.getMarginal(i), i,
                                     FunctionKind::EQUALITY, "ot_eq_" + std::to_string(i), 0.0, 0.0);
      }
      if (core_.hasInequalityConstraint())
      {
        const Function inequalityConstraint(core_.getInequalityConstraint());
        const UnsignedInteger shift(core_.getEqualityDimension());
        const Scalar infinity(SCIPinfinity(scip_));
        for (UnsignedInteger i = 0; i < core_.getInequalityDimension(); ++ i)
          createExpressionConstraint(inequalityConstraint.getMarginal(i), shift + i,
                                     FunctionKind::INEQUALITY, "ot_ineq_" + std::to_string(i), 0.0, infinity);
      }
      createExpressionObjective();
    }
    injectStartingPoint();
    // The initial evaluation may already exhaust a cooperative limit. Do not
    // start the solve in that case: a linear solve does not call back into the
    // evaluation functions, so the stop callback and the budget would
    // otherwise be ignored.
    if (core_.isStopped() || core_.isTimeOut() || core_.isCallLimitReached() || !core_.checkBudget())
    {
      if (core_.isStopped())
      {
        status_ = OptimizationResult::INTERRUPTION;
        statusMessage_ = "user interrupt";
      }
      else if (core_.isTimeOut())
      {
        status_ = OptimizationResult::TIMEOUT;
        statusMessage_ = "time limit";
      }
      else
      {
        status_ = OptimizationResult::MAXIMUMCALLS;
        statusMessage_ = "call limit";
      }
      return;
    }
    solve();
  }
  catch (const InvalidArgumentException &)
  {
    release();
    throw;
  }
  catch (const std::exception & exc)
  {
    solveFailed_ = true;
    if (evaluationErrorMessage_.empty())
      evaluationErrorMessage_ = exc.what();
    status_ = OptimizationResult::FAILURE;
    statusMessage_ = exc.what();
  }
  if (solved_)
    extractSolution();
  release();
}

/* SCIP object creation */
void SCIPProblem::createSCIP()
{
  OT_SCIP_CALL(SCIPcreate(&scip_));
  // Keep the plugin initialization quiet, the final verbosity is set in
  // setParameters() once the SCIP- keys have been forwarded
  OT_SCIP_CALL(SCIPsetIntParam(scip_, "display/verblevel", 0));
  OT_SCIP_CALL(SCIPincludeDefaultPlugins(scip_));
  // Poll the stop callback and the time budget at each node, so that a linear
  // solve, which never calls the evaluation callbacks, can be interrupted too
  OT_SCIP_CALL(SCIPincludeEventhdlrBasic(scip_, &stopEventhdlr_, "otstop",
                                         "OpenTURNS stop callback", stopEventExec,
                                         reinterpret_cast<SCIP_EVENTHDLRDATA *>(this)));
  OT_SCIP_CALL(SCIPsetEventhdlrInit(scip_, stopEventhdlr_, stopEventInit));
  OT_SCIP_CALL(SCIPcreateProbBasic(scip_, "OpenTURNS"));
  OT_SCIP_CALL(SCIPsetObjsense(scip_, core_.getProblem().isMinimization() ? SCIP_OBJSENSE_MINIMIZE : SCIP_OBJSENSE_MAXIMIZE));
}

/* Forward the OpenTURNS limits and the SCIP- ResourceMap keys */
void SCIPProblem::setParameters()
{
  if (maximumTimeDuration_ > 0.0)
    OT_SCIP_CALL(SCIPsetRealParam(scip_, "limits/time", maximumTimeDuration_));
  // limits/nodes is a longint parameter, while UnsignedInteger is only
  // 32-bit on some platforms such as Windows: cap through a 64-bit type.
  // A zero node limit is forwarded as is, consistent with the other solvers
  // where only a negative time duration means no limit.
  const Unsigned64BitsInteger maximumSCIPNodes = static_cast<Unsigned64BitsInteger>(std::numeric_limits<SCIP_Longint>::max());
  const Unsigned64BitsInteger requestedNodes = maximumIterationNumber_;
  const Unsigned64BitsInteger nodesNumber = std::min(requestedNodes, maximumSCIPNodes);
  OT_SCIP_CALL(SCIPsetLongintParam(scip_, "limits/nodes", static_cast<SCIP_Longint>(nodesNumber)));
  if (maximumConstraintError_ > 0.0)
    OT_SCIP_CALL(SCIPsetRealParam(scip_, "numerics/feastol", maximumConstraintError_));

  // A black-box expression is opaque to symmetry detection: SCIP cannot know
  // whether permuting its children leaves the expression unchanged, so the
  // symmetries it would infer may be invalid. Disable symmetry handling for
  // nonlinear problems unless the user configured it explicitly.
  if (!core_.isLinear() && !ResourceMap::HasKey("SCIP-misc/usesymmetry"))
    OT_SCIP_CALL(SCIPsetIntParam(scip_, "misc/usesymmetry", 0));

  // SCIPcreate() silenced the plugin initialization: restore SCIP's native
  // verbosity before forwarding the user options. A plain run stays quiet
  // because quiet mode is enabled at the end of this method, while debug
  // logging or a display option produces output. An explicit
  // SCIP-display/verblevel key still wins, as it is forwarded below.
  OT_SCIP_CALL(SCIPsetIntParam(scip_, "display/verblevel", SCIP_VERBLEVEL_NORMAL));

  const std::vector<String> keys(ResourceMap::GetKeys());
  Bool userVerbosity = false;
  for (const String & key : keys)
    if (key.substr(0, 5) == "SCIP-")
    {
      // These keys set the default OpenTURNS budgets, they are not SCIP parameters
      if ((key == "SCIP-DefaultMaximumCallsNumber") || (key == "SCIP-DefaultMaximumIterationNumber"))
        continue;
      const String name(key.substr(5));
      if (name.substr(0, 8) == "display/")
        userVerbosity = true;
      const String type(ResourceMap::GetType(key));
      SCIP_PARAM * parameter = SCIPgetParam(scip_, name.c_str());
      if (parameter == nullptr)
        throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name;
      const SCIP_PARAMTYPE parameterType = SCIPparamGetType(parameter);
      // Use the dedicated setters instead of formatting the value as a
      // string, which would lose precision for real parameters. A string
      // value may still target a non-string parameter, as the ResourceMap
      // only stores unsigned integers and some SCIP integer parameters accept
      // negative values (e.g. SCIP-heuristics/mpec/freq = "-1").
      if (type == "str")
      {
        const String value(ResourceMap::GetAsString(key));
        if (parameterType == SCIP_PARAMTYPE_STRING)
        {
          if (!SCIPisStringParamValid(scip_, parameter, value.c_str()))
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          OT_SCIP_CALL(SCIPsetStringParam(scip_, name.c_str(), value.c_str()));
        }
        else if (parameterType == SCIP_PARAMTYPE_CHAR)
        {
          if (value.size() != 1)
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          // SCIPsetCharParam takes a char, as required by the SCIP C API
          const char charValue = value[0];
          if (!SCIPisCharParamValid(scip_, parameter, charValue))
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          OT_SCIP_CALL(SCIPsetCharParam(scip_, name.c_str(), charValue));
        }
        else if (SCIPsetParam(scip_, name.c_str(), value.c_str()) != SCIP_OKAY)
          throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
      }
      else if (type == "float")
      {
        const Scalar value = ResourceMap::GetAsScalar(key);
        if (parameterType != SCIP_PARAMTYPE_REAL)
          throw InvalidArgumentException(HERE) << "Invalid type float for SCIP parameter " << name;
        if (!SCIPisRealParamValid(scip_, parameter, value))
          throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
        OT_SCIP_CALL(SCIPsetRealParam(scip_, name.c_str(), value));
      }
      else if (type == "int")
      {
        const UnsignedInteger value = ResourceMap::GetAsUnsignedInteger(key);
        const Unsigned64BitsInteger requestedValue = value;
        if (parameterType == SCIP_PARAMTYPE_INT)
        {
          const Unsigned64BitsInteger maxInt = static_cast<Unsigned64BitsInteger>(std::numeric_limits<int>::max());
          if (requestedValue > maxInt)
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          const int intValue = static_cast<int>(requestedValue);
          if (!SCIPisIntParamValid(scip_, parameter, intValue))
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          OT_SCIP_CALL(SCIPsetIntParam(scip_, name.c_str(), intValue));
        }
        else if (parameterType == SCIP_PARAMTYPE_LONGINT)
        {
          const Unsigned64BitsInteger maxLongint = static_cast<Unsigned64BitsInteger>(std::numeric_limits<SCIP_Longint>::max());
          if (requestedValue > maxLongint)
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          const SCIP_Longint longintValue = static_cast<SCIP_Longint>(requestedValue);
          if (!SCIPisLongintParamValid(scip_, parameter, longintValue))
            throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
          OT_SCIP_CALL(SCIPsetLongintParam(scip_, name.c_str(), longintValue));
        }
        else
          throw InvalidArgumentException(HERE) << "Invalid type int for SCIP parameter " << name;
      }
      else if (type == "bool")
      {
        const Bool value = ResourceMap::GetAsBool(key);
        if (parameterType != SCIP_PARAMTYPE_BOOL)
          throw InvalidArgumentException(HERE) << "Invalid type bool for SCIP parameter " << name;
        if (!SCIPisBoolParamValid(scip_, parameter, value))
          throw InvalidArgumentException(HERE) << "Invalid SCIP parameter " << name << " (value=" << value << ")";
        OT_SCIP_CALL(SCIPsetBoolParam(scip_, name.c_str(), value));
      }
      else
        throw InvalidArgumentException(HERE) << "Unsupported type " << type << " for SCIP option " << name;
    }

  // Keep the solver quiet unless debug logging is enabled or the user asked
  // for a specific display option
  SCIPsetMessagehdlrQuiet(scip_, !Log::HasDebug() && !userVerbosity);
}

/* Expression handler registration */
void SCIPProblem::includeExpressionHandler()
{
  OT_SCIP_CALL(SCIPincludeExprhdlr(scip_, &exprhdlr_, "openturns", "OpenTURNS black-box function", 0, evalExpr, nullptr));
  SCIPexprhdlrSetDiff(exprhdlr_, bwdiffExpr, fwdiffExpr, bwfwdiffExpr);
  SCIPexprhdlrSetCopyFreeData(exprhdlr_, copyData, freeData);
}

/* Variables creation */
void SCIPProblem::createVariables()
{
  const OptimizationProblem & problem = core_.getProblem();
  const UnsignedInteger dimension = core_.getDimension();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "No problem has been set.";

  const Scalar infinity = SCIPinfinity(scip_);
  const Point lowerBounds(problem.hasBounds() ? problem.getBounds().getLowerBound() : Point(dimension));
  const Point upperBounds(problem.hasBounds() ? problem.getBounds().getUpperBound() : Point(dimension));
  const Interval::BoolCollection finiteLowerBounds(problem.hasBounds() ? problem.getBounds().getFiniteLowerBound() : Interval::BoolCollection(dimension));
  const Interval::BoolCollection finiteUpperBounds(problem.hasBounds() ? problem.getBounds().getFiniteUpperBound() : Interval::BoolCollection(dimension));

  // Linear objective coefficients are set at variable creation
  const Point cost(core_.isLinear() ? core_.getLinearCost() : Point(dimension));

  const Indices variablesType(problem.getVariablesType());
  variables_.resize(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    Scalar lower = -infinity;
    Scalar upper = infinity;
    if (finiteLowerBounds[i])
      lower = lowerBounds[i];
    if (finiteUpperBounds[i])
      upper = upperBounds[i];

    switch (static_cast<OptimizationProblemImplementation::VariableType>(variablesType[i]))
    {
      case OptimizationProblemImplementation::BINARY:
        // A binary variable is always within [0, 1]
        lower = std::max(lower, 0.0);
        upper = std::min(upper, 1.0);
        break;
      case OptimizationProblemImplementation::INTEGER:
        // Keep the integer points of the interval
        if (finiteLowerBounds[i])
          lower = std::ceil(lower);
        if (finiteUpperBounds[i])
          upper = std::floor(upper);
        break;
      default:
        break;
    }
    if (lower > upper)
      throw InvalidArgumentException(HERE) << "Invalid bounds for variable " << i << ": lower bound "
                                           << lower << " is greater than upper bound " << upper;

    const Scalar objectiveCoefficient = core_.isLinear() ? cost[i] : 0.0;
    const String name("x" + std::to_string(i));
    OT_SCIP_CALL(SCIPcreateVarBasic(scip_, &variables_[i], name.c_str(), lower, upper,
                                    objectiveCoefficient, toSCIPType(static_cast<OptimizationProblemImplementation::VariableType>(variablesType[i]))));
    OT_SCIP_CALL(SCIPaddVar(scip_, variables_[i]));
  }

  // One variable expression per OpenTURNS variable, shared by all the
  // black-box constraints and by the objective.
  variableExpressions_.resize(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
    OT_SCIP_CALL(SCIPcreateExprVar(scip_, &variableExpressions_[i], variables_[i], nullptr, nullptr));
}

/* Matrix fast path for a structured linear problem */
void SCIPProblem::createLinearConstraints()
{
  // The coefficients are read in compressed sparse column form: a dense matrix
  // would store rows by columns entries, while the nonzeros are all the solver
  // needs to create one constraint per row.
  const SparseMatrix coefficients(core_.getSparseLinearConstraintCoefficients());
  const Interval bounds(core_.getLinearConstraintBounds());
  const UnsignedInteger nbRows(coefficients.getNbRows());
  if (nbRows == 0)
    return;

  const Scalar infinity(SCIPinfinity(scip_));
  const Point lowerBounds(bounds.getLowerBound());
  const Point upperBounds(bounds.getUpperBound());
  const Interval::BoolCollection finiteLowerBounds(bounds.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBounds(bounds.getFiniteUpperBound());

  // The storage is compressed sparse column and SCIPcreateConsBasicLinear wants
  // the variables of a row, so the nonzeros are gathered by row: the cost is
  // the number of nonzeros, not rows by columns.
  std::vector<std::vector<std::pair<UnsignedInteger, Scalar> > > rowEntries(nbRows);
  const Indices columnPointer(coefficients.getColumnPointer());
  const Indices rowIndices(coefficients.getRowIndices());
  const Point values(coefficients.getValues());
  const UnsignedInteger nbColumns(coefficients.getNbColumns());
  for (UnsignedInteger column = 0; column < nbColumns; ++ column)
    for (UnsignedInteger entry = columnPointer[column]; entry < columnPointer[column + 1]; ++ entry)
      rowEntries[rowIndices[entry]].push_back(std::make_pair(column, values[entry]));

  // SCIPcreateConsBasicLinear takes a writable SCIP_VAR ** array and
  // Collection only exposes a const data(), hence std::vector here.
  std::vector<SCIP_VAR *> rowVariables;
  std::vector<SCIP_Real> rowCoefficients;
  for (UnsignedInteger row = 0; row < nbRows; ++ row)
  {
    const Scalar lhs(finiteLowerBounds[row] ? lowerBounds[row] : -infinity);
    const Scalar rhs(finiteUpperBounds[row] ? upperBounds[row] : infinity);
    if ((lhs == -infinity) && (rhs == infinity))
      continue;

    rowVariables.clear();
    rowCoefficients.clear();
    rowVariables.reserve(rowEntries[row].size());
    rowCoefficients.reserve(rowEntries[row].size());
    for (const std::pair<UnsignedInteger, Scalar> & entry : rowEntries[row])
    {
      rowVariables.push_back(variables_[entry.first]);
      rowCoefficients.push_back(entry.second);
    }
    const String name("ot_linear_" + std::to_string(row));
    SCIP_CONS * cons = nullptr;
    OT_SCIP_CALL(SCIPcreateConsBasicLinear(scip_, &cons, name.c_str(),
                                           static_cast<int>(rowVariables.size()),
                                           rowVariables.data(), rowCoefficients.data(), lhs, rhs));
    // Release the capture before propagating an error: a failed SCIPaddCons()
    // throws, and the local capture would otherwise be lost.
    const SCIP_RETCODE addConsRetcode = SCIPaddCons(scip_, cons);
    OT_SCIP_CALL(SCIPreleaseCons(scip_, &cons));
    OT_SCIP_CALL(addConsRetcode);
  }
}

/* One black-box expression constraint */
void SCIPProblem::createExpressionConstraint(const Function & constraint,
                                             const UnsignedInteger marginalIndex,
                                             const FunctionKind kind,
                                             const String & name,
                                             const Scalar lhs,
                                             const Scalar rhs)
{
  FunctionData * data = new FunctionData;
  data->function = constraint;
  data->owner = this;
  data->kind = kind;
  data->marginalIndex = marginalIndex;

  const int dimension = static_cast<int>(variableExpressions_.size());
  SCIP_EXPR * expr = nullptr;
  const SCIP_RETCODE createExprRetcode = SCIPcreateExpr(scip_, &expr, exprhdlr_,
                                                        reinterpret_cast<SCIP_EXPRDATA *>(data),
                                                        dimension, variableExpressions_.data(), nullptr, nullptr);
  if (createExprRetcode != SCIP_OKAY)
  {
    delete data;
    OT_SCIP_CALL(createExprRetcode);
  }

  SCIP_CONS * cons = nullptr;
  const SCIP_RETCODE createConsRetcode = SCIPcreateConsBasicNonlinear(scip_, &cons, name.c_str(), expr, lhs, rhs);
  // SCIPcreateConsBasicNonlinear captures expr when it succeeds, so our
  // reference is released in both cases.
  OT_SCIP_CALL(SCIPreleaseExpr(scip_, &expr));
  OT_SCIP_CALL(createConsRetcode);
  // Release the capture before propagating an error: a failed SCIPaddCons()
  // throws, and the local capture would otherwise be lost.
  const SCIP_RETCODE addConsRetcode = SCIPaddCons(scip_, cons);
  OT_SCIP_CALL(SCIPreleaseCons(scip_, &cons));
  OT_SCIP_CALL(addConsRetcode);
}

/* Nonlinear objective: minimize the auxiliary variable z subject to z = f(x) */
void SCIPProblem::createExpressionObjective()
{
  const Scalar infinity = SCIPinfinity(scip_);
  OT_SCIP_CALL(SCIPcreateVarBasic(scip_, &objectiveVariable_, "objective", -infinity, infinity,
                                  1.0, SCIP_VARTYPE_CONTINUOUS));
  OT_SCIP_CALL(SCIPaddVar(scip_, objectiveVariable_));

  SCIP_EXPR * objectiveExpr = nullptr;
  OT_SCIP_CALL(SCIPcreateExprVar(scip_, &objectiveExpr, objectiveVariable_, nullptr, nullptr));

  // SCIPcreateExpr takes a writable SCIP_EXPR ** array and Collection only
  // exposes a const data(), hence std::vector here.
  std::vector<SCIP_EXPR *> children;
  children.reserve(variableExpressions_.size() + 1);
  children.push_back(objectiveExpr);
  children.insert(children.end(), variableExpressions_.begin(), variableExpressions_.end());

  FunctionData * data = new FunctionData;
  data->function = core_.getProblem().getObjective();
  data->owner = this;
  data->kind = FunctionKind::OBJECTIVE;
  data->marginalIndex = 0;

  SCIP_EXPR * expr = nullptr;
  const SCIP_RETCODE createExprRetcode = SCIPcreateExpr(scip_, &expr, exprhdlr_,
                                                        reinterpret_cast<SCIP_EXPRDATA *>(data),
                                                        static_cast<int>(children.size()), children.data(), nullptr, nullptr);
  // objectiveExpr has been captured by expr when the creation succeeds
  OT_SCIP_CALL(SCIPreleaseExpr(scip_, &objectiveExpr));
  if (createExprRetcode != SCIP_OKAY)
  {
    delete data;
    OT_SCIP_CALL(createExprRetcode);
  }

  SCIP_CONS * cons = nullptr;
  const SCIP_RETCODE createConsRetcode = SCIPcreateConsBasicNonlinear(scip_, &cons, "ot_objective",
                                                                      expr, 0.0, 0.0);
  OT_SCIP_CALL(SCIPreleaseExpr(scip_, &expr));
  OT_SCIP_CALL(createConsRetcode);
  // Release the capture before propagating an error: a failed SCIPaddCons()
  // throws, and the local capture would otherwise be lost.
  const SCIP_RETCODE addConsRetcode = SCIPaddCons(scip_, cons);
  OT_SCIP_CALL(SCIPreleaseCons(scip_, &cons));
  OT_SCIP_CALL(addConsRetcode);
}

/* Inject the starting point as an initial candidate */
void SCIPProblem::injectStartingPoint()
{
  if (startingPoint_.getDimension() == 0)
    return;

  // Always evaluate the starting point through the shared core so that it
  // appears in the evaluation history, even if SCIP rejects it.
  Scalar objectiveValue = 0.0;
  const Bool evaluated = core_.evaluateObjective(startingPoint_, objectiveValue);
  if (!evaluated || !core_.checkBudget())
  {
    // A false return means either a genuine failure in the user objective, or a
    // cooperative limit reached right after a successful evaluation. In the
    // first case there is no objective value to submit: checking the candidate
    // would call the nonlinear objective again and abort the solve. In the
    // second one the value is already recorded in the history and the solve is
    // about to stop, so checking the candidate would evaluate the objective
    // once more. Either way the injection is skipped, and the history keeps the
    // recorded evaluation.
    LOGINFO(OSS() << (core_.hasObjectiveEvaluationFailed()
                      ? "SCIP discarded the starting point: its objective could not be evaluated"
                      : "SCIP skipped the starting point injection: a cooperative limit was reached"));
    return;
  }

  // SCIPtrySolFree is only available once the problem is transformed. This is
  // idempotent and SCIPsolve() resumes from the transformed stage.
  if (SCIPgetStage(scip_) < SCIP_STAGE_TRANSFORMED)
    OT_SCIP_CALL(SCIPtransformProb(scip_));

  SCIP_SOL * sol = nullptr;
  OT_SCIP_CALL(SCIPcreateSol(scip_, &sol, nullptr));
  for (UnsignedInteger i = 0; i < core_.getDimension(); ++ i)
    OT_SCIP_CALL(SCIPsetSolVal(scip_, sol, SCIPvarGetTransVar(variables_[i]), startingPoint_[i]));
  // The auxiliary variable must always be set: a solution with unset values is
  // partial and SCIP refuses to check it. The objective was evaluated above, so
  // the recorded value is the one of the starting point.
  if (objectiveVariable_ != nullptr)
    OT_SCIP_CALL(SCIPsetSolVal(scip_, sol, SCIPvarGetTransVar(objectiveVariable_), objectiveValue));

  SCIP_Bool stored = FALSE;
  // An infeasible or out of bounds starting point is silently rejected.
  OT_SCIP_CALL(SCIPtrySolFree(scip_, &sol, FALSE, FALSE, TRUE, TRUE, FALSE, &stored));
  if (!stored)
    LOGINFO(OSS() << "SCIP rejected the starting point");
}

/* Run SCIP */
void SCIPProblem::solve()
{
  const SCIP_RETCODE retcode = SCIPsolve(scip_);
  solved_ = true;
  if (retcode != SCIP_OKAY)
  {
    solveFailed_ = true;
    if (evaluationErrorMessage_.empty())
      evaluationErrorMessage_ = OSS() << "SCIP solve failed (retcode=" << static_cast<int>(retcode) << ")";
  }
}

/* Extract the solution and the status */
void SCIPProblem::extractSolution()
{
  const SCIP_STATUS scipStatus = SCIPgetStatus(scip_);
  iterationNumber_ = static_cast<UnsignedInteger>(SCIPgetNNodes(scip_));

  SCIP_SOL * sol = SCIPgetBestSol(scip_);
  hasSolution_ = (sol != nullptr);

  // Compute the status before the bookkeeping evaluation below: recording the
  // incumbent in the history must not turn a successful solve into a call
  // limit when the budget was already exhausted.
  status_ = computeStatus(scipStatus);
  statusMessage_ = computeStatusMessage(scipStatus);

  if (hasSolution_)
  {
    const UnsignedInteger dimension = core_.getDimension();
    optimalPoint_ = Point(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++ i)
      optimalPoint_[i] = SCIPgetSolVal(scip_, sol, variables_[i]);
    optimalValue_ = SCIPgetSolOrigObj(scip_, sol);
    // Record the optimal point in the shared history, so that the result
    // contains it even when it was not produced by our callbacks.
    Scalar value = 0.0;
    core_.evaluateObjective(optimalPoint_, value);
  }
}

/* Map the SCIP status to the OpenTURNS one */
OptimizationResult::Status SCIPProblem::computeStatus(const SCIP_STATUS scipStatus) const
{
  if (solveFailed_)
    return OptimizationResult::FAILURE;
  if (core_.isCallLimitReached() || callLimitReached_)
    return OptimizationResult::MAXIMUMCALLS;
  if (core_.isTimeOut() || timeLimitReached_ || (scipStatus == SCIP_STATUS_TIMELIMIT))
    return OptimizationResult::TIMEOUT;
  if (core_.isStopped() || (scipStatus == SCIP_STATUS_USERINTERRUPT) || (scipStatus == SCIP_STATUS_TERMINATE))
    return OptimizationResult::INTERRUPTION;

  // Without an incumbent there is nothing to report. The infeasible-problem
  // contract of t_OptimizationAlgorithm_std.py expects FAILURE even when a
  // native node limit stopped the search before finding a feasible point: a
  // node limit does not prove infeasibility, and the status message already
  // reports the limit.
  if (!hasSolution_)
    return OptimizationResult::FAILURE;

  switch (scipStatus)
  {
    case SCIP_STATUS_OPTIMAL:
    case SCIP_STATUS_GAPLIMIT:
      return OptimizationResult::SUCCESS;
    // The OpenTURNS status enum has no dedicated iteration/node limit: follow
    // the HiGHS precedent and report a search limit as MAXIMUMCALLS.
    case SCIP_STATUS_NODELIMIT:
    case SCIP_STATUS_TOTALNODELIMIT:
    case SCIP_STATUS_STALLNODELIMIT:
    case SCIP_STATUS_SOLLIMIT:
    case SCIP_STATUS_BESTSOLLIMIT:
    // SCIP_STATUS_PRIMALLIMIT was introduced in SCIP 9.1 and SCIP 10 is the
    // version required by the build, so it is always defined.
    case SCIP_STATUS_PRIMALLIMIT:
      return OptimizationResult::MAXIMUMCALLS;
    default:
      return OptimizationResult::FAILURE;
  }
}

/* Human readable status */
String SCIPProblem::computeStatusMessage(const SCIP_STATUS scipStatus) const
{
  String statusName;
  // Report the cooperative limits with the OpenTURNS wording
  if (core_.isCallLimitReached() || callLimitReached_)
    statusName = "call limit";
  else if (core_.isTimeOut() || timeLimitReached_)
    statusName = "time limit";
  else
  switch (scipStatus)
  {
    case SCIP_STATUS_OPTIMAL:        statusName = "optimal"; break;
    case SCIP_STATUS_INFEASIBLE:     statusName = "infeasible"; break;
    case SCIP_STATUS_UNBOUNDED:      statusName = "unbounded"; break;
    case SCIP_STATUS_INFORUNBD:      statusName = "infeasible or unbounded"; break;
    case SCIP_STATUS_USERINTERRUPT:  statusName = "user interrupt"; break;
    case SCIP_STATUS_TERMINATE:      statusName = "terminate"; break;
    case SCIP_STATUS_NODELIMIT:      statusName = "node limit"; break;
    case SCIP_STATUS_TOTALNODELIMIT: statusName = "total node limit"; break;
    case SCIP_STATUS_STALLNODELIMIT: statusName = "stall node limit"; break;
    case SCIP_STATUS_TIMELIMIT:      statusName = "time limit"; break;
    case SCIP_STATUS_MEMLIMIT:       statusName = "memory limit"; break;
    case SCIP_STATUS_GAPLIMIT:       statusName = "gap limit"; break;
    case SCIP_STATUS_SOLLIMIT:       statusName = "solution limit"; break;
    case SCIP_STATUS_BESTSOLLIMIT:   statusName = "best solution limit"; break;
    // SCIP_STATUS_PRIMALLIMIT was introduced in SCIP 9.1 and SCIP 10 is the
    // version required by the build, so it is always defined.
    case SCIP_STATUS_PRIMALLIMIT:    statusName = "primal limit"; break;
    case SCIP_STATUS_RESTARTLIMIT:   statusName = "restart limit"; break;
    default:                         statusName = "unknown"; break;
  }

  OSS oss;
  oss << statusName << " nodes=" << iterationNumber_;
  // For a nonlinear problem the SCIP objective is the auxiliary variable z:
  // without a relaxation of the black-box terms its bounds are not meaningful,
  // so only report them for the linear path where they are exact.
  // The bound and gap accessors are only valid from the presolving stage on
  if (core_.isLinear() && hasSolution_ && (SCIPgetStage(scip_) >= SCIP_STAGE_PRESOLVING) && (SCIPgetStage(scip_) <= SCIP_STAGE_SOLVED))
    oss << " primal=" << SCIPgetPrimalbound(scip_)
        << " dual=" << SCIPgetDualbound(scip_)
        << " gap=" << SCIPgetGap(scip_);
  if (!evaluationErrorMessage_.empty())
    oss << " error=" << evaluationErrorMessage_;
  return oss;
}

/* Stop SCIP when a cooperative limit is reached */
Bool SCIPProblem::checkLimits()
{
  Bool allowed = true;
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  const Scalar timeDuration = std::chrono::duration<Scalar>(t1 - t0_).count();
  if ((maximumTimeDuration_ > 0.0) && (timeDuration > maximumTimeDuration_))
  {
    timeLimitReached_ = true;
    allowed = false;
  }
  if (allowed)
    // Poll the stop callback and the cooperative budgets. checkTermination()
    // sets the time/stop flags, checkBudget() enforces the exact call budget.
    allowed = core_.checkTermination() && core_.checkBudget();
  if (!allowed)
  {
    if (core_.isTimeOut() || timeLimitReached_)
      timeLimitReached_ = true;
    else if (!core_.isStopped())
      // The call budget is the only remaining reason to stop
      callLimitReached_ = true;
  }
  if (!allowed && (scip_ != nullptr))
    SCIPinterruptSolve(scip_);
  return allowed;
}

/* Point stored in the children of an expression */
Point SCIPProblem::getEvalPoint(SCIP_EXPR * expr, const Bool withObjectiveVariable)
{
  const int numberOfChildren = SCIPexprGetNChildren(expr);
  SCIP_EXPR ** children = SCIPexprGetChildren(expr);
  const int offset = withObjectiveVariable ? 1 : 0;
  Point x(numberOfChildren - offset);
  for (int i = offset; i < numberOfChildren; ++ i)
    x[i - offset] = SCIPexprGetEvalValue(children[i]);
  return x;
}

void SCIPProblem::setEvaluationError(const String & message)
{
  evaluationErrorMessage_ = message;
}

/* Expression evaluation callback */
SCIP_RETCODE SCIPProblem::evalExpr(::SCIP * /* scip */, SCIP_EXPR * expr, SCIP_Real * value, SCIP_SOL * /* sol */)
{
  FunctionData * data = reinterpret_cast<FunctionData *>(SCIPexprGetData(expr));
  if ((data == nullptr) || (data->owner == nullptr))
    return SCIP_ERROR;
  try
  {
    const Bool objective = (data->kind == FunctionKind::OBJECTIVE);
    const Point x(getEvalPoint(expr, objective));
    Scalar result = 0.0;
    if (objective)
    {
      const Bool evaluated = data->owner->core_.evaluateObjective(x, result);
      // A genuine failure in the user objective is an evaluation error, even
      // when a cooperative limit is already pending: dropping it would hand
      // SCIP the initial result as a valid objective value.
      if (!evaluated && data->owner->core_.hasObjectiveEvaluationFailed())
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      // A false return with a valid value only signals a cooperative limit:
      // the recorded value is used and checkLimits() interrupts the solve.
      // children[0] is the auxiliary variable z
      *value = result - SCIPexprGetEvalValue(SCIPexprGetChildren(expr)[0]);
    }
    else
    {
      if (!data->owner->core_.evaluateConstraintMarginal(data->marginalIndex, x, result))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      *value = result;
    }
    data->owner->checkLimits();
    return SCIP_OKAY;
  }
  catch (const std::exception & exc)
  {
    data->owner->setEvaluationError(exc.what());
    return SCIP_ERROR;
  }
}

/* Backward derivative callback */
SCIP_RETCODE SCIPProblem::bwdiffExpr(::SCIP * /* scip */, SCIP_EXPR * expr, int childIndex, SCIP_Real * value)
{
  FunctionData * data = reinterpret_cast<FunctionData *>(SCIPexprGetData(expr));
  if ((data == nullptr) || (data->owner == nullptr))
    return SCIP_ERROR;
  try
  {
    const Bool objective = (data->kind == FunctionKind::OBJECTIVE);
    if (objective && (childIndex == 0))
    {
      // d(f(x) - z)/dz
      *value = -1.0;
      return SCIP_OKAY;
    }

    const Point x(getEvalPoint(expr, objective));
    Matrix gradient;
    if (objective)
    {
      if (!data->owner->core_.evaluateObjectiveGradient(x, gradient))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      *value = gradient(childIndex - 1, 0);
    }
    else
    {
      if (!data->owner->core_.evaluateConstraintMarginalGradient(data->marginalIndex, x, gradient))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      *value = gradient(childIndex, 0);
    }
    return SCIP_OKAY;
  }
  catch (const std::exception & exc)
  {
    data->owner->setEvaluationError(exc.what());
    return SCIP_ERROR;
  }
}

/* Forward derivative callback */
SCIP_RETCODE SCIPProblem::fwdiffExpr(::SCIP * /* scip */, SCIP_EXPR * expr, SCIP_Real * dot, SCIP_SOL * /* direction */)
{
  FunctionData * data = reinterpret_cast<FunctionData *>(SCIPexprGetData(expr));
  if ((data == nullptr) || (data->owner == nullptr))
    return SCIP_ERROR;
  try
  {
    const Bool objective = (data->kind == FunctionKind::OBJECTIVE);
    const Point x(getEvalPoint(expr, objective));
    SCIP_EXPR ** children = SCIPexprGetChildren(expr);

    Matrix gradient;
    if (objective)
    {
      // The objective expression is f(x) - z: d/dz = -1 and d/dx_i = df/dx_i
      if (!data->owner->core_.evaluateObjectiveGradient(x, gradient))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      Scalar dotValue = -SCIPexprGetDot(children[0]);
      for (int i = 0; i < static_cast<int>(x.getDimension()); ++ i)
        dotValue += gradient(i, 0) * SCIPexprGetDot(children[i + 1]);
      *dot = dotValue;
    }
    else
    {
      if (!data->owner->core_.evaluateConstraintMarginalGradient(data->marginalIndex, x, gradient))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
      Scalar dotValue = 0.0;
      for (int i = 0; i < static_cast<int>(x.getDimension()); ++ i)
        dotValue += gradient(i, 0) * SCIPexprGetDot(children[i]);
      *dot = dotValue;
    }
    return SCIP_OKAY;
  }
  catch (const std::exception & exc)
  {
    data->owner->setEvaluationError(exc.what());
    return SCIP_ERROR;
  }
}

/* Backward-forward derivative callback (Hessian times a direction) */
SCIP_RETCODE SCIPProblem::bwfwdiffExpr(::SCIP * /* scip */, SCIP_EXPR * expr, int childIndex,
                                       SCIP_Real * bardot, SCIP_SOL * /* direction */)
{
  FunctionData * data = reinterpret_cast<FunctionData *>(SCIPexprGetData(expr));
  if ((data == nullptr) || (data->owner == nullptr))
    return SCIP_ERROR;
  try
  {
    const Bool objective = (data->kind == FunctionKind::OBJECTIVE);
    if (objective && (childIndex == 0))
    {
      // The auxiliary variable enters the objective linearly
      *bardot = 0.0;
      return SCIP_OKAY;
    }

    const Point x(getEvalPoint(expr, objective));
    SCIP_EXPR ** children = SCIPexprGetChildren(expr);
    SymmetricMatrix hessian;
    const UnsignedInteger offset = objective ? 1 : 0;
    if (objective)
    {
      if (!data->owner->core_.evaluateObjectiveHessian(x, hessian))
      {
        data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
        return SCIP_ERROR;
      }
    }
    else
    {
      const UnsignedInteger equalityDimension = data->owner->core_.getEqualityDimension();
      SymmetricTensor tensor;
      if (data->marginalIndex < equalityDimension)
      {
        if (!data->owner->core_.evaluateEqualityConstraintHessian(x, tensor))
        {
          data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
          return SCIP_ERROR;
        }
        hessian = tensor.getSheet(data->marginalIndex);
      }
      else
      {
        if (!data->owner->core_.evaluateInequalityConstraintHessian(x, tensor))
        {
          data->owner->setEvaluationError(data->owner->core_.getLastErrorMessage());
          return SCIP_ERROR;
        }
        hessian = tensor.getSheet(data->marginalIndex - equalityDimension);
      }
    }

    Scalar bardotValue = 0.0;
    for (UnsignedInteger i = 0; i < x.getDimension(); ++ i)
      bardotValue += hessian(i, childIndex - offset) * SCIPexprGetDot(children[i + offset]);
    *bardot = bardotValue;
    return SCIP_OKAY;
  }
  catch (const std::exception & exc)
  {
    data->owner->setEvaluationError(exc.what());
    return SCIP_ERROR;
  }
}

/* Expression data copy callback */
SCIP_RETCODE SCIPProblem::copyData(::SCIP * /* targetSCIP */, SCIP_EXPRHDLR * /* targetExprhdlr */,
                                   SCIP_EXPRDATA ** targetData,
                                   ::SCIP * /* sourceSCIP */, SCIP_EXPR * sourceExpr)
{
  const FunctionData * data = reinterpret_cast<const FunctionData *>(SCIPexprGetData(sourceExpr));
  *targetData = (data != nullptr) ? reinterpret_cast<SCIP_EXPRDATA *>(new FunctionData(*data)) : nullptr;
  return SCIP_OKAY;
}

/* Expression data free callback */
SCIP_RETCODE SCIPProblem::freeData(::SCIP * /* scip */, SCIP_EXPR * expr)
{
  delete reinterpret_cast<FunctionData *>(SCIPexprGetData(expr));
  SCIPexprSetData(expr, nullptr);
  return SCIP_OKAY;
}

/* Catch the node events during the initialization of the solving process */
SCIP_RETCODE SCIPProblem::stopEventInit(::SCIP * scip, SCIP_EVENTHDLR * eventhdlr)
{
  return SCIPcatchEvent(scip, SCIP_EVENTTYPE_NODEFOCUSED, eventhdlr, nullptr, nullptr);
}

/* Poll the stop callback and the time budget at each node */
SCIP_RETCODE SCIPProblem::stopEventExec(::SCIP * /* scip */, SCIP_EVENTHDLR * eventhdlr,
                                        SCIP_EVENT * /* event */, SCIP_EVENTDATA * /* eventdata */)
{
  SCIPProblem * owner = reinterpret_cast<SCIPProblem *>(SCIPeventhdlrGetData(eventhdlr));
  if (owner != nullptr)
    owner->checkLimits();
  return SCIP_OKAY;
}

/* Release every SCIP object */
void SCIPProblem::release()
{
  if (scip_ == nullptr)
    return;

  if (objectiveVariable_ != nullptr)
  {
    SCIPreleaseVar(scip_, &objectiveVariable_);
    objectiveVariable_ = nullptr;
  }
  for (SCIP_VAR * & variable : variables_)
    if (variable != nullptr)
    {
      SCIPreleaseVar(scip_, &variable);
      variable = nullptr;
    }
  variables_.clear();

  for (SCIP_EXPR * & expr : variableExpressions_)
    if (expr != nullptr)
    {
      SCIPreleaseExpr(scip_, &expr);
      expr = nullptr;
    }
  variableExpressions_.clear();

  SCIPfree(&scip_);
  scip_ = nullptr;
  exprhdlr_ = nullptr;
  stopEventhdlr_ = nullptr;
}

/* Accessors */
Sample SCIPProblem::getInputHistory() const
{
  return core_.getInputHistory();
}

Sample SCIPProblem::getOutputHistory() const
{
  return core_.getOutputHistory();
}

UnsignedInteger SCIPProblem::getGradientCallsNumber() const
{
  return core_.getGradientCallsNumber();
}

UnsignedInteger SCIPProblem::getHessianCallsNumber() const
{
  return core_.getHessianCallsNumber();
}

Bool SCIPProblem::isLinear() const
{
  return core_.isLinear();
}

Bool SCIPProblem::hasEqualityConstraint() const
{
  return core_.hasEqualityConstraint();
}

Sample SCIPProblem::computeConstraintErrorHistory(const Sample & inputHistory) const
{
  return core_.computeConstraintErrorHistory(inputHistory);
}

Bool SCIPProblem::hasInequalityConstraint() const
{
  return core_.hasInequalityConstraint();
}

Function SCIPProblem::getEqualityConstraint() const
{
  return core_.getEqualityConstraint();
}

Function SCIPProblem::getInequalityConstraint() const
{
  return core_.getInequalityConstraint();
}

OptimizationProblem SCIPProblem::getNormalizedProblem() const
{
  return core_.getNormalizedProblem();
}

Bool SCIPProblem::getTimeOut() const
{
  return core_.isTimeOut() || timeLimitReached_;
}

Bool SCIPProblem::getCallLimitReached() const
{
  return core_.isCallLimitReached() || callLimitReached_;
}

Bool SCIPProblem::getStopped() const
{
  return core_.isStopped();
}

Bool SCIPProblem::hasSolution() const
{
  return hasSolution_;
}

Point SCIPProblem::getOptimalPoint() const
{
  return optimalPoint_;
}

Scalar SCIPProblem::getOptimalValue() const
{
  return optimalValue_;
}

UnsignedInteger SCIPProblem::getIterationNumber() const
{
  return iterationNumber_;
}

OptimizationResult::Status SCIPProblem::getStatus() const
{
  return status_;
}

const String & SCIPProblem::getStatusMessage() const
{
  return statusMessage_;
}

void SCIPProblem::setProgressCallback(OptimizationAlgorithmImplementation::ProgressCallback callBack, void * state)
{
  core_.setProgressCallback(callBack, state);
}

void SCIPProblem::setStopCallback(OptimizationAlgorithmImplementation::StopCallback callBack, void * state)
{
  core_.setStopCallback(callBack, state);
}

#endif /* OPENTURNS_HAVE_SCIP */

CLASSNAMEINIT(SCIP)

static const Factory<SCIP> Factory_SCIP;

/* Default constructor */
SCIP::SCIP()
  : OptimizationAlgorithmImplementation()
{
  // One branch-and-bound node per iteration: MIP needs a much larger budget
  // than the default number of iterations of the smooth solvers.
  setMaximumCallsNumber(ResourceMap::GetAsUnsignedInteger("SCIP-DefaultMaximumCallsNumber"));
  setMaximumIterationNumber(ResourceMap::GetAsUnsignedInteger("SCIP-DefaultMaximumIterationNumber"));
}

/* Constructor with parameters */
SCIP::SCIP(const OptimizationProblem & problem)
  : OptimizationAlgorithmImplementation(problem)
{
  setMaximumCallsNumber(ResourceMap::GetAsUnsignedInteger("SCIP-DefaultMaximumCallsNumber"));
  setMaximumIterationNumber(ResourceMap::GetAsUnsignedInteger("SCIP-DefaultMaximumIterationNumber"));
  checkProblem(getProblem());
}

/* Name and version of the LP solver embedded in the SCIP library */
String SCIP::GetLPsolver()
{
#ifdef OPENTURNS_HAVE_SCIP
  return SCIPlpiGetSolverName();
#else
  return "";
#endif
}

/* Names of the NLP solvers embedded in the SCIP library */
Description SCIP::GetNLPsolvers()
{
  Description nlpSolvers;
#ifdef OPENTURNS_HAVE_SCIP
  // The NLP solvers are plugins, they show up once the default ones are included
  ::SCIP * scip = nullptr;
  if (SCIPcreate(&scip) == SCIP_OKAY && scip != nullptr)
  {
    if (SCIPincludeDefaultPlugins(scip) == SCIP_OKAY)
    {
      const int numberOfNlpis = SCIPgetNNlpis(scip);
      ::SCIP_NLPI ** nlpis = SCIPgetNlpis(scip);
      for (int i = 0; i < numberOfNlpis; ++ i)
        nlpSolvers.add(SCIPnlpiGetName(nlpis[i]));
    }
    SCIPfree(&scip);
  }
#endif
  return nlpSolvers;
}

/* Virtual constructor */
SCIP * SCIP::clone() const
{
  return new SCIP(*this);
}

/* Check whether this problem can be solved by this solver */
void SCIP::checkProblem(const OptimizationProblem & problem) const
{
  // Cannot solve multi-objective problems
  if (problem.hasMultipleObjective())
    throw InvalidArgumentException(HERE) << "SCIP does not support multi-objective optimization";

  // No LeastSquaresProblem / NearestPointProblem
  if (problem.hasResidualFunction() || problem.hasLevelFunction())
    throw InvalidArgumentException(HERE) << "SCIP does not support least squares or nearest point problems";
}

/* Performs the actual computation */
void SCIP::run()
{
  result_ = OptimizationResult(getProblem());
#ifdef OPENTURNS_HAVE_SCIP
  const UnsignedInteger dimension = getProblem().getDimension();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "No problem has been set.";
  checkProblem(getProblem());

  // Check the starting point, an empty one means no warm start
  const Point startingPoint(getStartingPoint());
  if ((startingPoint.getDimension() != 0) && (startingPoint.getDimension() != dimension))
    throw InvalidArgumentException(HERE) << "Invalid starting point dimension (" << startingPoint.getDimension()
                                         << "), expected " << dimension;

  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  SCIPProblem scipProblem(getProblem(), startingPoint,
                          getMaximumCallsNumber(), getMaximumTimeDuration(),
                          getMaximumIterationNumber(), getMaximumConstraintError(), t0);
  scipProblem.setProgressCallback(progressCallback_.first, progressCallback_.second);
  scipProblem.setStopCallback(stopCallback_.first, stopCallback_.second);
  scipProblem.run();

  const Sample inputHistory(scipProblem.getInputHistory());
  try
  {
    if (inputHistory.getSize() > 0)
    {
      if (scipProblem.isLinear())
        setResultFromEvaluationHistoryFromConstraintErrors(inputHistory, scipProblem.getOutputHistory(),
                                                           scipProblem.computeConstraintErrorHistory(inputHistory));
      else
        setResultFromEvaluationHistory(inputHistory, scipProblem.getOutputHistory(),
                                       scipProblem.hasInequalityConstraint() ? scipProblem.getInequalityConstraint()(inputHistory) : Sample(),
                                       scipProblem.hasEqualityConstraint() ? scipProblem.getEqualityConstraint()(inputHistory) : Sample(),
                                       scipProblem.getNormalizedProblem());
    }
  }
  catch (const InvalidArgumentException &)
  {
    // No feasible point has been evaluated, the SCIP incumbent is reported below
  }

  // Report the SCIP incumbent when the history does not contain it
  if (scipProblem.hasSolution() && (result_.getOptimalPoint().getDimension() == 0))
  {
    result_.setOptimalPoint(scipProblem.getOptimalPoint());
    result_.setOptimalValue(Point(1, scipProblem.getOptimalValue()));
  }

  OptimizationResult::Status status = scipProblem.getStatus();
  if ((status == OptimizationResult::SUCCESS) && (result_.getOptimalPoint().getDimension() == 0))
    status = OptimizationResult::FAILURE;
  result_.setStatus(status);
  result_.setStatusMessage(scipProblem.getStatusMessage());
  result_.setIterationNumber(scipProblem.getIterationNumber());
  result_.setGradientCallsNumber(scipProblem.getGradientCallsNumber());
  result_.setHessianCallsNumber(scipProblem.getHessianCallsNumber());
  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  result_.setTimeDuration(std::chrono::duration<Scalar>(t1 - t0).count());

  if (result_.getStatus() != OptimizationResult::SUCCESS)
  {
    if (getCheckStatus())
      throw InternalException(HERE) << "Solving problem by SCIP method failed (" << result_.getStatusMessage() << ")";
    else
      LOGWARN(OSS() << "SCIP algorithm failed. The error message is " << result_.getStatusMessage());
  }
#else
  result_.setStatus(OptimizationResult::FAILURE);
  throw NotYetImplementedException(HERE) << "No SCIP support";
#endif
}

/* Description of object */
String SCIP::__str__(const String &) const
{
  OSS oss(false);
  oss << "class=" << getClassName();
  return oss;
}

String SCIP::__repr__() const
{
  OSS oss(false);
  oss << __str__();
  oss << "\noptions=\n";

  // List user-defined options
  const std::vector<String> keys(ResourceMap::GetKeys());
  for (const String & key : keys)
    if ((key.substr(0, 5) == "SCIP-") && (key != "SCIP-DefaultMaximumCallsNumber")
        && (key != "SCIP-DefaultMaximumIterationNumber"))
    {
      const String optionName(key.substr(5));
      const String type(ResourceMap::GetType(key));
      if (type == "str")
        oss << optionName << "=" << ResourceMap::GetAsString(key) << "\n";
      else if (type == "float")
        oss << optionName << "=" << ResourceMap::GetAsScalar(key) << "\n";
      else if (type == "int")
        oss << optionName << "=" << ResourceMap::GetAsUnsignedInteger(key) << "\n";
      else if (type == "bool")
        oss << optionName << "=" << ResourceMap::GetAsBool(key) << "\n";
      else
        throw InvalidArgumentException(HERE) << "Unsupported type " << type << " for SCIP option " << optionName;
    }

  return oss;
}

/* Method save() stores the object through the StorageManager */
void SCIP::save(Advocate & adv) const
{
  OptimizationAlgorithmImplementation::save(adv);
}

/* Method load() reloads the object from the StorageManager */
void SCIP::load(Advocate & adv)
{
  OptimizationAlgorithmImplementation::load(adv);
}

END_NAMESPACE_OPENTURNS
