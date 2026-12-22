//                                               -*- C++ -*-
/**
 *  @brief OptimizationResult implements the result of an algorithm for solving an optimization problem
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
#ifndef OPENTURNS_OPTIMIZATIONRESULT_HXX
#define OPENTURNS_OPTIMIZATIONRESULT_HXX

#include "openturns/OTprivate.hxx"
#include "openturns/PersistentObject.hxx"
#include "openturns/OptimizationProblem.hxx"

BEGIN_NAMESPACE_OPENTURNS


/**
 * @class OptimizationResult
 * OptimizationResult stores the optimization result
 */
class OT_API OptimizationResult
  : public PersistentObject
{
  CLASSNAME

  // Make the OptimizationAlgorithmImplementation class friend in order to allow them to use protected methods
  friend class OptimizationAlgorithmImplementation;
  // TEMPORARY: direct access to error histories to avoid deprecated getters, remove with them
  friend class MultiStart;

public:
  typedef Collection<Sample> SampleCollection;

  /** Default constructor */
  OptimizationResult();

  /** Default constructor */
  explicit OptimizationResult(const OptimizationProblem & problem);

  /** Virtual constructor */
  OptimizationResult * clone() const override;

  /** Optimal point accessor */
  void setOptimalPoint(const Point & optimalPoint);
  Point getOptimalPoint() const;

  /** Optimal value accessor */
  void setOptimalValue(const Point & optimalValue);
  Point getOptimalValue() const;

  /** Final points accessor */
  void setFinalPoints(const Sample & finalPoints);
  Sample getFinalPoints() const;

  /** Final values accessor */
  void setFinalValues(const Sample & finalValues);
  Sample getFinalValues() const;

  /** Calls number accessor */
  void setCallsNumber(const UnsignedInteger callsNumber);
  UnsignedInteger getCallsNumber() const;

  /** Gradient calls number accessor */
  void setGradientCallsNumber(const UnsignedInteger gradientCallsNumber);
  UnsignedInteger getGradientCallsNumber() const;

  /** Hessian calls number accessor */
  void setHessianCallsNumber(const UnsignedInteger hessianCallsNumber);
  UnsignedInteger getHessianCallsNumber() const;

  /** Iteration number accessor */
  void setIterationNumber(const UnsignedInteger iterationNumber);
  UnsignedInteger getIterationNumber() const;

  /** Absolute error accessor */
  void setAbsoluteError(const Scalar absoluteError);
  Scalar getAbsoluteError() const;
  /** Absolute error history accessor
      @deprecated
   */
  Sample getAbsoluteErrorHistory() const;

  /** Relative error accessor */
  void setRelativeError(const Scalar relativeError);
  Scalar getRelativeError() const;
  /** Relative error history accessor
      @deprecated
   */
  Sample getRelativeErrorHistory() const;

  /** Residual error accessor */
  void setResidualError(const Scalar residualError);
  Scalar getResidualError() const;
  /** Residual error history accessor
      @deprecated
   */
  Sample getResidualErrorHistory() const;

  /** Constraint error accessor */
  void setConstraintError(const Scalar constraintError);
  Scalar getConstraintError() const;
  /** Constraint error history accessor
      @deprecated
   */
  Sample getConstraintErrorHistory() const;

  /** Input / output sample accessor */
  Sample getInputSample() const;
  Sample getOutputSample() const;

  /** Problem accessor */
  void setProblem(const OptimizationProblem & problem);
  OptimizationProblem getProblem() const;

  /** Computes the Lagrange multipliers associated with the constraints */
  Point computeLagrangeMultipliers() const;
  Point computeLagrangeMultipliers(const Point & x) const;

  /** String converter */
  String __repr__() const override;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

  /** Incremental history storage */
  void store(const Point & inP,
             const Point & outP,
             const Scalar absoluteError,
             const Scalar relativeError,
             const Scalar residualError,
             const Scalar constraintError, const Scalar maximumConstraintError = 0.0);

  /** Draw error history graph
      @deprecated
   */
  Graph drawErrorHistory() const;

  /** Draw optimal value graph */
  Graph drawOptimalValueHistory() const;

  /** Pareto fronts accessor */
  void setParetoFrontsIndices(const IndicesCollection & indices);
  IndicesCollection getParetoFrontsIndices() const;

  /** Status message accessor */
  void setStatusMessage(const String & statusMessage);
  String getStatusMessage() const;

  /** Status accessor */
  enum Status {SUCCESS, FAILURE, TIMEOUT, INTERRUPTION, MAXIMUMCALLS};
  void setStatus(const UnsignedInteger status);
  UnsignedInteger getStatus() const;

  /** Elapsed time accessor */
  void setTimeDuration(const Scalar time);
  Scalar getTimeDuration() const;

private:
  Point optimalPoint_;
  Point optimalValue_;
  UnsignedInteger callsNumber_ = 0; // Number of function calls
  UnsignedInteger gradientCallsNumber_ = 0; // Number of gradient calls
  UnsignedInteger hessianCallsNumber_ = 0; // Number of hessian calls
  UnsignedInteger iterationNumber_ = 0; // Number of outermost iterations (in case of nested iterations)
  Scalar time_ = 0.0;
  Scalar absoluteError_ = -1.0; /**< Value of ||x_n - x_{n-1}|| */
  Scalar relativeError_ = -1.0; /**< Value of ||x_n - x_{n-1}|| / ||x_n|| */
  Scalar residualError_ = -1.0; /**< Value of ||objectiveFunction(x_n) - objectiveFunction(x_{n-1})|| */
  Scalar constraintError_ = -1.0; /**< Value of ||constraints(x_n)|| for the active constraints */
  Sample absoluteErrorHistory_;
  Sample relativeErrorHistory_;
  Sample residualErrorHistory_;
  Sample constraintErrorHistory_;
  Sample inputHistory_;
  Sample outputHistory_;
  OptimizationProblem problem_;

  Sample finalPoints_;
  Sample finalValues_;

  // for multi-objective optimization
  IndicesCollection paretoFrontsIndices_;

  String statusMessage_;
  UnsignedInteger status_ = SUCCESS;

}; // class OptimizationResult


END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_OPTIMIZATIONRESULT_HXX */

