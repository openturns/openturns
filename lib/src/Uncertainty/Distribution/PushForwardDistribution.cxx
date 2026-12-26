//                                               -*- C++
/**
 *  @brief The PushForwardDistribution distribution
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
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <utility>
#include "openturns/PushForwardDistribution.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Brent.hxx"
#include "openturns/ComposedFunction.hxx"
#include "openturns/CompositeDistribution.hxx"
#include "openturns/ConstantFunction.hxx"
#include "openturns/EvaluationImplementation.hxx"
#include "openturns/Exception.hxx"
#include "openturns/FiniteDifferenceGradient.hxx"
#include "openturns/FiniteDifferenceHessian.hxx"
#include "openturns/GaussKronrod.hxx"
#include "openturns/GaussLegendre.hxx"
#include "openturns/Histogram.hxx"
#include "openturns/IdentityFunction.hxx"
#include "openturns/IndependentCopula.hxx"
#include "openturns/IntervalMesher.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/NestedQuadrature.hxx"
#include "openturns/LeastSquaresEquationsSolver.hxx"
#include "openturns/LevelSetContinuation.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/MarginalGradient.hxx"
#include "openturns/MarginalHessian.hxx"
#include "openturns/MultiStart.hxx"
#include "openturns/OptimizationAlgorithm.hxx"
#include "openturns/OptimizationProblem.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SimplicialCubature.hxx"
#include "openturns/HaltonSequence.hxx"
#include "openturns/LowDiscrepancySequence.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/SquareMatrix.hxx"
#include "openturns/SymbolicFunction.hxx"
#include "openturns/TruncatedDistribution.hxx"
#include "openturns/Uniform.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(PushForwardDistribution)

static const Factory<PushForwardDistribution> Factory_PushForwardDistribution;

namespace PushForwardDistributionFunctions
{

/**
 * Integrand of the co-area formula for a fibre of any dimension: the density
 * of the antecedent at the point u(t) = origin + kernel * t of the fibre
 * f(u) = point, divided by the p-dimensional Jacobian. The columns of the
 * kernel form an orthonormal basis of the kernel of the Jacobian matrix (a
 * single column for a one dimensional fibre), so that the Hausdorff element
 * along the fibre is exactly the Lebesgue element dt and no metric factor is
 * needed in the integrand.
 */
class CoAreaIntegrand: public EvaluationImplementation
{
public:
  CoAreaIntegrand(const Point & origin,
                  const Matrix & kernel,
                  const Distribution & antecedent,
                  const Scalar jacobian)
    : EvaluationImplementation()
    , origin_(origin)
    , kernel_(kernel)
    , antecedent_(antecedent)
    , jacobian_(jacobian)
  {
    // Nothing to do
  }

  CoAreaIntegrand * clone() const override
  {
    return new CoAreaIntegrand(*this);
  }

  Bool isParallel() const override
  {
    return antecedent_.getImplementation()->isParallel();
  }

  Point operator() (const Point & parameter) const override
  {
    const Point x(origin_ + kernel_ * parameter);
    const Scalar antecedentPDF = antecedent_.computePDF(x);
    // Outside the support of the antecedent the fibre carries no mass.
    if (!(antecedentPDF > 0.0))
      return Point(1, 0.0);
    return Point(1, antecedentPDF / jacobian_);
  }

  UnsignedInteger getInputDimension() const override
  {
    return kernel_.getNbColumns();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

private:
  Point origin_;
  Matrix kernel_;
  Distribution antecedent_;
  Scalar jacobian_;
}; // CoAreaIntegrand

/**
 * Integrand of the co-area formula on a level surface f(x) = level of a
 * scalar function f: R^3 -> R. The surface mesh supplies the Hausdorff
 * element, so the integrand only has to divide the antecedent density by the
 * norm of the gradient. When the function does not provide an analytical
 * gradient, a centered finite difference fallback is used. A vanishing
 * gradient is a critical point of the map: the co-area factor is singular
 * there, and the shared flag lets the caller return an infinite density.
 */
class NonlinearCoAreaSurfaceIntegrand: public EvaluationImplementation
{
public:
  NonlinearCoAreaSurfaceIntegrand(const Distribution & antecedent,
                                  const Function & function,
                                  const std::shared_ptr<std::atomic<Bool>> & singular)
    : EvaluationImplementation()
    , antecedent_(antecedent)
    , function_(function)
    , singular_(singular)
  {
    // Nothing to do
  }

  NonlinearCoAreaSurfaceIntegrand * clone() const override
  {
    return new NonlinearCoAreaSurfaceIntegrand(*this);
  }

  Bool isParallel() const override
  {
    return function_.getImplementation()->isParallel() && antecedent_.getImplementation()->isParallel();
  }

  Point operator() (const Point & point) const override
  {
    const Scalar antecedentPDF = antecedent_.computePDF(point);
    // Outside the support of the antecedent the level surface carries no mass.
    if (!(antecedentPDF > 0.0))
      return Point(1, 0.0);
    const Scalar gradientNorm = computeGradientNorm(point);
    if (!std::isfinite(gradientNorm) || !(gradientNorm > 0.0))
    {
      singular_->store(true);
      return Point(1, 0.0);
    }
    return Point(1, antecedentPDF / gradientNorm);
  }

  UnsignedInteger getInputDimension() const override
  {
    return function_.getInputDimension();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }


private:
  Scalar computeGradientNorm(const Point & point) const
  {
    // Prefer the analytical gradient of the function when it is available.
    try
    {
      const Matrix gradientMatrix(function_.gradient(point));
      if ((gradientMatrix.getNbRows() == point.getSize()) && (gradientMatrix.getNbColumns() == 1))
      {
        Scalar squaredNorm = 0.0;
        for (UnsignedInteger i = 0; i < point.getSize(); ++i)
          squaredNorm += gradientMatrix(i, 0) * gradientMatrix(i, 0);
        return std::sqrt(squaredNorm);
      }
    }
    catch (const Exception &)
    {
      // Fall through to the finite difference approximation
    }
    // Centered finite differences for a function without an analytical
    // gradient. The step is relative to the magnitude of the evaluation point
    // so that it remains meaningful for coordinates far from the origin.
    const Scalar step = std::sqrt(SpecFunc::ScalarEpsilon) * std::max(1.0, point.norm());
    Point plusPoint(point);
    Point minusPoint(point);
    Scalar squaredNorm = 0.0;
    for (UnsignedInteger i = 0; i < point.getSize(); ++i)
    {
      plusPoint[i] += step;
      minusPoint[i] -= step;
      Scalar plusValue = 0.0;
      Scalar minusValue = 0.0;
      try
      {
        plusValue = function_(plusPoint)[0];
        minusValue = function_(minusPoint)[0];
      }
      catch (const Exception &)
      {
        return 0.0;
      }
      const Scalar derivative = (plusValue - minusValue) / (2.0 * step);
      squaredNorm += derivative * derivative;
      plusPoint[i] = point[i];
      minusPoint[i] = point[i];
    }
    return std::sqrt(squaredNorm);
  }

  Distribution antecedent_;
  Function function_;
  std::shared_ptr<std::atomic<Bool>> singular_;
}; // NonlinearCoAreaSurfaceIntegrand

/**
 * Integrand of the co-area formula along a curve f(x) = point for a map
 * f: R^n -> R^{n-1}. The segment supplies the Hausdorff element, so the
 * integrand is the antecedent density multiplied by the segment length and
 * divided by the (n - 1)-dimensional Jacobian of f. The latter is the norm of
 * the generalized cross product of the n - 1 gradient vectors, i.e. the norm
 * of the vector of signed (n - 1) x (n - 1) minors. A rank deficient Jacobian
 * is a critical point of the map: the co-area factor is singular there, and
 * the shared flag lets the caller return an infinite density. When the
 * function does not provide an analytical gradient, a centered finite
 * difference fallback is used.
 */
class NonlinearCoAreaCurveIntegrand: public EvaluationImplementation
{
public:
  NonlinearCoAreaCurveIntegrand(const Point & origin,
                                const Point & direction,
                                const Distribution & antecedent,
                                const Function & function,
                                const std::shared_ptr<std::atomic<Bool>> & singular)
    : EvaluationImplementation()
    , origin_(origin)
    , direction_(direction)
    , length_(direction.norm())
    , antecedent_(antecedent)
    , function_(function)
    , singular_(singular)
  {
    // Nothing to do
  }

  NonlinearCoAreaCurveIntegrand * clone() const override
  {
    return new NonlinearCoAreaCurveIntegrand(*this);
  }

  Bool isParallel() const override
  {
    return function_.getImplementation()->isParallel() && antecedent_.getImplementation()->isParallel();
  }

  Point operator() (const Point & parameter) const override
  {
    const Point point(origin_ + parameter[0] * direction_);
    const Scalar antecedentPDF = antecedent_.computePDF(point);
    // Outside the support of the antecedent the curve carries no mass.
    if (!(antecedentPDF > 0.0))
      return Point(1, 0.0);
    const Scalar jacobian = computeJacobian(point);
    if (!std::isfinite(jacobian) || !(jacobian > 0.0))
    {
      singular_->store(true);
      return Point(1, 0.0);
    }
    return Point(1, antecedentPDF * length_ / jacobian);
  }

  UnsignedInteger getInputDimension() const override
  {
    return 1;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }


private:
  Scalar computeJacobian(const Point & point) const
  {
    const UnsignedInteger inputDimension = point.getSize();
    const UnsignedInteger outputDimension = function_.getOutputDimension();
    if ((inputDimension < 2) || (outputDimension + 1 != inputDimension))
      return 0.0;
    Matrix gradientMatrix;
    Bool hasGradient = false;
    // Prefer the analytical gradient of the function when it is available.
    try
    {
      gradientMatrix = function_.gradient(point);
      hasGradient = (gradientMatrix.getNbRows() == inputDimension)
                    && (gradientMatrix.getNbColumns() == outputDimension);
    }
    catch (const Exception &)
    {
      hasGradient = false;
    }
    if (!hasGradient)
    {
      // Centered finite differences for a function without an analytical
      // gradient. The step is relative to the magnitude of the evaluation point
      // so that it remains meaningful for coordinates far from the origin.
      const Scalar step = std::sqrt(SpecFunc::ScalarEpsilon) * std::max(1.0, point.norm());
      gradientMatrix = Matrix(inputDimension, outputDimension);
      Point plusPoint(point);
      Point minusPoint(point);
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
      {
        plusPoint[i] += step;
        minusPoint[i] -= step;
        Point plusValue;
        Point minusValue;
        try
        {
          plusValue = function_(plusPoint);
          minusValue = function_(minusPoint);
        }
        catch (const Exception &)
        {
          return 0.0;
        }
        for (UnsignedInteger j = 0; j < outputDimension; ++j)
          gradientMatrix(i, j) = (plusValue[j] - minusValue[j]) / (2.0 * step);
        plusPoint[i] = point[i];
        minusPoint[i] = point[i];
      }
    }
    // The gradient matrix returned by the function has the input dimension as
    // rows and the output dimension as columns. Its generalized cross product
    // gives both the co-area factor and the tangent of the fibre.
    return LevelSetContinuation::computeCoAreaFactor(gradientMatrix);
  }

  Point origin_;
  Point direction_;
  Scalar length_;
  Distribution antecedent_;
  Function function_;
  std::shared_ptr<std::atomic<Bool>> singular_;
}; // NonlinearCoAreaCurveIntegrand

/**
 * A half space alpha . t <= beta of the parameter space of a fibre of
 * dimension d >= 2
 */
struct CoAreaConstraint
{
  Point normal;
  Scalar bound;
};

typedef Collection<CoAreaConstraint> CoAreaConstraintCollection;

/**
 * Drop the constraints with a numerically zero normal after checking that
 * they are satisfied, and among constraints with the same normalised
 * direction keep the tightest only. The constraints are stored in the
 * normalised form alpha . t <= beta with ||alpha|| = 1, which leaves them
 * unchanged and makes the comparison of parallel constraints meaningful.
 * Return false when a constraint with a zero normal is violated, i.e. when
 * the fibre does not meet the search box.
 */
Bool pruneCoAreaConstraints(const CoAreaConstraintCollection & constraints,
                            const Scalar feasibilityTolerance,
                            const Scalar constraintTolerance,
                            CoAreaConstraintCollection & pruned)
{
  pruned.clear();
  for (UnsignedInteger i = 0; i < constraints.getSize(); ++i)
  {
    const Point & normal = constraints[i].normal;
    const Scalar norm = normal.norm();
    if (norm <= constraintTolerance)
    {
      // The constraint no longer depends on t: it is either trivially
      // satisfied or it makes the whole fibre empty
      if (constraints[i].bound < -feasibilityTolerance)
        return false;
      continue;
    }
    const Point unitNormal(normal / norm);
    const Scalar unitBound = constraints[i].bound / norm;
    Bool merged = false;
    for (UnsignedInteger j = 0; j < pruned.getSize(); ++j)
    {
      if ((unitNormal - pruned[j].normal).norm() <= constraintTolerance)
      {
        // Same direction: only the tightest bound matters
        if (unitBound < pruned[j].bound)
          pruned[j].bound = unitBound;
        merged = true;
        break;
      }
    }
    if (!merged)
    {
      CoAreaConstraint constraint;
      constraint.normal = unitNormal;
      constraint.bound = unitBound;
      pruned.add(constraint);
    }
  }
  return true;
}

/**
 * Fourier-Motzkin elimination of the coordinate t_level from a system of
 * constraints: the result describes the exact projection of the set
 * {alpha . t <= beta} onto the other coordinates. Return false when the
 * projection is empty.
 */
Bool eliminateCoAreaConstraint(const CoAreaConstraintCollection & constraints,
                               const UnsignedInteger level,
                               const Scalar feasibilityTolerance,
                               const Scalar constraintTolerance,
                               CoAreaConstraintCollection & eliminated)
{
  // alpha . t <= beta with alpha[level] > 0 bounds t_level from above, and
  // alpha[level] < 0 bounds it from below
  CoAreaConstraintCollection lowerBounds(0);
  CoAreaConstraintCollection upperBounds(0);
  CoAreaConstraintCollection independent(0);
  for (UnsignedInteger i = 0; i < constraints.getSize(); ++i)
  {
    const Scalar coefficient = constraints[i].normal[level];
    if (coefficient > constraintTolerance)
      upperBounds.add(constraints[i]);
    else if (coefficient < -constraintTolerance)
      lowerBounds.add(constraints[i]);
    else
      independent.add(constraints[i]);
  }
  // Each upper bound and each lower bound combine into a constraint on the
  // other coordinates by eliminating t_level
  for (UnsignedInteger i = 0; i < upperBounds.getSize(); ++i)
  {
    const Point & upperNormal = upperBounds[i].normal;
    for (UnsignedInteger j = 0; j < lowerBounds.getSize(); ++j)
    {
      const Point & lowerNormal = lowerBounds[j].normal;
      Point normal(upperNormal / upperNormal[level] - lowerNormal / lowerNormal[level]);
      normal[level] = 0.0;
      CoAreaConstraint constraint;
      constraint.normal = normal;
      constraint.bound = upperBounds[i].bound / upperNormal[level] - lowerBounds[j].bound / lowerNormal[level];
      independent.add(constraint);
    }
  }
  return pruneCoAreaConstraints(independent, feasibilityTolerance, constraintTolerance, eliminated);
}

/**
 * Bounds of the coordinate t_level of the fibre when the coordinates
 * t_0, ..., t_{level-1} are fixed to the given prefix, computed from the
 * exact projection of the fibre intersected with the search box onto
 * (t_0, ..., t_level). Return false when the prefix does not belong to the
 * projection, i.e. when the section of the fibre is empty.
 */
Bool computeCoAreaBounds(const CoAreaConstraintCollection & system,
                         const UnsignedInteger level,
                         const Point & prefix,
                         const Scalar feasibilityTolerance,
                         const Scalar constraintTolerance,
                         Scalar & lower,
                         Scalar & upper)
{
  lower = -SpecFunc::MaxScalar;
  upper = SpecFunc::MaxScalar;
  for (UnsignedInteger i = 0; i < system.getSize(); ++i)
  {
    const CoAreaConstraint & constraint = system[i];
    Scalar value = constraint.bound;
    for (UnsignedInteger j = 0; j < level; ++j)
      value -= constraint.normal[j] * prefix[j];
    const Scalar coefficient = constraint.normal[level];
    if (std::abs(coefficient) <= constraintTolerance)
    {
      // The constraint only involves the prefix: a violation means that the
      // section of the fibre is empty
      if (value < -feasibilityTolerance)
        return false;
      continue;
    }
    const Scalar extent = value / coefficient;
    if (coefficient > 0.0)
      upper = std::min(upper, extent);
    else
      lower = std::max(lower, extent);
  }
  return true;
}

/**
 * Bound function of a nested integration level: it returns the lower or the
 * upper bound of t_level given the already integrated coordinates t_0, ...,
 * t_{level-1}. An empty section is returned as the zero length interval
 * [0, 0], in which the quadrature naturally finds no mass.
 */
class CoAreaBoundFunction: public EvaluationImplementation
{
public:
  CoAreaBoundFunction(const CoAreaConstraintCollection & system,
                      const UnsignedInteger level,
                      const Bool upper,
                      const Scalar feasibilityTolerance,
                      const Scalar constraintTolerance)
    : EvaluationImplementation()
    , system_(system)
    , level_(level)
    , upper_(upper)
    , feasibilityTolerance_(feasibilityTolerance)
    , constraintTolerance_(constraintTolerance)
  {
    // Nothing to do
  }

  CoAreaBoundFunction * clone() const override
  {
    return new CoAreaBoundFunction(*this);
  }

  Point operator() (const Point & prefix) const override
  {
    Scalar lower = 0.0;
    Scalar upper = 0.0;
    if (!computeCoAreaBounds(system_, level_, prefix, feasibilityTolerance_, constraintTolerance_, lower, upper))
      return Point(1, 0.0);
    // The two bound functions are evaluated independently by the integration
    // algorithm: clamp the upper one to the lower one so that it never
    // describes a reversed interval, which the quadrature would integrate
    // backwards
    return Point(1, upper_ ? std::max(lower, upper) : lower);
  }

  UnsignedInteger getInputDimension() const override
  {
    return level_;
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

private:
  CoAreaConstraintCollection system_;
  UnsignedInteger level_;
  Bool upper_;
  Scalar feasibilityTolerance_;
  Scalar constraintTolerance_;
}; // CoAreaBoundFunction

/**
 * Drop the constraints with a numerically zero normal after checking that
 * they are satisfied, and among constraints with the same normalised
 * direction keep the tightest only. Every constraint represents the strict
 * inequality normal . t < bound. For a zero-normal constraint 0 < bound, the
 * positivity test is made on the bound itself: an unrelated box-scale
 * tolerance would reject positive slack when the support range is huge.
 * Return false when the system is inconsistent.
 */
Bool pruneStrictCoAreaConstraints(const CoAreaConstraintCollection & constraints,
                                  const Scalar constraintTolerance,
                                  CoAreaConstraintCollection & pruned)
{
  pruned.clear();
  for (UnsignedInteger i = 0; i < constraints.getSize(); ++i)
  {
    const Point & normal = constraints[i].normal;
    const Scalar norm = normal.norm();
    if (norm <= constraintTolerance)
    {
      // 0 < bound: the constraint no longer depends on t
      if (!(constraints[i].bound > 0.0))
        return false;
      continue;
    }
    const Point unitNormal(normal / norm);
    const Scalar unitBound = constraints[i].bound / norm;
    Bool merged = false;
    for (UnsignedInteger j = 0; j < pruned.getSize(); ++j)
    {
      if ((unitNormal - pruned[j].normal).norm() <= constraintTolerance)
      {
        // Same direction: only the tightest bound matters
        if (unitBound < pruned[j].bound)
          pruned[j].bound = unitBound;
        merged = true;
        break;
      }
    }
    if (!merged)
    {
      CoAreaConstraint constraint;
      constraint.normal = unitNormal;
      constraint.bound = unitBound;
      pruned.add(constraint);
    }
  }
  return true;
}

/**
 * Fourier-Motzkin elimination of the coordinate t_level from a system of
 * strict constraints normal . t < bound: the result describes the exact
 * projection of the open set onto the other coordinates. Return false when
 * the projection is empty.
 */
Bool eliminateStrictCoAreaConstraint(const CoAreaConstraintCollection & constraints,
                                     const UnsignedInteger level,
                                     const Scalar constraintTolerance,
                                     CoAreaConstraintCollection & eliminated)
{
  CoAreaConstraintCollection lowerBounds(0);
  CoAreaConstraintCollection upperBounds(0);
  CoAreaConstraintCollection independent(0);
  for (UnsignedInteger i = 0; i < constraints.getSize(); ++i)
  {
    const Scalar coefficient = constraints[i].normal[level];
    if (coefficient > constraintTolerance)
      upperBounds.add(constraints[i]);
    else if (coefficient < -constraintTolerance)
      lowerBounds.add(constraints[i]);
    else
      independent.add(constraints[i]);
  }
  for (UnsignedInteger i = 0; i < upperBounds.getSize(); ++i)
  {
    const Point & upperNormal = upperBounds[i].normal;
    for (UnsignedInteger j = 0; j < lowerBounds.getSize(); ++j)
    {
      const Point & lowerNormal = lowerBounds[j].normal;
      Point normal(upperNormal / upperNormal[level] - lowerNormal / lowerNormal[level]);
      normal[level] = 0.0;
      CoAreaConstraint constraint;
      constraint.normal = normal;
      constraint.bound = upperBounds[i].bound / upperNormal[level] - lowerBounds[j].bound / lowerNormal[level];
      independent.add(constraint);
    }
  }
  return pruneStrictCoAreaConstraints(independent, constraintTolerance, eliminated);
}

/**
 * Check whether the open system of strict linear inequalities normal . t <
 * bound has a solution t in R^fibreDimension. All constraints are strict, as
 * they describe the interior of a support box: a fibre touching a component
 * only at a shared boundary point has empty intersection with its interior and
 * therefore carries no mass.
 */
Bool strictCoAreaFeasible(const CoAreaConstraintCollection & constraints,
                          const UnsignedInteger fibreDimension,
                          const Scalar constraintTolerance)
{
  CoAreaConstraintCollection current(0);
  if (!pruneStrictCoAreaConstraints(constraints, constraintTolerance, current))
    return false;
  for (UnsignedInteger level = fibreDimension; level > 0; --level)
  {
    CoAreaConstraintCollection eliminated(0);
    if (!eliminateStrictCoAreaConstraint(current, level - 1, constraintTolerance, eliminated))
      return false;
    current = eliminated;
  }
  return true;
}

typedef Collection<Interval> CoAreaIntervalCollection;

/**
 * Support intervals of a one dimensional marginal: the union of the ranges of
 * the positive-weight components of a mixture, recursively, and the range
 * itself for any other absolutely continuous distribution. These intervals
 * describe the open set where the marginal has positive density.
 */
CoAreaIntervalCollection collectCoAreaSupportIntervals(const Distribution & marginal)
{
  CoAreaIntervalCollection intervals(0);
  const DistributionImplementation * implementation = marginal.getImplementation().get();
  const Mixture * mixture = dynamic_cast<const Mixture *>(implementation);
  if ((mixture != nullptr) && (marginal.getDimension() == 1))
  {
    const Mixture::DistributionCollection components(mixture->getDistributionCollection());
    const Point weights(mixture->getWeights());
    for (UnsignedInteger i = 0; i < components.getSize(); ++i)
    {
      if ((i < weights.getSize()) && !(weights[i] > 0.0))
        continue;
      const CoAreaIntervalCollection componentIntervals(collectCoAreaSupportIntervals(components[i]));
      for (UnsignedInteger j = 0; j < componentIntervals.getSize(); ++j)
        intervals.add(componentIntervals[j]);
    }
    if (intervals.getSize() > 0)
      return intervals;
  }
  const JointDistribution * joint = dynamic_cast<const JointDistribution *>(implementation);
  if ((joint != nullptr) && (marginal.getDimension() == 1) && joint->hasIndependentCopula())
  {
    const JointDistribution::DistributionCollection components(joint->getDistributionCollection());
    if (components.getSize() == 1)
      return collectCoAreaSupportIntervals(components[0]);
  }
  const Histogram * histogram = dynamic_cast<const Histogram *>(implementation);
  if ((histogram != nullptr) && (marginal.getDimension() == 1))
  {
    // A zero-height bin belongs to the range of the histogram but carries no
    // density: only the bins with a positive height describe the support.
    const Point widths(histogram->getWidth());
    const Point heights(histogram->getHeight());
    const Scalar first = histogram->getFirst();
    Scalar cumulativeWidth = 0.0;
    Bool open = false;
    Scalar startWidth = 0.0;
    for (UnsignedInteger i = 0; i < widths.getSize(); ++i)
    {
      const Scalar nextWidth = cumulativeWidth + widths[i];
      if (heights[i] > 0.0)
      {
        if (!open)
        {
          startWidth = cumulativeWidth;
          open = true;
        }
      }
      else if (open)
      {
        intervals.add(Interval(Point(1, first + startWidth), Point(1, first + cumulativeWidth)));
        open = false;
      }
      cumulativeWidth = nextWidth;
    }
    if (open)
      intervals.add(Interval(Point(1, first + startWidth), Point(1, first + cumulativeWidth)));
    return intervals;
  }
  const TruncatedDistribution * truncated = dynamic_cast<const TruncatedDistribution *>(implementation);
  if ((truncated != nullptr) && (marginal.getDimension() == 1))
  {
    // Truncating a distribution whose support has internal gaps keeps those
    // gaps inside the truncated range, so intersect the support intervals of
    // the wrapped distribution with the truncation range instead of using the
    // range itself.
    const CoAreaIntervalCollection wrappedIntervals(collectCoAreaSupportIntervals(truncated->getDistribution()));
    const Interval clipRange(marginal.getRange());
    for (UnsignedInteger i = 0; i < wrappedIntervals.getSize(); ++i)
    {
      const Interval clipped(wrappedIntervals[i].intersect(clipRange));
      const Interval::BoolCollection finiteLowerBound(clipped.getFiniteLowerBound());
      const Interval::BoolCollection finiteUpperBound(clipped.getFiniteUpperBound());
      if (finiteLowerBound[0] && finiteUpperBound[0]
          && !(clipped.getLowerBound()[0] < clipped.getUpperBound()[0]))
        continue;
      intervals.add(clipped);
    }
    return intervals;
  }
  intervals.add(Interval(marginal.getRange()));
  return intervals;
}

/**
 * Enumerate the support boxes of the independent marginals of a joint
 * distribution, pruning every partial choice that makes the fibre miss the
 * open product of the selected support intervals.
 */
Bool coAreaJointBoxesHavePositiveMass(const Point & origin,
                                      const Matrix & kernel,
                                      const Collection<CoAreaIntervalCollection> & intervalsByCoordinate,
                                      const Indices & coordinateOrder,
                                      const UnsignedInteger orderIndex,
                                      const CoAreaConstraintCollection & constraints,
                                      const Scalar constraintTolerance)
{
  const UnsignedInteger fibreDimension = kernel.getNbColumns();
  const UnsignedInteger coordinate = coordinateOrder[orderIndex];
  const CoAreaIntervalCollection & intervals = intervalsByCoordinate[coordinate];
  for (UnsignedInteger intervalIndex = 0; intervalIndex < intervals.getSize(); ++intervalIndex)
  {
    const Interval & cell = intervals[intervalIndex];
    const Interval::BoolCollection finiteLowerBound(cell.getFiniteLowerBound());
    const Interval::BoolCollection finiteUpperBound(cell.getFiniteUpperBound());
    if (finiteLowerBound[0] && finiteUpperBound[0] && !(cell.getLowerBound()[0] < cell.getUpperBound()[0]))
      continue;
    CoAreaConstraintCollection next(constraints);
    Point normal(fibreDimension);
    for (UnsignedInteger j = 0; j < fibreDimension; ++j)
      normal[j] = kernel(coordinate, j);
    if (finiteUpperBound[0])
    {
      CoAreaConstraint constraint;
      constraint.normal = normal;
      constraint.bound = cell.getUpperBound()[0] - origin[coordinate];
      next.add(constraint);
    }
    if (finiteLowerBound[0])
    {
      CoAreaConstraint constraint;
      constraint.normal = -normal;
      constraint.bound = origin[coordinate] - cell.getLowerBound()[0];
      next.add(constraint);
    }
    if (!strictCoAreaFeasible(next, fibreDimension, constraintTolerance))
      continue;
    if ((orderIndex + 1 == coordinateOrder.getSize())
        || coAreaJointBoxesHavePositiveMass(origin, kernel, intervalsByCoordinate,
                                            coordinateOrder, orderIndex + 1, next,
                                            constraintTolerance))
      return true;
  }
  return false;
}

/**
 * Check whether a generic antecedent actually carries positive mass on the
 * affine fibre inside the numerical search box. Its range box is only a
 * necessary condition: the support may be a strict subset of it, as for a
 * Dirichlet distribution on a simplex. The density of the antecedent is
 * therefore integrated along the fibre over the intersection of the fibre
 * with the support box, using a centred finite window on unbounded axes.
 */
Bool coAreaGenericHasPositiveMass(const Distribution & antecedent,
                                  const Point & origin,
                                  const Matrix & kernel,
                                  const Interval & box,
                                  const Scalar constraintTolerance)
{
  const UnsignedInteger inputDimension = origin.getSize();
  const UnsignedInteger fibreDimension = kernel.getNbColumns();
  const Interval antecedentRange(antecedent.getRange());
  const Point supportLowerBound(antecedentRange.getLowerBound());
  const Point supportUpperBound(antecedentRange.getUpperBound());
  const Interval::BoolCollection finiteLowerBound(antecedentRange.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(antecedentRange.getFiniteUpperBound());
  const Scalar windowScale = std::max(1.0, (box.getUpperBound() - box.getLowerBound()).norm());
  if (fibreDimension == 1)
  {
    const Scalar directionTolerance = inputDimension * SpecFunc::ScalarEpsilon;
    Bool lowerDefined = false;
    Bool upperDefined = false;
    Scalar tMin = 0.0;
    Scalar tMax = 0.0;
    for (UnsignedInteger i = 0; i < inputDimension; ++i)
    {
      const Scalar coefficient = kernel(i, 0);
      if (std::abs(coefficient) <= directionTolerance)
        continue;
      if (finiteLowerBound[i])
      {
        const Scalar bound = (supportLowerBound[i] - origin[i]) / coefficient;
        if (coefficient > 0.0)
        {
          if (!lowerDefined || (bound > tMin))
            tMin = bound;
          lowerDefined = true;
        }
        else
        {
          if (!upperDefined || (bound < tMax))
            tMax = bound;
          upperDefined = true;
        }
      }
      if (finiteUpperBound[i])
      {
        const Scalar bound = (supportUpperBound[i] - origin[i]) / coefficient;
        if (coefficient > 0.0)
        {
          if (!upperDefined || (bound < tMax))
            tMax = bound;
          upperDefined = true;
        }
        else
        {
          if (!lowerDefined || (bound > tMin))
            tMin = bound;
          lowerDefined = true;
        }
      }
    }
    if (lowerDefined && upperDefined && !(tMin < tMax))
      return false;
    if (!lowerDefined && !upperDefined)
    {
      tMin = -windowScale;
      tMax = windowScale;
    }
    else if (!lowerDefined)
      tMin = tMax - windowScale;
    else if (!upperDefined)
      tMax = tMin + windowScale;
    if (!(tMin < tMax))
      return false;
    Point parameters(0);
    parameters.add(tMin);
    parameters.add(0.5 * (tMin + tMax));
    parameters.add(tMax);
    if ((tMin < 0.0) && (0.0 < tMax))
      parameters.add(0.0);
    Scalar densityScale = 0.0;
    for (UnsignedInteger i = 0; i < parameters.getSize(); ++i)
    {
      const Scalar density = antecedent.computePDF(origin + kernel * Point(1, parameters[i]));
      if (std::isfinite(density))
        densityScale = std::max(densityScale, density);
    }
    const GaussKronrod integrator(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumSubIntervals"),
                                  ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaMaximumError") * std::max(densityScale, SpecFunc::ScalarEpsilon),
                                  GaussKronrodRule(GaussKronrodRule::G7K15));
    const CoAreaIntegrand integrand(origin, kernel, antecedent, 1.0);
    Scalar error = 0.0;
    return integrator.integrate(Function(integrand), Interval(tMin, tMax), error)[0] > 0.0;
  }
  const Scalar feasibilityTolerance = constraintTolerance * windowScale;
  const Scalar halfWidth = 0.5 * windowScale;
  CoAreaConstraintCollection constraints(0);
  for (UnsignedInteger i = 0; i < inputDimension; ++i)
  {
    Point normal(fibreDimension);
    for (UnsignedInteger j = 0; j < fibreDimension; ++j)
      normal[j] = kernel(i, j);
    CoAreaConstraint constraint;
    constraint.normal = normal;
    constraint.bound = finiteUpperBound[i] ? (supportUpperBound[i] - origin[i]) : halfWidth;
    constraints.add(constraint);
    constraint.normal = -normal;
    constraint.bound = finiteLowerBound[i] ? (origin[i] - supportLowerBound[i]) : halfWidth;
    constraints.add(constraint);
  }
  CoAreaConstraintCollection current(0);
  if (!pruneCoAreaConstraints(constraints, feasibilityTolerance, constraintTolerance, current))
    return false;
  Collection<CoAreaConstraintCollection> systems(fibreDimension + 1);
  systems[fibreDimension] = current;
  for (UnsignedInteger level = fibreDimension; level > 0; --level)
  {
    const UnsignedInteger coordinate = level - 1;
    systems[coordinate] = current;
    CoAreaConstraintCollection eliminated(0);
    if (!eliminateCoAreaConstraint(current, coordinate, feasibilityTolerance, constraintTolerance, eliminated))
      return false;
    current = eliminated;
  }
  Scalar tMin = 0.0;
  Scalar tMax = 0.0;
  if (!computeCoAreaBounds(systems[0], 0, Point(0), feasibilityTolerance, constraintTolerance, tMin, tMax))
    return false;
  if (!(tMin < tMax))
    return false;
  Point midParameter(fibreDimension, 0.0);
  midParameter[0] = 0.5 * (tMin + tMax);
  Scalar densityScale = 0.0;
  const Scalar midDensity = antecedent.computePDF(origin + kernel * midParameter);
  if (std::isfinite(midDensity))
    densityScale = std::max(0.0, midDensity);
  Scalar requestedError = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaMaximumError");
  if (fibreDimension > 2)
    requestedError = std::max(requestedError, ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaErrorFloor"));
  const GaussKronrod algorithm(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumSubIntervals"),
                               requestedError * std::max(densityScale, SpecFunc::ScalarEpsilon),
                               GaussKronrodRule(GaussKronrodRule::G7K15));
  const CoAreaIntegrand integrand(origin, kernel, antecedent, 1.0);
  NestedQuadrature::FunctionCollection lowerBounds(fibreDimension - 1);
  NestedQuadrature::FunctionCollection upperBounds(fibreDimension - 1);
  for (UnsignedInteger level = 1; level < fibreDimension; ++level)
  {
    lowerBounds[level - 1] = Function(new CoAreaBoundFunction(systems[level], level, false, feasibilityTolerance, constraintTolerance));
    upperBounds[level - 1] = Function(new CoAreaBoundFunction(systems[level], level, true, feasibilityTolerance, constraintTolerance));
  }
  return NestedQuadrature(algorithm).integrate(Function(integrand), tMin, tMax, lowerBounds, upperBounds)[0] > 0.0;
}

/**
 * Check whether the affine fibre origin + kernel * t carries positive
 * antecedent mass. The support of a mixture is the union of the supports of
 * its components, and the support of an independent joint distribution is the
 * product of the support intervals of its marginals. These are described as
 * open boxes and the fibre carries positive mass as soon as it meets the
 * interior of one of them in a set of positive relative measure. Boundary-only
 * contacts and mixture gaps are therefore rejected, while narrow interior
 * components are found independently of quadrature nodes and of the chosen
 * orthonormal kernel basis. A generic antecedent is checked by integrating its
 * density along the fibre.
 */
Bool coAreaDistributionHasPositiveMass(const Distribution & distribution,
                                       const Point & origin,
                                       const Matrix & kernel,
                                       const Interval & box,
                                       const Scalar constraintTolerance)
{
  const UnsignedInteger fibreDimension = kernel.getNbColumns();
  const DistributionImplementation * implementation = distribution.getImplementation().get();
  const Mixture * mixture = dynamic_cast<const Mixture *>(implementation);
  if (mixture != nullptr)
  {
    const Mixture::DistributionCollection components(mixture->getDistributionCollection());
    const Point weights(mixture->getWeights());
    for (UnsignedInteger i = 0; i < components.getSize(); ++i)
    {
      if ((i < weights.getSize()) && !(weights[i] > 0.0))
        continue;
      if (coAreaDistributionHasPositiveMass(components[i], origin, kernel, box, constraintTolerance))
        return true;
    }
    return false;
  }
  const JointDistribution * joint = dynamic_cast<const JointDistribution *>(implementation);
  if ((joint != nullptr) && joint->hasIndependentCopula())
  {
    const JointDistribution::DistributionCollection components(joint->getDistributionCollection());
    const UnsignedInteger dimension = components.getSize();
    if (dimension > 0)
    {
      Collection<CoAreaIntervalCollection> intervalsByCoordinate(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
        intervalsByCoordinate[i] = collectCoAreaSupportIntervals(components[i]);
      Indices coordinateOrder(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++i)
        coordinateOrder[i] = i;
      // Branch first on the coordinates with the fewest support intervals to
      // prune the Cartesian product as early as possible
      for (UnsignedInteger i = 1; i < dimension; ++i)
        for (UnsignedInteger j = i; (j > 0) && (intervalsByCoordinate[coordinateOrder[j]].getSize() < intervalsByCoordinate[coordinateOrder[j - 1]].getSize()); --j)
          std::swap(coordinateOrder[j], coordinateOrder[j - 1]);
      CoAreaConstraintCollection constraints(0);
      return coAreaJointBoxesHavePositiveMass(origin, kernel, intervalsByCoordinate,
                                              coordinateOrder, 0, constraints,
                                              constraintTolerance);
    }
  }
  // Generic antecedent: the open range box is a necessary condition, then the
  // antecedent density itself must be positive on a set of positive fibre
  // measure. The strict check rejects boundary-only contacts before the
  // numerical integration, while the integration rejects interior boxes that
  // are not part of the actual support.
  const Interval supportBox(distribution.getRange());
  const Point & lowerBound = supportBox.getLowerBound();
  const Point & upperBound = supportBox.getUpperBound();
  const Interval::BoolCollection finiteLowerBound(supportBox.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(supportBox.getFiniteUpperBound());
  CoAreaConstraintCollection constraints(0);
  for (UnsignedInteger i = 0; i < origin.getSize(); ++i)
  {
    Point normal(fibreDimension);
    for (UnsignedInteger j = 0; j < fibreDimension; ++j)
      normal[j] = kernel(i, j);
    if (finiteUpperBound[i])
    {
      CoAreaConstraint constraint;
      constraint.normal = normal;
      constraint.bound = upperBound[i] - origin[i];
      constraints.add(constraint);
    }
    if (finiteLowerBound[i])
    {
      CoAreaConstraint constraint;
      constraint.normal = -normal;
      constraint.bound = origin[i] - lowerBound[i];
      constraints.add(constraint);
    }
  }
  if (!strictCoAreaFeasible(constraints, fibreDimension, constraintTolerance))
    return false;
  return coAreaGenericHasPositiveMass(distribution, origin, kernel, box, constraintTolerance);
}

/**
 * Check whether the affine fibre origin + kernel * t carries positive
 * antecedent mass. The finite bounds of the antecedent support define the
 * feasibility of the fibre and the numerical search box gives the scale of
 * the finite window used to clip unbounded axes during density integration.
 */
Bool hasCoAreaFibreMass(const Distribution & antecedent,
                        const Point & origin,
                        const Matrix & kernel,
                        const Interval & box,
                        const Scalar constraintTolerance)
{
  return coAreaDistributionHasPositiveMass(antecedent, origin, kernel,
                                           box, constraintTolerance);
}

struct RangeOptimizationState
{
  Scalar bestFiniteObjective_ = SpecFunc::MaxScalar;
  Point bestNormalizedPoint_;
  Bool hasFiniteValue_ = false;
  Bool nonFiniteValue_ = false;
  // An interruption raised during an evaluation is recorded here so that it
  // can be rethrown once the optimizer returns, even when the optimizer
  // swallows the exception (e.g. TNC catches std::exception)
  std::exception_ptr interruption_;
};

/**
 * Objective of the range optimization in OPTIMIZATION mode: it maps a point of
 * the unit box to the search box of the antecedent and returns sign times one
 * output coordinate of the pushed-forward image. Non-finite function values or
 * evaluation failures are replaced by a finite penalty so that the solver is
 * not interrupted, while the state records that the image bound is not proven
 * finite and keeps the best finite value seen.
 */
class PushForwardRangeEvaluation : public EvaluationImplementation
{
public:
  PushForwardRangeEvaluation(const Function & function,
                             const Interval & searchInterval,
                             const UnsignedInteger outputIndex,
                             const Scalar sign,
                             const std::shared_ptr<RangeOptimizationState> & state)
    : EvaluationImplementation()
    , function_(function)
    , searchInterval_(searchInterval)
    , outputIndex_(outputIndex)
    , sign_(sign)
    , state_(state)
  {
    // Nothing to do
  }

  PushForwardRangeEvaluation * clone() const override
  {
    return new PushForwardRangeEvaluation(*this);
  }

  UnsignedInteger getInputDimension() const override
  {
    return searchInterval_.getDimension();
  }

  UnsignedInteger getOutputDimension() const override
  {
    return 1;
  }

  Point operator()(const Point & normalizedPoint) const override
  {
    // Once interrupted, no further function evaluation is performed
    if (state_->interruption_)
      std::rethrow_exception(state_->interruption_);
    const UnsignedInteger dimension = searchInterval_.getDimension();
    const Point lowerBound(searchInterval_.getLowerBound());
    const Point upperBound(searchInterval_.getUpperBound());
    Point normalizedCandidate(dimension);
    Point candidate(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      // Derivative-free solvers may evaluate trial points slightly outside the
      // bounds before their constraint penalty takes effect. Clamp them to the
      // search box so that values recorded from out-of-bounds trials cannot
      // contaminate the finite bound read from the state.
      const Scalar parameter = std::min(1.0, std::max(0.0, normalizedPoint[i]));
      normalizedCandidate[i] = parameter;
      candidate[i] = lowerBound[i] + parameter * (upperBound[i] - lowerBound[i]);
    }
    Scalar imageValue = 0.0;
    Bool isFinite = false;
    try
    {
      const Point image(function_(candidate));
      if ((outputIndex_ < image.getDimension()) && std::isfinite(image[outputIndex_]))
      {
        imageValue = image[outputIndex_];
        isFinite = true;
      }
    }
    catch (const InterruptionException &)
    {
      if (!state_->interruption_)
        state_->interruption_ = std::current_exception();
      throw;
    }
    catch (const Exception &)
    {
      // An evaluation failure is handled like a non-finite value below.
    }
    if (!isFinite)
    {
      state_->nonFiniteValue_ = true;
      return Point(1, std::sqrt(SpecFunc::MaxScalar));
    }
    const Scalar objective = sign_ * imageValue;
    if (!state_->hasFiniteValue_ || (objective < state_->bestFiniteObjective_))
    {
      state_->bestFiniteObjective_ = objective;
      state_->bestNormalizedPoint_ = normalizedCandidate;
      state_->hasFiniteValue_ = true;
    }
    return Point(1, objective);
  }

private:
  Function function_;
  Interval searchInterval_;
  UnsignedInteger outputIndex_;
  Scalar sign_;
  std::shared_ptr<RangeOptimizationState> state_;
};

// Tell whether the numerical range of the antecedent can be used as is: both
// bounds must be flagged finite, their values must be finite and ordered, and
// their width must be finite. A distribution with an unbounded support keeps a
// finite representative bound in its range, so the values alone are not enough:
// the finite flags are what tells an open bound from a closed one.
Bool isUsableAntecedentRange(const Interval & antecedentRange)
{
  const Scalar lower = antecedentRange.getLowerBound()[0];
  const Scalar upper = antecedentRange.getUpperBound()[0];
  return antecedentRange.getFiniteLowerBound()[0]
         && antecedentRange.getFiniteUpperBound()[0]
         && std::isfinite(lower) && std::isfinite(upper) && (lower < upper)
         && std::isfinite(upper - lower);
}

// Compute a finite bound of the numerical support of a univariate antecedent on
// the side given by lowerBound, such that the antecedent probability mass
// beyond it is at most epsilon. The antecedent quantile is used when it is
// finite. When the quantile implementation cannot resolve the tail, as for a
// FisherSnedecor distribution with a small second degree of freedom, the bound
// is located by bisecting the antecedent CDF on a geometric expansion from its
// median. The construction fails with a precise exception when no finite
// abscissa reaches the requested tail probability.
//
// Clipping an unbounded support at a quantile of probability epsilon is a
// numerical truncation of the integration domain, not a change of measure:
// the neglected tail mass is at most epsilon on each side and is documented
// in the PushForwardDistribution docstring.
Scalar computeAntecedentSupportBound(const Distribution & antecedent,
                                     const Bool lowerBound,
                                     const Scalar epsilon)
{
  const Scalar probability = lowerBound ? epsilon : 1.0 - epsilon;
  const Scalar quantile = antecedent.computeQuantile(probability)[0];
  if (std::isfinite(quantile)) return quantile;
  const Scalar median = antecedent.computeQuantile(0.5)[0];
  if (!std::isfinite(median))
    throw NotDefinedException(HERE) << "Error: cannot evaluate the univariate CDF of a PushForwardDistribution over an antecedent with unbounded support: its median is not finite";
  const auto isReached = [&antecedent, lowerBound, epsilon](const Scalar abscissa)
  {
    const Scalar cdf = antecedent.computeCDF(abscissa);
    return lowerBound ? (cdf <= epsilon) : (cdf >= 1.0 - epsilon);
  };
  Scalar step = std::max(1.0, std::abs(median));
  Scalar inside = median;
  Scalar outside = median;
  for (;;)
  {
    const Scalar candidate = lowerBound ? median - step : median + step;
    if (!std::isfinite(candidate))
      throw NotDefinedException(HERE) << "Error: cannot evaluate the univariate CDF of a PushForwardDistribution over an antecedent with unbounded support: no finite abscissa reduces the " << (lowerBound ? "lower" : "upper") << " tail probability to " << epsilon;
    if (isReached(candidate))
    {
      outside = candidate;
      break;
    }
    inside = candidate;
    step *= 10.0;
  }
  // Bisection of the double interval: the width strictly decreases down to
  // adjacent machine numbers, so the loop terminates in at most 1075 steps
  for (;;)
  {
    const Scalar middle = 0.5 * inside + 0.5 * outside;
    if ((middle == inside) || (middle == outside)) break;
    if (isReached(middle)) outside = middle;
    else inside = middle;
  }
  return outside;
}

// Present a univariate distribution to CompositeDistribution with a numerical
// range padded by the margin that CompositeDistribution::update() strips from
// both ends of that range. Delegating the CDF and the PDF keeps the wrapped
// measure unchanged: the padding only makes the monotone partition start and
// end at the requested bounds instead of ignoring a margin inside them.
class RangePaddedDistribution : public DistributionImplementation
{
public:
  explicit RangePaddedDistribution(const Distribution & distribution,
                                   const Scalar margin)
    : DistributionImplementation()
    , distribution_(distribution)
  {
    setName("RangePaddedDistribution");
    setDimension(1);
    setParallel(false);
    const Interval range(distribution_.getRange());
    setRange(Interval(Point(1, range.getLowerBound()[0] - margin),
                      Point(1, range.getUpperBound()[0] + margin)));
  }

  RangePaddedDistribution * clone() const override
  {
    return new RangePaddedDistribution(*this);
  }

  Bool isContinuous() const override
  {
    return distribution_.isContinuous();
  }

  Bool isDiscrete() const override
  {
    return distribution_.isDiscrete();
  }

  Scalar computePDF(const Point & point) const override
  {
    return distribution_.computePDF(point);
  }

  Scalar computeCDF(const Point & point) const override
  {
    return distribution_.computeCDF(point);
  }

private:
  Distribution distribution_;
};

// Build the antecedent of the univariate CompositeDistribution used for the
// CDF, and return the probability mass retained in clippedMass, the width of
// its finite numerical range in finiteWidth, and whether a closed finite bound
// of the antecedent support was kept in hasClosedBoundKept. Each unbounded
// side, or both sides when their finite width overflows, is clipped at its
// quantile at probability Distribution-DefaultQuantileEpsilon, so that the
// probability mass neglected on each clipped side is at most that epsilon.
// When clipClosedBounds is true, closed finite bounds are clipped the same way:
// the caller retries with this setting when the function or its derivative is
// singular at a support endpoint.
//
// TruncatedDistribution normalizes the clipped antecedent by the probability
// mass of the clipped interval. The mass is returned in clippedMass so that
// the caller multiplies the probabilities back by it: the result is the
// original measure restricted to the clipped support, not the conditional
// measure of the truncated distribution.
Distribution buildUnivariateCDFAntecedent(const Distribution & antecedent,
                                           const Bool clipClosedBounds,
                                           Scalar & clippedMass,
                                           Scalar & finiteWidth,
                                           Bool & hasClosedBoundKept)
{
  if (antecedent.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "Error: the univariate CDF expects an antecedent of dimension 1, here dimension=" << antecedent.getDimension();
  const Interval antecedentRange(antecedent.getRange());
  const Scalar lowerBound = antecedentRange.getLowerBound()[0];
  const Scalar upperBound = antecedentRange.getUpperBound()[0];
  const Bool lowerClosed = antecedentRange.getFiniteLowerBound()[0];
  const Bool upperClosed = antecedentRange.getFiniteUpperBound()[0];
  const Scalar epsilon = ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon");
  // A closed finite bound is kept as is unless the caller asks to clip it, or
  // unless both bounds are closed and their span overflows.
  const Bool overflowingSpan = lowerClosed && upperClosed && std::isfinite(lowerBound) && std::isfinite(upperBound)
                               && !std::isfinite(upperBound - lowerBound);
  const Bool lowerFinite = !clipClosedBounds && lowerClosed && std::isfinite(lowerBound) && !overflowingSpan;
  const Bool upperFinite = !clipClosedBounds && upperClosed && std::isfinite(upperBound) && !overflowingSpan;
  hasClosedBoundKept = lowerFinite || upperFinite;
  Distribution finiteAntecedent;
  if (lowerFinite && upperFinite && isUsableAntecedentRange(antecedentRange))
  {
    clippedMass = 1.0;
    finiteAntecedent = antecedent;
  }
  else
  {
    const Scalar lower = lowerFinite ? lowerBound : computeAntecedentSupportBound(antecedent, true, epsilon);
    const Scalar upper = upperFinite ? upperBound : computeAntecedentSupportBound(antecedent, false, epsilon);
    if (!(std::isfinite(lower) && std::isfinite(upper) && (lower < upper) && std::isfinite(upper - lower)))
      throw NotDefinedException(HERE) << "Error: cannot evaluate the univariate CDF of a PushForwardDistribution over an antecedent with an infinite or overflowing numerical support: the finite support at probability " << epsilon << " is [" << lower << ", " << upper << "]";
    const Interval clippedInterval(Point(1, lower), Point(1, upper));
    clippedMass = antecedent.computeProbability(clippedInterval);
    if (!(clippedMass > 0.0) || !std::isfinite(clippedMass))
      throw NotDefinedException(HERE) << "Error: cannot evaluate the univariate CDF of a PushForwardDistribution over an antecedent with an infinite or overflowing numerical support: the clipped support [" << lower << ", " << upper << "] has probability mass " << clippedMass;
    finiteAntecedent = TruncatedDistribution(antecedent, clippedInterval);
  }
  const Interval finiteRange(finiteAntecedent.getRange());
  finiteWidth = finiteRange.getUpperBound()[0] - finiteRange.getLowerBound()[0];
  if (!(finiteWidth > 0.0) || !std::isfinite(finiteWidth))
    throw NotDefinedException(HERE) << "Error: cannot evaluate the univariate CDF of a PushForwardDistribution over an antecedent with a non-positive or non-finite numerical support width=" << finiteWidth;
  return RangePaddedDistribution(finiteAntecedent, epsilon);
}

// Give the CompositeDistribution used for the univariate CDF a solver whose
// absolute tolerance is capped at CompositeDistribution-SolverEpsilon and whose
// call budget covers a bisection down to adjacent double precision numbers.
void configureUnivariateCDFSolver(CompositeDistribution & composite,
                                  const Scalar finiteWidth)
{
  const Scalar solverEpsilon = ResourceMap::GetAsScalar("CompositeDistribution-SolverEpsilon");
  const Scalar absoluteError = solverEpsilon * std::min(1.0, finiteWidth);
  const UnsignedInteger maximumCallsNumber = static_cast<UnsignedInteger>(2 * (std::numeric_limits<Scalar>::max_exponent - std::numeric_limits<Scalar>::min_exponent + std::numeric_limits<Scalar>::digits));
  composite.setSolver(Brent(absoluteError, solverEpsilon, solverEpsilon, maximumCallsNumber));
}

// Mass information attached to a box.  In the independent case the three
// values are equal; for a general joint antecedent they are respectively a
// lower bound, an upper bound and a numerical estimate of the box mass.
struct SublevelBoxMass
{
  Scalar lower = 0.0;
  Scalar upper = 0.0;
  Scalar estimate = 0.0;
};

// A box of the adaptive antecedent-space partition, together with its
// probability mass bounds and the current heuristic contribution estimate
// (contribution) and mass-based uncertainty indicator (uncertainty).
struct SublevelBox
{
  Point lower;
  Point upper;
  SublevelBoxMass mass;
  UnsignedInteger depth = 0;
  Scalar contribution = 0.0;
  Scalar uncertainty = 0.0;
  UnsignedInteger splitCoordinate = 0;

  SublevelBox(const Point & lowerPoint,
              const Point & upperPoint,
              const SublevelBoxMass & massBounds,
              const UnsignedInteger depthValue)
    : lower(lowerPoint)
    , upper(upperPoint)
    , mass(massBounds)
    , depth(depthValue)
  {
    // Nothing to do
  }
};

// Local black-box model of the scalar map at the centre of a box.  Only
// pointwise values and derivatives actually exposed by the Function are
// used; missing derivatives simply lower the model order.
struct SublevelLocalModel
{
  Point center;
  Scalar centerValue = 0.0;
  Bool hasGradient = false;
  Point gradient;
  Bool hasHessian = false;
  Matrix hessian;
  Scalar selectedMinimum = 0.0;
  Scalar selectedMaximum = 0.0;
  Scalar selectedResidual = 0.0;
  Scalar affineResidual = 0.0;
};

// One scalar output constraint sign * F_component(x) <= bound.  A joint CDF
// contributes one upper constraint per output component, and a rectangle
// probability contributes the finite lower and upper constraints.  Keeping
// the event as a list of scalar constraints avoids enumerating the 2^p
// corners of a vector threshold box.
struct OutputConstraint
{
  UnsignedInteger component = 0;
  Scalar sign = 1.0;
  Scalar bound = 0.0;
};

Bool functionExposesGradient(const Function & function)
{
  if (function.getUseDefaultGradientImplementation())
    return false;
  const GradientImplementation * implementation = function.getGradient().getImplementation().get();
  // Unwrap marginal gradient wrappers: a value-only function reached through
  // getMarginal() exposes a MarginalGradient that still calls the default
  // finite-difference gradient of its wrapped evaluation.
  while (implementation != nullptr)
  {
    if (!implementation->isActualImplementation())
      return false;
    // A finite-difference wrapper is installed as a fallback by some
    // constructors (for instance SymbolicFunction) but it still evaluates the
    // map many more times than the caller sees; treat it as absent rather than
    // hiding those calls inside a single gradient evaluation.
    if (dynamic_cast<const FiniteDifferenceGradient *>(implementation) != nullptr)
      return false;
    const MarginalGradient * marginal = dynamic_cast<const MarginalGradient *>(implementation);
    if (marginal == nullptr)
      return true;
    implementation = marginal->getGradient().get();
  }
  return false;
}

Bool functionExposesHessian(const Function & function)
{
  if (function.getUseDefaultHessianImplementation())
    return false;
  const HessianImplementation * implementation = function.getHessian().getImplementation().get();
  while (implementation != nullptr)
  {
    if (!implementation->isActualImplementation())
      return false;
    if (dynamic_cast<const FiniteDifferenceHessian *>(implementation) != nullptr)
      return false;
    const MarginalHessian * marginal = dynamic_cast<const MarginalHessian *>(implementation);
    if (marginal == nullptr)
      return true;
    implementation = marginal->getHessian().get();
  }
  return false;
}

/* Adaptive antecedent-space integration of a scalar sublevel-set probability
   for a black-box map f: R^n -> R.

   The partition is made of axis-aligned boxes in R^n.  Valid without
   assumption on the map, it only calls f pointwise, calls its gradient and
   Hessian when the Function actually exposes them, and uses checkable
   structural information of the antecedent (its marginals and independence
   copula).  On each box a constant, affine or quadratic local model is built
   from interior probes; the measured model discrepancy drives the heuristic
   unresolved-mass indicator.  In independent dimension two, the affine model
   gives a deterministic height-function quadrature of the box contribution.
   No symbolic expression tree is inspected and no model-specific monotone or
   conditional reduction is used.

   The present mode is the generic black-box heuristic contract: the returned
   scalar is an empirical adaptive estimate and its internal uncertainty
   indicator is not a certified enclosure.  The same partition loop is
   dimension-generic and handles a vector output through a list of scalar
   output constraints: a joint CDF uses one upper constraint per component
   and a rectangle probability uses the finite lower and upper constraints.
   Its current activation in PushForwardDistribution is dimension n=2 with
   general output dimension p, and the certified enclosure layer will plug
   into the same box interface.  The certified lower/upper bracket invariant, when certificates
   are supplied, is the interval-analysis branch-and-bound framework of
   L. Jaulin, M. Kieffer, O. Didrit and E. Walter, Applied Interval Analysis,
   Springer, 2001; high-order cut-cell quadrature is deferred to the optional
   Saye accelerator (M. Saye, High-order quadrature methods for implicitly
   defined surfaces and volumes in hyperrectangles, SIAM Journal on
   Scientific Computing, 37(2):A993-A1019, 2015, DOI 10.1137/130935964). */
class AdaptiveSublevelCDF
{
public:
  AdaptiveSublevelCDF(const Function & function,
                      const Distribution & antecedent,
                      const Point & lowerBound,
                      const Point & upperBound)
    : function_(function)
    , antecedent_(antecedent)
    , dimension_(antecedent.getDimension())
    , outputDimension_(function.getOutputDimension())
    , tolerance_(ResourceMap::GetAsScalar("PushForwardDistribution-CDFTolerance"))
    , tailEpsilon_(ResourceMap::GetAsScalar("PushForwardDistribution-CDFTailQuantileEpsilon"))
    , maximumCells_(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CDFMaximumCells"))
    , maximumEvaluations_(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CDFMaximumEvaluations"))
    , maximumDepth_(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CDFMaximumDepth"))
    , boundaryNodesNumber_(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CDFBoundaryQuadratureNodes"))
    , independent_(antecedent.hasIndependentCopula())
    , gradientAvailable_(functionExposesGradient(function))
    , hessianAvailable_(false)
    , marginals_(dimension_)
    , clippedLower_(dimension_)
    , clippedUpper_(dimension_)
  {
    if (!(outputDimension_ > 0))
      throw InvalidArgumentException(HERE) << "Error: expected a positive output dimension in the adaptive push-forward CDF";
    if ((lowerBound.getSize() != outputDimension_) || (upperBound.getSize() != outputDimension_))
      throw InvalidArgumentException(HERE) << "Error: expected output bounds of dimension " << outputDimension_ << ", got lower dimension " << lowerBound.getSize() << " and upper dimension " << upperBound.getSize();
    if (!(tolerance_ > 0.0) || !std::isfinite(tolerance_))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFTolerance must be a finite positive number, here " << tolerance_;
    if (!(tailEpsilon_ > 0.0) || !(tailEpsilon_ < 1.0) || !std::isfinite(tailEpsilon_))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFTailQuantileEpsilon must lie strictly between 0 and 1, here " << tailEpsilon_;
    if (!(maximumCells_ > 0))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFMaximumCells must be positive";
    if (!(maximumEvaluations_ > 0))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFMaximumEvaluations must be positive";
    if (!(maximumDepth_ > 0))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFMaximumDepth must be positive";
    if (!(boundaryNodesNumber_ > 0))
      throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-CDFBoundaryQuadratureNodes must be positive";
    const Scalar infinity = std::numeric_limits<Scalar>::infinity();
    for (UnsignedInteger j = 0; j < outputDimension_; ++j)
    {
      if (std::isnan(lowerBound[j]) || std::isnan(upperBound[j]))
        throw InvalidArgumentException(HERE) << "Error: output bounds must not contain NaN";
      if (lowerBound[j] > upperBound[j])
        eventImpossible_ = true;
      if (lowerBound[j] > -infinity)
      {
        OutputConstraint constraint;
        constraint.component = j;
        constraint.sign = -1.0;
        constraint.bound = -lowerBound[j];
        constraints_.add(constraint);
      }
      if (upperBound[j] < infinity)
      {
        OutputConstraint constraint;
        constraint.component = j;
        constraint.sign = 1.0;
        constraint.bound = upperBound[j];
        constraints_.add(constraint);
      }
    }
    if (gradientAvailable_)
      hessianAvailable_ = functionExposesHessian(function_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      marginals_[i] = antecedent_.getMarginal(i);
    // The rule over [0, 1] is used to integrate the one-dimensional
    // height-function representation of affine constraints in a box.
    const GaussLegendre rule(Indices(1, boundaryNodesNumber_));
    boundaryNodes_ = rule.getNodes();
    boundaryWeights_ = rule.getWeights();
    // A second, finer rule estimates the quadrature error of the affine
    // boundary integral without relying on the local-model residual.
    const GaussLegendre fineRule(Indices(1, 2 * boundaryNodesNumber_));
    boundaryNodesFine_ = fineRule.getNodes();
    boundaryWeightsFine_ = fineRule.getWeights();
    buildClippedDomain();
  }

  Scalar compute()
  {
    if (eventImpossible_)
      return 0.0;
    if (constraints_.isEmpty())
      return 1.0;
    const SublevelBoxMass rootMass(computeBoxMass(clippedLower_, clippedUpper_));
    SublevelBox root(clippedLower_, clippedUpper_, rootMass, 0);
    createdCells_ = 1;
    totalUncertainty_ = tailUpper_;
    // Active boundary boxes are ordered by decreasing uncertainty through
    // the last element of an ordered map keyed by (uncertainty, unique id).
    assessBox(root);
    totalEstimate_ += root.contribution;
    totalUncertainty_ += root.uncertainty;
    if (root.uncertainty > 0.0)
      activeBoxes_.insert(std::make_pair(std::make_pair(root.uncertainty, ++nextBoxId_), root));
    while (totalUncertainty_ > tolerance_)
    {
      if (activeBoxes_.empty())
      {
        OSS reason;
        reason << "the uncertainty indicator remained " << totalUncertainty_ << " above tolerance " << tolerance_;
        failBudget(reason.str());
      }
      const auto lastEntry = std::prev(activeBoxes_.end());
      const SublevelBox box(lastEntry->second);
      activeBoxes_.erase(lastEntry);
      // A box at maximum depth or at machine resolution is left in the
      // totals: it cannot be refined further, and the loop will fail if its
      // uncertainty prevents reaching the tolerance.
      if ((box.depth >= maximumDepth_) || !canSplit(box))
        continue;
      if (createdCells_ + 2 > maximumCells_)
      {
        OSS reason;
        reason << "maximum cell count " << maximumCells_ << " reached with uncertainty indicator " << totalUncertainty_;
        failBudget(reason.str());
      }
      totalEstimate_ -= box.contribution;
      totalUncertainty_ -= box.uncertainty;
      const UnsignedInteger splitCoordinate = box.splitCoordinate;
      const Point middle(0.5 * box.lower + 0.5 * box.upper);
      if (!(middle[splitCoordinate] > box.lower[splitCoordinate])
          || !(middle[splitCoordinate] < box.upper[splitCoordinate]))
      {
        OSS reason;
        reason << "box width became numerically unable to split in coordinate " << splitCoordinate;
        failBudget(reason.str());
      }
      Point childLower(box.lower);
      Point childUpper(box.upper);
      childUpper[splitCoordinate] = middle[splitCoordinate];
      SublevelBox firstChild(childLower, childUpper, computeBoxMass(childLower, childUpper), box.depth + 1);
      childLower = box.lower;
      childUpper = box.upper;
      childLower[splitCoordinate] = middle[splitCoordinate];
      SublevelBox secondChild(childLower, childUpper, computeBoxMass(childLower, childUpper), box.depth + 1);
      createdCells_ += 2;
      addChild(firstChild);
      addChild(secondChild);
    }
    return SpecFunc::Clip01(totalEstimate_);
  }

private:
  void failBudget(const String & detail) const
  {
    throw NotDefinedException(HERE) << "Error: generic adaptive push-forward CDF did not reach tolerance " << tolerance_
                                     << " (estimate=" << totalEstimate_
                                     << ", uncertainty indicator=" << totalUncertainty_
                                     << ", tail mass bound=" << tailUpper_
                                     << ", cells=" << createdCells_
                                     << ", evaluations=" << evaluationCount_
                                     << ", gradients=" << gradientCount_
                                     << ", hessians=" << hessianCount_
                                     << ", maximum evaluations=" << maximumEvaluations_
                                     << ", maximum depth=" << maximumDepth_
                                     << "): " << detail;
  }

  void buildClippedDomain()
  {
    Scalar marginalTailUpper = 0.0;
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      const Scalar lower = computeAntecedentSupportBound(marginals_[i], true, tailEpsilon_);
      const Scalar upper = computeAntecedentSupportBound(marginals_[i], false, tailEpsilon_);
      if (!std::isfinite(lower) || !std::isfinite(upper) || !(lower < upper) || !std::isfinite(upper - lower))
        throw NotDefinedException(HERE) << "Error: cannot build a finite clipped integration box for antecedent dimension " << dimension_
                                         << ": marginal " << i << " has clipped bounds [" << lower << ", " << upper << "]";
      clippedLower_[i] = lower;
      clippedUpper_[i] = upper;
      const Scalar cdfLower = specClip01(marginals_[i].computeCDF(lower));
      const Scalar cdfUpper = specClip01(marginals_[i].computeCDF(upper));
      marginalTailUpper += specClip01(cdfLower + (1.0 - cdfUpper));
    }
    // Union bound: the probability mass outside the clipped box is at most
    // the sum of the marginal tail masses, for any dependence structure.
    tailUpper_ = specClip01(marginalTailUpper);
  }

  static Scalar specClip01(const Scalar value)
  {
    if (!std::isfinite(value)) return 0.0;
    return std::min(1.0, std::max(0.0, value));
  }

  SublevelBoxMass computeBoxMass(const Point & lower, const Point & upper) const
  {
    SublevelBoxMass mass;
    if (independent_)
    {
      Scalar product = 1.0;
      for (UnsignedInteger i = 0; i < dimension_; ++i)
      {
        const Scalar cdfUpper = marginals_[i].computeCDF(upper[i]);
        const Scalar cdfLower = marginals_[i].computeCDF(lower[i]);
        const Scalar marginalMass = specClip01(cdfUpper - cdfLower);
        product *= marginalMass;
      }
      mass.lower = product;
      mass.upper = product;
      mass.estimate = product;
      return mass;
    }
    // Frechet bounds from the marginal box probabilities, plus the
    // distribution's own probability estimate when it is available.
    Scalar sumMarginals = 0.0;
    Scalar minimumMarginal = 1.0;
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      const Scalar cdfUpper = marginals_[i].computeCDF(upper[i]);
      const Scalar cdfLower = marginals_[i].computeCDF(lower[i]);
      const Scalar marginalMass = specClip01(cdfUpper - cdfLower);
      sumMarginals += marginalMass;
      minimumMarginal = std::min(minimumMarginal, marginalMass);
    }
    mass.lower = std::max(0.0, sumMarginals - (1.0 * dimension_ - 1.0));
    mass.upper = minimumMarginal;
    mass.estimate = 0.5 * (mass.lower + mass.upper);
    try
    {
      const Interval interval(lower, upper);
      const Scalar probability = antecedent_.computeProbability(interval);
      if (std::isfinite(probability))
        mass.estimate = std::min(mass.upper, std::max(mass.lower, probability));
    }
    catch (const InterruptionException &)
    {
      throw;
    }
    catch (const Exception &)
    {
      // Keep the midpoint of the Frechet bounds as the heuristic estimate.
    }
    return mass;
  }

  void checkEvaluationBudget() const
  {
    if (evaluationCount_ + gradientCount_ + hessianCount_ >= maximumEvaluations_)
    {
      OSS reason;
      reason << "maximum evaluation count " << maximumEvaluations_ << " reached";
      failBudget(reason.str());
    }
  }

  Bool evaluateVector(const Point & point, Point & values)
  {
    checkEvaluationBudget();
    ++evaluationCount_;
    try
    {
      const Point image(function_(point));
      if (image.getSize() != outputDimension_)
        return false;
      values = image;
    }
    catch (const InterruptionException &)
    {
      throw;
    }
    catch (const Exception &)
    {
      return false;
    }
    for (UnsignedInteger j = 0; j < outputDimension_; ++j)
      if (!std::isfinite(values[j]))
        return false;
    return true;
  }

  Point boxCenter(const SublevelBox & box) const
  {
    return 0.5 * box.lower + 0.5 * box.upper;
  }

  Collection<Point> buildInteriorProbes(const SublevelBox & box) const
  {
    const Point center(boxCenter(box));
    // Probes stay strictly inside the box, close to the faces but away from
    // the support endpoints, so no support endpoint or forbidden corner is
    // evaluated and the measured range covers nearly the whole box.
    const Scalar probeOffset = 0.01;
    Collection<Point> probes(2 * dimension_ + 4);
    UnsignedInteger index = 0;
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      const Scalar width = box.upper[i] - box.lower[i];
      Point lowProbe(center);
      lowProbe[i] = box.lower[i] + probeOffset * width;
      probes[index] = lowProbe;
      ++index;
      Point highProbe(center);
      highProbe[i] = box.upper[i] - probeOffset * width;
      probes[index] = highProbe;
      ++index;
    }
    for (UnsignedInteger pattern = 0; pattern < 4; ++pattern)
    {
      Point diagonal(center);
      for (UnsignedInteger i = 0; i < dimension_; ++i)
      {
        const Scalar width = box.upper[i] - box.lower[i];
        Bool useLow = false;
        if (pattern == 0)
          useLow = true;
        else if (pattern == 1)
          useLow = false;
        else if (pattern == 2)
          useLow = ((i % 2) == 0);
        else
          useLow = ((i % 2) != 0);
        diagonal[i] = useLow ? (box.lower[i] + probeOffset * width) : (box.upper[i] - probeOffset * width);
      }
      probes[index] = diagonal;
      ++index;
    }
    return probes;
  }

  Scalar evaluateModel(const SublevelLocalModel & model, const Point & point) const
  {
    Point delta(point - model.center);
    Scalar value = model.centerValue;
    if (model.hasGradient)
    {
      for (UnsignedInteger i = 0; i < dimension_; ++i)
        value += model.gradient[i] * delta[i];
    }
    if (model.hasHessian)
    {
      Scalar quadratic = 0.0;
      for (UnsignedInteger i = 0; i < dimension_; ++i)
        for (UnsignedInteger j = 0; j < dimension_; ++j)
          quadratic += delta[i] * model.hessian(i, j) * delta[j];
      value += 0.5 * quadratic;
    }
    return value;
  }

  Bool evaluateGradient(const Point & point, Matrix & gradient) const
  {
    checkEvaluationBudget();
    ++gradientCount_;
    try
    {
      gradient = function_.getGradient().getImplementation()->gradient(point);
      if ((gradient.getNbRows() != dimension_) || (gradient.getNbColumns() != outputDimension_))
        return false;
      const UnsignedInteger rowCount = gradient.getNbRows();
      const UnsignedInteger columnCount = gradient.getNbColumns();
      for (UnsignedInteger i = 0; i < rowCount; ++i)
        for (UnsignedInteger j = 0; j < columnCount; ++j)
          if (!std::isfinite(gradient(i, j)))
            return false;
    }
    catch (const InterruptionException &)
    {
      throw;
    }
    catch (const Exception &)
    {
      return false;
    }
    return true;
  }

  Bool evaluateHessian(const Point & point, Collection<Matrix> & hessians) const
  {
    checkEvaluationBudget();
    ++hessianCount_;
    try
    {
      const SymmetricTensor tensor(function_.getHessian().getImplementation()->hessian(point));
      if ((tensor.getNbRows() != dimension_) || (tensor.getNbColumns() != dimension_) || (tensor.getNbSheets() != outputDimension_))
        return false;
      hessians = Collection<Matrix>(outputDimension_);
      for (UnsignedInteger sheet = 0; sheet < outputDimension_; ++sheet)
      {
        Matrix hessian(dimension_, dimension_);
        for (UnsignedInteger i = 0; i < dimension_; ++i)
          for (UnsignedInteger j = 0; j < dimension_; ++j)
          {
            hessian(i, j) = tensor(i, j, sheet);
            if (!std::isfinite(hessian(i, j)))
              return false;
          }
        hessians[sheet] = hessian;
      }
    }
    catch (const InterruptionException &)
    {
      throw;
    }
    catch (const Exception &)
    {
      return false;
    }
    return true;
  }

  void assessBox(SublevelBox & box)
  {
    box.contribution = 0.0;
    box.uncertainty = 0.0;
    // Default split coordinate: the widest coordinate in relative terms, used
    // only if the box cannot be assessed and must be split blindly.
    box.splitCoordinate = 0;
    Scalar widestRelative = -1.0;
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      const Scalar width = box.upper[i] - box.lower[i];
      const Scalar relativeWidth = width / std::max(1.0, std::max(std::abs(box.lower[i]), std::abs(box.upper[i])));
      if (relativeWidth > widestRelative)
      {
        widestRelative = relativeWidth;
        box.splitCoordinate = i;
      }
    }
    if (!(box.mass.upper > 0.0) && !(box.mass.estimate > 0.0))
      return;
    // In generic black-box mode the box mass estimate drives both the
    // contribution and the heuristic residual uncertainty.  The rigorous
    // upper bound is kept in the box mass structure for the future
    // certified mode, where it will replace this estimate.
    const Scalar boxMassEstimate = box.mass.estimate > 0.0 ? box.mass.estimate : box.mass.upper;
    const Point center(boxCenter(box));
    Point centerValues;
    if (!evaluateVector(center, centerValues))
    {
      box.contribution = 0.0;
      box.uncertainty = boxMassEstimate;
      return;
    }
    Collection<SublevelLocalModel> models(outputDimension_);
    for (UnsignedInteger j = 0; j < outputDimension_; ++j)
    {
      models[j].center = center;
      models[j].centerValue = centerValues[j];
    }
    Bool hasGradientModel = false;
    if (gradientAvailable_)
    {
      Matrix gradientMatrix;
      if (evaluateGradient(center, gradientMatrix))
      {
        hasGradientModel = true;
        for (UnsignedInteger j = 0; j < outputDimension_; ++j)
        {
          models[j].hasGradient = true;
          models[j].gradient = Point(dimension_);
          for (UnsignedInteger i = 0; i < dimension_; ++i)
            models[j].gradient[i] = gradientMatrix(i, j);
        }
        if (hessianAvailable_)
        {
          Collection<Matrix> hessianMatrices;
          if (evaluateHessian(center, hessianMatrices))
          {
            for (UnsignedInteger j = 0; j < outputDimension_; ++j)
            {
              models[j].hasHessian = true;
              models[j].hessian = hessianMatrices[j];
            }
          }
        }
      }
    }
    const Collection<Point> probes(buildInteriorProbes(box));
    const UnsignedInteger probeCount = probes.getSize();
    Collection<Point> probeValues(probeCount);
    for (UnsignedInteger i = 0; i < probeCount; ++i)
    {
      if (!evaluateVector(probes[i], probeValues[i]))
      {
        box.contribution = 0.0;
        box.uncertainty = boxMassEstimate;
        return;
      }
    }
    // Coordinate-wise majorants of the linear and quadratic terms on the
    // box, per output component.  They avoid enumerating the 2^n corners and
    // remain exact for an affine map.
    Point halfWidth(dimension_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      halfWidth[i] = 0.5 * (box.upper[i] - box.lower[i]);
    Bool allModelsFinite = true;
    for (UnsignedInteger j = 0; j < outputDimension_; ++j)
    {
      SublevelLocalModel & model = models[j];
      Scalar linearBound = 0.0;
      if (model.hasGradient)
        for (UnsignedInteger i = 0; i < dimension_; ++i)
          linearBound += std::abs(model.gradient[i]) * halfWidth[i];
      Scalar quadraticBound = 0.0;
      if (model.hasHessian)
      {
        for (UnsignedInteger i = 0; i < dimension_; ++i)
          quadraticBound += 0.5 * std::abs(model.hessian(i, i)) * halfWidth[i] * halfWidth[i];
        for (UnsignedInteger i = 0; i < dimension_; ++i)
          for (UnsignedInteger l = i + 1; l < dimension_; ++l)
            quadraticBound += std::abs(model.hessian(i, l)) * halfWidth[i] * halfWidth[l];
      }
      const Scalar modelHalfWidth = model.hasGradient ? linearBound : 0.0;
      model.selectedMinimum = model.centerValue - modelHalfWidth - quadraticBound;
      model.selectedMaximum = model.centerValue + modelHalfWidth + quadraticBound;
      for (UnsignedInteger i = 0; i < probeCount; ++i)
      {
        const Scalar selectedValue = evaluateModel(model, probes[i]);
        model.selectedResidual = std::max(model.selectedResidual, std::abs(probeValues[i][j] - selectedValue));
        if (model.hasGradient)
        {
          Point delta(probes[i] - model.center);
          Scalar affineValue = model.centerValue;
          for (UnsignedInteger l = 0; l < dimension_; ++l)
            affineValue += model.gradient[l] * delta[l];
          model.affineResidual = std::max(model.affineResidual, std::abs(probeValues[i][j] - affineValue));
        }
      }
      if (!std::isfinite(model.selectedResidual) || !std::isfinite(model.affineResidual)
          || !std::isfinite(model.selectedMinimum) || !std::isfinite(model.selectedMaximum))
        allModelsFinite = false;
    }
    // Choose the split coordinate from the local model variation, which is
    // already available, so that no extra derivative evaluation is needed.
    // The quadratic diagonal and cross terms matter when the gradient
    // vanishes at the box centre, as for a quadratic map near its minimum.
    UnsignedInteger bestCoordinate = 0;
    Scalar bestScore = -1.0;
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      const Scalar width = box.upper[i] - box.lower[i];
      Scalar score = 0.0;
      for (UnsignedInteger j = 0; j < outputDimension_; ++j)
      {
        const SublevelLocalModel & model = models[j];
        if (model.hasGradient)
          score += std::abs(model.gradient[i]) * width;
        if (model.hasHessian)
        {
          score += 0.5 * std::abs(model.hessian(i, i)) * width * width;
          for (UnsignedInteger l = 0; l < dimension_; ++l)
            if (l != i)
              score += 0.5 * std::abs(model.hessian(i, l)) * width * (box.upper[l] - box.lower[l]);
        }
      }
      if (!(score > 0.0))
        score = width / std::max(1.0, std::max(std::abs(box.lower[i]), std::abs(box.upper[i])));
      if ((score > bestScore) || ((score == bestScore) && (width > (box.upper[bestCoordinate] - box.lower[bestCoordinate]))))
      {
        bestScore = score;
        bestCoordinate = i;
      }
    }
    box.splitCoordinate = bestCoordinate;
    if (!allModelsFinite)
    {
      box.contribution = 0.0;
      box.uncertainty = boxMassEstimate;
      return;
    }
    // Component-wise classification of the target event.  Tightening each
    // constraint by its measured component residual gives the inside test;
    // relaxing it by the same residual gives the outside test.  The remaining
    // boundary boxes stay unresolved without enumerating the 2^p threshold
    // corners.
    Bool inside = true;
    Bool outside = false;
    for (UnsignedInteger k = 0; k < constraints_.getSize(); ++k)
    {
      const OutputConstraint & constraint = constraints_[k];
      const SublevelLocalModel & model = models[constraint.component];
      Scalar constraintMinimum = 0.0;
      Scalar constraintMaximum = 0.0;
      if (constraint.sign > 0.0)
      {
        constraintMinimum = model.selectedMinimum;
        constraintMaximum = model.selectedMaximum;
      }
      else
      {
        constraintMinimum = -model.selectedMaximum;
        constraintMaximum = -model.selectedMinimum;
      }
      if (!(constraintMaximum + model.selectedResidual <= constraint.bound))
        inside = false;
      if (constraintMinimum - model.selectedResidual > constraint.bound)
        outside = true;
    }
    if (outside)
    {
      box.contribution = 0.0;
      box.uncertainty = 0.0;
      return;
    }
    if (inside)
    {
      box.contribution = boxMassEstimate;
      box.uncertainty = 0.0;
      return;
    }
    // Boundary box: estimate its contribution from the local affine model
    // when possible, with an uncertainty fraction driven by the measured
    // discrepancy.  Otherwise the whole cell mass remains undecided.
    if (hasGradientModel)
    {
      Scalar fraction = 0.0;
      for (UnsignedInteger k = 0; k < constraints_.getSize(); ++k)
      {
        const SublevelLocalModel & model = models[constraints_[k].component];
        Scalar variation = 0.0;
        if (model.hasGradient)
          for (UnsignedInteger i = 0; i < dimension_; ++i)
            variation += std::abs(model.gradient[i]) * (box.upper[i] - box.lower[i]);
        Scalar componentFraction = 1.0;
        if (variation > 0.0)
          componentFraction = std::min(1.0, std::max(0.0, 2.0 * model.affineResidual / variation));
        fraction = std::max(fraction, componentFraction);
      }
      Scalar affineMass = 0.0;
      Scalar affineError = boxMassEstimate;
      if ((dimension_ == 2) && estimateAffineConstraintMass(box, models, affineMass, affineError))
      {
        box.contribution = std::min(boxMassEstimate, std::max(0.0, affineMass));
        box.uncertainty = std::min(boxMassEstimate, std::max(boxMassEstimate * fraction, affineError));
      }
      else
      {
        box.contribution = 0.0;
        box.uncertainty = boxMassEstimate;
      }
      if (!std::isfinite(box.contribution) || !std::isfinite(box.uncertainty))
      {
        box.contribution = 0.0;
        box.uncertainty = boxMassEstimate;
      }
      return;
    }
    box.contribution = 0.0;
    box.uncertainty = boxMassEstimate;
  }

  Bool estimateAffineConstraintMass(const SublevelBox & box,
                                    const Collection<SublevelLocalModel> & models,
                                    Scalar & mass,
                                    Scalar & quadratureError) const
  {
    if (dimension_ != 2)
      return false;
    const Scalar lower1 = box.lower[0];
    const Scalar upper1 = box.upper[0];
    const Scalar lower2 = box.lower[1];
    const Scalar upper2 = box.upper[1];
    const Point center(boxCenter(box));
    const Scalar center1 = center[0];
    const Scalar center2 = center[1];
    const Distribution & marginal1 = marginals_[0];
    const Distribution & marginal2 = marginals_[1];
    const Scalar boxMass = box.mass.estimate;
    const UnsignedInteger constraintCount = constraints_.getSize();
    Collection<Scalar> lineA(constraintCount);
    Collection<Scalar> lineB(constraintCount);
    Collection<Scalar> lineR(constraintCount);
    Bool allStationary = true;
    for (UnsignedInteger k = 0; k < constraintCount; ++k)
    {
      const OutputConstraint & constraint = constraints_[k];
      const SublevelLocalModel & model = models[constraint.component];
      if (!model.hasGradient)
        return false;
      const Scalar sign = constraint.sign;
      lineA[k] = sign * model.gradient[0];
      lineB[k] = sign * model.gradient[1];
      lineR[k] = constraint.bound - sign * model.centerValue;
      if ((lineA[k] != 0.0) || (lineB[k] != 0.0))
        allStationary = false;
    }
    if (allStationary)
    {
      Bool satisfied = true;
      for (UnsignedInteger k = 0; k < constraintCount; ++k)
        if (lineR[k] < 0.0)
        {
          satisfied = false;
          break;
        }
      mass = satisfied ? boxMass : 0.0;
      quadratureError = 0.0;
      return true;
    }
    // Conditional probability that the second coordinate lies in
    // [intervalLower, intervalUpper] given the first coordinate.  For an
    // independent antecedent this is a marginal CDF difference; for a
    // general joint antecedent it uses the distribution's conditional CDF.
    const auto conditionalMass = [&](const Scalar firstCoordinate, const Scalar intervalLower, const Scalar intervalUpper, Scalar & conditionalValue) -> Bool
    {
      if (!(intervalUpper > intervalLower))
      {
        conditionalValue = 0.0;
        return true;
      }
      try
      {
        if (independent_)
          conditionalValue = SpecFunc::Clip01(marginal2.computeCDF(intervalUpper) - marginal2.computeCDF(intervalLower));
        else
        {
          const Point condition(1, firstCoordinate);
          conditionalValue = SpecFunc::Clip01(antecedent_.computeConditionalCDF(intervalUpper, condition)
                                             - antecedent_.computeConditionalCDF(intervalLower, condition));
        }
      }
      catch (const InterruptionException &)
      {
        throw;
      }
      catch (const Exception &)
      {
        return false;
      }
      return std::isfinite(conditionalValue);
    };
    // Split the first-coordinate range where any affine constraint enters or
    // leaves the box, where a constraint depends only on the first
    // coordinate, or where two constraint boundaries intersect inside the
    // box.  On each resulting segment the active lower and upper boundaries
    // in the second coordinate do not change.
    Collection<Scalar> cuts(2);
    cuts[0] = lower1;
    cuts[1] = upper1;
    for (UnsignedInteger k = 0; k < constraintCount; ++k)
    {
      const Scalar a = lineA[k];
      const Scalar b = lineB[k];
      const Scalar r = lineR[k];
      if (b != 0.0)
      {
        if (a != 0.0)
        {
          const Scalar cutAtLower = center1 + (r - b * (lower2 - center2)) / a;
          const Scalar cutAtUpper = center1 + (r - b * (upper2 - center2)) / a;
          if (std::isfinite(cutAtLower) && (cutAtLower > lower1) && (cutAtLower < upper1))
            cuts.add(cutAtLower);
          if (std::isfinite(cutAtUpper) && (cutAtUpper > lower1) && (cutAtUpper < upper1))
            cuts.add(cutAtUpper);
        }
      }
      else if (a != 0.0)
      {
        const Scalar firstRoot = center1 + r / a;
        if (std::isfinite(firstRoot) && (firstRoot > lower1) && (firstRoot < upper1))
          cuts.add(firstRoot);
      }
    }
    for (UnsignedInteger k = 0; k < constraintCount; ++k)
      for (UnsignedInteger l = k + 1; l < constraintCount; ++l)
      {
        const Scalar a1 = lineA[k];
        const Scalar b1 = lineB[k];
        const Scalar a2 = lineA[l];
        const Scalar b2 = lineB[l];
        const Scalar determinant = a1 * b2 - a2 * b1;
        if (determinant == 0.0)
          continue;
        const Scalar delta1 = (lineR[k] * b2 - b1 * lineR[l]) / determinant;
        const Scalar delta2 = (a1 * lineR[l] - lineR[k] * a2) / determinant;
        const Scalar intersection1 = center1 + delta1;
        const Scalar intersection2 = center2 + delta2;
        if (std::isfinite(intersection1) && std::isfinite(intersection2)
            && (intersection1 > lower1) && (intersection1 < upper1)
            && (intersection2 >= lower2) && (intersection2 <= upper2))
          cuts.add(intersection1);
      }
    std::sort(cuts.begin(), cuts.end());
    // Event mass conditional on the first coordinate, computed by
    // intersecting all affine constraints with the second-coordinate range of
    // the box.  Conditioned on the first coordinate, the admissible set in
    // the second coordinate is a single interval, so the cost remains linear
    // in the number of output constraints.
    const auto eventMass = [&](const Scalar firstCoordinate, Scalar & conditionalValue) -> Bool
    {
      Scalar intervalLower = lower2;
      Scalar intervalUpper = upper2;
      for (UnsignedInteger k = 0; k < constraintCount; ++k)
      {
        const Scalar residual = lineR[k] - lineA[k] * (firstCoordinate - center1);
        if (!std::isfinite(residual))
          return false;
        const Scalar b = lineB[k];
        if (b == 0.0)
        {
          if (residual < 0.0)
          {
            conditionalValue = 0.0;
            return true;
          }
          continue;
        }
        const Scalar bound = center2 + residual / b;
        if (!std::isfinite(bound))
          return false;
        if (b > 0.0)
          intervalUpper = std::min(intervalUpper, bound);
        else
          intervalLower = std::max(intervalLower, bound);
        if (!(intervalUpper > intervalLower))
        {
          conditionalValue = 0.0;
          return true;
        }
      }
      return conditionalMass(firstCoordinate, intervalLower, intervalUpper, conditionalValue);
    };
    const auto integrateRule = [&](const Sample & nodes,
                                   const Point & weights,
                                   Scalar & integral) -> Bool
    {
      integral = 0.0;
      for (UnsignedInteger segment = 0; segment + 1 < cuts.getSize(); ++segment)
      {
        const Scalar segmentLower = cuts[segment];
        const Scalar segmentUpper = cuts[segment + 1];
        if (!(segmentUpper > segmentLower))
          continue;
        const Scalar quantileStart = SpecFunc::Clip01(marginal1.computeCDF(segmentLower));
        const Scalar quantileEnd = SpecFunc::Clip01(marginal1.computeCDF(segmentUpper));
        const Scalar intervalProbability = quantileEnd - quantileStart;
        if (!(intervalProbability > 0.0))
          continue;
        Scalar segmentIntegral = 0.0;
        for (UnsignedInteger node = 0; node < nodes.getSize(); ++node)
        {
          const Scalar quantileValue = quantileStart + nodes(node, 0) * intervalProbability;
          Point quantilePoint;
          try
          {
            quantilePoint = marginal1.computeQuantile(SpecFunc::Clip01(quantileValue));
          }
          catch (const InterruptionException &)
          {
            throw;
          }
          catch (const Exception &)
          {
            return false;
          }
          if (quantilePoint.getSize() != 1 || !std::isfinite(quantilePoint[0]))
            return false;
          const Scalar firstCoordinate = quantilePoint[0];
          Scalar conditional = 0.0;
          if (!eventMass(firstCoordinate, conditional))
            return false;
          segmentIntegral += weights[node] * conditional;
        }
        integral += intervalProbability * segmentIntegral;
      }
      return std::isfinite(integral);
    };
    Scalar coarseMass = 0.0;
    Scalar fineMass = 0.0;
    if (!integrateRule(boundaryNodes_, boundaryWeights_, coarseMass)
        || !integrateRule(boundaryNodesFine_, boundaryWeightsFine_, fineMass))
      return false;
    const Scalar clippedFine = std::min(boxMass, std::max(0.0, fineMass));
    const Scalar clippedCoarse = std::min(boxMass, std::max(0.0, coarseMass));
    if (!std::isfinite(clippedFine) || !std::isfinite(clippedCoarse))
      return false;
    mass = clippedFine;
    // The finer rule is the estimate; the difference between the two rules
    // is the quadrature error indicator passed to the box residual budget.
    quadratureError = std::min(boxMass, 2.0 * std::abs(clippedFine - clippedCoarse));
    return true;
  }

  Bool canSplit(const SublevelBox & box) const
  {
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      if ((box.upper[i] > box.lower[i])
          && (0.5 * box.lower[i] + 0.5 * box.upper[i] > box.lower[i])
          && (0.5 * box.lower[i] + 0.5 * box.upper[i] < box.upper[i]))
        return true;
    }
    return false;
  }

  void addChild(SublevelBox & child)
  {
    assessBox(child);
    totalEstimate_ += child.contribution;
    totalUncertainty_ += child.uncertainty;
    if (child.uncertainty > 0.0)
      activeBoxes_.insert(std::make_pair(std::make_pair(child.uncertainty, ++nextBoxId_), child));
  }

  // Store the function and antecedent by copy: the integrator is short-lived
  // and the Function/Distribution interfaces use shared implementations.
  Function function_;
  Distribution antecedent_;
  UnsignedInteger dimension_ = 0;
  UnsignedInteger outputDimension_ = 0;
  Collection<OutputConstraint> constraints_;
  Bool eventImpossible_ = false;
  Scalar tolerance_ = 0.0;
  Scalar tailEpsilon_ = 0.0;
  UnsignedInteger maximumCells_ = 0;
  UnsignedInteger maximumEvaluations_ = 0;
  UnsignedInteger maximumDepth_ = 0;
  UnsignedInteger boundaryNodesNumber_ = 0;
  Bool independent_ = false;
  Bool gradientAvailable_ = false;
  Bool hessianAvailable_ = false;
  Collection<Distribution> marginals_;
  Point clippedLower_;
  Point clippedUpper_;
  Scalar tailUpper_ = 0.0;
  Sample boundaryNodes_;
  Point boundaryWeights_;
  Sample boundaryNodesFine_;
  Point boundaryWeightsFine_;
  std::map<std::pair<Scalar, UnsignedInteger>, SublevelBox> activeBoxes_;
  UnsignedInteger nextBoxId_ = 0;
  UnsignedInteger createdCells_ = 0;
  Scalar totalEstimate_ = 0.0;
  Scalar totalUncertainty_ = 0.0;
  mutable UnsignedInteger evaluationCount_ = 0;
  mutable UnsignedInteger gradientCount_ = 0;
  mutable UnsignedInteger hessianCount_ = 0;
}; // AdaptiveSublevelCDF

String rangeModeToString(const PushForwardDistribution::RangeMode rangeMode)
{
  switch (rangeMode)
  {
    case PushForwardDistribution::SAMPLING:
      return "SAMPLING";
    case PushForwardDistribution::OPTIMIZATION:
      return "OPTIMIZATION";
    case PushForwardDistribution::USER:
      return "USER";
    default:
      return "UNKNOWN";
  }
}

} // namespace PushForwardDistributionFunctions

/* Default constructor */
PushForwardDistribution::PushForwardDistribution()
  : DistributionImplementation()
  , function_(IdentityFunction(1))
  , antecedent_(Uniform(0.0, 1.0))
  , solver_(LeastSquaresEquationsSolver(ResourceMap::GetAsScalar("Solver-DefaultAbsoluteError"),
                                        ResourceMap::GetAsScalar("Solver-DefaultRelativeError"),
                                        ResourceMap::GetAsScalar("PushForwardDistribution-SolverResidualTolerance"),
                                        ResourceMap::GetAsUnsignedInteger("Solver-DefaultMaximumFunctionEvaluation")))
  , univariateCDFDistribution_()
  , univariateCDFAntecedentMass_(1.0)
  , rangeMode_(OPTIMIZATION)
  , userRange_()
  , hasUserRange_(false)
{
  setFunctionAndAntecedent(function_, antecedent_);
}

/* Parameters constructor */
PushForwardDistribution::PushForwardDistribution(const Function & function,
    const Distribution & antecedent)
  : DistributionImplementation()
  , function_()
  , antecedent_()
  , solver_(LeastSquaresEquationsSolver(ResourceMap::GetAsScalar("Solver-DefaultAbsoluteError"),
                                        ResourceMap::GetAsScalar("Solver-DefaultRelativeError"),
                                        ResourceMap::GetAsScalar("PushForwardDistribution-SolverResidualTolerance"),
                                        ResourceMap::GetAsUnsignedInteger("Solver-DefaultMaximumFunctionEvaluation")))
  , univariateCDFDistribution_()
  , univariateCDFAntecedentMass_(1.0)
  , rangeMode_(OPTIMIZATION)
  , userRange_()
  , hasUserRange_(false)
{
  setFunctionAndAntecedent(function, antecedent);
}

/* Comparison operator */
Bool PushForwardDistribution::operator ==(const PushForwardDistribution & other) const
{
  if (this == &other) return true;
  if ((function_ != other.function_) || (antecedent_ != other.antecedent_)) return false;
  if ((rangeMode_ != other.rangeMode_) || (hasUserRange_ != other.hasUserRange_)) return false;
  if (hasUserRange_ && !(userRange_ == other.userRange_)) return false;
  return true;
}

Bool PushForwardDistribution::equals(const DistributionImplementation & other) const
{
  const PushForwardDistribution* p_other = dynamic_cast<const PushForwardDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String PushForwardDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << PushForwardDistribution::GetClassName()
      << " name=" << getName()
      << " function=" << function_
      << " antecedent=" << antecedent_
      << " solver=" << solver_
      << " rangeMode=" << PushForwardDistributionFunctions::rangeModeToString(rangeMode_);
  if (hasUserRange_)
    oss << " userRange=" << userRange_;
  return oss;
}

String PushForwardDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "=f(" << antecedent_.__str__() << ") with f=" << function_.getEvaluation().__str__();
  return oss;
}

/* Virtual constructor */
PushForwardDistribution * PushForwardDistribution::clone() const
{
  return new PushForwardDistribution(*this);
}

/* Set the function and antecedent with check */
void PushForwardDistribution::setFunctionAndAntecedent(const Function & function,
    const Distribution & antecedent)
{
  const UnsignedInteger inputDimension = function.getInputDimension();
  const UnsignedInteger outputDimension = function.getOutputDimension();
  if (inputDimension != antecedent.getDimension())
    throw InvalidArgumentException(HERE) << "Error: the function must have an input dimension equal to the dimension of the antecedent, here input dimension=" << inputDimension << " and dimension of the antecedent=" << antecedent.getDimension();
  if (!antecedent.isContinuous())
    throw InvalidArgumentException(HERE) << "Error: the antecedent must be absolutely continuous, here isContinuous()=" << antecedent.isContinuous();
  if ((rangeMode_ == USER) && hasUserRange_ && (userRange_.getDimension() != outputDimension))
    throw InvalidArgumentException(HERE) << "Error: the user-supplied range has dimension=" << userRange_.getDimension() << " whereas the function output dimension is=" << outputDimension;
  // A nonlinear co-area map is accepted for sampling, range and moments: these
  // operations only need evaluations of the function or integrals over the
  // input space. The co-area density itself needs an implicit fibre and is
  // rejected in computePDF() when the function does not declare its affinity.
  //
  // Build the complete new state in a copy and commit it only once the search
  // box and the range have been computed, so that a failure leaves the object
  // unchanged.
  PushForwardDistribution candidate(*this);
  candidate.function_ = function;
  candidate.antecedent_ = antecedent;
  candidate.univariateCDFDistribution_.reset();
  candidate.univariateCDFAntecedentMass_ = 1.0;
  // The search box only depends on the antecedent, cache it: rebuilding it at
  // each PDF evaluation would redo the marginal quantiles and the mean
  candidate.searchInterval_ = candidate.buildSearchInterval();
  candidate.setDimension(outputDimension);
  // We don't know if the function is thread-safe and it could be called in parallel in computePDF()
  candidate.setParallel(false);
  candidate.isAlreadyComputedMean_ = false;
  candidate.isAlreadyComputedCovariance_ = false;
  candidate.computeRange();
  *this = candidate;
}

/* Function accessors */
void PushForwardDistribution::setFunction(const Function & function)
{
  setFunctionAndAntecedent(function, antecedent_);
}

Function PushForwardDistribution::getFunction() const
{
  return function_;
}

/* Antecedent accessor */
void PushForwardDistribution::setAntecedent(const Distribution & antecedent)
{
  setFunctionAndAntecedent(function_, antecedent);
}

Distribution PushForwardDistribution::getAntecedent() const
{
  return antecedent_;
}

/* Set the solver used to invert the function */
void PushForwardDistribution::setSolver(const Solver & solver)
{
  solver_ = solver;
}

Solver PushForwardDistribution::getSolver() const
{
  return solver_;
}

/* Range computation mode accessor */
void PushForwardDistribution::setRangeMode(const RangeMode rangeMode)
{
  if (rangeMode == rangeMode_) return;
  if ((rangeMode == USER) && !hasUserRange_)
    throw InvalidArgumentException(HERE) << "Error: cannot switch to USER range mode before setting a range with setRange()";
  const RangeMode previousMode = rangeMode_;
  const Interval previousRange(getRange());
  rangeMode_ = rangeMode;
  try
  {
    computeRange();
  }
  catch (...)
  {
    // Keep the object consistent with its previous range and mode if the
    // range computation fails, for example with an invalid ResourceMap entry
    rangeMode_ = previousMode;
    DistributionImplementation::setRange(previousRange);
    throw;
  }
}

PushForwardDistribution::RangeMode PushForwardDistribution::getRangeMode() const
{
  return rangeMode_;
}

/* User supplied range accessor, switches to USER mode */
void PushForwardDistribution::setRange(const Interval & range)
{
  DistributionImplementation::setRange(range);
  userRange_ = range;
  hasUserRange_ = true;
  rangeMode_ = USER;
}

/* Get one realization of the distribution */
Point PushForwardDistribution::getRealization() const
{
  return function_(antecedent_.getRealization());
}

/* Get the i-th marginal distribution */
Distribution PushForwardDistribution::getMarginal(const UnsignedInteger i) const
{
  if (isCopula())
    return new IndependentCopula(1);
  return getMarginal(Indices(1, i));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution PushForwardDistribution::getMarginal(const Indices & indices) const
{
  if (!indices.check(dimension_))
    throw InvalidArgumentException(HERE) << "Marginal indices cannot exceed dimension";
  Indices full(dimension_);
  full.fill();
  if (indices == full)
    return clone();
  if (isCopula() && (indices.getSize() == 1))
    return new Uniform(0.0, 1.0);
  // The marginal of the push-forward Y = f(X) on the selected output
  // components is the push-forward of the same antecedent X by the
  // restriction f_I of f to those components. Restricting the function
  // instead of integrating a MarginalDistribution avoids the numerical
  // integration over the discarded output components.
  PushForwardDistribution marginal(*this);
  // Reject an empty selection through setDimension() and reset the
  // dimension dependent caches
  marginal.setDimension(indices.getSize());
  marginal.function_ = function_.getMarginal(indices);
  marginal.univariateCDFDistribution_.reset();
  marginal.univariateCDFAntecedentMass_ = 1.0;
  marginal.isAlreadyComputedMean_ = false;
  marginal.isAlreadyComputedCovariance_ = false;
  marginal.isAlreadyComputedGaussNodesAndWeights_ = false;
  marginal.isAlreadyComputedStandardDistribution_ = false;
  marginal.p_standardDistribution_.reset();
  marginal.isAlreadyCreatedGeneratingFunction_ = false;
  // Keep the range mode and slice the current range and the user range
  // without switching to USER mode
  marginal.DistributionImplementation::setRange(range_.getMarginal(indices));
  if (hasUserRange_ && (userRange_.getDimension() == dimension_))
    marginal.userRange_ = userRange_.getMarginal(indices);
  else
    marginal.hasUserRange_ = false;
  marginal.setDescription(getDescription().select(indices));
  return marginal.clone();
}

/* Compute the numerical range of the distribution given the parameters values */
void PushForwardDistribution::computeRange()
{
  switch (rangeMode_)
  {
    case SAMPLING:
      computeRangeBySampling();
      break;
    case OPTIMIZATION:
      computeRangeByOptimization();
      break;
    case USER:
      if (!hasUserRange_)
        throw InvalidArgumentException(HERE) << "Error: no user-supplied range has been set in USER range mode";
      if (userRange_.getDimension() != function_.getOutputDimension())
        throw InvalidArgumentException(HERE) << "Error: the user-supplied range has dimension=" << userRange_.getDimension() << " whereas the function output dimension is=" << function_.getOutputDimension();
      DistributionImplementation::setRange(userRange_);
      break;
    default:
      throw InvalidArgumentException(HERE) << "Error: unknown range mode=" << static_cast<UnsignedInteger>(rangeMode_);
  }
}

/* Compute the numerical range of the distribution in SAMPLING mode */
void PushForwardDistribution::computeRangeBySampling()
{
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  const UnsignedInteger sampleSize = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-SampleSize");
  const Sample sample(function_(antecedent_.getSample(sampleSize)));
  const Point lowerBound(sample.getMin());
  const Point upperBound(sample.getMax());
  Point marginedLowerBound(outputDimension);
  Point marginedUpperBound(outputDimension);
  const Scalar rangeMargin = ResourceMap::GetAsScalar("PushForwardDistribution-RangeMargin");
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
  {
    // Add a margin to each marginal span to avoid rejecting points lying on
    // the edge of the sampled support
    const Scalar halfSpan = rangeMargin * (upperBound[i] - lowerBound[i]);
    marginedLowerBound[i] = lowerBound[i] - halfSpan;
    marginedUpperBound[i] = upperBound[i] + halfSpan;
  }
  const Interval::BoolCollection finiteLowerBound(outputDimension, true);
  const Interval::BoolCollection finiteUpperBound(outputDimension, true);
  DistributionImplementation::setRange(Interval(marginedLowerBound, marginedUpperBound, finiteLowerBound, finiteUpperBound));
}

/* Compute the numerical range of the distribution in OPTIMIZATION mode */
void PushForwardDistribution::computeRangeByOptimization()
{
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  const UnsignedInteger inputDimension = antecedent_.getDimension();
  const Interval searchInterval(searchInterval_);
  const Interval antecedentRange(antecedent_.getRange());
  const Interval::BoolCollection antecedentFiniteLowerBound(antecedentRange.getFiniteLowerBound());
  const Interval::BoolCollection antecedentFiniteUpperBound(antecedentRange.getFiniteUpperBound());
  const UnsignedInteger maximumMultiStart = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-MaximumMultiStart");
  if (maximumMultiStart == 0)
    throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-MaximumMultiStart must be positive";
  const String solverName = ResourceMap::GetAsString("PushForwardDistribution-OptimizationAlgorithm");
  const Scalar boundaryTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-RangeBoundaryTolerance");
  if (!(boundaryTolerance >= 0.0))
    throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution-RangeBoundaryTolerance must be non-negative";

  // Deterministic low-discrepancy starting points in the unit box, with both
  // opposite corners explicitly present so that linear or boundary extrema
  // are reached even when the local solver stops early. Halton's sequence has
  // no dimension ceiling and takes over above the Sobol maximum dimension.
  const LowDiscrepancySequence sequence = (inputDimension <= SobolSequence::MaximumDimension)
                                          ? LowDiscrepancySequence(SobolSequence(inputDimension))
                                          : LowDiscrepancySequence(HaltonSequence(inputDimension));
  Sample normalizedStartingSample(0, inputDimension);
  for (UnsignedInteger k = 0; k < maximumMultiStart; ++k)
  {
    Point normalizedPoint(sequence.generate());
    if (maximumMultiStart > 1)
    {
      if (k + 2 == maximumMultiStart)
        normalizedPoint = Point(inputDimension, 0.0);
      else if (k + 1 == maximumMultiStart)
        normalizedPoint = Point(inputDimension, 1.0);
    }
    normalizedStartingSample.add(normalizedPoint);
  }

  Point lowerBound(outputDimension);
  Point upperBound(outputDimension);
  Interval::BoolCollection finiteLowerBound(outputDimension, true);
  Interval::BoolCollection finiteUpperBound(outputDimension, true);
  for (UnsignedInteger outputIndex = 0; outputIndex < outputDimension; ++outputIndex)
  {
    for (UnsignedInteger side = 0; side < 2; ++side)
    {
      const Scalar sign = (side == 0) ? 1.0 : -1.0;
      const std::shared_ptr<PushForwardDistributionFunctions::RangeOptimizationState> state = std::make_shared<PushForwardDistributionFunctions::RangeOptimizationState>();
      const Function objective(new PushForwardDistributionFunctions::PushForwardRangeEvaluation(function_, searchInterval, outputIndex, sign, state));
      OptimizationProblem problem(objective);
      problem.setBounds(Interval(inputDimension));
      OptimizationAlgorithm solver(OptimizationAlgorithm::GetByName(solverName));
      solver.setProblem(problem);
      MultiStart multiStart(solver, normalizedStartingSample);
      try
      {
        multiStart.run();
      }
      catch (const InterruptionException &)
      {
        throw;
      }
      catch (const Exception & ex)
      {
        // A recorded interruption takes precedence over the solver failure it
        // may have caused
        if (state->interruption_)
          std::rethrow_exception(state->interruption_);
        throw InternalException(HERE) << "Error: the range optimization failed for output marginal " << outputIndex << " in " << (side == 0 ? "minimization" : "maximization") << " mode: " << ex;
      }
      // Some solvers swallow the interruption exception in their own handler:
      // rethrow the recorded one after they return
      if (state->interruption_)
        std::rethrow_exception(state->interruption_);
      if (!state->hasFiniteValue_)
        throw InternalException(HERE) << "Error: the range optimization found no finite value for output marginal " << outputIndex;
      const Scalar bound = sign * state->bestFiniteObjective_;
      Bool isUnbounded = state->nonFiniteValue_;
      // Use the point that realized the best finite objective rather than the
      // solver result, which may come from a different start when some starts
      // failed or ended on the penalty value
      const Point bestNormalizedPoint(state->bestNormalizedPoint_);
      if (bestNormalizedPoint.getDimension() == inputDimension)
        for (UnsignedInteger j = 0; j < inputDimension; ++j)
        {
          // The search box is clipped beyond the support of the antecedent: an
          // extremum reached on a clipped face may continue to improve outside
          // the numerical box, so the corresponding image bound is not proven
          // finite
          const Scalar normalizedCoordinate = std::min(1.0, std::max(0.0, bestNormalizedPoint[j]));
          if (!antecedentFiniteLowerBound[j] && (normalizedCoordinate <= boundaryTolerance))
            isUnbounded = true;
          if (!antecedentFiniteUpperBound[j] && (normalizedCoordinate >= 1.0 - boundaryTolerance))
            isUnbounded = true;
        }
      if (side == 0)
      {
        lowerBound[outputIndex] = bound;
        finiteLowerBound[outputIndex] = !isUnbounded;
      }
      else
      {
        upperBound[outputIndex] = bound;
        finiteUpperBound[outputIndex] = !isUnbounded;
      }
    }
    if (!(lowerBound[outputIndex] <= upperBound[outputIndex]))
      throw InternalException(HERE) << "Error: inconsistent optimized range for output marginal " << outputIndex << ": lower bound=" << lowerBound[outputIndex] << " is greater than upper bound=" << upperBound[outputIndex];
  }
  DistributionImplementation::setRange(Interval(lowerBound, upperBound, finiteLowerBound, finiteUpperBound));
}

/* Build the finite search box in the support of the antecedent */
Interval PushForwardDistribution::buildSearchInterval() const
{
  const UnsignedInteger dimension = antecedent_.getDimension();
  const Interval antecedentRange(antecedent_.getRange());
  const Interval::BoolCollection finiteLowerBound(antecedentRange.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(antecedentRange.getFiniteUpperBound());
  // When a bound is not finite, clip it using such a marginal quantile of
  // the antecedent that the probability mass outside the box is negligible
  const Scalar upperQuantile = 1.0 - quantileEpsilon_;
  Point lowerBound(antecedentRange.getLowerBound());
  Point upperBound(antecedentRange.getUpperBound());
  const Point mean(antecedent_.getMean());
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (!finiteLowerBound[i] || !finiteUpperBound[i])
    {
      const Distribution marginal(antecedent_.getMarginal(i));
      if (!finiteLowerBound[i]) lowerBound[i] = marginal.computeQuantile(quantileEpsilon_)[0];
      if (!finiteUpperBound[i]) upperBound[i] = marginal.computeQuantile(upperQuantile)[0];
    }
    if (!(lowerBound[i] < upperBound[i]))
    {
      // A continuous distribution with a non-degenerate support normally
      // gives a positive width. If a numerical quantile still collapses the
      // interval, fall back to a finite box around the mean whose half width
      // is controlled by the ResourceMap, so that the search remains bounded.
      const Scalar halfWidth = ResourceMap::GetAsScalar("PushForwardDistribution-DegenerateSearchIntervalHalfWidth");
      lowerBound[i] = mean[i] - halfWidth;
      upperBound[i] = mean[i] + halfWidth;
    }
  }
  return Interval(lowerBound, upperBound, Interval::BoolCollection(dimension, true), Interval::BoolCollection(dimension, true));
}

/* Compute the PDF in the co-area case, i.e. when the output dimension of the
   function is lower than its input dimension */
Scalar PushForwardDistribution::computePDFByCoArea(const Point & point) const
{
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  const UnsignedInteger inputDimension = function_.getInputDimension();
  const UnsignedInteger fibreDimension = inputDimension - outputDimension;
  // computePDF() routes only affine functions here: a nonlinear co-area map
  // is rejected before this point. The Jacobian matrix is therefore constant
  // and is evaluated once, at the mean of the antecedent.
  const Point mean(antecedent_.getMean());
  const Matrix gradientMatrix(function_.gradient(mean));
  if ((gradientMatrix.getNbRows() != inputDimension) || (gradientMatrix.getNbColumns() != outputDimension))
    throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
  const Interval searchInterval(searchInterval_);
  const Point lowerBound(searchInterval.getLowerBound());
  const Point upperBound(searchInterval.getUpperBound());
  const Point meanImage(function_(mean));
  // Equilibrate the output coordinates (the columns of the gradient matrix and
  // of the Jacobian) before the rank detection: scaling column j by its
  // largest magnitude divides the singular values by that scale and multiplies
  // the p-dimensional Jacobian by the same scale, so a genuinely nonzero
  // coordinate scaling is not mistaken for an exact rank deficiency. Column
  // scaling preserves the column space and therefore the kernel of J.
  Point columnScaling(outputDimension, 1.0);
  Matrix scaledMatrix(gradientMatrix);
  for (UnsignedInteger j = 0; j < outputDimension; ++j)
  {
    Scalar columnMaximum = 0.0;
    for (UnsignedInteger i = 0; i < inputDimension; ++i)
      columnMaximum = std::max(columnMaximum, std::abs(scaledMatrix(i, j)));
    if (columnMaximum > 0.0)
    {
      columnScaling[j] = columnMaximum;
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
        scaledMatrix(i, j) /= columnMaximum;
    }
  }
  // Full SVD of the n x p Jacobian matrix J of the function: its p singular
  // values give the p-dimensional Jacobian |J_p f| = prod sigma_i, i.e. the
  // factor relating the p-dimensional Hausdorff measure on the image to the
  // n-dimensional Lebesgue measure of the antecedent, and the last n - p
  // columns of the full left factor span the kernel of J, i.e. the directions
  // along which the function is constant, which are precisely the tangent
  // directions of the fibre.
  // Matrix::computeSVD is used directly rather than SVDMethod: the latter is
  // a least-squares solver based on an economic SVD, it throws on a zero
  // singular value and exposes neither the full left factor needed for the
  // kernel nor the residual needed to test membership of the image. The
  // co-area formula needs all of these
  Matrix leftFactor;
  Matrix rightFactorTransposed;
  const Point singularValues(scaledMatrix.computeSVD(leftFactor, rightFactorTransposed, true));
  // A singular value below this threshold is numerically zero, so that the
  // corresponding direction of the output space is not reached at all
  const Scalar rankTolerance = inputDimension * SpecFunc::ScalarEpsilon * singularValues[0];
  UnsignedInteger rank = 0;
  // Accumulate the Jacobian factors in log space: the intermediate product of
  // the row and column scales may overflow while the compensated determinant
  // is finite
  Scalar jacobianLog = 0.0;
  for (UnsignedInteger index = 0; index < outputDimension; ++index)
  {
    if (singularValues[index] > rankTolerance)
    {
      jacobianLog += std::log(singularValues[index]);
      ++rank;
    }
  }
  const Bool rankDeficient = rank < outputDimension;
  for (UnsignedInteger j = 0; j < outputDimension; ++j)
    jacobianLog += std::log(columnScaling[j]);
  const Scalar jacobian = std::exp(jacobianLog);
  // Solve J * delta = point - f(mean) in the least squares sense, keeping the
  // minimum norm solution, so that origin = mean + delta is the point of the
  // fibre closest to the mean of the antecedent. Writing the residual in the
  // directions of the output space that J cannot reach tells whether the
  // point belongs to the image of the function at all
  const Point target(point - meanImage);
  Point scaledTarget(target);
  for (UnsignedInteger j = 0; j < outputDimension; ++j)
    scaledTarget[j] = target[j] / columnScaling[j];
  Point delta(inputDimension, 0.0);
  Scalar imageResidual = 0.0;
  for (UnsignedInteger index = 0; index < outputDimension; ++index)
  {
    Point leftVector(inputDimension);
    for (UnsignedInteger i = 0; i < inputDimension; ++i)
      leftVector[i] = leftFactor(i, index);
    Scalar projection = 0.0;
    for (UnsignedInteger i = 0; i < outputDimension; ++i)
      projection += rightFactorTransposed(index, i) * scaledTarget[i];
    // Minimum norm solution of J * delta = target
    if (singularValues[index] > rankTolerance)
      delta += (projection / singularValues[index]) * leftVector;
    else
      imageResidual += projection * projection;
  }
  // Membership of the image is a measure zero condition when J is rank
  // deficient. A point that is even slightly off the image has an empty fibre
  // and a zero density, while a point exactly on it carries a singular
  // density. The threshold is the CDF epsilon of the distribution, which is
  // the natural relative tolerance for a measure zero test
  if (std::sqrt(imageResidual) > cdfEpsilon_ * std::max(1.0, scaledTarget.norm()))
    // The point is not in the image of the function: its fibre is empty
    return 0.0;
  const Point origin(mean + delta);
  if (rankDeficient)
  {
    // The image of the function is contained in a set of zero measure of the
    // output space: the density is singular wherever the fibre carries mass.
    // The algebraic image membership above is not enough: the fibre must also
    // meet the support of the antecedent. Check the affine subspace against
    // the finite bounds of that support before returning the singular density
    Matrix kernel(inputDimension, inputDimension - rank);
    UnsignedInteger kernelIndex = 0;
    for (UnsignedInteger index = 0; index < outputDimension; ++index)
      if (singularValues[index] <= rankTolerance)
      {
        for (UnsignedInteger i = 0; i < inputDimension; ++i)
          kernel(i, kernelIndex) = leftFactor(i, index);
        ++kernelIndex;
      }
    for (UnsignedInteger index = outputDimension; index < inputDimension; ++index)
    {
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
        kernel(i, kernelIndex) = leftFactor(i, index);
      ++kernelIndex;
    }
    const Scalar constraintTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaConstraintTolerance");
    if (!PushForwardDistributionFunctions::hasCoAreaFibreMass(antecedent_,
        origin,
        kernel,
        searchInterval,
        constraintTolerance))
      // The fibre does not meet the support of the antecedent: its density is
      // zero, even though the point belongs to the algebraic image
      return 0.0;
    return SpecFunc::Infinity;
  }
  // Orthonormal basis of the kernel of J: it is made of the last n - p
  // columns of the full left factor of the SVD. Being orthonormal, the
  // Hausdorff element along the fibre parameterised as origin + t * direction
  // for d = 1, resp. origin + kernel * t for d >= 2, is exactly dt
  if (fibreDimension == 1)
  {
    // The fibre is a straight line directed by the single unit vector of the
    // kernel
    Point direction(inputDimension);
    for (UnsignedInteger i = 0; i < inputDimension; ++i)
      direction[i] = leftFactor(i, inputDimension - 1);
    // The fibre is integrated over its intersection with the search box in the
    // support of the antecedent. Each coordinate of the box constrains t
    // independently, so their intersection is exactly the set of admissible t
    const Scalar directionTolerance = inputDimension * SpecFunc::ScalarEpsilon;
    Scalar tMin = -SpecFunc::MaxScalar;
    Scalar tMax = SpecFunc::MaxScalar;
    for (UnsignedInteger i = 0; i < inputDimension; ++i)
    {
      if (std::abs(direction[i]) <= directionTolerance)
      {
        // The fibre does not move along this axis: it meets the search box only
        // if its coordinate already lies inside it
        if ((origin[i] < lowerBound[i]) || (origin[i] > upperBound[i]))
          return 0.0;
        continue;
      }
      Scalar first = (lowerBound[i] - origin[i]) / direction[i];
      Scalar second = (upperBound[i] - origin[i]) / direction[i];
      if (first > second) std::swap(first, second);
      tMin = std::max(tMin, first);
      tMax = std::min(tMax, second);
    }
    if (!(tMin < tMax)) return 0.0;
    // Magnitude of the integrand at the fibre point: it scales both the error
    // requested from GaussKronrod and the significance test of the ends of the
    // integration interval
    const Scalar densityScale = antecedent_.computePDF(origin) / jacobian;
    // The intersection with the search box clips the fibre. The clipping is
    // exact for an antecedent with a bounded support, as the integrand then
    // vanishes beyond the box, but for an unbounded antecedent it neglects a
    // relative mass of the order of Distribution-DefaultQuantileEpsilon. Each
    // end is therefore pushed outward while the integrand is still significant
    // there. A heavy tail stops the extension immediately: its box already
    // extends far into the region where its density is negligible, which is
    // precisely the situation where a wider interval would make the quadrature
    // miss the bulk of the mass. The threshold is a numerical zero on the
    // density at the end point, not a requested relative accuracy: a large
    // end point multiplied by this density still estimates the neglected tail
    const Scalar negligibleIntegrand = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaTailEpsilon") * densityScale;
    if (densityScale > 0.0)
    {
      // A finite support bound is a hard stop: the integrand is zero beyond it
      // and extending the interval to a jump discontinuity would only make the
      // adaptive quadrature miss the mass along the fibre
      const Interval antecedentRange(antecedent_.getRange());
      const Interval::BoolCollection finiteLowerBound(antecedentRange.getFiniteLowerBound());
      const Interval::BoolCollection finiteUpperBound(antecedentRange.getFiniteUpperBound());
      const UnsignedInteger maximumExtensions = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumExtensions");
      for (UnsignedInteger extension = 0; extension < maximumExtensions; ++extension)
      {
        if (!(antecedent_.computePDF(origin + tMax * direction) > negligibleIntegrand * jacobian))
          break;
        Scalar candidateTMax = tMax + (tMax - tMin);
        for (UnsignedInteger i = 0; i < inputDimension; ++i)
        {
          if (std::abs(direction[i]) <= directionTolerance)
            continue;
          if ((direction[i] > 0.0) && finiteUpperBound[i])
            candidateTMax = std::min(candidateTMax, (upperBound[i] - origin[i]) / direction[i]);
          if ((direction[i] < 0.0) && finiteLowerBound[i])
            candidateTMax = std::min(candidateTMax, (lowerBound[i] - origin[i]) / direction[i]);
        }
        if (!(candidateTMax > tMax))
          break;
        tMax = candidateTMax;
      }
      for (UnsignedInteger extension = 0; extension < maximumExtensions; ++extension)
      {
        if (!(antecedent_.computePDF(origin + tMin * direction) > negligibleIntegrand * jacobian))
          break;
        Scalar candidateTMin = tMin - (tMax - tMin);
        for (UnsignedInteger i = 0; i < inputDimension; ++i)
        {
          if (std::abs(direction[i]) <= directionTolerance)
            continue;
          if ((direction[i] > 0.0) && finiteLowerBound[i])
            candidateTMin = std::max(candidateTMin, (lowerBound[i] - origin[i]) / direction[i]);
          if ((direction[i] < 0.0) && finiteUpperBound[i])
            candidateTMin = std::max(candidateTMin, (upperBound[i] - origin[i]) / direction[i]);
        }
        if (!(candidateTMin < tMin))
          break;
        tMin = candidateTMin;
      }
    }
    const Matrix kernel(inputDimension, 1, direction);
    const PushForwardDistributionFunctions::CoAreaIntegrand integrand(origin, kernel, antecedent_, jacobian);
    // The error requested from GaussKronrod is an absolute error, whereas the
    // accuracy of a density is naturally relative: scaling it by the magnitude
    // of the integrand at the fibre point requests a number of significant
    // digits instead, which is what matters in the tails of the antecedent
    const GaussKronrod integrator(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumSubIntervals"),
                                  ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaMaximumError") * std::max(densityScale, SpecFunc::ScalarEpsilon),
                                  GaussKronrodRule(GaussKronrodRule::G7K15));
    Scalar error = 0.0;
    // GaussKronrod reports by itself, at the info level, when it cannot reach
    // the requested error
    return integrator.integrate(Function(integrand), Interval(tMin, tMax), error)[0];
  }
  // The fibre has dimension d >= 2: it is the affine subspace origin +
  // kernel * t, t in R^d, whose intersection with the search box in the
  // support of the antecedent is the convex polytope defined by the 2 n
  // constraints lower <= origin + kernel * t <= upper
  Matrix kernel(inputDimension, fibreDimension);
  for (UnsignedInteger i = 0; i < inputDimension; ++i)
    for (UnsignedInteger j = 0; j < fibreDimension; ++j)
      kernel(i, j) = leftFactor(i, outputDimension + j);
  // The normals of the constraints are built from the rows of an orthonormal
  // basis of the kernel of the Jacobian and combined by the Fourier-Motzkin
  // elimination below: their entries are of order one and their rounding error
  // is a small multiple of the machine precision, amplified by the elimination.
  // Two unit normals closer than the constraint tolerance are numerically the
  // same direction, and a coefficient below it is numerically zero. It is far
  // above the machine precision to absorb the amplification, but small enough
  // not to merge distinct facets of the projected box.
  const Scalar constraintTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaConstraintTolerance");
  // The parameter t has the same scale as the point x because the kernel is
  // orthonormal, so the diagonal of the search box bounds the extent of the
  // fibre and gives the scale of a meaningful feasibility tolerance
  const Scalar feasibilityTolerance = constraintTolerance * std::max(1.0, (upperBound - lowerBound).norm());
  PushForwardDistributionFunctions::CoAreaConstraintCollection constraints(0);
  for (UnsignedInteger i = 0; i < inputDimension; ++i)
  {
    Point normal(fibreDimension);
    for (UnsignedInteger j = 0; j < fibreDimension; ++j)
      normal[j] = kernel(i, j);
    PushForwardDistributionFunctions::CoAreaConstraint constraint;
    constraint.normal = normal;
    constraint.bound = upperBound[i] - origin[i];
    constraints.add(constraint);
    // The same face seen from the other side: -normal . t <= origin[i] - lower[i]
    constraint.normal = -normal;
    constraint.bound = origin[i] - lowerBound[i];
    constraints.add(constraint);
  }
  // systems[k] describes the exact projection of the polytope onto
  // (t_0, ..., t_k), computed once by eliminating the coordinates from the
  // last one to the first. The nested interval description of the fibre is
  // then exact: at a feasible prefix, the extent of t_k is the set of values
  // satisfying systems[k], and the kinks of these piecewise affine bounds are
  // left to the adaptive quadrature rule
  PushForwardDistributionFunctions::CoAreaConstraintCollection current(0);
  if (!PushForwardDistributionFunctions::pruneCoAreaConstraints(constraints, feasibilityTolerance, constraintTolerance, current))
    // The fibre does not meet the search box: its density is zero
    return 0.0;
  Collection<PushForwardDistributionFunctions::CoAreaConstraintCollection> systems(fibreDimension + 1);
  systems[fibreDimension] = current;
  for (UnsignedInteger level = fibreDimension; level > 0; --level)
  {
    const UnsignedInteger coordinate = level - 1;
    systems[coordinate] = current;
    PushForwardDistributionFunctions::CoAreaConstraintCollection eliminated(0);
    if (!PushForwardDistributionFunctions::eliminateCoAreaConstraint(current, coordinate, feasibilityTolerance, constraintTolerance, eliminated))
      // The projection is empty: the fibre does not meet the search box
      return 0.0;
    current = eliminated;
  }
  Scalar tMin = 0.0;
  Scalar tMax = 0.0;
  if (!PushForwardDistributionFunctions::computeCoAreaBounds(systems[0], 0, Point(0), feasibilityTolerance, constraintTolerance, tMin, tMax))
    return 0.0;
  if (!(tMin < tMax)) return 0.0;
  // Magnitude of the integrand at the point of the fibre closest to the mean:
  // it scales the error requested from the adaptive rule, as in the one
  // dimensional case
  const Scalar densityScale = antecedent_.computePDF(origin) / jacobian;
  // The nested bounds are piecewise affine functions with kinks along the
  // projected facets of the polytope. Adaptive quadrature converges only
  // algebraically across a kink: for a fibre of dimension three the measured
  // relative error stalls above 1e-9, and the nested error of the inner
  // integrals prevents any gain from a tighter request. For the sum of four
  // uniform variables, a request of 1e-7 reaches 5.5e-9 in 8.5 s whereas a
  // request of 1e-8 reaches 7.4e-9 in 57 s. Floor the request at the
  // PushForwardDistribution-CoAreaErrorFloor value for d >= 3. The one and
  // two dimensional fibres reached 3e-16 on the same integrand at a request of
  // 1e-14, so they are not floored.
  Scalar requestedError = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaMaximumError");
  if (fibreDimension > 2)
    requestedError = std::max(requestedError, ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaErrorFloor"));
  // The floor on densityScale only avoids a zero absolute error request when
  // the density vanishes at the origin; it is a numerical safeguard, not an
  // accuracy target.
  const GaussKronrod algorithm(ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-CoAreaMaximumSubIntervals"),
                               requestedError * std::max(densityScale, SpecFunc::ScalarEpsilon),
                               GaussKronrodRule(GaussKronrodRule::G7K15));
  const PushForwardDistributionFunctions::CoAreaIntegrand integrand(origin, kernel, antecedent_, jacobian);
  NestedQuadrature::FunctionCollection lowerBounds(fibreDimension - 1);
  NestedQuadrature::FunctionCollection upperBounds(fibreDimension - 1);
  for (UnsignedInteger level = 1; level < fibreDimension; ++level)
  {
    lowerBounds[level - 1] = Function(new PushForwardDistributionFunctions::CoAreaBoundFunction(systems[level], level, false, feasibilityTolerance, constraintTolerance));
    upperBounds[level - 1] = Function(new PushForwardDistributionFunctions::CoAreaBoundFunction(systems[level], level, true, feasibilityTolerance, constraintTolerance));
  }
  return NestedQuadrature(algorithm).integrate(Function(integrand), tMin, tMax, lowerBounds, upperBounds)[0];
}

/* Compute the PDF for an affine function in the square or intrinsic case,
   i.e. when the output dimension is greater than or equal to the input
   dimension. The Jacobian matrix is constant and the preimage of a point is
   the solution of a linear system, so there is no need for the generic
   Newton or multi-start least squares search. A full SVD of the Jacobian
   handles both the unique full column rank preimage and the rank deficient
   cases consistently with the affine co-area path. */
Scalar PushForwardDistribution::computePDFByLinearPreimage(const Point & point) const
{
  const UnsignedInteger inputDimension = antecedent_.getDimension();
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  // The gradient matrix returned by the function has the input dimension as
  // rows and the output dimension as columns: it is the transpose of the
  // outputDimension x inputDimension Jacobian matrix. Being affine, the
  // function has a constant gradient evaluated once at the mean of the
  // antecedent.
  const Point mean(antecedent_.getMean());
  const Matrix gradientMatrix(function_.gradient(mean));
  if ((gradientMatrix.getNbRows() != inputDimension) || (gradientMatrix.getNbColumns() != outputDimension))
    throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
  const Point meanImage(function_(mean));
  // Normalize the input coordinates (the rows of the gradient matrix) before
  // the rank detection: scaling row i by its largest magnitude divides the
  // singular values by that scale and multiplies the Jacobian by the same
  // scale. In the square case the output coordinates (the columns) are
  // normalized as well, with the same multiplicative effect on the Jacobian.
  // This makes the rank test independent of a nonzero coordinate scaling and
  // preserves the exact rank-deficiency detection.
  Point rowScaling(inputDimension, 1.0);
  Matrix scaledMatrix(gradientMatrix);
  for (UnsignedInteger i = 0; i < inputDimension; ++i)
  {
    Scalar rowMaximum = 0.0;
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
      rowMaximum = std::max(rowMaximum, std::abs(scaledMatrix(i, j)));
    if (rowMaximum > 0.0)
    {
      rowScaling[i] = rowMaximum;
      for (UnsignedInteger j = 0; j < outputDimension; ++j)
        scaledMatrix(i, j) /= rowMaximum;
    }
  }
  const Bool scaleOutput = (inputDimension == outputDimension);
  Point columnScaling(outputDimension, 1.0);
  if (scaleOutput)
  {
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
    {
      Scalar columnMaximum = 0.0;
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
        columnMaximum = std::max(columnMaximum, std::abs(scaledMatrix(i, j)));
      if (columnMaximum > 0.0)
      {
        columnScaling[j] = columnMaximum;
        for (UnsignedInteger i = 0; i < inputDimension; ++i)
          scaledMatrix(i, j) /= columnMaximum;
      }
    }
  }
  // Full SVD of the inputDimension x outputDimension gradient matrix
  // G = J^T = U Sigma V^T. The outputDimension x inputDimension Jacobian is
  // J = V Sigma^T U^T: its right singular vectors spanning the image of J are
  // the first columns of V, stored as rows of V^T, and its left singular
  // vectors spanning the input space are the columns of U. The remaining
  // columns of U span the kernel of J when the Jacobian is rank deficient.
  Matrix leftFactor;
  Matrix rightFactorTransposed;
  const Point singularValues(scaledMatrix.computeSVD(leftFactor, rightFactorTransposed, true));
  // A singular value below this threshold is numerically zero, as in the
  // affine co-area path
  const Scalar rankTolerance = inputDimension * SpecFunc::ScalarEpsilon * singularValues[0];
  UnsignedInteger rank = 0;
  // Recover the Jacobian in the original coordinates from the scaling factors,
  // accumulating in log space so an intermediate product of row scales cannot
  // overflow before the compensating output-column scale is applied
  Scalar jacobianLog = 0.0;
  for (UnsignedInteger singularIndex = 0; singularIndex < inputDimension; ++singularIndex)
  {
    if (singularValues[singularIndex] > rankTolerance)
    {
      jacobianLog += std::log(singularValues[singularIndex]);
      ++rank;
    }
  }
  for (UnsignedInteger i = 0; i < inputDimension; ++i)
    jacobianLog += std::log(rowScaling[i]);
  if (scaleOutput)
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
      jacobianLog += std::log(columnScaling[j]);
  const Scalar jacobian = std::exp(jacobianLog);
  // Solve J * delta = point - f(mean) in the least squares sense, keeping the
  // minimum norm solution, so that origin = mean + delta is the point of the
  // fibre closest to the mean of the antecedent. The residual in the output
  // directions not spanned by the columns of J tells whether the point
  // belongs to the image of the affine map.
  const Point target(point - meanImage);
  Point scaledTarget(target);
  if (scaleOutput)
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
      scaledTarget[j] = target[j] / columnScaling[j];
  Point scaledDelta(inputDimension, 0.0);
  Scalar imageResidual = 0.0;
  for (UnsignedInteger outputIndex = 0; outputIndex < outputDimension; ++outputIndex)
  {
    Scalar projection = 0.0;
    for (UnsignedInteger i = 0; i < outputDimension; ++i)
      projection += rightFactorTransposed(outputIndex, i) * scaledTarget[i];
    if ((outputIndex < inputDimension) && (singularValues[outputIndex] > rankTolerance))
    {
      const Scalar scaledProjection = projection / singularValues[outputIndex];
      for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
        scaledDelta[inputIndex] += scaledProjection * leftFactor(inputIndex, outputIndex);
    }
    else
      imageResidual += projection * projection;
  }
  // As in the affine co-area path, membership of a lower dimensional image is
  // a measure zero condition tested with the CDF epsilon of the distribution
  if (std::sqrt(imageResidual) > cdfEpsilon_ * std::max(1.0, scaledTarget.norm()))
    return 0.0;
  Point delta(inputDimension, 0.0);
  for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
    delta[inputIndex] = scaledDelta[inputIndex] / rowScaling[inputIndex];
  Matrix kernel;
  if (rank < inputDimension)
  {
    // The image of the affine map is a lower dimensional affine subspace: the
    // density is singular on it, provided that the fibre meets the support of
    // the antecedent. The last inputDimension - rank columns of U form an
    // orthonormal basis of the kernel of J in the scaled input coordinates;
    // undo the row scaling and orthonormalize the resulting basis.
    kernel = Matrix(inputDimension, inputDimension - rank);
    UnsignedInteger kernelIndex = 0;
    for (UnsignedInteger singularIndex = 0; singularIndex < inputDimension; ++singularIndex)
      if (singularValues[singularIndex] <= rankTolerance)
      {
        Point candidate(inputDimension);
        Scalar candidateMaximum = 0.0;
        for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
        {
          candidate[inputIndex] = leftFactor(inputIndex, singularIndex) / rowScaling[inputIndex];
          candidateMaximum = std::max(candidateMaximum, std::abs(candidate[inputIndex]));
        }
        if (candidateMaximum > 0.0)
          for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
            candidate[inputIndex] /= candidateMaximum;
        // Two passes of modified Gram-Schmidt keep the basis orthonormal for
        // the support and fibre-mass checks that follow
        for (UnsignedInteger pass = 0; pass < 2; ++pass)
          for (UnsignedInteger previous = 0; previous < kernelIndex; ++previous)
          {
            Scalar projection = 0.0;
            for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
              projection += candidate[inputIndex] * kernel(inputIndex, previous);
            for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
              candidate[inputIndex] -= projection * kernel(inputIndex, previous);
          }
        const Scalar candidateNorm = candidate.norm();
        if (candidateNorm > 0.0)
          for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
            candidate[inputIndex] /= candidateNorm;
        for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
          kernel(inputIndex, kernelIndex) = candidate[inputIndex];
        ++kernelIndex;
      }
    // The scaled solve minimizes the scaled norm, not the original one:
    // removing the component along the kernel restores the point of the fibre
    // closest to the mean in the original coordinates
    for (UnsignedInteger kernelColumn = 0; kernelColumn < kernel.getNbColumns(); ++kernelColumn)
    {
      Scalar projection = 0.0;
      for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
        projection += delta[inputIndex] * kernel(inputIndex, kernelColumn);
      for (UnsignedInteger inputIndex = 0; inputIndex < inputDimension; ++inputIndex)
        delta[inputIndex] -= projection * kernel(inputIndex, kernelColumn);
    }
  }
  const Point origin(mean + delta);
  if (rank < inputDimension)
  {
    const Scalar constraintTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-CoAreaConstraintTolerance");
    if (!PushForwardDistributionFunctions::hasCoAreaFibreMass(antecedent_,
        origin,
        kernel,
        searchInterval_,
        constraintTolerance))
      // The fibre does not meet the support of the antecedent
      return 0.0;
    return SpecFunc::Infinity;
  }
  const Interval antecedentRange(antecedent_.getRange());
  if (!antecedentRange.contains(origin))
    return 0.0;
  const Scalar numerator = antecedent_.computePDF(origin);
  if (!(numerator > 0.0))
    return 0.0;
  // The p-dimensional Jacobian is the product of the singular values of J,
  // equal to |det J| in the square case and to sqrt(det(J^T J)) in the
  // intrinsic case
  if (!std::isfinite(jacobian) || !(jacobian > 0.0))
    return SpecFunc::Infinity;
  return numerator / jacobian;
}

/* Compute the PDF in the scalar nonlinear co-area case f: R^3 -> R. The
   tetrahedral mesh of the search box supplies the topology of the level
   surface: a tetrahedron is crossed when its vertices are not all on the same
   side of the requested level. The intersection of the level with a crossed
   tetrahedron is a convex polygon whose vertices lie on the actual level set:
   each crossed edge is solved with a scalar Brent solve on the actual
   function. The polygon is triangulated by an angular sort in a local tangent
   plane, and the antecedent density divided by the norm of the gradient of f
   is integrated over the resulting surface mesh with SimplicialCubature.
   This is the two-dimensional analogue of the scalar R^2 path, restricted to
   a regular level surface, and it keeps the affine co-area path dedicated to
   the exact affine case. */
Scalar PushForwardDistribution::computePDFByNonlinearCoAreaSurface(const Point & point) const
{
  const Scalar level = point[0];
  const UnsignedInteger discretization = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-NonlinearCoAreaSurfaceDiscretization");
  const Scalar levelTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-NonlinearCoAreaLevelTolerance");
  // A uniform tetrahedral mesh of the search box is enough for a first
  // deterministic implementation. The level crossings are polished on the
  // actual function, so the geometric error is quadratic in the mesh size,
  // and the resource key lets the caller trade cost for accuracy without
  // changing the algorithm.
  const Mesh mesh(IntervalMesher(Indices(3, discretization)).build(searchInterval_));
  const Sample vertexValues(function_(mesh.getVertices()));
  const Brent edgeSolver;
  const Scalar pointTolerance = levelTolerance * std::max(1.0, (searchInterval_.getUpperBound() - searchInterval_.getLowerBound()).norm());
  // The surface mesh is stored as a flat list of triangles. Each triangle has
  // three new vertices, padded with a repeated vertex to make the ambient
  // dimension three and the intrinsic dimension two, as expected by Mesh and
  // SimplicialCubature.
  Sample surfaceVertices(0, 3);
  const auto addTriangle = [&](const Point & first, const Point & second, const Point & third)
  {
    const Point firstEdge(second - first);
    const Point secondEdge(third - first);
    Point normal(3);
    normal[0] = firstEdge[1] * secondEdge[2] - firstEdge[2] * secondEdge[1];
    normal[1] = firstEdge[2] * secondEdge[0] - firstEdge[0] * secondEdge[2];
    normal[2] = firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0];
    if (!(normal.norm() > 0.0))
      return;
    surfaceVertices.add(first);
    surfaceVertices.add(second);
    surfaceVertices.add(third);
  };
  // When the level set coincides exactly with a tetrahedron face, the two
  // adjacent tetrahedra see the same face. Count it once; this only happens
  // on a set of level values of measure zero, but it keeps the result stable
  // for round levels such as the mean of a symmetric distribution.
  std::set<std::array<UnsignedInteger, 3>> countedFaces;
  for (UnsignedInteger simplexIndex = 0; simplexIndex < mesh.getSimplicesNumber(); ++simplexIndex)
  {
    const Indices simplex(mesh.getSimplex(simplexIndex));
    if (simplex.getSize() != 4)
      continue;
    Point x[4];
    Scalar value[4];
    SignedInteger sign[4];
    for (UnsignedInteger vertexIndex = 0; vertexIndex < 4; ++vertexIndex)
    {
      x[vertexIndex] = mesh.getVertex(simplex[vertexIndex]);
      value[vertexIndex] = vertexValues(simplex[vertexIndex], 0);
      // The tolerance is relative to the level and to the local values, so
      // that a vertex is classified as lying on the level set consistently
      // with the floating point representation of f.
      const Scalar scale = std::max(1.0, std::max(std::abs(level), std::abs(value[vertexIndex])));
      const Scalar tolerance = levelTolerance * scale;
      sign[vertexIndex] = (value[vertexIndex] < level - tolerance) ? -1 : ((value[vertexIndex] > level + tolerance) ? 1 : 0);
    }
    const UnsignedInteger zeroCount = (sign[0] == 0) + (sign[1] == 0) + (sign[2] == 0) + (sign[3] == 0);
    // A whole tetrahedron at the requested level is a three dimensional part
    // of the fibre: the two dimensional co-area density is singular there.
    if (zeroCount == 4)
      return SpecFunc::Infinity;
    const auto addCrossing = [&](const UnsignedInteger firstVertex, const UnsignedInteger secondVertex) -> Point
    {
      // The two vertices are on opposite sides of the level. Solve
      // f(x) = level on the edge instead of using the P1 interpolation only:
      // the root is bracketed, and this keeps the surface vertices on the
      // actual level set even when the function is strongly curved.
      const Point edgeDirection(x[secondVertex] - x[firstVertex]);
      const LinearFunction edge(Point(1, 0.0), x[firstVertex], Matrix(3, 1, edgeDirection));
      const Function edgeFunction(ComposedFunction(function_, edge));
      Scalar parameter = (level - value[firstVertex]) / (value[secondVertex] - value[firstVertex]);
      try
      {
        parameter = edgeSolver.solve(edgeFunction, level, 0.0, 1.0, value[firstVertex], value[secondVertex]);
      }
      catch (const Exception &)
      {
        // Keep the linear estimate when the scalar solver cannot improve it.
      }
      if (!(parameter >= 0.0) || !(parameter <= 1.0))
        parameter = (level - value[firstVertex]) / (value[secondVertex] - value[firstVertex]);
      return x[firstVertex] + parameter * edgeDirection;
    };
    Sample points(0, 3);
    const auto addPoint = [&](const Point & pointToAdd)
    {
      // Consecutive crossings can coincide when the level passes through a
      // mesh vertex. Drop such duplicates, which would only add degenerate
      // triangles to the surface mesh.
      for (UnsignedInteger i = 0; i < points.getSize(); ++i)
        if ((points[i] - pointToAdd).norm() <= pointTolerance)
          return;
      points.add(pointToAdd);
    };
    if (zeroCount == 3)
    {
      Indices zeroVertices(0);
      for (UnsignedInteger vertexIndex = 0; vertexIndex < 4; ++vertexIndex)
        if (sign[vertexIndex] == 0)
          zeroVertices.add(vertexIndex);
      std::array<UnsignedInteger, 3> face = {simplex[zeroVertices[0]], simplex[zeroVertices[1]], simplex[zeroVertices[2]]};
      std::sort(face.begin(), face.end());
      if (countedFaces.insert(face).second)
      {
        // The face is already a part of the level surface. Add its vertices
        // in the order of the tetrahedron to preserve a consistent polygon.
        for (UnsignedInteger vertexIndex = 0; vertexIndex < 4; ++vertexIndex)
          if (sign[vertexIndex] == 0)
            addPoint(x[vertexIndex]);
      }
    }
    else if (zeroCount == 2)
    {
      Indices zeroVertices(0);
      Indices otherVertices(0);
      for (UnsignedInteger vertexIndex = 0; vertexIndex < 4; ++vertexIndex)
        if (sign[vertexIndex] == 0)
          zeroVertices.add(vertexIndex);
        else
          otherVertices.add(vertexIndex);
      // If the two other vertices are on the same side, the level only
      // touches the tetrahedron along an edge, whose area is zero.
      if (sign[otherVertices[0]] * sign[otherVertices[1]] < 0)
      {
        addPoint(x[zeroVertices[0]]);
        addPoint(x[zeroVertices[1]]);
        addPoint(addCrossing(otherVertices[0], otherVertices[1]));
      }
    }
    else if (zeroCount == 1)
    {
      UnsignedInteger zeroVertex = 4;
      Indices otherVertices(0);
      for (UnsignedInteger vertexIndex = 0; vertexIndex < 4; ++vertexIndex)
        if (sign[vertexIndex] == 0)
          zeroVertex = vertexIndex;
        else
          otherVertices.add(vertexIndex);
      // If the three other vertices are on the same side, the level only
      // touches the tetrahedron at the vertex: its area is zero. Otherwise
      // the intersection is the vertex plus the crossings of the two edges
      // joining the opposite vertex to the two vertices on the other side.
      if (!((sign[otherVertices[0]] == sign[otherVertices[1]]) && (sign[otherVertices[1]] == sign[otherVertices[2]])))
      {
        addPoint(x[zeroVertex]);
        for (UnsignedInteger first = 0; first < 3; ++first)
          for (UnsignedInteger second = first + 1; second < 3; ++second)
            if (sign[otherVertices[first]] * sign[otherVertices[second]] < 0)
              addPoint(addCrossing(otherVertices[first], otherVertices[second]));
      }
    }
    else
    {
      // No vertex is on the level: the level either crosses three or four
      // edges, giving a triangle or a quadrilateral. Find every crossing.
      for (UnsignedInteger first = 0; first < 4; ++first)
        for (UnsignedInteger second = first + 1; second < 4; ++second)
          if (sign[first] * sign[second] < 0)
            addPoint(addCrossing(first, second));
    }
    if (points.getSize() < 3)
      continue;
    // For a quadrilateral, order the points around their centroid in a local
    // tangent plane before building the two triangles. A triangle does not
    // need an ordering, but the same projection is harmless.
    if (points.getSize() > 3)
    {
      Point normal(3);
      // Use the constant P1 gradient of f on the tetrahedron as the normal of
      // the local tangent plane. When the tetrahedron is degenerate, fall
      // back to the cross product of two of its edges.
      Matrix edgeMatrix(3, 3);
      Point valueDifference(3);
      for (UnsignedInteger row = 0; row < 3; ++row)
      {
        const Point edge(x[row + 1] - x[0]);
        for (UnsignedInteger column = 0; column < 3; ++column)
          edgeMatrix(row, column) = edge[column];
        valueDifference[row] = value[row + 1] - value[0];
      }
      try
      {
        const Point gradient(edgeMatrix.solveLinearSystem(valueDifference));
        normal = gradient;
      }
      catch (const Exception &)
      {
        // Fall through to the geometric normal below
      }
      if (!(normal.norm() > 0.0))
      {
        for (UnsignedInteger first = 0; (first < 4) && !(normal.norm() > 0.0); ++first)
          for (UnsignedInteger second = first + 1; (second < 4) && !(normal.norm() > 0.0); ++second)
            for (UnsignedInteger third = second + 1; (third < 4) && !(normal.norm() > 0.0); ++third)
            {
              const Point firstEdge(x[second] - x[first]);
              const Point secondEdge(x[third] - x[first]);
              normal[0] = firstEdge[1] * secondEdge[2] - firstEdge[2] * secondEdge[1];
              normal[1] = firstEdge[2] * secondEdge[0] - firstEdge[0] * secondEdge[2];
              normal[2] = firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0];
            }
      }
      const Scalar normalNorm = normal.norm();
      if (!(normalNorm > 0.0))
        continue;
      normal /= normalNorm;
      // Build an orthonormal basis of the tangent plane. The coordinate axis
      // least aligned with the normal gives a stable first direction.
      UnsignedInteger axis = 0;
      for (UnsignedInteger coordinate = 1; coordinate < 3; ++coordinate)
        if (std::abs(normal[coordinate]) < std::abs(normal[axis]))
          axis = coordinate;
      Point axisVector(3, 0.0);
      axisVector[axis] = 1.0;
      Point tangent(3);
      tangent[0] = normal[1] * axisVector[2] - normal[2] * axisVector[1];
      tangent[1] = normal[2] * axisVector[0] - normal[0] * axisVector[2];
      tangent[2] = normal[0] * axisVector[1] - normal[1] * axisVector[0];
      const Scalar tangentNorm = tangent.norm();
      if (!(tangentNorm > 0.0))
        continue;
      tangent /= tangentNorm;
      Point binormal(3);
      binormal[0] = normal[1] * tangent[2] - normal[2] * tangent[1];
      binormal[1] = normal[2] * tangent[0] - normal[0] * tangent[2];
      binormal[2] = normal[0] * tangent[1] - normal[1] * tangent[0];
      Point centroid(3);
      for (UnsignedInteger i = 0; i < points.getSize(); ++i)
        centroid += points[i];
      centroid /= (1.0 * (points.getSize()));
      Collection<std::pair<Scalar, UnsignedInteger> > angles(points.getSize());
      for (UnsignedInteger i = 0; i < points.getSize(); ++i)
      {
        const Point offset(points[i] - centroid);
        angles[i] = std::make_pair(std::atan2(offset.dot(binormal), offset.dot(tangent)), i);
      }
      std::sort(angles.begin(), angles.end());
      // Keep the reordered sample in its own scope so that points is not
      // shared with the temporary during the triangulation.
      {
        Sample orderedPoints(points.getSize(), points.getDimension());
        for (UnsignedInteger i = 0; i < points.getSize(); ++i)
          orderedPoints[i] = points[angles[i].second];
        points = orderedPoints;
      }
    }
    // Triangulate the polygon as a fan from its first vertex.
    for (UnsignedInteger i = 1; i + 1 < points.getSize(); ++i)
      addTriangle(points[0], points[i], points[i + 1]);
  }
  if (surfaceVertices.getSize() == 0)
    return 0.0;
  // Pack the triangles as intrinsic two dimensional simplices embedded in R^3:
  // the last vertex index is repeated, which Mesh and SimplicialCubature both
  // understand as a lower intrinsic dimension.
  const UnsignedInteger triangleNumber = surfaceVertices.getSize() / 3;
  Indices flatSimplices(4 * triangleNumber);
  for (UnsignedInteger triangleIndex = 0; triangleIndex < triangleNumber; ++triangleIndex)
  {
    flatSimplices[4 * triangleIndex] = 3 * triangleIndex;
    flatSimplices[4 * triangleIndex + 1] = 3 * triangleIndex + 1;
    flatSimplices[4 * triangleIndex + 2] = 3 * triangleIndex + 2;
    flatSimplices[4 * triangleIndex + 3] = 3 * triangleIndex + 2;
  }
  const Mesh surfaceMesh(surfaceVertices, IndicesCollection(triangleNumber, 4, flatSimplices));
  const std::shared_ptr<std::atomic<Bool>> singular = std::make_shared<std::atomic<Bool>>(false);
  const Function integrand(new PushForwardDistributionFunctions::NonlinearCoAreaSurfaceIntegrand(antecedent_, function_, singular));
  const Point integral(SimplicialCubature().integrate(integrand, surfaceMesh));
  if (singular->load())
    return SpecFunc::Infinity;
  return integral[0];
}

/* Compute the PDF in the nonlinear co-area case f: R^n -> R^{n-1} with
   n >= 3. The n-dimensional mesh of the search box supplies the topology of
   the fibre: in each n-simplex, the n - 1 components of f are replaced by
   their P1 interpolations, and the intersection of the corresponding level
   hyperplanes with the simplex is a segment. The segment is obtained from the
   null space of the n x (n + 1) barycentric system, clipped to the simplex,
   and both ends are polished on the active facet by an (n - 1)-dimensional
   damped Newton solve of f(x) = point on the actual function. The antecedent
   density divided by the (n - 1)-dimensional Jacobian is then integrated
   along the segment. The same code handles R^3 -> R^2 and R^4 -> R^3; only
   the background mesh and the discretization key depend on the dimension. */
Scalar PushForwardDistribution::computePDFByNonlinearCoAreaCurve(const Point & point) const
{
  const UnsignedInteger inputDimension = function_.getInputDimension();
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  if ((inputDimension < 3) || (outputDimension + 1 != inputDimension))
    throw InvalidArgumentException(HERE)
        << "Error: the nonlinear curve co-area path expects a map from R^n to R^(n-1) with n >= 3, here input dimension="
        << inputDimension << " and output dimension=" << outputDimension;
  const UnsignedInteger simplexSize = inputDimension + 1;
  const String discretizationKey = (inputDimension == 3)
                                   ? "PushForwardDistribution-NonlinearCoAreaSurfaceDiscretization"
                                   : "PushForwardDistribution-NonlinearCoAreaVolumeDiscretization";
  const UnsignedInteger discretization = ResourceMap::GetAsUnsignedInteger(discretizationKey);
  const Scalar levelTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-NonlinearCoAreaLevelTolerance");
  // The uniform mesh of the search box is the global seeder. The level
  // crossings are polished on the actual function, so the geometric error is
  // quadratic in the mesh size, and the resource key lets the caller trade
  // cost for accuracy without changing the algorithm.
  const Mesh mesh(IntervalMesher(Indices(inputDimension, discretization)).build(searchInterval_));
  const Sample vertexValues(function_(mesh.getVertices()));
  const GaussLegendre quadrature(1);
  const Scalar pointTolerance = levelTolerance * std::max(1.0, (searchInterval_.getUpperBound() - searchInterval_.getLowerBound()).norm());
  const Scalar barycentricTolerance = 1.0e-10;
  // Two adjacent simplices can produce the same segment when the fibre lies
  // on a shared facet or on a lower dimensional face of the mesh. Deduplicate
  // by the two polished endpoints rather than by the simplex face: a line in
  // R^4 can lie in a triangular face, which is neither a facet nor an edge.
  const Scalar segmentDedupTolerance = 1.0e-10 * std::max(1.0, (searchInterval_.getUpperBound() - searchInterval_.getLowerBound()).norm());
  const std::shared_ptr<std::atomic<Bool>> singular = std::make_shared<std::atomic<Bool>>(false);
  Scalar density = 0.0;
  Collection<LevelSetContinuation::Segment> continuationSegments;
  std::set<Collection<SignedInteger> > countedSegments;
  for (UnsignedInteger simplexIndex = 0; simplexIndex < mesh.getSimplicesNumber(); ++simplexIndex)
  {
    const Indices simplex(mesh.getSimplex(simplexIndex));
    if (simplex.getSize() != simplexSize)
      continue;
    Sample x(simplexSize, inputDimension);
    Sample value(simplexSize, outputDimension);
    Sample delta(simplexSize, outputDimension);
    Indices positive(outputDimension, 0);
    Indices negative(outputDimension, 0);
    Indices onLevel(outputDimension, 0);
    Bool allOnLevel = true;
    for (UnsignedInteger vertexIndex = 0; vertexIndex < simplexSize; ++vertexIndex)
    {
      x[vertexIndex] = mesh.getVertex(simplex[vertexIndex]);
      for (UnsignedInteger outputIndex = 0; outputIndex < outputDimension; ++outputIndex)
        value[vertexIndex][outputIndex] = vertexValues(simplex[vertexIndex], outputIndex);
      delta[vertexIndex] = Point(value[vertexIndex]) - point;
      if (!(Point(delta[vertexIndex]).norm() <= levelTolerance * std::max(1.0, point.norm())))
        allOnLevel = false;
      for (UnsignedInteger outputIndex = 0; outputIndex < outputDimension; ++outputIndex)
      {
        const Scalar tolerance = levelTolerance * std::max(1.0, std::abs(point[outputIndex]));
        if (delta[vertexIndex][outputIndex] > tolerance)
          positive[outputIndex] = 1;
        else if (delta[vertexIndex][outputIndex] < -tolerance)
          negative[outputIndex] = 1;
        else
          onLevel[outputIndex] = 1;
      }
    }
    // A whole simplex maps to the requested point: the n-dimensional part of
    // the fibre makes the one dimensional co-area density singular.
    if (allOnLevel)
      return SpecFunc::Infinity;
    // Cheap rejection: a simplex whose vertices are all strictly on the same
    // side of one of the levels cannot contain the fibre.
    Bool crosses = true;
    for (UnsignedInteger outputIndex = 0; outputIndex < outputDimension; ++outputIndex)
      if (!(onLevel[outputIndex] || (positive[outputIndex] && negative[outputIndex])))
      {
        crosses = false;
        break;
      }
    if (!crosses)
      continue;
    // The P1 fibre is the set of barycentric coordinates lambda such that
    // sum_i lambda_i = 1 and sum_i lambda_i delta_i = 0. This is an
    // n x (n + 1) linear system; its null vector gives the direction of the
    // fibre and a particular solution is obtained by setting its largest
    // component to 0.
    Matrix system(inputDimension, simplexSize);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
    {
      for (UnsignedInteger row = 0; row < outputDimension; ++row)
        system(row, column) = delta[column][row];
      system(outputDimension, column) = 1.0;
    }
    Point nullVector(simplexSize);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
    {
      SquareMatrix minorMatrix(inputDimension);
      UnsignedInteger reducedColumn = 0;
      for (UnsignedInteger otherColumn = 0; otherColumn < simplexSize; ++otherColumn)
      {
        if (otherColumn == column)
          continue;
        for (UnsignedInteger row = 0; row < inputDimension; ++row)
          minorMatrix(row, reducedColumn) = system(row, otherColumn);
        ++reducedColumn;
      }
      const Scalar sign = (column % 2 == 0) ? 1.0 : -1.0;
      nullVector[column] = sign * minorMatrix.computeDeterminant();
    }
    const Scalar nullNorm = nullVector.norm();
    const Scalar nullTolerance = 1.0e-12 * nullNorm;
    if (!(nullNorm > 0.0))
      // The P1 level hyperplanes are parallel or coincident: no well defined
      // curve in this simplex. The true fibre may still be regular, but the
      // neighbouring simplices carry its segments.
      continue;
    UnsignedInteger freeColumn = 0;
    for (UnsignedInteger column = 1; column < simplexSize; ++column)
      if (std::abs(nullVector[column]) > std::abs(nullVector[freeColumn]))
        freeColumn = column;
    SquareMatrix reducedSystem(inputDimension);
    UnsignedInteger reducedColumn = 0;
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
    {
      if (column == freeColumn)
        continue;
      for (UnsignedInteger row = 0; row < inputDimension; ++row)
        reducedSystem(row, reducedColumn) = system(row, column);
      ++reducedColumn;
    }
    Point rightHandSide(inputDimension, 0.0);
    rightHandSide[outputDimension] = 1.0;
    Point particularSolution(simplexSize, 0.0);
    try
    {
      const Point reducedSolution(reducedSystem.solveLinearSystem(rightHandSide));
      reducedColumn = 0;
      for (UnsignedInteger column = 0; column < simplexSize; ++column)
      {
        if (column == freeColumn)
          continue;
        particularSolution[column] = reducedSolution[reducedColumn];
        ++reducedColumn;
      }
    }
    catch (const Exception &)
    {
      continue;
    }
    // Intersect the barycentric line lambda(t) = particular + t * null with
    // the simplex lambda_i >= 0. The active constraints give the two facets
    // where the fibre enters and leaves the simplex.
    Scalar lowerParameter = -SpecFunc::MaxScalar;
    Scalar upperParameter = SpecFunc::MaxScalar;
    UnsignedInteger lowerFace = simplexSize;
    UnsignedInteger upperFace = simplexSize;
    Bool feasible = true;
    for (UnsignedInteger vertexIndex = 0; vertexIndex < simplexSize; ++vertexIndex)
    {
      const Scalar directionComponent = nullVector[vertexIndex];
      if (std::abs(directionComponent) <= nullTolerance)
      {
        if (particularSolution[vertexIndex] < -barycentricTolerance)
        {
          feasible = false;
          break;
        }
        continue;
      }
      const Scalar bound = -particularSolution[vertexIndex] / directionComponent;
      if (directionComponent > 0.0)
      {
        if (bound > lowerParameter)
        {
          lowerParameter = bound;
          lowerFace = vertexIndex;
        }
      }
      else if (bound < upperParameter)
      {
        upperParameter = bound;
        upperFace = vertexIndex;
      }
    }
    if (!feasible || (lowerFace == simplexSize) || (upperFace == simplexSize))
      continue;
    if (upperParameter < lowerParameter - barycentricTolerance)
      continue;
    if (upperParameter - lowerParameter <= barycentricTolerance)
      continue;
    Point lowerBarycentric(simplexSize);
    Point upperBarycentric(simplexSize);
    for (UnsignedInteger vertexIndex = 0; vertexIndex < simplexSize; ++vertexIndex)
    {
      lowerBarycentric[vertexIndex] = particularSolution[vertexIndex] + lowerParameter * nullVector[vertexIndex];
      upperBarycentric[vertexIndex] = particularSolution[vertexIndex] + upperParameter * nullVector[vertexIndex];
    }
    const auto pointFromBarycentric = [&](const Point & barycentric) -> Point
    {
      Point barycentricPoint(inputDimension, 0.0);
      Scalar barycentricSum = 0.0;
      for (UnsignedInteger vertexIndex = 0; vertexIndex < simplexSize; ++vertexIndex)
      {
        barycentricPoint += barycentric[vertexIndex] * x[vertexIndex];
        barycentricSum += barycentric[vertexIndex];
      }
      if (barycentricSum != 0.0)
        barycentricPoint /= barycentricSum;
      return barycentricPoint;
    };
    // Polish a P1 endpoint on the corresponding facet of the simplex by
    // solving the n - 1 actual equations f(x) = point in the n - 1
    // barycentric coordinates of that facet.
    const auto refineOnFace = [&](const Point & linearPoint,
                                  const UnsignedInteger faceIndex,
                                  const Point & barycentric) -> Point
    {
      Indices faceVertices(0);
      for (UnsignedInteger vertexIndex = 0; vertexIndex < simplexSize; ++vertexIndex)
        if (vertexIndex != faceIndex)
          faceVertices.add(vertexIndex);
      if (faceVertices.getSize() != inputDimension)
        return linearPoint;
      const UnsignedInteger firstVertex = faceVertices[0];
      Matrix faceMatrix(inputDimension, inputDimension - 1);
      for (UnsignedInteger row = 0; row < inputDimension; ++row)
        for (UnsignedInteger column = 1; column < inputDimension; ++column)
          faceMatrix(row, column - 1) = x[faceVertices[column]][row] - x[firstVertex][row];
      Point startingPoint(inputDimension - 1);
      Scalar parameterSum = 0.0;
      for (UnsignedInteger column = 1; column < inputDimension; ++column)
      {
        Scalar parameter = barycentric[faceVertices[column]];
        parameter = std::max(0.0, std::min(1.0 - parameterSum, parameter));
        startingPoint[column - 1] = parameter;
        parameterSum += parameter;
      }
      try
      {
        const LinearFunction faceFunction(Point(inputDimension - 1, 0.0), x[firstVertex], faceMatrix);
        const Function faceResidual(ComposedFunction(function_, faceFunction) - ConstantFunction(outputDimension, point));
        const Point root(dampedNewton(faceResidual, startingPoint));
        if (root.getSize() == inputDimension - 1)
        {
          const Scalar simplexTolerance = 1.0e-8;
          Scalar rootSum = 0.0;
          Bool inside = true;
          for (UnsignedInteger column = 0; column < inputDimension - 1; ++column)
          {
            if (root[column] < -simplexTolerance)
            {
              inside = false;
              break;
            }
            rootSum += root[column];
          }
          if (inside && (rootSum <= 1.0 + simplexTolerance))
          {
            Point parameters(inputDimension - 1);
            Scalar remaining = 1.0;
            for (UnsignedInteger column = 0; column < inputDimension - 1; ++column)
            {
              const Scalar parameter = std::max(0.0, std::min(remaining, root[column]));
              parameters[column] = parameter;
              remaining -= parameter;
            }
            return faceFunction(parameters);
          }
        }
      }
      catch (const Exception &)
      {
        // Keep the P1 endpoint when the face solve is not available.
      }
      return linearPoint;
    };
    const Point firstPoint(refineOnFace(pointFromBarycentric(lowerBarycentric), lowerFace, lowerBarycentric));
    const Point secondPoint(refineOnFace(pointFromBarycentric(upperBarycentric), upperFace, upperBarycentric));
    const Point direction(secondPoint - firstPoint);
    const Scalar length = direction.norm();
    if (!(length > pointTolerance))
      continue;
    const auto segmentKey = [&](const Point & first, const Point & second)
    {
      Collection<SignedInteger> firstKey(inputDimension);
      Collection<SignedInteger> secondKey(inputDimension);
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
      {
        firstKey[i] = static_cast<SignedInteger>(std::llround(first[i] / segmentDedupTolerance));
        secondKey[i] = static_cast<SignedInteger>(std::llround(second[i] / segmentDedupTolerance));
      }
      if (secondKey < firstKey)
        std::swap(firstKey, secondKey);
      Collection<SignedInteger> key(firstKey);
      key.add(secondKey);
      return key;
    };
    if (!countedSegments.insert(segmentKey(firstPoint, secondPoint)).second)
      continue;
    const Function integrand(new PushForwardDistributionFunctions::NonlinearCoAreaCurveIntegrand(firstPoint, direction, antecedent_, function_, singular));
    density += quadrature.integrate(integrand, Interval(0.0, 1.0))[0];
    LevelSetContinuation::Segment continuationSegment;
    continuationSegment.first = firstPoint;
    continuationSegment.second = secondPoint;
    continuationSegments.add(continuationSegment);
  }
  if (singular->load())
    return SpecFunc::Infinity;
  if (ResourceMap::GetAsBool("PushForwardDistribution-NonlinearCoAreaContinuation")
      && !continuationSegments.isEmpty())
  {
    const Point width(searchInterval_.getUpperBound() - searchInterval_.getLowerBound());
    Scalar meshStep = 0.0;
    for (UnsignedInteger i = 0; i < width.getSize(); ++i)
      meshStep = std::max(meshStep, width[i] / discretization);
    const LevelSetContinuation continuation(function_, antecedent_.getPDF(), searchInterval_, point);
    const LevelSetContinuation::Result result = continuation.computeDensity(
          continuationSegments, meshStep, 1.0e-4 * meshStep);
    if (result.status == LevelSetContinuation::SINGULAR)
      return SpecFunc::Infinity;
    if ((result.status == LevelSetContinuation::SUCCESS)
        && ((result.density > 0.0) || (density == 0.0)))
      return result.density;
  }
  return density;
}

/* Compute the PDF in the scalar nonlinear co-area case f: R^2 -> R. The
   triangulation of the search box supplies the topology of the level set: a
   triangle is crossed when its vertices are not all on the same side of the
   requested level. The intersection of the level with each crossed mesh edge
   is found with a scalar Brent solve on the actual function, so that the
   segment ends lie on the true level set. The co-area factor is the norm of
   the gradient of f at the segment midpoint, and the antecedent density is
   integrated along the segment. The path is deterministic, handles several
   connected components and closed curves, and keeps the affine co-area path
   dedicated to the exact affine case. */
Scalar PushForwardDistribution::computePDFByNonlinearCoArea(const Point & point) const
{
  const UnsignedInteger inputDimension = function_.getInputDimension();
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  if ((outputDimension >= 2) && (outputDimension + 1 == inputDimension))
    return computePDFByNonlinearCoAreaCurve(point);
  if (outputDimension != 1)
    throw NotYetImplementedException(HERE) << "Error: the nonlinear co-area density is only implemented for a scalar function on R^2 or R^3, or for a map from R^n to R^(n-1) with n >= 3, here input dimension=" << inputDimension << " and output dimension=" << outputDimension;
  if (inputDimension == 3)
    return computePDFByNonlinearCoAreaSurface(point);
  if (inputDimension != 2)
    throw NotYetImplementedException(HERE) << "Error: the nonlinear co-area density is only implemented for a scalar function on R^2 or R^3, here input dimension=" << inputDimension << " and output dimension=" << outputDimension;
  const Scalar level = point[0];
  const UnsignedInteger discretization = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-NonlinearCoAreaDiscretization");
  const Scalar levelTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-NonlinearCoAreaLevelTolerance");
  const Bool continuationEnabled = ResourceMap::GetAsBool("PushForwardDistribution-NonlinearCoAreaContinuation");
  // The background mesh only has to provide one seed per connected component
  // of the fibre: the continuation then traces the actual level set, so its
  // accuracy is governed by the requested integration resolution rather than
  // by the seeding mesh. Build a coarser mesh first to seed the continuation,
  // and keep the requested resolution for the mesh fallback used when the
  // continuation fails.
  const UnsignedInteger seedDiscretization = continuationEnabled ? std::max<UnsignedInteger>(1, discretization / 4) : discretization;
  const Point width(searchInterval_.getUpperBound() - searchInterval_.getLowerBound());
  Scalar seedMeshStep = 0.0;
  Scalar fineMeshStep = 0.0;
  for (UnsignedInteger i = 0; i < width.getSize(); ++i)
  {
    seedMeshStep = std::max(seedMeshStep, width[i] / seedDiscretization);
    fineMeshStep = std::max(fineMeshStep, width[i] / discretization);
  }
  const Function antecedentPDF(antecedent_.getPDF());
  const GaussLegendre quadrature(1);
  const Brent edgeSolver;
  for (UnsignedInteger pass = 0; ; ++pass)
  {
    const Bool useFallback = (pass == 0) && (seedDiscretization < discretization);
    const UnsignedInteger meshDiscretization = (pass == 0) ? seedDiscretization : discretization;
    const Scalar meshStep = (pass == 0) ? seedMeshStep : fineMeshStep;
    // A uniform triangulation of the search box is enough for a first
    // deterministic implementation. The level crossings are polished on the
    // actual function, so the geometric error is quadratic in the mesh size,
    // and the resource key lets the caller trade cost for accuracy without
    // changing the algorithm.
    const Mesh mesh(IntervalMesher(Indices(2, meshDiscretization)).build(searchInterval_));
    const Sample vertexValues(function_(mesh.getVertices()));
    Scalar density = 0.0;
    Collection<LevelSetContinuation::Segment> continuationSegments;
    // When the level set coincides exactly with a mesh edge, the two adjacent
    // triangles see the same edge. Count it once; this only happens on a set of
    // level values of measure zero, but it keeps the result stable for round
    // levels such as the mean of a symmetric distribution.
    std::set<std::pair<UnsignedInteger, UnsignedInteger>> countedEdges;
    for (UnsignedInteger simplexIndex = 0; simplexIndex < mesh.getSimplicesNumber(); ++simplexIndex)
    {
      const Indices simplex(mesh.getSimplex(simplexIndex));
      if (simplex.getSize() != 3)
        continue;
      Point x[3];
      Scalar value[3];
      SignedInteger sign[3];
      for (UnsignedInteger vertexIndex = 0; vertexIndex < 3; ++vertexIndex)
      {
        x[vertexIndex] = mesh.getVertex(simplex[vertexIndex]);
        value[vertexIndex] = vertexValues(simplex[vertexIndex], 0);
        // The tolerance is relative to the level and to the local values, so
        // that a vertex is classified as lying on the level set consistently
        // with the floating point representation of f.
        const Scalar scale = std::max(1.0, std::max(std::abs(level), std::abs(value[vertexIndex])));
        const Scalar tolerance = levelTolerance * scale;
        sign[vertexIndex] = (value[vertexIndex] < level - tolerance) ? -1 : ((value[vertexIndex] > level + tolerance) ? 1 : 0);
      }
      const UnsignedInteger zeroCount = (sign[0] == 0) + (sign[1] == 0) + (sign[2] == 0);
      // A whole triangle at the requested level is a two dimensional part of
      // the fibre: the one dimensional co-area density is singular there.
      if (zeroCount == 3)
        return SpecFunc::Infinity;
      Point firstPoint(2);
      Point secondPoint(2);
      UnsignedInteger pointCount = 0;
      const auto addPoint = [&](const Point & pointToAdd)
      {
        if (pointCount == 0)
          firstPoint = pointToAdd;
        else if (pointCount == 1)
          secondPoint = pointToAdd;
        ++pointCount;
      };
      const auto addCrossing = [&](const UnsignedInteger firstVertex, const UnsignedInteger secondVertex)
      {
        // The two vertices are on opposite sides of the level. Solve
        // f(x) = level on the edge instead of using the P1 interpolation only:
        // the root is bracketed, and this keeps the segment ends on the actual
        // level set even when the function is strongly curved.
        const Point edgeDirection(x[secondVertex] - x[firstVertex]);
        const LinearFunction edge(Point(1, 0.0), x[firstVertex], Matrix(2, 1, edgeDirection));
        const Function edgeFunction(ComposedFunction(function_, edge));
        Scalar parameter = (level - value[firstVertex]) / (value[secondVertex] - value[firstVertex]);
        try
        {
          parameter = edgeSolver.solve(edgeFunction, level, 0.0, 1.0, value[firstVertex], value[secondVertex]);
        }
        catch (const Exception &)
        {
          // Keep the linear estimate when the scalar solver cannot improve it.
        }
        // Brent may return a value marginally outside the bracket because of
        // its termination criterion; fall back to the linear estimate in this
        // unlikely case.
        if (!(parameter >= 0.0) || !(parameter <= 1.0))
          parameter = (level - value[firstVertex]) / (value[secondVertex] - value[firstVertex]);
        addPoint(x[firstVertex] + parameter * edgeDirection);
      };
      if (zeroCount == 2)
      {
        UnsignedInteger firstZero = 3;
        UnsignedInteger secondZero = 3;
        for (UnsignedInteger vertexIndex = 0; vertexIndex < 3; ++vertexIndex)
          if (sign[vertexIndex] == 0)
          {
            if (firstZero == 3)
              firstZero = vertexIndex;
            else
              secondZero = vertexIndex;
          }
        const UnsignedInteger firstGlobal = simplex[firstZero];
        const UnsignedInteger secondGlobal = simplex[secondZero];
        const std::pair<UnsignedInteger, UnsignedInteger> edge(std::min(firstGlobal, secondGlobal), std::max(firstGlobal, secondGlobal));
        if (countedEdges.insert(edge).second)
        {
          addPoint(x[firstZero]);
          addPoint(x[secondZero]);
        }
      }
      else if (zeroCount == 1)
      {
        UnsignedInteger zeroVertex = 3;
        for (UnsignedInteger vertexIndex = 0; vertexIndex < 3; ++vertexIndex)
          if (sign[vertexIndex] == 0)
            zeroVertex = vertexIndex;
        const UnsignedInteger firstOther = (zeroVertex + 1) % 3;
        const UnsignedInteger secondOther = (zeroVertex + 2) % 3;
        // If the two other vertices are on the same side, the level set only
        // touches the triangle at the vertex: its length is zero.
        if (sign[firstOther] * sign[secondOther] < 0)
        {
          addPoint(x[zeroVertex]);
          addCrossing(firstOther, secondOther);
        }
      }
      else
      {
        // No vertex is on the level: either the level crosses two edges or it
        // does not enter the triangle.
        if (sign[0] * sign[1] < 0)
          addCrossing(0, 1);
        if (sign[1] * sign[2] < 0)
          addCrossing(1, 2);
        if (sign[2] * sign[0] < 0)
          addCrossing(2, 0);
      }
      if (pointCount != 2)
        continue;
      const Point direction(secondPoint - firstPoint);
      const Scalar length = direction.norm();
      if (!(length > 0.0))
        continue;
      // Co-area factor: norm of the gradient of the actual function at the
      // midpoint of the segment. When the function does not provide a gradient,
      // fall back to the constant gradient of its P1 interpolation on the
      // triangle, which solves grad f . (x_i - x_0) = f_i - f_0.
      Point midpoint(2);
      for (UnsignedInteger coordinate = 0; coordinate < 2; ++coordinate)
        midpoint[coordinate] = 0.5 * (firstPoint[coordinate] + secondPoint[coordinate]);
      Scalar gradientNorm = 0.0;
      try
      {
        const Matrix gradientMatrix(function_.gradient(midpoint));
        if ((gradientMatrix.getNbRows() == 2) && (gradientMatrix.getNbColumns() == 1))
          gradientNorm = std::hypot(gradientMatrix(0, 0), gradientMatrix(1, 0));
      }
      catch (const Exception &)
      {
        gradientNorm = 0.0;
      }
      if (!(gradientNorm > 0.0))
      {
        const Point firstEdge(x[1] - x[0]);
        const Point secondEdge(x[2] - x[0]);
        const Scalar determinant = firstEdge[0] * secondEdge[1] - firstEdge[1] * secondEdge[0];
        const Scalar determinantTolerance = SpecFunc::ScalarEpsilon * firstEdge.norm() * secondEdge.norm();
        if (std::abs(determinant) <= determinantTolerance)
          continue;
        const Scalar gradientX = ((value[1] - value[0]) * secondEdge[1] - (value[2] - value[0]) * firstEdge[1]) / determinant;
        const Scalar gradientY = ((value[2] - value[0]) * firstEdge[0] - (value[1] - value[0]) * secondEdge[0]) / determinant;
        gradientNorm = std::hypot(gradientX, gradientY);
      }
      if (!(gradientNorm > 0.0))
        continue;
      // Parameterisation of the segment: t in [0, 1] maps to firstPoint +
      // t * direction. The antecedent density is integrated along the segment
      // with a fixed Gauss-Legendre rule; the rule is accurate for the smooth
      // densities considered here, while the mesh controls the geometric error.
      const LinearFunction segment(Point(1, 0.0), firstPoint, Matrix(2, 1, direction));
      const Function integrand(ComposedFunction(antecedentPDF, segment));
      const Scalar segmentIntegral = quadrature.integrate(integrand, Interval(0.0, 1.0))[0];
      density += segmentIntegral * length / gradientNorm;
      LevelSetContinuation::Segment continuationSegment;
      continuationSegment.first = firstPoint;
      continuationSegment.second = secondPoint;
      continuationSegments.add(continuationSegment);
    }
    if (continuationEnabled && !continuationSegments.isEmpty())
    {
      const LevelSetContinuation continuation(function_, antecedentPDF, searchInterval_, point);
      const LevelSetContinuation::Result result = continuation.computeDensity(
            continuationSegments, fineMeshStep, 1.0e-4 * meshStep);
      if (result.status == LevelSetContinuation::SINGULAR)
        return SpecFunc::Infinity;
      if ((result.status == LevelSetContinuation::SUCCESS)
          && ((result.density > 0.0) || (!useFallback && (density == 0.0))))
        return result.density;
    }
    // The coarse seeding failed: rebuild the mesh at the requested resolution
    // and use the same continuation and mesh fallback as before.
    if (useFallback)
      continue;
    return density;
  }
}

/* Solve r(u) = 0 by damped Newton with step control from the given starting point */
Point PushForwardDistribution::dampedNewton(const Function & residualFunction,
    const Point & startingPoint) const
{
  const Scalar residualTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-SolverResidualTolerance");
  const UnsignedInteger maximumIterations = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-NewtonMaximumIterations");
  const Scalar stepReduction = ResourceMap::GetAsScalar("PushForwardDistribution-NewtonStepReduction");
  const UnsignedInteger dimension = residualFunction.getInputDimension();
  Point point(startingPoint);
  for (UnsignedInteger iteration = 0; iteration < maximumIterations; ++iteration)
  {
    // Residual at the current point
    Point residual;
    Scalar residualNorm = -1.0;
    try
    {
      residual = residualFunction(point);
      residualNorm = residual.norm();
    }
    catch (const Exception &)
    {
      // The residual does not exist at this point
      return Point();
    }
    if (residualNorm <= residualTolerance)
    {
      // Polish the root by a few pure Newton steps: as the Jacobian of the
      // residual is computed analytically, the residual converges up to the
      // machine precision and the roots found from different starting
      // points coincide, so that they can be distinguished from the other
      // distinct roots
      for (UnsignedInteger polish = 0; polish < maximumIterations; ++polish)
      {
        const Point currentPoint(point);
        Matrix jacobianMatrix;
        try
        {
          jacobianMatrix = residualFunction.gradient(currentPoint);
        }
        catch (const Exception &)
        {
          break;
        }
        Point correction;
        try
        {
          const SquareMatrix jacobian(*jacobianMatrix.getImplementation());
          correction = jacobian.transpose().solveLinearSystem(residualFunction(currentPoint));
        }
        catch (const Exception &)
        {
          break;
        }
        const Point polishedPoint(Point(currentPoint - correction));
        Scalar polishedResidualNorm = residualNorm;
        try
        {
          polishedResidualNorm = residualFunction(polishedPoint).norm();
        }
        catch (const Exception &)
        {
          break;
        }
        if (!(polishedResidualNorm < residualNorm))
          break;
        point = polishedPoint;
        residualNorm = polishedResidualNorm;
      }
      return point;
    }
    // Jacobian of the residual
    Matrix gradientMatrix;
    try
    {
      gradientMatrix = residualFunction.gradient(point);
    }
    catch (const Exception &)
    {
      // The residual has no computable Jacobian at this point
      return Point();
    }
    if ((gradientMatrix.getNbRows() != dimension) || (gradientMatrix.getNbColumns() != dimension))
      throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
    // Solve J * correction = residual. As the gradient matrix returned by
    // the function is the transpose of the Jacobian J of the residual, the
    // Jacobian is the transpose of the gradient matrix.
    Point correction;
    try
    {
      const SquareMatrix jacobian(*gradientMatrix.getImplementation());
      correction = jacobian.transpose().solveLinearSystem(residual);
    }
    catch (const Exception &)
    {
      // The Jacobian is not invertible at this point
      return Point();
    }
    // Step control: shrink the step until the residual norm decreases
    Scalar step = 1.0;
    Point nextPoint(point);
    Scalar nextResidualNorm = residualNorm;
    for (UnsignedInteger backtracking = 0; backtracking < maximumIterations; ++backtracking)
    {
      nextPoint = Point(point - step * correction);
      try
      {
        nextResidualNorm = residualFunction(nextPoint).norm();
      }
      catch (const Exception &)
      {
        // The residual does not exist at the trial point: keep reducing the step
        nextResidualNorm = residualNorm;
      }
      if (std::isfinite(nextResidualNorm) && (nextResidualNorm < residualNorm))
        break;
      if (step * correction.norm() <= SpecFunc::ScalarEpsilon * std::max(1.0, point.norm()))
        // No step can reduce the residual norm from here: no preimage reached
        return Point();
      step *= stepReduction;
    }
    if (nextResidualNorm >= residualNorm)
      // The residual norm could not be decreased: no preimage reached
      return Point();
    point = nextPoint;
  }
  return Point();
}

/* Find all the preimages of the given point by a damped Newton solver with step control */
DistributionImplementation::PointCollection PushForwardDistribution::findPreimages(const Function & residualFunction) const
{
  PointCollection preimages(0);
  const UnsignedInteger dimension = antecedent_.getDimension();
  const Interval searchInterval(searchInterval_);
  const Point lowerBound(searchInterval.getLowerBound());
  const Point upperBound(searchInterval.getUpperBound());
  const Scalar residualTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-SolverResidualTolerance");
  const UnsignedInteger sampleSize = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-PreimageSearchSampleSize");
  const UnsignedInteger maximumBisections = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-MaximumBisections");
  if (sampleSize == 0)
    throw InvalidArgumentException(HERE) << "Error: the resource map key PushForwardDistribution-PreimageSearchSampleSize must be nonzero.";
  // Tolerance below which two preimages are considered to be the same one
  const Scalar dedupTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * std::max(1.0, std::max(lowerBound.norm(), upperBound.norm()));
  const auto isValidRoot = [&](const Point & candidate)
  {
    try
    {
      return residualFunction(candidate).norm() <= residualTolerance;
    }
    catch (const Exception &)
    {
      return false;
    }
  };
  const auto addRoot = [&](const Point & candidate)
  {
    if (!isValidRoot(candidate))
      return;
    for (UnsignedInteger i = 0; i < preimages.getSize(); ++i)
      if ((preimages[i] - candidate).norm() <= dedupTolerance)
        return;
    preimages.add(candidate);
  };
  // Refine a candidate by damped Newton, so that all the preimages are
  // accurate up to the machine precision and can be deduplicated
  const auto addRefinedRoot = [&](const Point & startingPoint)
  {
    const Point refined(dampedNewton(residualFunction, startingPoint));
    if (refined.getSize() > 0)
      addRoot(refined);
    else
      addRoot(startingPoint);
  };
  if (dimension == 1)
  {
    const Scalar a = lowerBound[0];
    const Scalar b = upperBound[0];
    if (a >= b)
      return preimages;
    // Evaluate the residual on a regular grid over the search interval
    Point gridPoints(sampleSize + 1);
    Point residualValues(sampleSize + 1);
    for (UnsignedInteger i = 0; i <= sampleSize; ++i)
    {
      const Scalar u = (i * b + (sampleSize - i) * a) / sampleSize;
      gridPoints[i] = u;
      try
      {
        residualValues[i] = residualFunction(Point(1, u))[0];
      }
      catch (const Exception &)
      {
        residualValues[i] = SpecFunc::ScalarEpsilon;
      }
    }
    // Detect the preimages with an odd multiplicity through the sign
    // changes of the residual and refine them by damped Newton starting
    // from the middle of the sign change interval, with a bisection
    // fallback which guarantees the convergence
    for (UnsignedInteger i = 0; i < sampleSize; ++i)
    {
      const Scalar rA = residualValues[i];
      const Scalar rB = residualValues[i + 1];
      if (!std::isfinite(rA) || !std::isfinite(rB))
        continue;
      if (std::abs(rA) <= residualTolerance)
        addRefinedRoot(Point(1, gridPoints[i]));
      if (std::abs(rB) <= residualTolerance)
        addRefinedRoot(Point(1, gridPoints[i + 1]));
      if ((rA < 0.0) != (rB < 0.0))
      {
        // Refine the preimage by damped Newton from the middle of the
        // sign change interval, with a bisection fallback which
        // guarantees the convergence given the opposite signs of the
        // residual at the interval ends
        Point root(dampedNewton(residualFunction, Point(1, 0.5 * (gridPoints[i] + gridPoints[i + 1]))));
        if (root.getSize() == 0)
        {
          Scalar uLow = gridPoints[i];
          Scalar uHigh = gridPoints[i + 1];
          Scalar rLow = rA;
          Scalar rootValue = 0.5 * (uLow + uHigh);
          for (UnsignedInteger bisection = 0; bisection < maximumBisections; ++bisection)
          {
            rootValue = 0.5 * (uLow + uHigh);
            Scalar rMiddle = SpecFunc::ScalarEpsilon;
            try
            {
              rMiddle = residualFunction(Point(1, rootValue))[0];
            }
            catch (const Exception &)
            {
              break;
            }
            if (std::abs(rMiddle) <= residualTolerance)
              break;
            if ((rMiddle < 0.0) == (rLow < 0.0))
            {
              uLow = rootValue;
              rLow = rMiddle;
            }
            else uHigh = rootValue;
          }
          root = Point(1, rootValue);
        }
        addRoot(root);
      }
    }
    // Detect the preimages with an even multiplicity through the local
    // minima of the absolute value of the residual
    for (UnsignedInteger i = 1; i < sampleSize; ++i)
    {
      const Scalar rA = residualValues[i];
      if (!std::isfinite(rA) || !std::isfinite(residualValues[i - 1]) || !std::isfinite(residualValues[i + 1]))
        continue;
      if (std::abs(rA) < std::abs(residualValues[i - 1]) && std::abs(rA) < std::abs(residualValues[i + 1]))
      {
        const Point root(dampedNewton(residualFunction, Point(1, gridPoints[i])));
        if (root.getSize() > 0)
          addRoot(root);
      }
    }
  }
  else
  {
    // Multi-start damped Newton from a low-discrepancy sequence over the
    // search interval
    const Sample startingPoints(SobolSequence(dimension).generate(sampleSize));
    for (UnsignedInteger i = 0; i < sampleSize; ++i)
    {
      Point startingPoint(dimension);
      for (UnsignedInteger j = 0; j < dimension; ++j)
        startingPoint[j] = lowerBound[j] + (upperBound[j] - lowerBound[j]) * startingPoints(i, j);
      const Point root(dampedNewton(residualFunction, startingPoint));
      if (root.getSize() > 0)
        addRoot(root);
    }
  }
  // Whatever the dimension, also try the mean of the antecedent as a
  // starting point, which is the natural preimage for injective functions
  const Point mean(antecedent_.getMean());
  if (searchInterval.contains(mean))
  {
    const Point root(dampedNewton(residualFunction, mean));
    if (root.getSize() > 0)
      addRoot(root);
  }
  return preimages;
}

/* Compute the numerical PDF of the distribution at the given point */
Scalar PushForwardDistribution::computePDF(const Point & point) const
{
  const UnsignedInteger inputDimension = antecedent_.getDimension();
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  if (point.getDimension() != outputDimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << outputDimension << ", here dimension=" << point.getDimension();
  // The co-area case has no discrete preimage structure: the fibre f(u) =
  // point is a continuum and its contribution is integrated along it. An
  // affine function uses the dedicated exact SVD path. A scalar nonlinear
  // map on R^2 or R^3 has a one or two dimensional fibre, extracted from a
  // triangulation or tetrahedralisation of the search box. A map from R^n to
  // R^(n-1) with n >= 3 has a one dimensional fibre, the intersection of its
  // n - 1 level hypersurfaces. Other nonlinear fibres require a general
  // implicit-manifold integration or equality-intersection meshing and are
  // outside this dispatch.
  if (outputDimension < inputDimension)
  {
    if (!function_.isLinear())
    {
      if (((outputDimension == 1) && ((inputDimension == 2) || (inputDimension == 3)))
          || ((outputDimension >= 2) && (outputDimension + 1 == inputDimension)))
        return computePDFByNonlinearCoArea(point);
      throw NotYetImplementedException(HERE) << "Error: the PDF in the co-area case (output dimension < input dimension) is only implemented for an affine function, for a nonlinear scalar function on R^2 or R^3, or for a nonlinear map from R^n to R^(n-1) with n >= 3; this nonlinear co-area map can be sampled and its moments computed, but its density requires an implicit fibre integration";
    }
    return computePDFByCoArea(point);
  }
  // In the square and intrinsic cases an affine map has a constant Jacobian
  // matrix: its preimage is the solution of a linear system, obtained directly
  // by a full SVD instead of the nonlinear preimage search below
  if (function_.isLinear())
    return computePDFByLinearPreimage(point);
  // The preimages of the point are the roots of the residual function
  // r(u) = f(u) - point
  const Function residualFunction(function_ - ConstantFunction(inputDimension, point));
  const Interval antecedentRange(antecedent_.getRange());
  // Search for the preimages of the point:
  // - in the square case (p == n), a damped Newton solver with step control
  //   finds all the preimages, being comprehensive in dimension one through
  //   a decomposition of the search interval and multi-start in higher
  //   dimensions, hence supporting non-injective functions;
  // - in the intrinsic case (p > n), all the preimages are searched for by
  //   multi-start least squares over the finite search box, deduplicated by
  //   distance up to the solver accuracy, hence supporting non-injective maps
  PointCollection preimages(0);
  if (outputDimension == inputDimension)
  {
    preimages = findPreimages(residualFunction);
  }
  else
  {
    // Intrinsic case: collect all the preimages by multi-start least
    // squares from a low-discrepancy sequence over the finite search box
    // plus the antecedent mean, deduplicated by distance. This extends the
    // previous closest-to-mean single branch, which underestimated the
    // density for non-injective maps.
    const Interval searchInterval(searchInterval_);
    const Point searchLowerBound(searchInterval.getLowerBound());
    const Point searchUpperBound(searchInterval.getUpperBound());
    const Scalar residualTolerance = ResourceMap::GetAsScalar("PushForwardDistribution-SolverResidualTolerance");
    const UnsignedInteger sampleSize = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-PreimageSearchSampleSize");
    // The least squares solver is only accurate up to residualTolerance, so
    // two solves of the same branch may differ by order sqrt(residualTolerance):
    // deduplicate at that scale, unlike the square case whose Newton polish
    // reaches machine precision
    const Scalar dedupTolerance = std::sqrt(residualTolerance) * std::max(1.0, std::max(searchLowerBound.norm(), searchUpperBound.norm()));
    PointCollection startingPoints(0);
    if (inputDimension == 1)
    {
      const Scalar a = searchLowerBound[0];
      const Scalar b = searchUpperBound[0];
      for (UnsignedInteger i = 0; i <= sampleSize; ++i)
        startingPoints.add(Point(1, (i * b + (sampleSize - i) * a) / sampleSize));
    }
    else
    {
      const Sample sobolPoints(SobolSequence(inputDimension).generate(sampleSize));
      for (UnsignedInteger i = 0; i < sampleSize; ++i)
      {
        Point startingPoint(inputDimension);
        for (UnsignedInteger j = 0; j < inputDimension; ++j)
          startingPoint[j] = searchLowerBound[j] + (searchUpperBound[j] - searchLowerBound[j]) * sobolPoints(i, j);
        startingPoints.add(startingPoint);
      }
    }
    startingPoints.add(antecedent_.getMean());
    for (UnsignedInteger s = 0; s < startingPoints.getSize(); ++s)
    {
      Point preimage(0);
      try
      {
        preimage = solver_.solve(residualFunction, startingPoints[s], searchInterval);
      }
      catch (const InternalException &)
      {
        continue;
      }
      if (preimage.getSize() == 0)
        continue;
      if ((function_(preimage) - point).norm() > residualTolerance)
        continue;
      if (!antecedentRange.contains(preimage))
        continue;
      Bool duplicate = false;
      for (UnsignedInteger k = 0; k < preimages.getSize(); ++k)
        if ((preimages[k] - preimage).norm() <= dedupTolerance)
        {
          duplicate = true;
          break;
        }
      if (!duplicate)
        preimages.add(preimage);
    }
  }
  // Change of variables formula: the density at the point is the sum of the
  // contributions over all its preimages
  Scalar pdf = 0.0;
  for (UnsignedInteger k = 0; k < preimages.getSize(); ++k)
  {
    const Point preimage(preimages[k]);
    if (!antecedentRange.contains(preimage))
      continue;
    const Scalar numerator = antecedent_.computePDF(preimage);
    if (!(numerator > 0.0))
      continue;
    const Matrix gradientMatrix(function_.gradient(preimage));
    if ((gradientMatrix.getNbRows() != inputDimension) || (gradientMatrix.getNbColumns() != outputDimension))
      throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
    // In the square case the denominator is |det(J)|, in the intrinsic case
    // it is sqrt(det(J^T J)) where J is the Jacobian matrix of the function.
    // The gradient matrix returned by the function is the transpose of J.
    Scalar denominator = 0.0;
    if (outputDimension == inputDimension)
    {
      const SquareMatrix jacobianSquareMatrix(*gradientMatrix.getImplementation());
      denominator = std::abs(jacobianSquareMatrix.computeDeterminant());
    }
    else
    {
      // sqrt(det(J^T J)) is the product of the singular values of J. Taking
      // the determinant of the Gram matrix J^T J instead would square the
      // conditioning of the computation and lose the sign of its square
      // root to roundoff, turning a finite density into +inf.
      denominator = 1.0;
      const Point singularValues(gradientMatrix.computeSingularValues());
      for (UnsignedInteger index = 0; index < inputDimension; ++index)
        denominator *= singularValues[index];
    }
    if (!std::isfinite(denominator) || !(denominator > 0.0))
    {
      // Critical value of the function where the Jacobian is singular: the
      // density diverges where the antecedent carries mass (e.g. Y=X^2 at 0)
      return SpecFunc::Infinity;
    }
    pdf += numerator / denominator;
  }
  return pdf;
}

/* Lazily build the univariate CompositeDistribution used to evaluate the CDF
   and the interval probabilities when the function maps R to R */
Distribution PushForwardDistribution::getUnivariateCDFDistribution() const
{
  if (!univariateCDFDistribution_)
  {
    Scalar clippedMass = 1.0;
    Scalar finiteWidth = 1.0;
    Bool hasClosedBoundKept = false;
    Distribution finiteAntecedent(PushForwardDistributionFunctions::buildUnivariateCDFAntecedent(antecedent_, false, clippedMass, finiteWidth, hasClosedBoundKept));
    try
    {
      CompositeDistribution composite(function_, finiteAntecedent);
      PushForwardDistributionFunctions::configureUnivariateCDFSolver(composite, finiteWidth);
      univariateCDFDistribution_ = std::make_shared<Distribution>(composite);
    }
    catch (const NotDefinedException &)
    {
      if (!hasClosedBoundKept) throw;
      // The function or its derivative is not finite at a closed support
      // endpoint: clip that endpoint at its epsilon quantile and retry.
      clippedMass = 1.0;
      finiteWidth = 1.0;
      finiteAntecedent = PushForwardDistributionFunctions::buildUnivariateCDFAntecedent(antecedent_, true, clippedMass, finiteWidth, hasClosedBoundKept);
      CompositeDistribution composite(function_, finiteAntecedent);
      PushForwardDistributionFunctions::configureUnivariateCDFSolver(composite, finiteWidth);
      univariateCDFDistribution_ = std::make_shared<Distribution>(composite);
    }
    univariateCDFAntecedentMass_ = clippedMass;
  }
  return *univariateCDFDistribution_;
}

/* Get the CDF of the distribution. In the univariate scalar case f: R -> R,
   the CDF is evaluated in the antecedent space from the monotone partition of
   the function instead of integrating the pushed density over the output
   range, which avoids evaluating f at the singular corners of its domain and
   gives the exact tail behaviour on every monotone branch.

   For a monotone branch g: [a, b] -> R, the event g(X) <= y is the interval
   X <= g^{-1}(y) when g is increasing and X >= g^{-1}(y) when g is
   decreasing, so the branch contributes a difference of two values of the
   antecedent CDF. This is the probability integral transform for a measurable
   transformation of a random variable, described in:

   M. Rosenblatt, "Remarks on a Multivariate Transformation", The Annals of
   Mathematical Statistics, 23(3):470-472, 1952, DOI 10.1214/aoms/1177729394.

   The monotone partition itself (zeros of the derivative located on a regular
   grid, then root solving on each segment) is the implementation of
   CompositeDistribution::update() and has no published algorithmic source:
   this method delegates to CompositeDistribution::computeCDF() so that the
   univariate scalar case is not reimplemented. Each unbounded side of the
   antecedent support, or the closed support endpoints when the function or
   its derivative is singular there, is clipped at its
   Distribution-DefaultQuantileEpsilon quantile, which leaves a residual tail
   mass of at most twice that epsilon, as documented in the class docstring.
   The probability is multiplied by the mass of the clipped support so that
   the clipped antecedent is not renormalized: the measure is restricted to
   the clipped support, not conditioned on it. For a two-dimensional antecedent
   and any positive output dimension, the adaptive antecedent-space integrator
   evaluates the joint CDF from the upper output constraints. For the other
   dimensions the generic integration of the pushed density over the numerical
   range is used. */
Scalar PushForwardDistribution::computeCDF(const Point & point) const
{
  if ((antecedent_.getDimension() == 1) && (function_.getOutputDimension() == 1))
  {
    const Distribution composite(getUnivariateCDFDistribution());
    return univariateCDFAntecedentMass_ * composite.computeCDF(point);
  }
  if ((antecedent_.getDimension() == 2)
      && (function_.getOutputDimension() > 0)
      && (point.getSize() == function_.getOutputDimension()))
  {
    const Scalar infinity = std::numeric_limits<Scalar>::infinity();
    const Point lowerBound(function_.getOutputDimension(), -infinity);
    PushForwardDistributionFunctions::AdaptiveSublevelCDF integrator(function_, antecedent_, lowerBound, point);
    return integrator.compute();
  }
  return DistributionImplementation::computeCDF(point);
}

/* Get the probability content of an interval. In the univariate scalar case,
   the probability content is evaluated in the antecedent space by the same
   monotone partition as computeCDF() (Rosenblatt 1952, The Annals of
   Mathematical Statistics, 23(3):470-472, DOI 10.1214/aoms/1177729394):
   each monotone branch contributes the antecedent probability of the
   preimage of the intersection of its image with the interval. The
   implementation delegates to CompositeDistribution::computeProbability()
   (original OpenTURNS monotone partition, no published algorithmic source).
   Each unbounded side of the antecedent support, or the closed support
   endpoints where the function or its derivative is singular, is clipped at
   its Distribution-DefaultQuantileEpsilon quantile, leaving a residual tail
   mass of at most twice that epsilon, and the probabilities are multiplied by
   the mass of the clipped support to avoid renormalizing the measure. For a
   two-dimensional antecedent, the interval probability uses the adaptive CDF
   route in the scalar case and the direct lower/upper output constraints in
   the vector case; the other dimensions integrate the pushed density over
   the numerical range. */
Scalar PushForwardDistribution::computeProbability(const Interval & interval) const
{
  if ((antecedent_.getDimension() == 1) && (function_.getOutputDimension() == 1))
  {
    if (interval.getDimension() != 1)
      throw InvalidArgumentException(HERE) << "Error: expected an interval of dimension=1, got dimension=" << interval.getDimension();
    const Distribution composite(getUnivariateCDFDistribution());
    const Bool finiteLower = interval.getFiniteLowerBound()[0];
    const Bool finiteUpper = interval.getFiniteUpperBound()[0];
    if (!finiteLower && !finiteUpper)
      return univariateCDFAntecedentMass_;
    // Normalize an unbounded side to an actual infinite bound so that the
    // delegate still handles atoms at the finite endpoint inclusively
    const Scalar infinity = std::numeric_limits<Scalar>::infinity();
    const Point lowerBound(1, finiteLower ? interval.getLowerBound()[0] : -infinity);
    const Point upperBound(1, finiteUpper ? interval.getUpperBound()[0] : infinity);
    const Interval normalizedInterval(lowerBound, upperBound);
    return univariateCDFAntecedentMass_ * SpecFunc::Clip01(composite.computeProbability(normalizedInterval));
  }
  if ((antecedent_.getDimension() == 2) && (function_.getOutputDimension() == 1))
  {
    if (interval.getDimension() != 1)
      throw InvalidArgumentException(HERE) << "Error: expected an interval of dimension=1, got dimension=" << interval.getDimension();
    const Bool finiteLower = interval.getFiniteLowerBound()[0];
    const Bool finiteUpper = interval.getFiniteUpperBound()[0];
    if (!finiteLower && !finiteUpper)
      return 1.0;
    if (!finiteLower)
      return computeCDF(Point(1, interval.getUpperBound()[0]));
    if (!finiteUpper)
      return SpecFunc::Clip01(1.0 - computeCDF(Point(1, interval.getLowerBound()[0])));
    const Scalar upperCDF = computeCDF(Point(1, interval.getUpperBound()[0]));
    const Scalar lowerCDF = computeCDF(Point(1, interval.getLowerBound()[0]));
    return SpecFunc::Clip01(upperCDF - lowerCDF);
  }
  if ((antecedent_.getDimension() == 2) && (function_.getOutputDimension() > 1))
  {
    const UnsignedInteger outputDimension = function_.getOutputDimension();
    if (interval.getDimension() != outputDimension)
      throw InvalidArgumentException(HERE) << "Error: expected an interval of dimension=" << outputDimension << ", got dimension=" << interval.getDimension();
    const Scalar infinity = std::numeric_limits<Scalar>::infinity();
    Point lowerBound(outputDimension, -infinity);
    Point upperBound(outputDimension, infinity);
    const Interval::BoolCollection finiteLowerBound(interval.getFiniteLowerBound());
    const Interval::BoolCollection finiteUpperBound(interval.getFiniteUpperBound());
    Bool allUnbounded = true;
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
    {
      if (finiteLowerBound[j])
      {
        lowerBound[j] = interval.getLowerBound()[j];
        allUnbounded = false;
      }
      if (finiteUpperBound[j])
      {
        upperBound[j] = interval.getUpperBound()[j];
        allUnbounded = false;
      }
    }
    if (allUnbounded)
      return 1.0;
    // Classify the rectangle directly against its finite lower and upper
    // constraints instead of combining CDF corner values, which would lose
    // accuracy to cancellation for small or far-tail vector probabilities.
    PushForwardDistributionFunctions::AdaptiveSublevelCDF integrator(function_, antecedent_, lowerBound, upperBound);
    return integrator.compute();
  }
  return DistributionImplementation::computeProbability(interval);
}

/* Parameters value and description accessor */
PushForwardDistribution::PointWithDescriptionCollection PushForwardDistribution::getParametersCollection() const
{
  return antecedent_.getParametersCollection();
}

void PushForwardDistribution::setParametersCollection(const PointCollection & parametersCollection)
{
  Distribution candidateAntecedent(antecedent_);
  candidateAntecedent.setParametersCollection(parametersCollection);
  setFunctionAndAntecedent(function_, candidateAntecedent);
}

/* Parameters value accessors */
void PushForwardDistribution::setParameter(const Point & parameter)
{
  if (SpecFunc::HasNaN(parameter)) throw InvalidArgumentException(HERE) << "Error: PushForwardDistribution parameter must not contain NaN";
  Distribution candidateAntecedent(antecedent_);
  candidateAntecedent.setParameter(parameter);
  setFunctionAndAntecedent(function_, candidateAntecedent);
}

Point PushForwardDistribution::getParameter() const
{
  return antecedent_.getParameter();
}

/* Parameters description accessor */
Description PushForwardDistribution::getParameterDescription() const
{
  return antecedent_.getParameterDescription();
}

/* Tell if the distribution is continuous */
Bool PushForwardDistribution::isContinuous() const
{
  return antecedent_.isContinuous();
}

/* Tell if the distribution is discrete */
Bool PushForwardDistribution::isDiscrete() const
{
  return antecedent_.isDiscrete();
}

/* Compute the mean of the distribution */
void PushForwardDistribution::computeMean() const
{
  // An affine function has an exact image mean. A nonlinear function is
  // integrated deterministically over the finite search box built from the
  // support of the antecedent or from its extreme quantiles.  The cost of the
  // iterated quadrature grows exponentially with the input dimension, so fall
  // back to a Monte-Carlo estimate above the configured dimension.
  if (function_.isLinear())
    mean_ = function_(antecedent_.getMean());
  else if (function_.getInputDimension() <= ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-MomentsMaximumDimension"))
    mean_ = NestedQuadrature().integrate(Function(antecedent_.getPDF() * function_), searchInterval_);
  else
  {
    const UnsignedInteger sampleSize = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-SampleSize");
    const Sample sample(function_(antecedent_.getSample(sampleSize)));
    mean_ = sample.computeMean();
  }
  isAlreadyComputedMean_ = true;
}

/* Compute the covariance of the distribution */
void PushForwardDistribution::computeCovariance() const
{
  const UnsignedInteger outputDimension = function_.getOutputDimension();
  // The centered moments need the mean, which is exact for an affine
  // function, deterministic in low dimension and estimated otherwise
  (void) getMean();
  if (function_.isLinear())
  {
    // For f(x) = A x + c, Cov(Y) = A Cov(X) A^T. Function::gradient returns
    // the transposed Jacobian, hence the transpose below
    const Matrix gradient(function_.gradient(antecedent_.getMean()));
    if ((gradient.getNbRows() != function_.getInputDimension()) || (gradient.getNbColumns() != outputDimension))
      throw InternalException(HERE) << "Error: the given function has no actual gradient. Consider using finite differences.";
    const Matrix covarianceMatrix(gradient.transpose() * antecedent_.getCovariance() * gradient);
    covariance_ = CovarianceMatrix(outputDimension);
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
      for (UnsignedInteger i = 0; i <= j; ++i)
        covariance_(i, j) = covarianceMatrix(i, j);
  }
  else if (function_.getInputDimension() <= ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-MomentsMaximumDimension"))
  {
    // Integrate the centered second order products against the antecedent
    // density over the finite search box, deterministically
    const Description imageVariables(Description::BuildDefault(outputDimension, "y"));
    Description formulas((outputDimension * (outputDimension + 1)) / 2);
    Description meanAsStrings(outputDimension);
    UnsignedInteger index = 0;
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
    {
      meanAsStrings[j] = (OSS() << std::setprecision(17) << mean_[j]);
      for (UnsignedInteger i = 0; i <= j; ++i)
      {
        formulas[index] = "(" + imageVariables[i] + "-(" + meanAsStrings[i] + "))*(" + imageVariables[j] + "-(" + meanAsStrings[j] + "))";
        ++index;
      }
    }
    const Function momentsFunction(ComposedFunction(SymbolicFunction(imageVariables, formulas), function_));
    const Function integrand(antecedent_.getPDF() * momentsFunction);
    const Point covarianceAsPoint(NestedQuadrature().integrate(integrand, searchInterval_));
    covariance_ = CovarianceMatrix(outputDimension);
    index = 0;
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
    {
      for (UnsignedInteger i = 0; i <= j; ++i)
      {
        covariance_(i, j) = covarianceAsPoint[index];
        ++index;
      }
    }
  }
  else
  {
    const UnsignedInteger sampleSize = ResourceMap::GetAsUnsignedInteger("PushForwardDistribution-SampleSize");
    const Sample sample(function_(antecedent_.getSample(sampleSize)));
    covariance_ = sample.computeCovariance();
  }
  isAlreadyComputedCovariance_ = true;
}

/* Method save() stores the object through the StorageManager */
void PushForwardDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("function_", function_);
  adv.saveAttribute("antecedent_", antecedent_);
  adv.saveAttribute("solver_", solver_);
  adv.saveAttribute("rangeMode_", static_cast<UnsignedInteger>(rangeMode_));
  adv.saveAttribute("userRange_", userRange_);
  adv.saveAttribute("hasUserRange_", hasUserRange_);
}

/* Method load() reloads the object from the StorageManager */
void PushForwardDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("function_", function_);
  adv.loadAttribute("antecedent_", antecedent_);
  adv.loadAttribute("solver_", solver_);
  // Archives written before the range modes used the sampling range, whose
  // saved value has just been restored by DistributionImplementation::load()
  if (adv.hasAttribute("rangeMode_"))
  {
    UnsignedInteger rangeMode = OPTIMIZATION;
    adv.loadAttribute("rangeMode_", rangeMode);
    if (rangeMode > USER)
      throw InvalidArgumentException(HERE) << "Error: invalid saved range mode=" << rangeMode;
    rangeMode_ = static_cast<RangeMode>(rangeMode);
  }
  else
    rangeMode_ = SAMPLING;
  if (adv.hasAttribute("hasUserRange_"))
    adv.loadAttribute("hasUserRange_", hasUserRange_);
  if (adv.hasAttribute("userRange_"))
    adv.loadAttribute("userRange_", userRange_);
  if ((rangeMode_ == USER) && !hasUserRange_)
    throw InvalidArgumentException(HERE) << "Error: USER range mode loaded without a user-supplied range";
  // The search interval is derived from the function and antecedent and is not
  // serialized, so rebuild it once both have been restored.
  searchInterval_ = buildSearchInterval();
  // The cached univariate CDF distribution is also derived from the restored
  // function and antecedent.
  univariateCDFDistribution_.reset();
  univariateCDFAntecedentMass_ = 1.0;
}

END_NAMESPACE_OPENTURNS
