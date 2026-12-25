//                                               -*- C++ -*-
/**
 *  @brief Meshing algorithm for intersections of level sets
 *
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#include <cmath>
#include <limits>

#include "openturns/LevelSetIntersectionMesher.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/LevelSetMesher.hxx"
#include "openturns/IntervalMesher.hxx"
#include "openturns/Exception.hxx"
#include "openturns/CenteredFiniteDifferenceGradient.hxx"
#include "openturns/ComparisonOperator.hxx"
#include "openturns/Gradient.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/SquareMatrix.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(LevelSetIntersectionMesher)
static const Factory<LevelSetIntersectionMesher> Factory_LevelSetIntersectionMesher;

namespace
{

/* Level set data used by the active-set feature graph. The residuals are
 * f_k(x) - level_k so that every zero set is the same residual = 0. */
struct ConstraintSystem
{
  UnsignedInteger dimension = 0;
  Collection<Function> functions;
  Collection<ComparisonOperator> operators;
  Point levels;
  Collection<Gradient> gradients;
  Scalar residualTolerance = 1.0e-8;
};

struct FeatureSegment
{
  Point first;
  Point second;
  UnsignedInteger firstConstraint = 0;
  UnsignedInteger secondConstraint = 0;
};

struct PointSnapCandidate
{
  Scalar distance = 0.0;
  UnsignedInteger pointIndex = 0;
  UnsignedInteger vertexIndex = 0;
};

ConstraintSystem BuildConstraintSystem(const Collection<LevelSet> & collection)
{
  const UnsignedInteger constraintNumber = collection.getSize();
  if (!constraintNumber)
    throw InvalidArgumentException(HERE) << "Error: expected a non-empty collection of level sets";
  ConstraintSystem system;
  system.dimension = collection[0].getDimension();
  system.levels = Point(constraintNumber);
  for (UnsignedInteger k = 0; k < constraintNumber; ++k)
  {
    if (collection[k].getDimension() != system.dimension)
      throw InvalidArgumentException(HERE) << "Error: expected level sets of dimension=" << system.dimension
                                            << ", here dimension=" << collection[k].getDimension();
    system.functions.add(collection[k].getFunction());
    system.operators.add(collection[k].getOperator());
    system.levels[k] = collection[k].getLevel();
    system.gradients.add(Gradient());
  }
  const Scalar featureTolerance = ResourceMap::GetAsScalar("LevelSetIntersectionMesher-FeatureTolerance");
  system.residualTolerance = featureTolerance * (1.0 + system.levels.norm1());
  for (UnsignedInteger k = 0; k < constraintNumber; ++k)
  {
    try
    {
      system.gradients[k] = system.functions[k].getGradient();
    }
    catch (const Exception &)
    {
      const Scalar epsilon = std::sqrt(SpecFunc::Precision);
      system.gradients[k] = Gradient(CenteredFiniteDifferenceGradient(epsilon, system.functions[k].getEvaluation()));
    }
  }
  return system;
}

Bool EvaluateValue(const Function & function,
                   const Point & point,
                   Scalar & value)
{
  try
  {
    const Point output(function(point));
    if (output.getSize() != 1)
      return false;
    value = output[0];
    return std::isfinite(value);
  }
  catch (const Exception &)
  {
    return false;
  }
}

Bool EvaluateResidual(const ConstraintSystem & system,
                      const UnsignedInteger constraint,
                      const Point & point,
                      Scalar & residual)
{
  Scalar value = 0.0;
  if (!EvaluateValue(system.functions[constraint], point, value))
    return false;
  residual = value - system.levels[constraint];
  return true;
}

Bool EvaluateResidualVector(const ConstraintSystem & system,
                            const Indices & constraints,
                            const Point & point,
                            Point & residual)
{
  const UnsignedInteger size = constraints.getSize();
  residual = Point(size);
  for (UnsignedInteger k = 0; k < size; ++k)
    if (!EvaluateResidual(system, constraints[k], point, residual[k]))
      return false;
  return true;
}

Bool GetGradientMatrix(const ConstraintSystem & system,
                       const UnsignedInteger constraint,
                       const Point & point,
                       Matrix & gradientMatrix)
{
  try
  {
    gradientMatrix = system.gradients[constraint].gradient(point);
  }
  catch (const Exception &)
  {
    return false;
  }
  if ((gradientMatrix.getNbRows() != system.dimension) || (gradientMatrix.getNbColumns() != 1))
    return false;
  for (UnsignedInteger i = 0; i < system.dimension; ++i)
    if (!std::isfinite(gradientMatrix(i, 0)))
      return false;
  return true;
}

Bool IsInsideWithTolerance(const ConstraintSystem & system,
                           const UnsignedInteger constraint,
                           const Scalar value,
                           const Scalar tolerance)
{
  if (system.operators[constraint](value, system.levels[constraint]))
    return true;
  return std::abs(value - system.levels[constraint]) <= tolerance;
}

Bool IsPointInside(const ConstraintSystem & system,
                   const Point & point,
                   const Scalar tolerance)
{
  for (UnsignedInteger k = 0; k < system.functions.getSize(); ++k)
  {
    Scalar value = 0.0;
    if (!EvaluateValue(system.functions[k], point, value))
      return false;
    if (!IsInsideWithTolerance(system, k, value, tolerance))
      return false;
  }
  return true;
}

Bool InBoundingBox(const Point & point,
                   const Interval & boundingBox,
                   const Scalar margin)
{
  const Point lower(boundingBox.getLowerBound());
  const Point upper(boundingBox.getUpperBound());
  for (UnsignedInteger i = 0; i < point.getSize(); ++i)
    if ((point[i] < lower[i] - margin) || (point[i] > upper[i] + margin))
      return false;
  return true;
}

Bool InBoundingBox(const Point & point,
                   const Interval & boundingBox,
                   const Point & margins)
{
  const Point lower(boundingBox.getLowerBound());
  const Point upper(boundingBox.getUpperBound());
  for (UnsignedInteger i = 0; i < point.getSize(); ++i)
    if ((point[i] < lower[i] - margins[i]) || (point[i] > upper[i] + margins[i]))
      return false;
  return true;
}

Bool SolveSquareSystem(const ConstraintSystem & system,
                       const Indices & constraints,
                       const Point & initial,
                       const Interval & boundingBox,
                       Point & solution)
{
  const UnsignedInteger size = constraints.getSize();
  if (size != system.dimension)
    return false;
  const Scalar boxMargin = 1.0e-10 * (1.0 + boundingBox.getLowerBound().norm() + boundingBox.getUpperBound().norm());
  Point point(initial);
  for (UnsignedInteger iteration = 0; iteration < 30; ++iteration)
  {
    Point residual;
    if (!EvaluateResidualVector(system, constraints, point, residual))
      return false;
    const Scalar residualNorm = residual.norm();
    if (!std::isfinite(residualNorm))
      return false;
    if (residualNorm <= system.residualTolerance)
    {
      if (!InBoundingBox(point, boundingBox, boxMargin))
        return false;
      solution = point;
      return true;
    }
    SquareMatrix jacobian(size);
    for (UnsignedInteger column = 0; column < size; ++column)
    {
      Matrix gradientMatrix;
      if (!GetGradientMatrix(system, constraints[column], point, gradientMatrix))
        return false;
      for (UnsignedInteger row = 0; row < size; ++row)
        jacobian(column, row) = gradientMatrix(row, 0);
    }
    Point delta;
    try
    {
      delta = jacobian.solveLinearSystem(residual);
    }
    catch (const Exception &)
    {
      return false;
    }
    Bool accepted = false;
    Scalar alpha = 1.0;
    for (UnsignedInteger attempt = 0; attempt < 16; ++attempt)
    {
      const Point candidate(point - delta * alpha);
      if (!InBoundingBox(candidate, boundingBox, boxMargin))
      {
        alpha *= 0.5;
        continue;
      }
      Point candidateResidual;
      if (EvaluateResidualVector(system, constraints, candidate, candidateResidual))
      {
        const Scalar candidateNorm = candidateResidual.norm();
        if (std::isfinite(candidateNorm) && ((candidateNorm < residualNorm) || (candidateNorm <= system.residualTolerance)))
        {
          point = candidate;
          accepted = true;
          break;
        }
      }
      alpha *= 0.5;
    }
    if (!accepted)
      return false;
  }
  return false;
}

Bool ProjectOntoPair(const ConstraintSystem & system,
                     const UnsignedInteger firstConstraint,
                     const UnsignedInteger secondConstraint,
                     Point & point,
                     const Interval & boundingBox)
{
  Indices constraints(2);
  constraints[0] = firstConstraint;
  constraints[1] = secondConstraint;
  const Scalar boxMargin = 1.0e-10 * (1.0 + boundingBox.getLowerBound().norm() + boundingBox.getUpperBound().norm());
  for (UnsignedInteger iteration = 0; iteration < 30; ++iteration)
  {
    Point residual;
    if (!EvaluateResidualVector(system, constraints, point, residual))
      return false;
    const Scalar residualNorm = residual.norm();
    if (!std::isfinite(residualNorm))
      return false;
    if (residualNorm <= system.residualTolerance)
      return InBoundingBox(point, boundingBox, boxMargin);
    Matrix jacobian(system.dimension, 2);
    for (UnsignedInteger column = 0; column < 2; ++column)
    {
      Matrix gradientMatrix;
      if (!GetGradientMatrix(system, constraints[column], point, gradientMatrix))
        return false;
      for (UnsignedInteger row = 0; row < system.dimension; ++row)
        jacobian(row, column) = gradientMatrix(row, 0);
    }
    SquareMatrix normal(2);
    Point rightHandSide(2);
    for (UnsignedInteger row = 0; row < 2; ++row)
    {
      for (UnsignedInteger column = 0; column < 2; ++column)
      {
        Scalar sum = 0.0;
        for (UnsignedInteger coordinate = 0; coordinate < system.dimension; ++coordinate)
          sum += jacobian(coordinate, row) * jacobian(coordinate, column);
        normal(row, column) = sum;
      }
      rightHandSide[row] = residual[row];
    }
    Point parameters;
    try
    {
      parameters = normal.solveLinearSystem(rightHandSide);
    }
    catch (const Exception &)
    {
      return false;
    }
    Point correction(system.dimension, 0.0);
    for (UnsignedInteger coordinate = 0; coordinate < system.dimension; ++coordinate)
      for (UnsignedInteger column = 0; column < 2; ++column)
        correction[coordinate] += jacobian(coordinate, column) * parameters[column];
    Bool accepted = false;
    Scalar alpha = 1.0;
    for (UnsignedInteger attempt = 0; attempt < 16; ++attempt)
    {
      const Point candidate(point - correction * alpha);
      if (!InBoundingBox(candidate, boundingBox, boxMargin))
      {
        alpha *= 0.5;
        continue;
      }
      Point candidateResidual;
      if (EvaluateResidualVector(system, constraints, candidate, candidateResidual))
      {
        const Scalar candidateNorm = candidateResidual.norm();
        if (std::isfinite(candidateNorm) && ((candidateNorm < residualNorm) || (candidateNorm <= system.residualTolerance)))
        {
          point = candidate;
          accepted = true;
          break;
        }
      }
      alpha *= 0.5;
    }
    if (!accepted)
      return false;
  }
  return false;
}

void AddUniquePoint(Collection<Point> & points,
                    const Point & candidate,
                    const Scalar tolerance)
{
  for (UnsignedInteger i = 0; i < points.getSize(); ++i)
    if ((points[i] - candidate).norm() <= tolerance)
      return;
  points.add(candidate);
}

Bool SamePoint(const Point & first,
               const Point & second,
               const Scalar tolerance)
{
  return (first - second).norm() <= tolerance;
}

void AddUniqueSegment(Collection<FeatureSegment> & segments,
                      const Point & first,
                      const Point & second,
                      const UnsignedInteger firstConstraint,
                      const UnsignedInteger secondConstraint,
                      const Scalar tolerance)
{
  for (UnsignedInteger i = 0; i < segments.getSize(); ++i)
  {
    const FeatureSegment & existing = segments[i];
    if (((SamePoint(existing.first, first, tolerance) && SamePoint(existing.second, second, tolerance))
         || (SamePoint(existing.first, second, tolerance) && SamePoint(existing.second, first, tolerance))))
      return;
  }
  FeatureSegment segment;
  segment.first = first;
  segment.second = second;
  segment.firstConstraint = firstConstraint;
  segment.secondConstraint = secondConstraint;
  segments.add(segment);
}

Sample ComputeResiduals(const ConstraintSystem & system,
                        const Sample & values)
{
  const UnsignedInteger numVertices = values.getSize();
  const UnsignedInteger constraintNumber = system.functions.getSize();
  Sample residuals(numVertices, constraintNumber);
  for (UnsignedInteger i = 0; i < numVertices; ++i)
    for (UnsignedInteger k = 0; k < constraintNumber; ++k)
      residuals(i, k) = values(i, k) - system.levels[k];
  return residuals;
}

Collection<Indices> ComputeSimplexActiveConstraints(const Mesh & backgroundMesh,
                                                    const Sample & residuals)
{
  const UnsignedInteger dimension = backgroundMesh.getDimension();
  const UnsignedInteger numSimplices = backgroundMesh.getSimplicesNumber();
  const UnsignedInteger constraintNumber = residuals.getDimension();
  const IndicesCollection simplices(backgroundMesh.getSimplices());
  Collection<Indices> activeConstraints(numSimplices);
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    for (UnsignedInteger k = 0; k < constraintNumber; ++k)
    {
      Scalar minValue = residuals(simplices(simplex, 0), k);
      Scalar maxValue = minValue;
      for (UnsignedInteger j = 1; j <= dimension; ++j)
      {
        const Scalar value = residuals(simplices(simplex, j), k);
        minValue = std::min(minValue, value);
        maxValue = std::max(maxValue, value);
      }
      if ((minValue <= 0.0) && (maxValue >= 0.0))
        activeConstraints[simplex].add(k);
    }
  }
  return activeConstraints;
}

Scalar ComputeEdgeScale(const Mesh & mesh)
{
  const UnsignedInteger dimension = mesh.getDimension();
  const IndicesCollection simplices(mesh.getSimplices());
  const Sample vertices(mesh.getVertices());
  const UnsignedInteger numSimplices = simplices.getSize();
  Scalar maxEdgeLength = 0.0;
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
    for (UnsignedInteger first = 0; first <= dimension; ++first)
      for (UnsignedInteger second = first + 1; second <= dimension; ++second)
      {
        const Point difference(vertices[simplices(simplex, first)] - vertices[simplices(simplex, second)]);
        maxEdgeLength = std::max(maxEdgeLength, difference.norm());
      }
  return maxEdgeLength;
}

Bool ComputeFaceIntersection(const Sample & vertices,
                             const Indices & faceVertices,
                             const Sample & residuals,
                             const UnsignedInteger firstConstraint,
                             const UnsignedInteger secondConstraint,
                             Point & intersection)
{
  SquareMatrix matrix(3);
  Point rightHandSide(3);
  rightHandSide[0] = 1.0;
  for (UnsignedInteger column = 0; column < 3; ++column)
  {
    matrix(0, column) = 1.0;
    matrix(1, column) = residuals(faceVertices[column], firstConstraint);
    matrix(2, column) = residuals(faceVertices[column], secondConstraint);
  }
  Point weights;
  try
  {
    weights = matrix.solveLinearSystem(rightHandSide);
  }
  catch (const Exception &)
  {
    return false;
  }
  for (UnsignedInteger i = 0; i < 3; ++i)
    if (!std::isfinite(weights[i]) || (weights[i] < -1.0e-8) || (weights[i] > 1.0 + 1.0e-8))
      return false;
  const UnsignedInteger dimension = vertices.getDimension();
  intersection = Point(dimension);
  for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
    for (UnsignedInteger column = 0; column < 3; ++column)
      intersection[coordinate] += weights[column] * vertices(faceVertices[column], coordinate);
  return true;
}

Collection<Point> ExtractFeaturePoints2D(const ConstraintSystem & system,
                                         const Mesh & backgroundMesh,
                                         const Collection<Indices> & activeConstraints,
                                         const Interval & boundingBox,
                                         const Scalar dedupTolerance)
{
  Collection<Point> featurePoints(0);
  const Sample vertices(backgroundMesh.getVertices());
  const IndicesCollection simplices(backgroundMesh.getSimplices());
  const UnsignedInteger numSimplices = simplices.getSize();
  const Scalar insideTolerance = 10.0 * system.residualTolerance;
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    const Indices & active = activeConstraints[simplex];
    if (active.getSize() < 2)
      continue;
    Point centroid(system.dimension);
    for (UnsignedInteger j = 0; j <= system.dimension; ++j)
      centroid += vertices[simplices(simplex, j)];
    centroid /= 1.0 * (system.dimension + 1);
    for (UnsignedInteger a = 0; a < active.getSize(); ++a)
      for (UnsignedInteger b = a + 1; b < active.getSize(); ++b)
      {
        Indices constraints(2);
        constraints[0] = active[a];
        constraints[1] = active[b];
        Point solution;
        if (!SolveSquareSystem(system, constraints, centroid, boundingBox, solution))
          continue;
        if (!IsPointInside(system, solution, insideTolerance))
          continue;
        AddUniquePoint(featurePoints, solution, dedupTolerance);
      }
  }
  return featurePoints;
}

Collection<Point> ExtractFeaturePoints3D(const ConstraintSystem & system,
                                         const Mesh & backgroundMesh,
                                         const Collection<Indices> & activeConstraints,
                                         const Interval & boundingBox,
                                         const Scalar dedupTolerance)
{
  Collection<Point> featurePoints(0);
  const Sample vertices(backgroundMesh.getVertices());
  const IndicesCollection simplices(backgroundMesh.getSimplices());
  const UnsignedInteger numSimplices = simplices.getSize();
  const Scalar insideTolerance = 10.0 * system.residualTolerance;
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    const Indices & active = activeConstraints[simplex];
    if (active.getSize() < 3)
      continue;
    Point centroid(system.dimension);
    for (UnsignedInteger j = 0; j <= system.dimension; ++j)
      centroid += vertices[simplices(simplex, j)];
    centroid /= 1.0 * (system.dimension + 1);
    for (UnsignedInteger a = 0; a < active.getSize(); ++a)
      for (UnsignedInteger b = a + 1; b < active.getSize(); ++b)
        for (UnsignedInteger c = b + 1; c < active.getSize(); ++c)
        {
          Indices constraints(3);
          constraints[0] = active[a];
          constraints[1] = active[b];
          constraints[2] = active[c];
          Point solution;
          if (!SolveSquareSystem(system, constraints, centroid, boundingBox, solution))
            continue;
          if (!IsPointInside(system, solution, insideTolerance))
            continue;
          AddUniquePoint(featurePoints, solution, dedupTolerance);
        }
  }
  return featurePoints;
}

Collection<FeatureSegment> ExtractFeatureSegments3D(const ConstraintSystem & system,
                                                    const Mesh & backgroundMesh,
                                                    const Sample & residuals,
                                                    const Collection<Indices> & activeConstraints,
                                                    const Interval & boundingBox,
                                                    const Scalar dedupTolerance)
{
  Collection<FeatureSegment> segments(0);
  const Sample vertices(backgroundMesh.getVertices());
  const IndicesCollection simplices(backgroundMesh.getSimplices());
  const UnsignedInteger numSimplices = simplices.getSize();
  const Scalar insideTolerance = 10.0 * system.residualTolerance;
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    const Indices & active = activeConstraints[simplex];
    if (active.getSize() < 2)
      continue;
    for (UnsignedInteger a = 0; a < active.getSize(); ++a)
      for (UnsignedInteger b = a + 1; b < active.getSize(); ++b)
      {
        const UnsignedInteger firstConstraint = active[a];
        const UnsignedInteger secondConstraint = active[b];
        Collection<Point> facePoints(0);
        for (UnsignedInteger excluded = 0; excluded <= 3; ++excluded)
        {
          Indices faceVertices(3);
          UnsignedInteger count = 0;
          for (UnsignedInteger j = 0; j <= 3; ++j)
            if (j != excluded)
              faceVertices[count++] = simplices(simplex, j);
          Point facePoint;
          if (ComputeFaceIntersection(vertices, faceVertices, residuals, firstConstraint, secondConstraint, facePoint))
            AddUniquePoint(facePoints, facePoint, dedupTolerance);
        }
        if (facePoints.getSize() < 2)
          continue;
        UnsignedInteger bestFirst = 0;
        UnsignedInteger bestSecond = 1;
        Scalar bestSquaredLength = -1.0;
        for (UnsignedInteger p = 0; p < facePoints.getSize(); ++p)
          for (UnsignedInteger q = p + 1; q < facePoints.getSize(); ++q)
          {
            const Scalar squaredLength = (facePoints[p] - facePoints[q]).normSquare();
            if (squaredLength > bestSquaredLength)
            {
              bestSquaredLength = squaredLength;
              bestFirst = p;
              bestSecond = q;
            }
          }
        if (!(bestSquaredLength > 0.0))
          continue;
        Point first(facePoints[bestFirst]);
        Point second(facePoints[bestSecond]);
        if (!ProjectOntoPair(system, firstConstraint, secondConstraint, first, boundingBox))
          continue;
        if (!ProjectOntoPair(system, firstConstraint, secondConstraint, second, boundingBox))
          continue;
        if ((first - second).norm() <= dedupTolerance)
          continue;
        Point midpoint((first + second) / 2.0);
        if (!ProjectOntoPair(system, firstConstraint, secondConstraint, midpoint, boundingBox)
            || !IsPointInside(system, midpoint, insideTolerance)
            || !IsPointInside(system, first, insideTolerance)
            || !IsPointInside(system, second, insideTolerance))
          continue;
        AddUniqueSegment(segments, first, second, firstConstraint, secondConstraint, dedupTolerance);
      }
  }
  return segments;
}

struct SimplexDeterminant
{
  Scalar value = 0.0;
  Scalar scale = 0.0;
  Bool valid = false;
};

SimplexDeterminant ComputeSimplexDeterminant(const Sample & vertices,
                                             const IndicesCollection & simplices,
                                             const UnsignedInteger simplex,
                                             const UnsignedInteger dimension,
                                             const UnsignedInteger movedVertex,
                                             const Point & movedPoint)
{
  // Compute the determinant from edge vectors rather than absolute
  // coordinates so that translated meshes keep their determinant accuracy.
  // Normalize the edges by their largest norm before evaluating the
  // determinant: this keeps the matrix entries bounded and avoids the
  // intermediate overflow of large finite determinants.
  SimplexDeterminant result;
  const UnsignedInteger baseIndex = simplices(simplex, 0);
  const Point basePoint = (baseIndex == movedVertex) ? movedPoint : vertices[baseIndex];
  Collection<Point> edges(dimension);
  Scalar maxEdge = 0.0;
  for (UnsignedInteger column = 1; column <= dimension; ++column)
  {
    const UnsignedInteger vertexIndex = simplices(simplex, column);
    const Point vertex = (vertexIndex == movedVertex) ? movedPoint : vertices[vertexIndex];
    Point edge(vertex - basePoint);
    for (UnsignedInteger row = 0; row < dimension; ++row)
      if (!std::isfinite(edge[row]))
        return result;
    const Scalar edgeLength = edge.norm();
    if (!std::isfinite(edgeLength))
      return result;
    maxEdge = std::max(maxEdge, edgeLength);
    edges[column - 1] = edge;
  }
  result.scale = maxEdge;
  if (!(maxEdge > 0.0))
  {
    result.value = 0.0;
    result.valid = true;
    return result;
  }
  SquareMatrix matrix(dimension);
  for (UnsignedInteger column = 1; column <= dimension; ++column)
  {
    const Point & edge = edges[column - 1];
    for (UnsignedInteger row = 0; row < dimension; ++row)
    {
      const Scalar scaled = edge[row] / maxEdge;
      // A nonzero finite component that underflows during normalization
      // erases the orientation information: reject the candidate instead of
      // computing a zero determinant from rounded matrix entries.
      if ((edge[row] != 0.0) && (scaled == 0.0))
        return result;
      matrix(row, column - 1) = scaled;
    }
  }
  const Scalar determinant = matrix.computeDeterminant();
  if (!std::isfinite(determinant))
    return result;
  result.value = (dimension % 2 == 0) ? determinant : -determinant;
  result.valid = true;
  return result;
}

Bool IsSimplexDeterminantDegenerate(const SimplexDeterminant & determinant)
{
  if (!determinant.valid)
    return true;
  if ((determinant.value == 0.0) || !(determinant.scale > 0.0))
    return true;
  // The determinant is already normalized by the largest edge norm raised
  // to the dimension, so the relative threshold is scale-independent.
  const Scalar relativeTolerance = 1.0e-12;
  return std::abs(determinant.value) <= relativeTolerance;
}

Scalar ComputeLogDeterminantMagnitude(const SimplexDeterminant & determinant,
                                      const UnsignedInteger dimension)
{
  return std::log(std::abs(determinant.value)) + 1.0 * dimension * std::log(determinant.scale);
}

Scalar ComputeMeshOrientation(const Sample & vertices,
                              const IndicesCollection & simplices,
                              const UnsignedInteger dimension)
{
  const UnsignedInteger numSimplices = simplices.getSize();
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    const SimplexDeterminant determinant = ComputeSimplexDeterminant(vertices, simplices, simplex, dimension, simplices(simplex, 0), vertices[simplices(simplex, 0)]);
    if (!determinant.valid)
      continue;
    if (IsSimplexDeterminantDegenerate(determinant))
      continue;
    return (determinant.value > 0.0) ? 1.0 : -1.0;
  }
  return 0.0;
}

Bool CanMoveVertex(const Sample & vertices,
                   const IndicesCollection & simplices,
                   const UnsignedInteger dimension,
                   const UnsignedInteger vertexIndex,
                   const Point & newPoint,
                   const Scalar meshOrientation)
{
  const UnsignedInteger numSimplices = simplices.getSize();
  Bool found = false;
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    Bool contains = false;
    for (UnsignedInteger j = 0; j <= dimension; ++j)
      if (simplices(simplex, j) == vertexIndex)
      {
        contains = true;
        break;
      }
    if (!contains)
      continue;
    found = true;
    const Point oldPoint(vertices[vertexIndex]);
    const SimplexDeterminant oldDet = ComputeSimplexDeterminant(vertices, simplices, simplex, dimension, vertexIndex, oldPoint);
    const SimplexDeterminant newDet = ComputeSimplexDeterminant(vertices, simplices, simplex, dimension, vertexIndex, newPoint);
    if (!oldDet.valid || !newDet.valid)
      return false;
    const Bool oldDegenerate = IsSimplexDeterminantDegenerate(oldDet);
    const Bool newDegenerate = IsSimplexDeterminantDegenerate(newDet);
    if (oldDet.value == 0.0)
    {
      if (!newDegenerate && (meshOrientation != 0.0) && ((newDet.value > 0.0) != (meshOrientation > 0.0)))
        return false;
      continue;
    }
    if (newDet.value == 0.0)
      return false;
    if (!oldDegenerate && newDegenerate)
      return false;
    // Both determinants are finite and non-zero (clear simplices or
    // roundoff-level slivers): preserve sign and collapse protection even
    // when the simplex is too thin to provide a reliable orientation.  The
    // old sliver sign is unreliable, so rely on the mesh orientation when
    // one is available, and otherwise still require the new sign to match
    // the old non-zero determinant.
    const Scalar referenceDet = (oldDegenerate && (meshOrientation != 0.0)) ? meshOrientation : oldDet.value;
    if ((newDet.value > 0.0) != (referenceDet > 0.0))
      return false;
    const Scalar oldLogMagnitude = ComputeLogDeterminantMagnitude(oldDet, dimension);
    const Scalar newLogMagnitude = ComputeLogDeterminantMagnitude(newDet, dimension);
    if (newLogMagnitude < oldLogMagnitude + std::log(1.0e-12))
      return false;
  }
  return found;
}

Scalar DistanceToSegment(const Point & point,
                         const FeatureSegment & segment,
                         Point & projected)
{
  const Point edge(segment.second - segment.first);
  const Scalar length = edge.norm();
  if (!(length > 0.0))
  {
    projected = segment.first;
    return (point - projected).norm();
  }
  const Point unitEdge(edge / length);
  Scalar parameter = (point - segment.first).dot(unitEdge) / length;
  parameter = std::max(0.0, std::min(1.0, parameter));
  projected = Point(segment.first + edge * parameter);
  return (point - projected).norm();
}

Mesh SnapMeshVertices(const Mesh & mesh,
                      const Collection<Point> & featurePoints,
                      const Collection<FeatureSegment> & featureSegments,
                      const ConstraintSystem & system,
                      const Interval & boundingBox,
                      const Scalar snapTolerance)
{
  if (mesh.getVerticesNumber() == 0)
    return mesh;
  Sample vertices(mesh.getVertices());
  const IndicesCollection simplices(mesh.getSimplices());
  const UnsignedInteger dimension = mesh.getDimension();
  const UnsignedInteger numVertices = vertices.getSize();
  const Scalar insideTolerance = 10.0 * system.residualTolerance;
  const Scalar coordinateScale = 1.0 + boundingBox.getLowerBound().norm() + boundingBox.getUpperBound().norm();
  const Scalar tieTolerance = 1.0e-12 * coordinateScale;
  const Point lowerBound(boundingBox.getLowerBound());
  const Point upperBound(boundingBox.getUpperBound());
  Point boxRoundingMargins(dimension, 0.0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    boxRoundingMargins[i] = 32.0 * SpecFunc::ScalarEpsilon * (1.0 + std::abs(lowerBound[i]) + std::abs(upperBound[i]));
  const Scalar meshOrientation = ComputeMeshOrientation(vertices, simplices, dimension);
  Indices assigned(numVertices, 0);

  Collection<PointSnapCandidate> candidates(0);
  for (UnsignedInteger p = 0; p < featurePoints.getSize(); ++p)
  {
    Scalar nearestDistance = std::numeric_limits<Scalar>::infinity();
    for (UnsignedInteger v = 0; v < numVertices; ++v)
      nearestDistance = std::min(nearestDistance, (vertices[v] - featurePoints[p]).norm());
    if (!(nearestDistance <= snapTolerance + tieTolerance))
      continue;
    UnsignedInteger bestVertex = numVertices;
    for (UnsignedInteger v = 0; v < numVertices; ++v)
    {
      const Scalar distance = (vertices[v] - featurePoints[p]).norm();
      if ((distance <= nearestDistance + tieTolerance) && (distance <= snapTolerance + tieTolerance))
      {
        bestVertex = v;
        break;
      }
    }
    if (bestVertex < numVertices)
    {
      PointSnapCandidate candidate;
      candidate.distance = nearestDistance;
      candidate.pointIndex = p;
      candidate.vertexIndex = bestVertex;
      candidates.add(candidate);
    }
  }
  // Process feature points in distance order with explicit tie-breaking so that
  // symmetric configurations choose the same vertex independently of the
  // standard library sort implementation and of libm rounding differences.
  Collection<UnsignedInteger> pending(candidates.getSize());
  for (UnsignedInteger i = 0; i < candidates.getSize(); ++i)
    pending[i] = i;
  while (pending.getSize())
  {
    Scalar minimumDistance = std::numeric_limits<Scalar>::infinity();
    for (UnsignedInteger i = 0; i < pending.getSize(); ++i)
      minimumDistance = std::min(minimumDistance, candidates[pending[i]].distance);
    UnsignedInteger bestPosition = 0;
    for (UnsignedInteger i = 1; i < pending.getSize(); ++i)
    {
      const PointSnapCandidate & current = candidates[pending[i]];
      const PointSnapCandidate & best = candidates[pending[bestPosition]];
      if (current.distance > minimumDistance + tieTolerance)
        continue;
      if ((best.distance > minimumDistance + tieTolerance)
          || (current.pointIndex < best.pointIndex)
          || ((current.pointIndex == best.pointIndex) && (current.vertexIndex < best.vertexIndex)))
        bestPosition = i;
    }
    const PointSnapCandidate candidate = candidates[pending[bestPosition]];
    for (UnsignedInteger i = bestPosition + 1; i < pending.getSize(); ++i)
      pending[i - 1] = pending[i];
    pending.resize(pending.getSize() - 1);
    if (assigned[candidate.vertexIndex])
      continue;
    const Point & point = featurePoints[candidate.pointIndex];
    if (!InBoundingBox(point, boundingBox, boxRoundingMargins))
      continue;
    if (!IsPointInside(system, point, insideTolerance))
      continue;
    if (!CanMoveVertex(vertices, simplices, dimension, candidate.vertexIndex, point, meshOrientation))
      continue;
    vertices[candidate.vertexIndex] = point;
    assigned[candidate.vertexIndex] = 1;
  }

  for (UnsignedInteger v = 0; v < numVertices; ++v)
  {
    if (assigned[v] || !featureSegments.getSize())
      continue;
    Scalar nearestDistance = std::numeric_limits<Scalar>::infinity();
    Collection<Scalar> distances(featureSegments.getSize());
    for (UnsignedInteger s = 0; s < featureSegments.getSize(); ++s)
    {
      Point projected;
      distances[s] = DistanceToSegment(vertices[v], featureSegments[s], projected);
      nearestDistance = std::min(nearestDistance, distances[s]);
    }
    if (!(nearestDistance <= snapTolerance + tieTolerance))
      continue;
    UnsignedInteger bestSegment = featureSegments.getSize();
    for (UnsignedInteger s = 0; s < featureSegments.getSize(); ++s)
      if ((distances[s] <= nearestDistance + tieTolerance) && (distances[s] <= snapTolerance + tieTolerance))
      {
        bestSegment = s;
        break;
      }
    if (bestSegment == featureSegments.getSize())
      continue;
    Point bestProjected;
    DistanceToSegment(vertices[v], featureSegments[bestSegment], bestProjected);
    Point candidate(bestProjected);
    const FeatureSegment & segment = featureSegments[bestSegment];
    if (!ProjectOntoPair(system, segment.firstConstraint, segment.secondConstraint, candidate, boundingBox))
      continue;
    if (!InBoundingBox(candidate, boundingBox, boxRoundingMargins))
      continue;
    if (!IsPointInside(system, candidate, insideTolerance))
      continue;
    if ((candidate - vertices[v]).norm() > 2.0 * snapTolerance)
      continue;
    if (!CanMoveVertex(vertices, simplices, dimension, v, candidate, meshOrientation))
      continue;
    vertices[v] = candidate;
    assigned[v] = 1;
  }
  return Mesh(vertices, simplices, false);
}

LevelSetMesher CreateDelegateMesher(const Indices & discretization,
                                    const OptimizationAlgorithm & solver,
                                    const Bool useQEF)
{
  LevelSetMesher delegate(discretization, solver);
  delegate.setUseQEF(useQEF);
  return delegate;
}

} // anonymous namespace

/* Default constructor */
LevelSetIntersectionMesher::LevelSetIntersectionMesher()
  : PersistentObject()
  , discretization_(0)
  , solver_(AbdoRackwitz())
  , useQEF_(ResourceMap::GetAsBool("LevelSetIntersectionMesher-UseQEF"))
  , useFeatureGraph_(ResourceMap::GetAsBool("LevelSetIntersectionMesher-UseFeatureGraph"))
{
  // Nothing to do
}

/* Parameter constructor */
LevelSetIntersectionMesher::LevelSetIntersectionMesher(const Indices & discretization,
                                                       const OptimizationAlgorithm & solver)
  : PersistentObject()
  , discretization_(discretization)
  , solver_(solver)
  , useQEF_(ResourceMap::GetAsBool("LevelSetIntersectionMesher-UseQEF"))
  , useFeatureGraph_(ResourceMap::GetAsBool("LevelSetIntersectionMesher-UseFeatureGraph"))
{
  for (UnsignedInteger i = 0; i < discretization.getSize(); ++i)
    if (!(discretization[i] > 0))
      throw InvalidArgumentException(HERE) << "Error: expected a positive discretization, got " << discretization;
}

/* Virtual constructor */
LevelSetIntersectionMesher * LevelSetIntersectionMesher::clone() const
{
  return new LevelSetIntersectionMesher(*this);
}

/* String converter */
String LevelSetIntersectionMesher::__repr__() const
{
  OSS oss(true);
  oss << "class=" << LevelSetIntersectionMesher::GetClassName()
      << " discretization=" << discretization_
      << " useQEF=" << (useQEF_ ? "true" : "false")
      << " useFeatureGraph=" << (useFeatureGraph_ ? "true" : "false");
  return oss;
}

/* String converter */
String LevelSetIntersectionMesher::__str__(const String & ) const
{
  return __repr__();
}

/* Discretization accessors */
void LevelSetIntersectionMesher::setDiscretization(const Indices & discretization)
{
  for (UnsignedInteger i = 0; i < discretization.getSize(); ++i)
    if (!(discretization[i] > 0))
      throw InvalidArgumentException(HERE) << "Error: expected positive values for the discretization, here discretization[" << i << "]=" << discretization[i];
  discretization_ = discretization;
}

Indices LevelSetIntersectionMesher::getDiscretization() const
{
  return discretization_;
}

/* Optimization solver accessor */
void LevelSetIntersectionMesher::setOptimizationAlgorithm(const OptimizationAlgorithm & solver)
{
  solver_ = solver;
}

OptimizationAlgorithm LevelSetIntersectionMesher::getOptimizationAlgorithm() const
{
  return solver_;
}

/* QEF sharp-edge recovery accessor */
void LevelSetIntersectionMesher::setUseQEF(const Bool useQEF)
{
  useQEF_ = useQEF;
}

Bool LevelSetIntersectionMesher::getUseQEF() const
{
  return useQEF_;
}

/* Feature graph accessor */
void LevelSetIntersectionMesher::setUseFeatureGraph(const Bool useFeatureGraph)
{
  useFeatureGraph_ = useFeatureGraph;
}

Bool LevelSetIntersectionMesher::getUseFeatureGraph() const
{
  return useFeatureGraph_;
}

/* Build the mesh of the intersection of a collection of level sets */
Mesh LevelSetIntersectionMesher::build(const Collection<LevelSet> & collection,
                                       const Bool project) const
{
  const UnsignedInteger size = collection.getSize();
  if (!size)
    throw InvalidArgumentException(HERE) << "Error: expected a non-empty collection of level sets";
  const UnsignedInteger dimension = collection[0].getDimension();
  if (discretization_.getSize() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the mesh factory is for levelSets of dimension=" << discretization_.getSize() << ", here dimension=" << dimension;
  if (size == 1)
    return CreateDelegateMesher(discretization_, solver_, useQEF_).build(collection[0], project);
  Point lower(collection[0].getLowerBound());
  Point upper(collection[0].getUpperBound());
  for (UnsignedInteger i = 1; i < size; ++i)
  {
    if (collection[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "Error: expected level sets of dimension=" << dimension << ", here dimension=" << collection[i].getDimension();
    const Point lowI(collection[i].getLowerBound());
    const Point uppI(collection[i].getUpperBound());
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      lower[k] = std::max(lower[k], lowI[k]);
      upper[k] = std::min(upper[k], uppI[k]);
    }
  }
  for (UnsignedInteger k = 0; k < dimension; ++k)
    if (!(lower[k] <= upper[k]))
      return Mesh(Sample(0, dimension));
  return build(collection, Interval(lower, upper), project);
}

Mesh LevelSetIntersectionMesher::build(const Collection<LevelSet> & collection,
                                       const Interval & boundingBox,
                                       const Bool project) const
{
  const UnsignedInteger size = collection.getSize();
  if (!size)
    throw InvalidArgumentException(HERE) << "Error: expected a non-empty collection of level sets";
  const UnsignedInteger dimension = collection[0].getDimension();
  if (discretization_.getSize() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the mesh factory is for levelSets of dimension=" << discretization_.getSize() << ", here dimension=" << dimension;
  if (boundingBox.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the bounding box is of dimension=" << boundingBox.getDimension() << ", expected dimension=" << dimension;
  for (UnsignedInteger i = 0; i < size; ++i)
    if (collection[i].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "Error: expected level sets of dimension=" << dimension << ", here dimension=" << collection[i].getDimension();
  if (size == 1)
    return CreateDelegateMesher(discretization_, solver_, useQEF_).build(collection[0], boundingBox, project);
  const Mesh boundingMesh(IntervalMesher(discretization_).build(boundingBox));
  const Sample boundingVertices(boundingMesh.getVertices());
  const UnsignedInteger numVertices = boundingVertices.getSize();
  Sample values(numVertices, size);
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    const Sample valuesK(collection[k].getFunction()(boundingVertices));
    for (UnsignedInteger i = 0; i < numVertices; ++i)
      values(i, k) = valuesK(i, 0);
  }
  return build(collection, Field(boundingMesh, values), project);
}

Mesh LevelSetIntersectionMesher::build(const Collection<LevelSet> & collection,
                                       const Field & field,
                                       const Bool project) const
{
  const UnsignedInteger constraintNumber = collection.getSize();
  if (!constraintNumber)
    throw InvalidArgumentException(HERE) << "Error: expected a non-empty collection of level sets";
  const UnsignedInteger dimension = collection[0].getDimension();
  if (discretization_.getSize() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the mesh factory is for levelSets of dimension=" << discretization_.getSize() << ", here dimension=" << dimension;
  if (field.getMesh().getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the field is of mesh dimension=" << field.getMesh().getDimension() << ", expected input dimension=" << dimension;
  for (UnsignedInteger k = 0; k < constraintNumber; ++k)
    if (collection[k].getDimension() != dimension)
      throw InvalidArgumentException(HERE) << "Error: expected level sets of dimension=" << dimension << ", here dimension=" << collection[k].getDimension();
  if (constraintNumber == 1)
    return CreateDelegateMesher(discretization_, solver_, useQEF_).build(collection[0], field, project);
  const LevelSetMesher delegate(CreateDelegateMesher(discretization_, solver_, useQEF_));
  Mesh result(delegate.build(collection, field, project));
  if (!project || !useFeatureGraph_ || ((dimension != 2) && (dimension != 3)) || (result.getVerticesNumber() == 0))
    return result;
  const Mesh backgroundMesh(field.getMesh());
  if ((backgroundMesh.getVerticesNumber() == 0) || (backgroundMesh.getSimplicesNumber() == 0))
    return result;
  const ConstraintSystem system(BuildConstraintSystem(collection));
  Sample backgroundValues;
  if (field.getDimension() == constraintNumber)
    backgroundValues = field.getValues();
  else
  {
    const Sample backgroundVertices(backgroundMesh.getVertices());
    backgroundValues = Sample(backgroundVertices.getSize(), constraintNumber);
    for (UnsignedInteger k = 0; k < constraintNumber; ++k)
    {
      const Sample valuesK(system.functions[k](backgroundVertices));
      for (UnsignedInteger i = 0; i < backgroundVertices.getSize(); ++i)
        backgroundValues(i, k) = valuesK(i, 0);
    }
  }
  const Sample residuals(ComputeResiduals(system, backgroundValues));
  const Interval boundingBox(backgroundMesh.getLowerBound(), backgroundMesh.getUpperBound());
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (!(boundingBox.getLowerBound()[i] <= boundingBox.getUpperBound()[i]))
      return result;
  const Scalar edgeScale = ComputeEdgeScale(backgroundMesh);
  const Scalar diagonal = (boundingBox.getUpperBound() - boundingBox.getLowerBound()).norm();
  const Scalar characteristicLength = (diagonal > 0.0) ? diagonal : edgeScale;
  if (!(characteristicLength > 0.0))
    return result;
  const Scalar snapFactor = ResourceMap::GetAsScalar("LevelSetIntersectionMesher-FeatureSnapFactor");
  if (!(snapFactor > 0.0))
    return result;
  const Scalar snapTolerance = snapFactor * ((edgeScale > 0.0) ? edgeScale : characteristicLength);
  const Scalar dedupTolerance = 1.0e-7 * characteristicLength;
  const Collection<Indices> activeConstraints(ComputeSimplexActiveConstraints(backgroundMesh, residuals));
  Collection<Point> featurePoints(0);
  Collection<FeatureSegment> featureSegments(0);
  if (dimension == 2)
    featurePoints = ExtractFeaturePoints2D(system, backgroundMesh, activeConstraints, boundingBox, dedupTolerance);
  else
  {
    featurePoints = ExtractFeaturePoints3D(system, backgroundMesh, activeConstraints, boundingBox, dedupTolerance);
    featureSegments = ExtractFeatureSegments3D(system, backgroundMesh, residuals, activeConstraints, boundingBox, dedupTolerance);
  }
  if (!featurePoints.getSize() && !featureSegments.getSize())
    return result;
  return SnapMeshVertices(result, featurePoints, featureSegments, system, boundingBox, snapTolerance);
}

/* Method save() stores the object through the StorageManager */
void LevelSetIntersectionMesher::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("discretization_", discretization_);
  adv.saveAttribute("solver_", solver_);
  adv.saveAttribute("useQEF_", useQEF_);
  adv.saveAttribute("useFeatureGraph_", useFeatureGraph_);
}

/* Method load() reloads the object from the StorageManager */
void LevelSetIntersectionMesher::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute("discretization_", discretization_);
  adv.loadAttribute("solver_", solver_);
  adv.loadAttribute("useQEF_", useQEF_);
  adv.loadAttribute("useFeatureGraph_", useFeatureGraph_);
}

END_NAMESPACE_OPENTURNS
