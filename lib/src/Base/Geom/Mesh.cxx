//                                               -*- C++ -*-
/**
 *  @brief Mesh is defined as a collection of n-D vertices and simplices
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
#include <fstream>
#include <algorithm>
#include <array>
#include <deque>
#include <set>
#include <vector>

#include "openturns/Mesh.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Log.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Graph.hxx"
#include "openturns/Cloud.hxx"
#include "openturns/Curve.hxx"
#include "openturns/Polygon.hxx"
#include "openturns/PolygonArray.hxx"
#include "openturns/Collection.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/KDTree.hxx"
#include "openturns/PlatformInfo.hxx"
#include "ConvexIntersection.hxx"


BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Mesh)

static const Factory<Mesh> Factory_Mesh;

/* Default constructor */
Mesh::Mesh(const UnsignedInteger dimension)
  : PersistentObject()
  , dimension_(dimension)
  , vertices_(1, dimension) // At least one point
{
  // Nothing to do
  if (vertices_.getDescription().isBlank()) vertices_.setDescription(Description::BuildDefault(dimension, "t"));
}

/* Parameters constructor, simplified interface for 1D case */
Mesh::Mesh(const Sample & vertices)
  : PersistentObject()
  , dimension_(vertices.getDimension())
  , vertices_(0, vertices.getDimension())
{
  // Use the vertices accessor to initialize the kd-tree
  setVertices(vertices);
}

/* Parameters constructor, simplified interface for 1D case */
Mesh::Mesh(const Sample & vertices,
           const IndicesCollection & simplices,
           const Bool checkMeshValidity)
  : PersistentObject()
  , dimension_(vertices.getDimension())
  , vertices_(0, vertices.getDimension())
  , simplices_(simplices)
{
  // Use the vertices accessor to initialize the kd-tree
  setVertices(vertices);
  if (checkMeshValidity)
    checkValidity();
}

/* Clone method */
Mesh * Mesh::clone() const
{
  return new Mesh(*this);
}

/* Dimension accessor */
UnsignedInteger Mesh::getDimension() const
{
  return dimension_;
}

/* Intrinsic dimension accessor */
UnsignedInteger Mesh::getIntrinsicDimension() const
{
  if (!getSimplicesNumber())
    return 0;
  // Convention: the simplices of a mesh of intrinsic dimension d embedded
  // in an ambient space of dimension D are stored with d+1 distinct leading
  // vertex indices followed by trailing entries all equal to one of the
  // leading vertex indices, so that the number of vertex indices per simplex
  // is D+1. The intrinsic dimension is thus the position of the first
  // repeated vertex index minus 1. A full dimension mesh has D+1 pairwise
  // distinct vertex indices, in which case the intrinsic dimension is the
  // number of vertex indices per simplex minus 1. Every simplex must share
  // the same padding: a padded triangle followed by a padded segment would
  // otherwise silently reuse the first simplex dimension for the whole mesh.
  const UnsignedInteger verticesPerSimplex = simplices_.getStride();
  if (verticesPerSimplex <= 1) return 0;
  const UnsignedInteger simplicesNumber = getSimplicesNumber();
  UnsignedInteger intrinsicDimension = verticesPerSimplex - 1;
  for (UnsignedInteger i = 0; i < simplicesNumber; ++i)
  {
    std::set< UnsignedInteger > indices;
    indices.insert(simplices_(i, 0));
    UnsignedInteger firstRepeat = verticesPerSimplex;
    for (UnsignedInteger j = 1; j < verticesPerSimplex; ++j)
    {
      const UnsignedInteger vertexIndex = simplices_(i, j);
      if (indices.find(vertexIndex) != indices.end())
      {
        firstRepeat = j;
        break;
      }
      indices.insert(vertexIndex);
    }
    if (i == 0)
      intrinsicDimension = firstRepeat - 1;
    else if (firstRepeat - 1 != intrinsicDimension)
      throw InvalidArgumentException(HERE) << "Error: simplex #" << i << " has intrinsic dimension " << (firstRepeat - 1) << " but simplex #0 has intrinsic dimension " << intrinsicDimension;
  }
  return intrinsicDimension;
}

/* Description of the vertices accessor */
void Mesh::setDescription(const Description & description)
{
  vertices_.setDescription(description);
}

Description Mesh::getDescription() const
{
  return vertices_.getDescription();
}

/* Vertices accessor */
Sample Mesh::getVertices() const
{
  return vertices_;
}

void Mesh::setVertices(const Sample & vertices)
{
  vertices_ = vertices;
  if (vertices_.getDescription().isBlank()) vertices_.setDescription(Description::BuildDefault(vertices_.getDimension(), "t"));
  hasBeenChecked_ = false;
  isConvex_ = false;
}

/* Vertex accessor */
Point Mesh::getVertex(const UnsignedInteger index) const
{
  if (!(index < getVerticesNumber())) throw InvalidArgumentException(HERE) << "Error: the vertex index=" << index << " must be less than the number of vertices=" << getVerticesNumber();
  return vertices_[index];
}

void Mesh::setVertex(const UnsignedInteger index,
                     const Point & vertex)
{
  vertices_[index] = vertex;
  hasBeenChecked_ = false;
}

/* Simplices accessor */
IndicesCollection Mesh::getSimplices() const
{
  return simplices_;
}

void Mesh::setSimplices(const IndicesCollection & simplices)
{
  if (!(simplices == simplices_))
  {
    simplices_ = simplices;
    hasBeenChecked_ = false;
    isConvex_ = false;
  }
}

/* Simplex accessor */
Indices Mesh::getSimplex(const UnsignedInteger index) const
{
  if (!(index < getSimplicesNumber())) throw InvalidArgumentException(HERE) << "Error: the simplex index=" << index << " must be less than the number of simplices=" << getSimplicesNumber();
  return Indices(simplices_.cbegin_at(index), simplices_.cend_at(index));
}

/* Check the mesh validity */
void Mesh::checkValidity() const
{
  if (hasBeenChecked_) return;

  // Check the vertices: no duplicate, no unused vertex
  // Check the simplices: no simplex with duplicate vertices, no simplex with unknown vertex, no simplex with a number of vertices different from dimension+1
  Indices arity(getVerticesNumber(), 0);
  for (UnsignedInteger i = 0; i < getSimplicesNumber(); ++ i)
  {
    Indices simplex(getSimplex(i));
    if (simplex.getSize() != getDimension() + 1)
      throw InvalidArgumentException(HERE) << "Error: mesh has dimension " << getDimension() << " but simplex #" << i << " has size " << simplex.getSize();

    if (*std::max_element(simplex.begin(), simplex.end()) >= getVerticesNumber())
      throw InvalidArgumentException(HERE) << "Error: mesh has " << getVerticesNumber() << " vertices but simplex #" << i << " = " << simplex << " refers to an unknown vertex";

    for (UnsignedInteger j = 0; j <= getDimension(); ++ j)
      ++ arity[simplex[j]];
  }

  // Check for unused vertex
  const UnsignedInteger unusedVertexIndex = arity.find(0);
  if (unusedVertexIndex < getVerticesNumber())
    throw InvalidArgumentException(HERE) << "Vertex #" << unusedVertexIndex << " is unconnected";

  // Check that no ball can be included into the intersection of two simplices
  // One it has been checked everything is ok
  hasBeenChecked_ = true;
}

Bool Mesh::isValid() const
{
  Bool result = true;
  try
  {
    checkValidity();
  }
  catch (const Exception &)
  {
    result = false;
  }
  return result;
}

/* Build the affine matrix associated to the simplex at the given index*/
void Mesh::buildSimplexMatrix(const UnsignedInteger index,
                              SquareMatrix & matrix) const
{
  if (!(index < getSimplicesNumber())) throw InvalidArgumentException(HERE) << "Error: the simplex index=" << index << " must be less than the number of simplices=" << getSimplicesNumber();
  if (matrix.getDimension() != dimension_ + 1)
    matrix = SquareMatrix(dimension_ + 1);
  // Loop over the vertices of the simplex
  for (UnsignedInteger j = 0; j <= dimension_; ++j)
  {
    const UnsignedInteger vertexJ = simplices_(index, j);
    for (UnsignedInteger i = 0; i < dimension_; ++i) matrix(i, j) = vertices_(vertexJ, i);
    matrix(dimension_, j) = 1.0;
  }
}

/* Check if the given point is in the given simplex and returns its barycentric coordinates */
Bool Mesh::checkPointInSimplexWithCoordinates(const Point & point,
    const UnsignedInteger index,
    Point & coordinates) const
{
  if (!(index < getSimplicesNumber())) return false;
  const Scalar epsilon = ResourceMap::GetAsScalar("Mesh-VertexEpsilon");
  if (dimension_ == 1)
  {
    const Scalar x = point[0];
    const Scalar x0 = vertices_(simplices_(index, 0), 0);
    const Scalar x1 = vertices_(simplices_(index, 1), 0);
    const Scalar xMin = std::min(x0, x1);
    const Scalar xMax = std::max(x0, x1);
    if ((x < xMin - epsilon) || (x > xMax + epsilon))
      return false;
    coordinates = Point(2);
    if (x0 == x1)
    {
      // x, x0 and x1 are amost at the same position, any value would work.
      coordinates = {1.0, 0.0};
    }
    else
    {
      const Scalar alpha = (x1 - x) / (x1 - x0);
      coordinates = {alpha, 1.0 - alpha};
    }
    return true;
  }
  else if (dimension_ == 2)
  {
    const Scalar x0 = vertices_(simplices_(index, 0), 0);
    const Scalar y0 = vertices_(simplices_(index, 0), 1);
    const Scalar x01 = vertices_(simplices_(index, 1), 0) - x0;
    const Scalar y01 = vertices_(simplices_(index, 1), 1) - y0;
    const Scalar x02 = vertices_(simplices_(index, 2), 0) - x0;
    const Scalar y02 = vertices_(simplices_(index, 2), 1) - y0;
    Scalar maxEdgeSq = x01 * x01 + y01 * y01;
    const Scalar edge02Sq = x02 * x02 + y02 * y02;
    if (edge02Sq > maxEdgeSq) maxEdgeSq = edge02Sq;
    const Scalar x12 = x02 - x01;
    const Scalar y12 = y02 - y01;
    const Scalar edge12Sq = x12 * x12 + y12 * y12;
    if (edge12Sq > maxEdgeSq) maxEdgeSq = edge12Sq;
    const Scalar det = (x02 * y01 - y02 * x01);
    if (std::abs(det) < epsilon * maxEdgeSq)
    {
      return false;
    }
    const Scalar x = point[0] - x0;
    const Scalar y = point[1] - y0;
    coordinates = Point(3);
    coordinates[1] = (x02 * y - y02 * x) / det;
    coordinates[2] = (x * y01 - y * x01) / det;
    coordinates[0] = 0.5 + (0.5 - coordinates[1] - coordinates[2]);
    return coordinates[0] >= -epsilon && coordinates[0] <= 1.0 + epsilon && coordinates[1] >= -epsilon && coordinates[1] <= 1.0 + epsilon && coordinates[2] >= -epsilon && coordinates[2] <= 1.0 + epsilon;
  }
  SquareMatrix matrix(dimension_ + 1);
  buildSimplexMatrix(index, matrix);
  Point v(point);
  v.add(1.0);
  coordinates = matrix.solveLinearSystemInPlace(v);
  for (UnsignedInteger i = 0; i <= dimension_; ++i) if ((coordinates[i] < -epsilon) || (coordinates[i] > 1.0 + epsilon)) return false;
  return true;
}

/* Get the number of vertices */
UnsignedInteger Mesh::getVerticesNumber() const
{
  return vertices_.getSize();
}

/* Get the number of simplices */
UnsignedInteger Mesh::getSimplicesNumber() const
{
  return simplices_.getSize();
}

Point Mesh::computeSimplicesVolume() const
{
  const UnsignedInteger nrSimplices = getSimplicesNumber();
  Point result(nrSimplices);
  // No simplex
  if (nrSimplices == 0) return result;
  // The mesh has the same dimension as the ambiant space
  const UnsignedInteger intrinsicDimension = getIntrinsicDimension();
  if (dimension_ == intrinsicDimension)
  {
    if (dimension_ == 1)
    {
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        const Scalar x0 = vertices_(simplices_(index, 0), 0);
        const Scalar x1 = vertices_(simplices_(index, 1), 0);
        result[index] = std::abs(x1 - x0);
      }
    } // dimension_ == 1
    else if (dimension_ == 2)
    {
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        const Scalar x0 = vertices_(simplices_(index, 0), 0);
        const Scalar y0 = vertices_(simplices_(index, 0), 1);
        const Scalar x01 = vertices_(simplices_(index, 1), 0) - x0;
        const Scalar y01 = vertices_(simplices_(index, 1), 1) - y0;
        const Scalar x02 = vertices_(simplices_(index, 2), 0) - x0;
        const Scalar y02 = vertices_(simplices_(index, 2), 1) - y0;
        result[index] = 0.5 * std::abs(x02 * y01 - x01 * y02);
      }
    } // dimension_ = 2
    else if (dimension_ == 3)
    {
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        const Scalar x0 = vertices_(simplices_(index, 0), 0);
        const Scalar y0 = vertices_(simplices_(index, 0), 1);
        const Scalar z0 = vertices_(simplices_(index, 0), 2);
        const Scalar x01 = vertices_(simplices_(index, 1), 0) - x0;
        const Scalar y01 = vertices_(simplices_(index, 1), 1) - y0;
        const Scalar z01 = vertices_(simplices_(index, 1), 2) - z0;
        const Scalar x02 = vertices_(simplices_(index, 2), 0) - x0;
        const Scalar y02 = vertices_(simplices_(index, 2), 1) - y0;
        const Scalar z02 = vertices_(simplices_(index, 2), 2) - z0;
        const Scalar x03 = vertices_(simplices_(index, 3), 0) - x0;
        const Scalar y03 = vertices_(simplices_(index, 3), 1) - y0;
        const Scalar z03 = vertices_(simplices_(index, 3), 2) - z0;
        result[index] = std::abs(x01 * (y02 * z03 - z02 * y03) + y01 * (z02 * x03 - x02 * z03) + z01 * (x02 * y03 - y02 * x03)) / 6.0;
      }
    } // dimension_ == 3
    else
    {
      // General case
      SquareMatrix matrix(dimension_ + 1);
      Scalar sign = 0.0;
      const Scalar logGamma = SpecFunc::LogGamma(dimension_ + 1);
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        buildSimplexMatrix(index, matrix);
        result[index] = exp(matrix.computeLogAbsoluteDeterminantInPlace(sign) - logGamma);
      }
    } // dimension_ > 3
  } // dimension_ == getIntrinsicDimension()
  // The mesh is of codimension 1
  else if (dimension_ == intrinsicDimension + 1)
  {
    if (intrinsicDimension == 1)
    {
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
        result[index] = (vertices_[simplices_(index, 0)] - vertices_[simplices_(index, 1)]).norm();
    } // intrinsicDimension == 1
    else if (intrinsicDimension == 2)
    {
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        Scalar a = (vertices_[simplices_(index, 0)] - vertices_[simplices_(index, 1)]).norm();
        Scalar b = (vertices_[simplices_(index, 1)] - vertices_[simplices_(index, 2)]).norm();
        Scalar c = (vertices_[simplices_(index, 2)] - vertices_[simplices_(index, 0)]).norm();
        // Sort a, b, c in decreasing order
        if (a < b)
          std::swap(a, b);
        if (a < c)
          std::swap(a, c);
        if (b < c)
          std::swap(b, c);
        // Here we use a stable formula
        result[index] = 0.25 * std::sqrt((a + (b + c)) * (c - (a - b)) * (c + (a - b)) * (a + (b - c)));
      } // index
    } // intrinsicDimension == 2
    else
    {
      Sample workingVertices(dimension_ + 1, dimension_);
      IndicesCollection simplex(1, dimension_ + 1);
      SquareMatrix M(dimension_);
      SquareMatrix eigenVectors;
      // For each simplex in the mesh
      for (UnsignedInteger index = 0; index < nrSimplices; ++index)
      {
        // We know (https://urresearch.rochester.edu/fileDownloadForInstitutionalItem.action?itemId=13451&itemFileId=31154)
        // that the hyperplane goes through the center of the vertices
        // (ie the mean) and has the eigenvector associated with the
        // smallest eigenvalue of M'M (a semi-definite symmetric real
        // matrix, so its eigenvalues are all nonnegative)
        Point sum(dimension_, 0.0);
        for (UnsignedInteger i = 0; i < dimension_; ++i)
        {
          sum += vertices_[simplices_(index, i)];
          workingVertices[i] = vertices_[simplices_(index, i)];
        }
        // Here we cannot use computeMean as the last vertex has to
        // be dropped from the computation
        workingVertices -= sum / dimension_;
        // Compute a vector normal to the hyperplane containing
        // the current degenerated simplex
        for (UnsignedInteger i = 0; i < dimension_; ++i)
          for (UnsignedInteger j = 0; j < dimension_; ++j)
            M(j, i) = workingVertices(i, j);
        CovarianceMatrix MtM(M.computeGram(false));
        // We know that the eigenvalues are sorted into ascending
        // order so the eigenvector we are looking for is the first one.
        // No need to store the eigenvalues.
        (void) MtM.computeEVInPlace(eigenVectors);
        const Point normal(eigenVectors.getImplementation()->begin(), eigenVectors.getImplementation()->begin() + dimension_);
        // Add the new point defining a full dimension simplex which
        // volume is the surface of the lower dimensional simplex
        for (UnsignedInteger i = 0; i < dimension_; ++i)
        {
          workingVertices(dimension_, i) = workingVertices(dimension_ - 1, i) + normal[i];
          simplex(0, i) = i;
        }
        simplex(0, dimension_) = dimension_;
        result[index] = dimension_ * Mesh(workingVertices, simplex).computeSimplicesVolume()[0];
      } // index
    } // intrinsicDimension > 3
  } // dimension_ == intrinsicDimension + 1
  // Other codimensions: compute the intrinsic volume of each simplex as
  // sqrt(det(G)) / d! where G is the Gram matrix of the d edge vectors of
  // the simplex, eg a surface when d=2 and D=3, a length when d=1 and
  // D=2 or 3, etc. The expected intrinsic dimension is small (1-3), so the
  // direct factorial form is used.
  else
  {
    if (intrinsicDimension == 0)
      return result;
    const Scalar factorial = SpecFunc::Factorial(intrinsicDimension);
    SquareMatrix gram(intrinsicDimension);
    for (UnsignedInteger index = 0; index < nrSimplices; ++index)
    {
      const Point origin(vertices_[simplices_(index, 0)]);
      for (UnsignedInteger j = 0; j < intrinsicDimension; ++j)
      {
        const Point edgeJ(vertices_[simplices_(index, j + 1)] - origin);
        for (UnsignedInteger k = j; k < intrinsicDimension; ++k)
        {
          const Scalar value = edgeJ.dot(vertices_[simplices_(index, k + 1)] - origin);
          gram(j, k) = value;
          gram(k, j) = value;
        }
      }
      const Scalar determinant = gram.computeDeterminant();
      result[index] = (determinant > 0.0) ? std::sqrt(determinant) / factorial : 0.0;
    } // index
  }
  return result;
}

/* Compute P1 gram matrix */
CovarianceMatrix Mesh::computeP1Gram() const
{
  // If no simplex, the P1 gram matrix is null
  if (simplices_.getSize() == 0) return CovarianceMatrix(0);
  const UnsignedInteger simplexSize = getIntrinsicDimension() + 1;
  SquareMatrix elementaryGram(simplexSize, Point(simplexSize * simplexSize, 1.0 / (simplexSize * (simplexSize + 1.0))));
  for (UnsignedInteger i = 0; i < simplexSize; ++i) elementaryGram(i, i) *= 2.0;
  const UnsignedInteger verticesSize = vertices_.getSize();
  const UnsignedInteger simplicesSize = simplices_.getSize();
  const Point simplexVolume(computeSimplicesVolume());
  SquareMatrix gram(verticesSize);
  for (UnsignedInteger i = 0; i < simplicesSize; ++i)
  {
    const Scalar delta = simplexVolume[i];
    for (UnsignedInteger j = 0; j < simplexSize; ++j)
    {
      const UnsignedInteger newJ = simplices_(i, j);
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        const UnsignedInteger newK = simplices_(i, k);
        gram(newJ, newK) += delta * elementaryGram(j, k);
      } // Loop over second vertex
    } // Loop over first vertex
  } // Loop over simplices
  return CovarianceMatrix(gram.getImplementation());
}

/* Get the numerical volume of the domain */
Scalar Mesh::getVolume() const
{
  const Point volumes(computeSimplicesVolume());
  return volumes.norm1();
}

/* Check if the domain is empty, i.e if its numerical volume is zero */
Bool Mesh::isEmpty() const
{
  return isNumericallyEmpty();
}

Bool Mesh::isNumericallyEmpty() const
{
  return getVolume() <= ResourceMap::GetAsScalar("Domain-SmallVolume");
}

/* Tells if the mesh is regular */
Bool Mesh::isRegular() const
{
  // For now, only 1D regular meshes are considered
  if (getDimension() != 1) return false;
  const UnsignedInteger size = getSimplicesNumber();
  if (size <= 1) return true;
  Bool regular = true;
  const Scalar epsilon = ResourceMap::GetAsScalar("Mesh-VertexEpsilon");
  const Scalar step = vertices_(simplices_(0, 1), 0) - vertices_(simplices_(0, 0), 0);
  const Scalar absStep = std::abs(step);
  for (UnsignedInteger i = 1; (i < size) && regular; ++ i)
  {
    const Scalar delta = vertices_(simplices_(i, 1), 0) - vertices_(simplices_(i, 0), 0);
    regular = (std::abs(delta - step) <= absStep * epsilon);
  }
  return regular;
}

/* Lower bound of the bounding box */
Point Mesh::getLowerBound() const
{
  return vertices_.getMin();
}

/* Upper bound of the bounding box */
Point Mesh::getUpperBound() const
{
  return vertices_.getMax();
}

/* Orientation management */
void Mesh::fixOrientation()
{
  SquareMatrix matrix(dimension_ + 1);
  const UnsignedInteger size = getSimplicesNumber();
  for (UnsignedInteger i = 0; i < size; ++i)
    fixOrientation(i, matrix);
}

void Mesh::fixOrientation(const UnsignedInteger & index,
                          SquareMatrix & matrix)
{
  if (getDimension() == 1)
  {
    IndicesCollection::iterator cit = simplices_.begin_at(index);
    if (vertices_(*(cit + 1), 0) < vertices_(*cit, 0)) std::swap(*cit, *(cit + 1));
    return;
  }
  if (getDimension() == 2)
  {
    IndicesCollection::iterator cit = simplices_.begin_at(index);
    const Scalar v1x = vertices_(*cit, 0);
    const Scalar v1y = vertices_(*cit, 1);
    const Scalar v2x = vertices_(*(cit + 1), 0);
    const Scalar v2y = vertices_(*(cit + 1), 1);
    const Scalar v3x = vertices_(*(cit + 2), 0);
    const Scalar v3y = vertices_(*(cit + 2), 1);
    if ((v3x - v2x) * (v1y - v2y) < (v1x - v2x) * (v3y - v2y)) std::swap(*cit, *(cit + 1));
    return;
  }
  if (getDimension() == 3)
  {
    IndicesCollection::iterator cit = simplices_.begin_at(index);
    const Scalar v1x = vertices_(*cit, 0);
    const Scalar v1y = vertices_(*cit, 1);
    const Scalar v1z = vertices_(*cit, 2);
    const Scalar v2x = vertices_(*(cit + 1), 0);
    const Scalar v2y = vertices_(*(cit + 1), 1);
    const Scalar v2z = vertices_(*(cit + 1), 2);
    const Scalar v3x = vertices_(*(cit + 2), 0);
    const Scalar v3y = vertices_(*(cit + 2), 1);
    const Scalar v3z = vertices_(*(cit + 2), 2);
    const Scalar v4x = vertices_(*(cit + 3), 0);
    const Scalar v4y = vertices_(*(cit + 3), 1);
    const Scalar v4z = vertices_(*(cit + 3), 2);
    if ((v1x - v4x) * ((v2y - v4y) * (v3z - v4z) - (v3y - v4y) * (v2z - v4z)) + (v3x - v4x) * ((v1y - v4y) * (v2z - v4z) - (v2y - v4y) * (v1z - v4z)) < (v2x - v4x) * ((v1y - v4y) * (v3z - v4z) - (v3y - v4y) * (v1z - v4z)) ) std::swap(*cit, *(cit + 1));
    return;
  }
  buildSimplexMatrix(index, matrix);
  Scalar sign = 0.0;
  (void) matrix.computeLogAbsoluteDeterminantInPlace(sign);
  // In odd dimension the positive orientation is for a negative determinant of
  // the simplex matrix
  if ((sign > 0.0) == (dimension_ % 2 == 1)) return;
  IndicesCollection::iterator cit = simplices_.begin_at(index);
  std::swap(*cit, *(cit + 1));
}

/* Compute weights such that an integral of a function over the mesh
 * is a weighted sum of its values at the vertices
 */
Point Mesh::computeWeights() const
{
  // Compute the weights of the vertices by distributing the volume of each simplex among its vertices
  checkValidity();
  const UnsignedInteger numVertices = getVerticesNumber();
  const UnsignedInteger numSimplices = getSimplicesNumber();
  Point weights(numVertices, 0.0);
  const UnsignedInteger verticesPerSimplex = getIntrinsicDimension() + 1;
  Point simplexVolume(computeSimplicesVolume());
  for (UnsignedInteger simplex = 0; simplex < numSimplices; ++simplex)
  {
    const Scalar weight = simplexVolume[simplex];
    for (UnsignedInteger j = 0; j < verticesPerSimplex; ++j)
    {
      weights[simplices_(simplex, j)] += weight;
    }
  }
  // Normalize the weights: each simplex has intrinsicDimension+1 distinct
  // vertices, so each vertex get 1/(intrinsicDimension+1) of the volume of
  // the simplices it belongs to
  weights /= (verticesPerSimplex);
  return weights;
}

/* Comparison operator */
Bool Mesh::operator == (const Mesh & other) const
{
  if (this == &other) return true;
  return (vertices_ == other.vertices_) && (simplices_ == other.simplices_);
}

Bool Mesh::operator != (const Mesh & other) const
{
  return !operator==(other);
}

/* String converter */
String Mesh::__repr__() const
{
  return OSS(true) << "class=" << GetClassName()
         << " name=" << getName()
         << " dimension=" << getDimension()
         << " vertices=" << vertices_.__repr__()
         << " simplices=" << simplices_.__repr__();
}

String Mesh::__str__(const String & ) const
{
  return OSS() << getClassName() << "(dimension=" << getDimension()
         << ", vertices=" << vertices_.getSize()
         << ", simplices=" << simplices_.getSize() << ")";
}

/* Drawing method */
Graph Mesh::draw() const
{
  if (!(dimension_ <= 3)) throw InvalidArgumentException(HERE) << "Error: cannot draw a mesh of dimension > 3, here dimension=" << dimension_;
  if (dimension_ == 1) return draw1D();
  if (dimension_ == 2) return draw2D();
  if (dimension_ == 3) return draw3D();
  return Graph();
}

Graph Mesh::draw1D() const
{
  checkValidity();
  if (dimension_ != 1) throw InvalidArgumentException(HERE) << "Error: cannot draw a mesh of dimension different from 1 with the draw1D() method, here dimension=" << dimension_;
  const UnsignedInteger verticesSize = getVerticesNumber();
  const UnsignedInteger simplicesSize = getSimplicesNumber();
  if (!(verticesSize > 0)) throw InvalidArgumentException(HERE) << "Error: cannot draw a mesh with no vertex.";
  Graph graph(String(OSS() << "Mesh " << getName()), "", getDescription()[0]);
  graph.setLegendPosition("topright");
  // The vertices
  Cloud vertices(vertices_, Sample(verticesSize, Point(1, 0.0)));
  vertices.setColor("red");
  vertices.setLegend(String(OSS() << verticesSize << " node" << (verticesSize > 1 ? "s" : "")));
  // The simplices
  for (UnsignedInteger i = 0; i < simplicesSize; ++i)
  {
    Sample data(2, 2);
    data(0, 0) = vertices_(simplices_(i, 0), 0);
    data(1, 0) = vertices_(simplices_(i, 1), 0);
    Curve simplex(data);
    simplex.setColor("blue");
    if (i == 0) simplex.setLegend(String(OSS() << simplicesSize << " element" << (simplicesSize > 1 ? "s" : "")));
    graph.add(simplex);
  }
  graph.add(vertices);
  return graph;
}

Graph Mesh::draw2D() const
{
  checkValidity();
  const UnsignedInteger verticesSize = getVerticesNumber();
  const UnsignedInteger simplicesSize = getSimplicesNumber();
  if (!(verticesSize > 0)) throw InvalidArgumentException(HERE) << "Error: cannot draw a mesh with no vertex.";
  Graph graph(String(OSS() << "Mesh " << getName()), getDescription()[0], getDescription()[1]);
  graph.setLegendPosition("topright");
  // The vertices
  Cloud vertices(vertices_);
  vertices.setColor("red");
  if (vertices_.getSize() > ResourceMap::GetAsUnsignedInteger("Mesh-LargeSize")) vertices.setPointStyle("dot");
  vertices.setLegend(String(OSS() << verticesSize << " node" << (verticesSize > 1 ? "s" : "")));
  // The simplices
  for (UnsignedInteger i = 0; i < simplicesSize; ++i)
  {
    Sample data(4, 2);
    data[0] = vertices_[simplices_(i, 0)];
    data[1] = vertices_[simplices_(i, 1)];
    data[2] = vertices_[simplices_(i, 2)];
    data[3] = vertices_[simplices_(i, 0)];
    Curve simplex(data);
    simplex.setColor("blue");
    if (i == 0) simplex.setLegend(String(OSS() << simplicesSize << " element" << (simplicesSize > 1 ? "s" : "")));
    graph.add(simplex);
  }
  graph.add(vertices);
  return graph;
}

/* Create a rotation matrix from three Euler angles */
SquareMatrix Mesh::BuildRotationFromAngles(const Scalar thetaX,
    const Scalar thetaY,
    const Scalar thetaZ)
{
  SquareMatrix R(3);
  const Scalar sinThetaX = sin(thetaX);
  const Scalar cosThetaX = cos(thetaX);
  const Scalar sinThetaY = sin(thetaY);
  const Scalar cosThetaY = cos(thetaY);
  const Scalar sinThetaZ = sin(thetaZ);
  const Scalar cosThetaZ = cos(thetaZ);
  R(0, 0) =  cosThetaY * cosThetaZ;
  R(1, 0) = -cosThetaY * sinThetaZ;
  R(2, 0) =  sinThetaY;
  R(0, 1) =  cosThetaX * sinThetaZ + sinThetaX * sinThetaY * cosThetaZ;
  R(1, 1) =  cosThetaX * cosThetaZ - sinThetaX * sinThetaY * sinThetaZ;
  R(2, 1) = -sinThetaX * cosThetaY;
  R(0, 2) =  sinThetaX * sinThetaZ - cosThetaX * sinThetaY * cosThetaZ;
  R(1, 2) =  sinThetaX * cosThetaZ + cosThetaX * sinThetaY * sinThetaZ;
  R(2, 2) =  cosThetaX * cosThetaY;
  return R;
}

Graph Mesh::draw3D(const Bool drawEdge,
                   const Scalar thetaX,
                   const Scalar thetaY,
                   const Scalar thetaZ,
                   const Bool shading,
                   const Scalar rho) const
{
  return draw3D(drawEdge, BuildRotationFromAngles(thetaX, thetaY, thetaZ), shading, rho);
}

namespace
{
// Check whether a face of a simplex is inner or on a boundary.  Arguments must be sorted.
Bool Mesh_isInnerFace(const Indices & simplices0, const Indices & simplices1, const Indices & simplices2)
{
  Indices common01(std::min(simplices0.getSize(), simplices1.getSize()));
  Indices::iterator end01 = std::set_intersection(simplices0.begin(), simplices0.end(), simplices1.begin(), simplices1.end(), common01.begin());
  common01.resize(end01 - common01.begin());
  if (common01.getSize() < 2) return false;
  Indices common012(std::min(simplices2.getSize(), common01.getSize()));
  Indices::iterator end012 = std::set_intersection(simplices2.begin(), simplices2.end(), common01.begin(), common01.end(), common012.begin());
  common012.resize(end012 - common012.begin());
  return common012.getSize() > 1;
}

// Check whether a face of a simplex is oriented toward the front or back
Bool Mesh_isVisible(const Point & visuVertex0, const Point & visuVertex1, const Point & visuVertex2)
{
  return (visuVertex1[0] - visuVertex0[0]) * (visuVertex2[1] - visuVertex0[1]) <= (visuVertex1[1] - visuVertex0[1]) * (visuVertex2[0] - visuVertex0[0]);
}
} // anonymous namespace

Graph Mesh::draw3D(const Bool drawEdge,
                   const SquareMatrix & rotation,
                   const Bool shading,
                   const Scalar rho) const
{
  const UnsignedInteger simplicesSize = simplices_.getSize();
  const Description colors(simplicesSize, ResourceMap::GetAsString("Mesh-FaceColor"));
  return draw3D(drawEdge, rotation, shading, rho, colors);
}

Graph Mesh::draw3D(const Bool drawEdge,
                   const SquareMatrix & rotation,
                   const Bool shading,
                   const Scalar rho,
                   const Description & colors) const
{
  checkValidity();
  // First, check if the matrix is a rotation matrix of R^3
  if (rotation.getDimension() != 3) throw InvalidArgumentException(HERE) << "Error: the matrix is not a 3d square matrix.";
  if (!(Point((rotation.computeGram() - IdentityMatrix(3)).getImplementation()).norm() <= std::sqrt(SpecFunc::Precision))) throw InvalidArgumentException(HERE) << "Error: the matrix is not an orthogonal matrix.";
  const UnsignedInteger verticesSize = getVerticesNumber();
  const UnsignedInteger simplicesSize = getSimplicesNumber();
  if (!(verticesSize > 0)) throw InvalidArgumentException(HERE) << "Error: cannot draw a mesh with no vertex or no simplex.";
  // Get the colors, to see if one alpha channel has been activated
  Bool hasTransparency = false;
  UnsignedInteger colorNumber = colors.getSize();
  IndicesCollection colorsAsRGBA(colorNumber, 4);
  // If no color given, take it from ResourceMap
  if (colorNumber == 0)
  {
    const Indices faceRGBA(Drawable::ConvertToRGBA(Drawable::ConvertFromName(ResourceMap::GetAsString("Mesh-FaceColor"))));
    // Update the colors to contain the default color
    colorsAsRGBA = IndicesCollection(1, 4);
    std::copy(faceRGBA.begin(), faceRGBA.end(), colorsAsRGBA.begin_at(0));
    hasTransparency = (faceRGBA[3] < 255);
    ++ colorNumber;
  }
  // Convert the colors to RGBA quadruplets
  else
  {
    for (UnsignedInteger i = 0; i < colorNumber; ++i)
    {
      const Indices faceRGBA(Drawable::ConvertToRGBA(Drawable::ConvertFromName(colors[i])));
      std::copy(faceRGBA.begin(), faceRGBA.end(), colorsAsRGBA.begin_at(i));
    }
  } // colorNumber > 0

  String edgeColor(ResourceMap::GetAsString("Mesh-EdgeColor"));
  const Indices edgeRGBA(Drawable::ConvertToRGBA(Drawable::ConvertFromName(edgeColor)));
  const Scalar redEdge = edgeRGBA[0] / 255.0;
  const Scalar greenEdge = edgeRGBA[1] / 255.0;
  const Scalar blueEdge = edgeRGBA[2] / 255.0;
  const Scalar alphaEdge = edgeRGBA[3] / 255.0;

  hasTransparency = hasTransparency || (drawEdge && (edgeRGBA[3] < 255));

  // We use a basic Painter algorithm for the visualization
  // Second, transform the vertices if needed
  const Bool noRotation = rotation.isDiagonal();
  const Point verticesCenter(noRotation ? Point(3) : vertices_.computeMean());
  const Sample visuVertices(noRotation ? vertices_ : rotation.getImplementation()->genSampleProd(vertices_ - verticesCenter, true, false, 'R') + verticesCenter);
  // Third, split all the simplices into triangles and compute their mean depth
  Collection< std::pair<Scalar, Indices> > trianglesAndDepth(4 * simplicesSize);
  UnsignedInteger triangleIndex = 0;
  Indices triangle(4);
  const UnsignedInteger numSimplices = getSimplicesNumber();
  const UnsignedInteger numVertices = getVerticesNumber();
  Collection<Indices> mapVerticesToSimplices(numVertices, Indices(0));
  for (UnsignedInteger i = 0; i < numSimplices; ++i)
  {
    for (IndicesCollection::const_iterator cit = simplices_.cbegin_at(i), guard = simplices_.cend_at(i); cit != guard; ++cit)
    {
      mapVerticesToSimplices[*cit].add(i);
    }
  } // Loop over simplices
  IndicesCollection verticesToSimplices(mapVerticesToSimplices);
  const Bool backfaceCulling = ResourceMap::GetAsBool("Mesh-BackfaceCulling") && (!hasTransparency) && (rho == 1.0);
  for (UnsignedInteger i = 0; i < simplicesSize; ++i)
  {
    const UnsignedInteger i0 = simplices_(i, 0);
    const UnsignedInteger i1 = simplices_(i, 1);
    const UnsignedInteger i2 = simplices_(i, 2);
    const UnsignedInteger i3 = simplices_(i, 3);
    const Indices simplicesVertex0(verticesToSimplices.cbegin_at(i0), verticesToSimplices.cend_at(i0));
    const Indices simplicesVertex1(verticesToSimplices.cbegin_at(i1), verticesToSimplices.cend_at(i1));
    const Indices simplicesVertex2(verticesToSimplices.cbegin_at(i2), verticesToSimplices.cend_at(i2));
    const Indices simplicesVertex3(verticesToSimplices.cbegin_at(i3), verticesToSimplices.cend_at(i3));
    const Point visuVertex0(visuVertices[i0]);
    const Point visuVertex1(visuVertices[i1]);
    const Point visuVertex2(visuVertices[i2]);
    const Point visuVertex3(visuVertices[i3]);
    // First face: AB=p0p1, AC=p0p2.
    if (((!backfaceCulling) || Mesh_isVisible(visuVertex0, visuVertex1, visuVertex2)) && (!Mesh_isInnerFace(simplicesVertex0, simplicesVertex1, simplicesVertex2)))
    {
      triangle = {i0, i1, i2, i % colorNumber};
      trianglesAndDepth[triangleIndex].first = visuVertices(i0, 2) + visuVertices(i1, 2) + visuVertices(i2, 2);
      trianglesAndDepth[triangleIndex].second = triangle;
      ++triangleIndex;
    }

    // Second face: AB=p0p2, AC=p0p3.
    if (((!backfaceCulling) || Mesh_isVisible(visuVertex0, visuVertex2, visuVertex3)) && (!Mesh_isInnerFace(simplicesVertex0, simplicesVertex2, simplicesVertex3)))
    {
      triangle = {i0, i2, i3, i % colorNumber};
      trianglesAndDepth[triangleIndex].first = visuVertices(i0, 2) + visuVertices(i2, 2) + visuVertices(i3, 2);
      trianglesAndDepth[triangleIndex].second = triangle;
      ++triangleIndex;
    }

    // Third face: AB=p0p3, AC=p0p1.
    if (((!backfaceCulling) || Mesh_isVisible(visuVertex0, visuVertex3, visuVertex1)) && (!Mesh_isInnerFace(simplicesVertex0, simplicesVertex3, simplicesVertex1)))
    {
      triangle = {i0, i3, i1, i % colorNumber};
      trianglesAndDepth[triangleIndex].first = visuVertices(i0, 2) + visuVertices(i3, 2) + visuVertices(i1, 2);
      trianglesAndDepth[triangleIndex].second = triangle;
      ++triangleIndex;
    }

    // Fourth face: AB=p1p3, AC=p1p2.
    if (((!backfaceCulling) || Mesh_isVisible(visuVertex1, visuVertex3, visuVertex2)) && (!Mesh_isInnerFace(simplicesVertex1, simplicesVertex3, simplicesVertex2)))
    {
      triangle = {i1, i3, i2, i % colorNumber};
      triangle[0] = i1;
      triangle[1] = i3;
      triangle[2] = i2;
      trianglesAndDepth[triangleIndex].first = visuVertices(i1, 2) + visuVertices(i3, 2) + visuVertices(i2, 2);
      trianglesAndDepth[triangleIndex].second = triangle;
      ++triangleIndex;
    }
  }
  trianglesAndDepth.resize(triangleIndex);

  // Fourth, draw the triangles in decreasing depth
  std::sort(trianglesAndDepth.begin(), trianglesAndDepth.end());
  const Scalar clippedRho = SpecFunc::Clip01(rho);
  if (rho != clippedRho) LOGWARN(OSS() << "The shrinking factor must be in (0,1), here rho=" << rho);
  Sample face(3, 2);
  Sample data;
  Description palette;
  // If we don't draw edges, we use a PolygonArray for better performance, otherwise we use
  // a collection of Polygon
  if (!drawEdge)
  {
    data = Sample(3 * trianglesAndDepth.getSize(), 2);
    palette = Description(trianglesAndDepth.getSize());
  }
  UnsignedInteger base = 0;
  UnsignedInteger index = 0;

  const Scalar kSpecular = ResourceMap::GetAsScalar("Mesh-SpecularFactor");
  const Scalar kDiffuse = ResourceMap::GetAsScalar("Mesh-DiffuseFactor");
  const Scalar kAmbient = ResourceMap::GetAsScalar("Mesh-AmbientFactor");
  const Scalar shininess = ResourceMap::GetAsScalar("Mesh-Shininess");

  const Indices ambientRGB(Drawable::ConvertToRGB(Drawable::ConvertFromName(ResourceMap::GetAsString("Mesh-AmbientColor"))));
  const Scalar redAmbient = ambientRGB[0] / 255.0;
  const Scalar greenAmbient = ambientRGB[1] / 255.0;
  const Scalar blueAmbient = ambientRGB[2] / 255.0;

  Point Iambient(3);
  Iambient[0] = kAmbient * redAmbient;
  Iambient[1] = kAmbient * greenAmbient;
  Iambient[2] = kAmbient * blueAmbient;

  const Indices lightRGB(Drawable::ConvertToRGB(Drawable::ConvertFromName(ResourceMap::GetAsString("Mesh-LightColor"))));
  const Scalar redLight = lightRGB[0] / 255.0;
  const Scalar greenLight = lightRGB[1] / 255.0;
  const Scalar blueLight = lightRGB[2] / 255.0;

  Point Ilight(3);
  String faceColor;

  // Fourth, draw the triangles in decreasing depth
  Graph graph(String(OSS() << "Mesh " << getName()), getDescription()[0], getDescription()[1]);
  graph.setLegendPosition("topright");
  for (UnsignedInteger i = trianglesAndDepth.getSize(); i > 0; --i)
  {
    const UnsignedInteger i0 = trianglesAndDepth[i - 1].second[0];
    const UnsignedInteger i1 = trianglesAndDepth[i - 1].second[1];
    const UnsignedInteger i2 = trianglesAndDepth[i - 1].second[2];
    const UnsignedInteger colorIndex = trianglesAndDepth[i - 1].second[3];
    const Scalar redFace = colorsAsRGBA(colorIndex, 0) / 255.0;
    const Scalar greenFace = colorsAsRGBA(colorIndex, 1) / 255.0;
    const Scalar blueFace = colorsAsRGBA(colorIndex, 2) / 255.0;
    const Scalar alphaFace = colorsAsRGBA(colorIndex, 3) / 255.0;
    if (clippedRho < 1.0)
    {
      const Point faceCenter((visuVertices[i0] + visuVertices[i1] + visuVertices[i2]) / 3.0);
      face(0, 0) = faceCenter[0];
      face(0, 1) = faceCenter[1];
      face(1, 0) = faceCenter[0];
      face(1, 1) = faceCenter[1];
      face(2, 0) = faceCenter[0];
      face(2, 1) = faceCenter[1];
      if (clippedRho > 0.0)
      {
        face(0, 0) += clippedRho * (visuVertices(i0, 0) - faceCenter[0]);
        face(0, 1) += clippedRho * (visuVertices(i0, 1) - faceCenter[1]);
        face(1, 0) += clippedRho * (visuVertices(i1, 0) - faceCenter[0]);
        face(1, 1) += clippedRho * (visuVertices(i1, 1) - faceCenter[1]);
        face(2, 0) += clippedRho * (visuVertices(i2, 0) - faceCenter[0]);
        face(2, 1) += clippedRho * (visuVertices(i2, 1) - faceCenter[1]);
      }
    }
    else
    {
      face(0, 0) = visuVertices(i0, 0);
      face(0, 1) = visuVertices(i0, 1);
      face(1, 0) = visuVertices(i1, 0);
      face(1, 1) = visuVertices(i1, 1);
      face(2, 0) = visuVertices(i2, 0);
      face(2, 1) = visuVertices(i2, 1);
    }

    if (shading)
    {
      // The light source is behind the observer
      const Point ab(visuVertices[i1] - visuVertices[i0]);
      const Point ac(visuVertices[i2] - visuVertices[i0]);
      Point N(3);
      // The normal is vect(ab, ac)
      N[0] = ab[1] * ac[2] - ab[2] * ac[1];
      N[1] = ab[2] * ac[0] - ab[0] * ac[2];
      N[2] = ab[0] * ac[1] - ab[1] * ac[0];
      const Scalar Nnorm = N.norm();
      if (Nnorm == 0.0) continue;
      N /= N.norm();
      // Flip the normal if it is pointing backward
      if (N[2] < 0.0) N *= -1.0;
      const Scalar cosTheta = N[2];
      // R is a unit vector by construction
      Point R(N * (2.0 * cosTheta));
      R[2] -= 1.0;
      const Scalar cosPhi = std::abs(R[2]);
      const Scalar Idiffuse = kDiffuse * cosTheta;
      const Scalar Ispecular = kSpecular * pow(cosPhi, shininess);
      Ilight[0] = Ispecular * redLight;
      Ilight[1] = Ispecular * greenLight;
      Ilight[2] = Ispecular * blueLight;
      // Face color using Phong model
      const Scalar finalFaceRed   = Iambient[0] + Idiffuse * redFace + Ilight[0];
      const Scalar finalFaceGreen = Iambient[1] + Idiffuse * greenFace + Ilight[1];
      const Scalar finalFaceBlue  = Iambient[2] + Idiffuse * blueFace + Ilight[2];
      if (drawEdge)
      {
        const Scalar finalEdgeRed   = Iambient[0] + Idiffuse * redEdge + Ilight[0];
        const Scalar finalEdgeGreen = Iambient[1] + Idiffuse * greenEdge + Ilight[1];
        const Scalar finalEdgeBlue  = Iambient[2] + Idiffuse * blueEdge + Ilight[2];
        edgeColor = Drawable::ConvertFromRGBA(finalEdgeRed, finalEdgeGreen, finalEdgeBlue, alphaEdge);
      }
      faceColor = Drawable::ConvertFromRGBA(finalFaceRed, finalFaceGreen, finalFaceBlue, alphaFace);
    } // shading
    else
      faceColor = Drawable::ConvertFromRGBA(redFace, greenFace, blueFace, alphaFace);
    if (drawEdge)
    {
      Polygon faceAndEdge(face);
      faceAndEdge.setColor(faceColor);
      faceAndEdge.setEdgeColor(edgeColor);
      graph.add(faceAndEdge);
    } // drawEdge
    else
    {
      data(base, 0) = face(0, 0);
      data(base, 1) = face(0, 1);
      data(base + 1, 0) = face(1, 0);
      data(base + 1, 1) = face(1, 1);
      data(base + 2, 0) = face(2, 0);
      data(base + 2, 1) = face(2, 1);
      base += 3;
      palette[index] = faceColor;
      ++index;
    } // !drawEdge
  }
  if (!drawEdge) graph.add(PolygonArray(data, 3, palette));
  return graph;
}

/* Import mesh from FreeFem 2D mesh files */
Mesh Mesh::ImportFromMSHFile(const String & fileName)
{
  std::ifstream file(fileName.c_str(), std::ios::in);
  if (!file) throw FileNotFoundException(HERE) << "Error: can't open file " << fileName;
  // Boarding case: empty file
  if (file.eof())
  {
    LOGINFO(OSS() << "File " << fileName << " is empty.");
    return Mesh();
  }
  // First, the header: it is made of 3 integers, the number of vertices, the number of simplices and the number of elements on the boundary, currently not used by OT
  UnsignedInteger verticesNumber = 0;
  UnsignedInteger simplicesNumber = 0;
  UnsignedInteger scratch = 0;
  file >> verticesNumber;
  file >> simplicesNumber;
  file >> scratch;
  LOGINFO(OSS() << "Number of vertices=" << verticesNumber << ", number of simplices=" << simplicesNumber);
  // Parse the vertices
  Sample vertices(verticesNumber, 2);
  for (UnsignedInteger i = 0; i < verticesNumber; ++i)
  {
    file >> vertices(i, 0);
    file >> vertices(i, 1);
    file >> scratch;
    LOGINFO(OSS() << "vertex " << i << "=" << vertices[i]);
  }
  // Parse the simplices
  IndicesCollection simplices(simplicesNumber, 3);
  for (UnsignedInteger i = 0; i < simplicesNumber; ++i)
  {
    file >> simplices(i, 0);
    file >> simplices(i, 1);
    file >> simplices(i, 2);
    --simplices(i, 0);
    --simplices(i, 1);
    --simplices(i, 2);
    file >> scratch;
    LOGINFO(OSS() << "simplex " << i << "=" << simplices(i, 0) << " " << simplices(i, 1) << " " << simplices(i, 2));
  }
  file.close();
  Mesh result(vertices, simplices);
  result.fixOrientation();
  return result;
}

/* VTK export */
String Mesh::streamToVTKFormat() const
{
  return streamToVTKFormat(simplices_);
}

String Mesh::streamToVTKFormat(const IndicesCollection & simplices) const
{
  if (!(dimension_ <= 3)) throw InvalidDimensionException(HERE) << "Error: cannot export a mesh of dimension=" << dimension_ << " into the VTK format. Maximum dimension is 3.";
  const UnsignedInteger oldPrecision = PlatformInfo::GetNumericalPrecision();
  PlatformInfo::SetNumericalPrecision(16);
  OSS oss;
  // First, the file version and identifier
  oss << "# vtk DataFile Version 3.0\n";
  // Second, the header
  oss << getName() << "\n";
  // Third, the format
  oss << "ASCII\n";
  oss << "\n";
  // Fourth, the data set
  oss << "DATASET UNSTRUCTURED_GRID\n";
  // Fifth, the geometrical and topological data
  // The vertices
  const UnsignedInteger numVertices = getVerticesNumber();
  oss << "POINTS " << numVertices << " float\n";
  for (UnsignedInteger i = 0; i < numVertices; ++i)
  {
    String separator("");
    for (UnsignedInteger j = 0; j < dimension_; ++j, separator = " ")
      oss << separator << vertices_(i, j);
    for (UnsignedInteger j = dimension_; j < 3; ++j)
      oss << separator << "0.0";
    oss << "\n";
  }
  // The simplices
  oss << "\n";
  const UnsignedInteger numSimplices = simplices.getSize();
  // If no simplex, assume that it is a cloud of points
  if (numSimplices == 0)
  {
    oss << "CELLS " << numVertices << " " << 2 * numVertices << "\n";
    for (UnsignedInteger i = 0; i < numVertices; ++i) oss << "1 " << i << "\n";
    oss << "\n";
    oss << "CELL_TYPES " << numVertices << "\n";
    for (UnsignedInteger i = 0; i < numVertices; ++i) oss << "1\n";
    PlatformInfo::SetNumericalPrecision(oldPrecision);
    return oss;
  }
  // There is at least one simplex. Assume homogeneous simplices,
  // ie all the simplices are of the same kind as the first one
  UnsignedInteger verticesPerSimplex = 1;
  UnsignedInteger lastIndex = simplices(0, 0);
  while ((verticesPerSimplex <= dimension_) && (simplices(0, verticesPerSimplex) != lastIndex))
  {
    lastIndex = simplices(0, verticesPerSimplex);
    ++verticesPerSimplex;
  }
  oss << "CELLS " << numSimplices << " " << (verticesPerSimplex + 1) * numSimplices << "\n";
  for (UnsignedInteger i = 0; i < numSimplices; ++i)
  {
    oss << verticesPerSimplex;
    for (UnsignedInteger j = 0; j < verticesPerSimplex; ++j) oss << " " << simplices(i, j);
    oss << "\n";
  }
  oss << "\n";
  // If no simplices, assume vertices type
  oss << "CELL_TYPES " << numSimplices << "\n";
  UnsignedInteger cellType = 0;
  // Cell type is:
  // 1 for vertex
  // 3 for line
  // 5 for triangle
  // 10 for tetrahedron
  if (verticesPerSimplex == 1) cellType = 1;
  if (verticesPerSimplex == 2) cellType = 3;
  if (verticesPerSimplex == 3) cellType = 5;
  if (verticesPerSimplex == 4) cellType = 10;
  for (UnsignedInteger i = 0; i < numSimplices; ++i) oss << cellType << "\n";
  PlatformInfo::SetNumericalPrecision(oldPrecision);
  return oss;
}

void Mesh::exportToVTKFile(const String & fileName) const
{
  exportToVTKFile(fileName, simplices_);
}

void Mesh::exportToVTKFile(const String & fileName,
                           const IndicesCollection & simplices) const
{
  std::ofstream file(fileName.c_str(), std::ios::out);
  if (!file) throw FileNotFoundException(HERE) << "Error: can't open file " << fileName;
  const String content(streamToVTKFormat(simplices));
  file << content;
  file.close();
}

namespace
{
// Conservative 2D separating-axis test for two triangles.  A separation is
// reported only when an edge normal of either triangle yields a strict
// projection gap beyond the scale-relative rounding bound, so touching or
// nearly touching triangles fall through to the clipper.
Bool Mesh_trianglesSeparated(const Point & s0, const Point & s1, const Point & s2,
                             const Point & c0, const Point & c1, const Point & c2)
{
  const Scalar originX = s0[0];
  const Scalar originY = s0[1];
  const std::array<Scalar, 3> firstX = {s0[0] - originX, s1[0] - originX, s2[0] - originX};
  const std::array<Scalar, 3> firstY = {s0[1] - originY, s1[1] - originY, s2[1] - originY};
  const std::array<Scalar, 3> secondX = {c0[0] - originX, c1[0] - originX, c2[0] - originX};
  const std::array<Scalar, 3> secondY = {c0[1] - originY, c1[1] - originY, c2[1] - originY};
  Scalar maxAbs = 0.0;
  for (UnsignedInteger i = 0; i < 3; ++i)
  {
    maxAbs = std::max(maxAbs, std::abs(firstX[i]));
    maxAbs = std::max(maxAbs, std::abs(firstY[i]));
    maxAbs = std::max(maxAbs, std::abs(secondX[i]));
    maxAbs = std::max(maxAbs, std::abs(secondY[i]));
  }
  // Generous multiple of the scalar epsilon covering the edge-normal dot
  // products evaluated below.
  const Scalar tolerance = 1024.0 * SpecFunc::ScalarEpsilon * maxAbs;
  const auto separates = [&](const Scalar normalX, const Scalar normalY)
  {
    const Scalar norm = std::sqrt(normalX * normalX + normalY * normalY);
    if (!(norm > 0.0)) return false;
    const Scalar unitX = normalX / norm;
    const Scalar unitY = normalY / norm;
    Scalar minimumFirst = unitX * firstX[0] + unitY * firstY[0];
    Scalar maximumFirst = minimumFirst;
    Scalar minimumSecond = unitX * secondX[0] + unitY * secondY[0];
    Scalar maximumSecond = minimumSecond;
    for (UnsignedInteger i = 1; i < 3; ++i)
    {
      const Scalar projectionFirst = unitX * firstX[i] + unitY * firstY[i];
      minimumFirst = std::min(minimumFirst, projectionFirst);
      maximumFirst = std::max(maximumFirst, projectionFirst);
      const Scalar projectionSecond = unitX * secondX[i] + unitY * secondY[i];
      minimumSecond = std::min(minimumSecond, projectionSecond);
      maximumSecond = std::max(maximumSecond, projectionSecond);
    }
    return (maximumFirst < minimumSecond - tolerance)
           || (maximumSecond < minimumFirst - tolerance);
  };
  for (UnsignedInteger i = 0; i < 3; ++i)
  {
    const UnsignedInteger j = (i + 1) % 3;
    if (separates(-(firstY[j] - firstY[i]), firstX[j] - firstX[i])) return true;
    if (separates(-(secondY[j] - secondY[i]), secondX[j] - secondX[i])) return true;
  }
  return false;
}
} // anonymous namespace

/* Intersection */
Mesh Mesh::intersect(const Mesh & other) const
{
  if (getDimension() != other.getDimension())
    throw InvalidArgumentException(HERE) << "Expected a mesh of dimension " << getDimension() << " got " << other.getDimension();
  const Bool oneEmpty = (getSimplicesNumber() == 0) || (other.getSimplicesNumber() == 0);
  const Bool bothFullDimension = (getIntrinsicDimension() == getDimension())
                                 && (other.getIntrinsicDimension() == other.getDimension());
  const Bool bothConvex = bothFullDimension && isConvex() && other.isConvex();
  // The historical dimension-2 triangle overlay assumes full-dimensional
  // triangles.  Every other ambient dimension and every mixed intrinsic
  // dimension case goes through the dimension-agnostic kernel.
  const Bool mixedIntrinsicDimension = !oneEmpty && !bothFullDimension;
  if ((getDimension() != 2) || mixedIntrinsicDimension)
  {
    if (getDimension() >= 1)
    {
      if (bothConvex)
        return ConvexIntersection::Intersect(*this, other);
      return ConvexIntersection::IntersectGeneral(*this, other);
    }
    throw NotYetImplementedException(HERE) << "Cannot compute intersection of a Mesh of dimension != 2";
  }

  // Sutherland-Hodgman clip of a convex subject polygon by the half-planes
  // of a CCW clip triangle, on raw doubles (no allocation in the hot loop).
  // Points on the boundary are kept. Used as an alternative to the per-pair
  // convex triangle clip. A triangle clipped by three
  // half-planes keeps at most 6 vertices in exact arithmetic
  // (up to 9 under floating-point sign alternation).
  struct TriangleClipper
  {
    static Scalar cross(Scalar ax, Scalar ay, Scalar bx, Scalar by, Scalar px, Scalar py)
    {
      return (bx - ax) * (py - ay) - (by - ay) * (px - ax);
    }

    // clip n-vertex convex polygon (sx, sy) by the left of edge a->b.
    // Returns the output vertex count: n + 1 in exact arithmetic,
    // up to n + n / 2 under floating-point sign alternation.
    static UnsignedInteger clipHalfPlane(const Scalar * sx, const Scalar * sy,
                                         const UnsignedInteger n,
                                         Scalar ax, Scalar ay, Scalar bx, Scalar by,
                                         Scalar * ox, Scalar * oy)
    {
      if (!n)
        return 0;
      UnsignedInteger m = 0;
      Scalar previousX = sx[n - 1];
      Scalar previousY = sy[n - 1];
      Scalar previousSide = cross(ax, ay, bx, by, previousX, previousY);
      for (UnsignedInteger i = 0; i < n; ++ i)
      {
        const Scalar currentX = sx[i];
        const Scalar currentY = sy[i];
        const Scalar currentSide = cross(ax, ay, bx, by, currentX, currentY);
        if (currentSide >= 0.0)
        {
          if (previousSide < 0.0)
          {
            // entering: add the crossing (linear interpolation)
            const Scalar fraction = previousSide / (previousSide - currentSide);
            ox[m] = previousX + fraction * (currentX - previousX);
            oy[m] = previousY + fraction * (currentY - previousY);
            ++ m;
          }
          ox[m] = currentX;
          oy[m] = currentY;
          ++ m;
        }
        else if (previousSide >= 0.0)
        {
          // exiting: add the crossing only
          const Scalar fraction = previousSide / (previousSide - currentSide);
          ox[m] = previousX + fraction * (currentX - previousX);
          oy[m] = previousY + fraction * (currentY - previousY);
          ++ m;
        }
        previousX = currentX;
        previousY = currentY;
        previousSide = currentSide;
      }
      return m;
    }
  };

  const UnsignedInteger simplicesNumber = getSimplicesNumber();
  const UnsignedInteger otherSimplicesNumber = other.getSimplicesNumber();
  // Precompute triangle bounding boxes to reject disjoint pairs without overlay
  Sample lower1(simplicesNumber, 2);
  Sample upper1(simplicesNumber, 2);
  for (UnsignedInteger i1 = 0; i1 < simplicesNumber; ++ i1)
  {
    Point minTri(2, SpecFunc::Infinity);
    Point maxTri(2, -SpecFunc::Infinity);
    for (UnsignedInteger j1 = 0; j1 < 3; ++ j1)
    {
      const Point vertex(vertices_[simplices_(i1, j1)]);
      for (UnsignedInteger k = 0; k < 2; ++ k)
      {
        minTri[k] = std::min(minTri[k], vertex[k]);
        maxTri[k] = std::max(maxTri[k], vertex[k]);
      }
    }
    lower1[i1] = minTri;
    upper1[i1] = maxTri;
  }
  Sample lower2(otherSimplicesNumber, 2);
  Sample upper2(otherSimplicesNumber, 2);
  for (UnsignedInteger i2 = 0; i2 < otherSimplicesNumber; ++ i2)
  {
    Point minTri(2, SpecFunc::Infinity);
    Point maxTri(2, -SpecFunc::Infinity);
    for (UnsignedInteger j2 = 0; j2 < 3; ++ j2)
    {
      const Point vertex(other.vertices_[other.simplices_(i2, j2)]);
      for (UnsignedInteger k = 0; k < 2; ++ k)
      {
        minTri[k] = std::min(minTri[k], vertex[k]);
        maxTri[k] = std::max(maxTri[k], vertex[k]);
      }
    }
    lower2[i2] = minTri;
    upper2[i2] = maxTri;
  }

  // Candidate triangle pairs: dense product below the grid threshold, AABB
  // uniform-grid candidates above (exact overlap re-test, sort-unique
  // dedup). Grouped by first index for cache locality.
  const UnsignedInteger toDoSize = simplicesNumber * otherSimplicesNumber;
  const UnsignedInteger gridThreshold = ResourceMap::GetAsUnsignedInteger("Mesh-GridThreshold");
  Collection<Indices> pairs(0);
  if (toDoSize > gridThreshold)
  {
    Point globalLower(2, SpecFunc::Infinity);
    Point globalUpper(2, -SpecFunc::Infinity);
    for (UnsignedInteger i1 = 0; i1 < simplicesNumber; ++ i1)
      for (UnsignedInteger k = 0; k < 2; ++ k)
      {
        globalLower[k] = std::min(globalLower[k], lower1(i1, k));
        globalUpper[k] = std::max(globalUpper[k], upper1(i1, k));
      }
    for (UnsignedInteger i2 = 0; i2 < otherSimplicesNumber; ++ i2)
      for (UnsignedInteger k = 0; k < 2; ++ k)
      {
        globalLower[k] = std::min(globalLower[k], lower2(i2, k));
        globalUpper[k] = std::max(globalUpper[k], upper2(i2, k));
      }
    UnsignedInteger cellsPerSide = static_cast<UnsignedInteger>(std::ceil(std::sqrt(std::sqrt(1.0 * toDoSize))));
    cellsPerSide = std::max(cellsPerSide, static_cast<UnsignedInteger>(1));
    UnsignedInteger totalCells = cellsPerSide * cellsPerSide;
    while ((totalCells > 16384) && (cellsPerSide > 1))
    {
      cellsPerSide /= 2;
      totalCells = cellsPerSide * cellsPerSide;
    }
    Point cellSize(2);
    for (UnsignedInteger k = 0; k < 2; ++ k)
    {
      cellSize[k] = (globalUpper[k] - globalLower[k]) / cellsPerSide;
      if (!(cellSize[k] > 0.0))
        cellSize[k] = 1.0;
    }
    // Grid cells store one packed 64-bit word per simplex: the simplex index
    // occupies the 32 low bits and the pass number (0 for this mesh, 1 for
    // the other mesh) occupies the 8 most significant bits. The 24 middle
    // bits are unused padding keeping the two fields independent, so that
    // the pass test is a single shift and the index an AND mask.
    constexpr UnsignedInteger passShift = 56;
    constexpr Unsigned64BitsInteger simplexMask = 0x00ffffffffffffffULL;
    Collection< Collection<Unsigned64BitsInteger> > grid(totalCells);
    Indices global1(0);
    Indices global2(0);
    for (UnsignedInteger pass = 0; pass < 2; ++ pass)
    {
      const Sample & lower = pass ? lower2 : lower1;
      const Sample & upper = pass ? upper2 : upper1;
      const UnsignedInteger count = pass ? otherSimplicesNumber : simplicesNumber;
      Indices & globals = pass ? global2 : global1;
      for (UnsignedInteger i = 0; i < count; ++ i)
      {
        UnsignedInteger x0 = static_cast<UnsignedInteger>((lower(i, 0) - globalLower[0]) / cellSize[0]);
        UnsignedInteger x1 = static_cast<UnsignedInteger>((upper(i, 0) - globalLower[0]) / cellSize[0]);
        UnsignedInteger y0 = static_cast<UnsignedInteger>((lower(i, 1) - globalLower[1]) / cellSize[1]);
        UnsignedInteger y1 = static_cast<UnsignedInteger>((upper(i, 1) - globalLower[1]) / cellSize[1]);
        x0 = std::min(x0, cellsPerSide - 1);
        x1 = std::min(x1, cellsPerSide - 1);
        y0 = std::min(y0, cellsPerSide - 1);
        y1 = std::min(y1, cellsPerSide - 1);
        if ((x1 - x0 + 1) * (y1 - y0 + 1) > 64)
        {
          globals.add(i);
          continue;
        }
        for (UnsignedInteger cx = x0; cx <= x1; ++ cx)
          for (UnsignedInteger cy = y0; cy <= y1; ++ cy)
            grid[cx + cy * cellsPerSide].add((static_cast<Unsigned64BitsInteger>(pass) << passShift) | i);
      }
    }
    // Pair keys pack two 32-bit simplex indices: the first index in the high
    // 32 bits, the second in the low 32 bits, so that sorting groups the
    // pairs by first index.
    Collection<Unsigned64BitsInteger> keys(0);
    for (UnsignedInteger g = 0; g < global1.getSize(); ++ g)
      for (UnsignedInteger j = 0; j < otherSimplicesNumber; ++ j)
        keys.add((static_cast<Unsigned64BitsInteger>(global1[g]) << 32) | j);
    for (UnsignedInteger g = 0; g < global2.getSize(); ++ g)
      for (UnsignedInteger i = 0; i < simplicesNumber; ++ i)
        keys.add((static_cast<Unsigned64BitsInteger>(i) << 32) | global2[g]);
    for (UnsignedInteger cell = 0; cell < totalCells; ++ cell)
    {
      const Collection<Unsigned64BitsInteger> & content = grid[cell];
      for (UnsignedInteger a = 0; a < content.getSize(); ++ a)
      {
        // keep the entries of the first pass only
        if (content[a] >> passShift)
          continue;
        const UnsignedInteger i1 = static_cast<UnsignedInteger>(content[a] & simplexMask);
        for (UnsignedInteger b = 0; b < content.getSize(); ++ b)
        {
          // keep the entries of the second pass only
          if (!(content[b] >> passShift))
            continue;
          const UnsignedInteger i2 = static_cast<UnsignedInteger>(content[b] & simplexMask);
          // exact overlap re-test: sharing a cell is not sufficient
          if ((upper1(i1, 0) < lower2(i2, 0)) || (upper2(i2, 0) < lower1(i1, 0))
              || (upper1(i1, 1) < lower2(i2, 1)) || (upper2(i2, 1) < lower1(i1, 1)))
            continue;
          keys.add((static_cast<Unsigned64BitsInteger>(i1) << 32) | i2);
        }
      }
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
    LOGDEBUG(OSS() << "Mesh::intersect grid filter: " << toDoSize << " pairs -> " << keys.getSize() << " candidates");
    for (UnsignedInteger q = 0; q < keys.getSize(); ++ q)
    {
      Indices pair(2);
      pair[0] = static_cast<UnsignedInteger>(keys[q] >> 32);
      pair[1] = static_cast<UnsignedInteger>(keys[q] & 0xffffffffu);
      pairs.add(pair);
    }
  }
  else
  {
    for (UnsignedInteger i1 = 0; i1 < simplicesNumber; ++ i1)
      for (UnsignedInteger i2 = 0; i2 < otherSimplicesNumber; ++ i2)
      {
        Indices pair(2);
        pair[0] = i1;
        pair[1] = i2;
        pairs.add(pair);
      }
  }
  Sample vertices(0, 2);
  Collection<Indices> simplices;
  // compute the intersection as union of intersection of triangle combinations from each mesh
  UnsignedInteger cursor = 0;
  while (cursor < pairs.getSize())
  {
    const UnsignedInteger i1 = pairs[cursor][0];
    {
      for (; (cursor < pairs.getSize()) && (pairs[cursor][0] == i1); ++ cursor)
      {
        const UnsignedInteger i2 = pairs[cursor][1];
        // bounding-box reject: touching boxes (shared edge/vertex) are kept
        if ((upper1(i1, 0) < lower2(i2, 0)) || (upper2(i2, 0) < lower1(i1, 0))
            || (upper1(i1, 1) < lower2(i2, 1)) || (upper2(i2, 1) < lower1(i1, 1)))
          continue;
        {
          // convex triangle clip

          const Point s0(vertices_[simplices_(i1, 0)]);
          const Point s1(vertices_[simplices_(i1, 1)]);
          const Point s2(vertices_[simplices_(i1, 2)]);
          const Point c0(other.vertices_[other.simplices_(i2, 0)]);
          const Point c1(other.vertices_[other.simplices_(i2, 1)]);
          const Point c2(other.vertices_[other.simplices_(i2, 2)]);
          // Rotated triangles can have overlapping bounding boxes yet be
          // separated along an edge normal; skip them before clipping.
          if (Mesh_trianglesSeparated(s0, s1, s2, c0, c1, c2))
            continue;
          std::array<Scalar, 3> subjectX = {s0[0], s1[0], s2[0]};
          std::array<Scalar, 3> subjectY = {s0[1], s1[1], s2[1]};
          if ((s1[0] - s0[0]) * (s2[1] - s0[1]) - (s1[1] - s0[1]) * (s2[0] - s0[0]) < 0.0)
          {
            subjectX[1] = s2[0];
            subjectY[1] = s2[1];
            subjectX[2] = s1[0];
            subjectY[2] = s1[1];
          }
          // floating-point sign alternation near the clip line can add up to
          // floor(n/2) vertices per pass: 3 -> 4 -> 6 -> 9
          std::array<Scalar, 9> bufferX[2];
          std::array<Scalar, 9> bufferY[2];
          UnsignedInteger count = 3;
          if ((c1[0] - c0[0]) * (c2[1] - c0[1]) - (c1[1] - c0[1]) * (c2[0] - c0[0]) >= 0.0)
          {
            count = TriangleClipper::clipHalfPlane(subjectX.data(), subjectY.data(), 3, c0[0], c0[1], c1[0], c1[1], bufferX[0].data(), bufferY[0].data());
            count = TriangleClipper::clipHalfPlane(bufferX[0].data(), bufferY[0].data(), count, c1[0], c1[1], c2[0], c2[1], bufferX[1].data(), bufferY[1].data());
            count = TriangleClipper::clipHalfPlane(bufferX[1].data(), bufferY[1].data(), count, c2[0], c2[1], c0[0], c0[1], bufferX[0].data(), bufferY[0].data());
          }
          else
          {
            count = TriangleClipper::clipHalfPlane(subjectX.data(), subjectY.data(), 3, c0[0], c0[1], c2[0], c2[1], bufferX[0].data(), bufferY[0].data());
            count = TriangleClipper::clipHalfPlane(bufferX[0].data(), bufferY[0].data(), count, c2[0], c2[1], c1[0], c1[1], bufferX[1].data(), bufferY[1].data());
            count = TriangleClipper::clipHalfPlane(bufferX[1].data(), bufferY[1].data(), count, c1[0], c1[1], c0[0], c0[1], bufferX[0].data(), bufferY[0].data());
          }
          // drop zero-area slivers from touching contacts (same output as
          // the overlay dropping empty results); threshold relative to the
          // input triangles so true thin overlaps are kept
          Scalar outputArea2 = 0.0;
          if (count >= 3)
          {
            for (UnsignedInteger j3 = 0; j3 < count; ++ j3)
            {
              const UnsignedInteger j4 = (j3 + 1) % count;
              outputArea2 += bufferX[0][j3] * bufferY[0][j4] - bufferX[0][j4] * bufferY[0][j3];
            }
          }
          const Scalar subjectArea = std::abs((s1[0] - s0[0]) * (s2[1] - s0[1]) - (s1[1] - s0[1]) * (s2[0] - s0[0]));
          const Scalar clipArea = std::abs((c1[0] - c0[0]) * (c2[1] - c0[1]) - (c1[1] - c0[1]) * (c2[0] - c0[0]));
          if ((count >= 3) && (std::abs(outputArea2) > SpecFunc::Precision * (subjectArea + clipArea)))
          {
            const UnsignedInteger offset = vertices.getSize();
            for (UnsignedInteger j3 = 0; j3 < count; ++ j3)
              vertices.add(Point({bufferX[0][j3], bufferY[0][j3]}));
            for (UnsignedInteger j3 = 0; j3 < count - 2; ++ j3)
              simplices.add(Indices({offset, offset + j3 + 1, offset + j3 + 2}));
          }
        }
      } // pairs of i1
    } // current i1
  } // pairs
  const UnsignedInteger fullSize = vertices.getSize();
  if (!fullSize)
  {
    const IndicesCollection simplices2(0, 3);
    Mesh result(vertices, simplices2);
    if (isConvex() && other.isConvex())
      result.setIsConvex(true);
    return result;
  }
  // Weld coincident vertices: shared input edges produce duplicated points,
  // one per intersecting pair, which must be merged (transitive closure).
  Indices parent(fullSize);
  parent.fill();
  // iterative find with full path compression
  auto find = [&](UnsignedInteger x) -> UnsignedInteger
  {
    UnsignedInteger root = x;
    while (root != parent[root])
      root = parent[root];
    while (x != root)
    {
      const UnsignedInteger next = parent[x];
      parent[x] = root;
      x = next;
    }
    return root;
  };
  // Crossing coordinates are linear interpolations of the input vertices,
  // so their rounding error scales with the coordinate magnitude, not only
  // with the mesh extent. Use the Mesh-WeldEpsilon ResourceMap key relative
  // to the vertex range plus the largest coordinate magnitude: well above a
  // few ulps, far below any meaningful mesh edge length.
  Scalar maxAbs = 0.0;
  for (UnsignedInteger i = 0; i < fullSize; ++ i)
    for (UnsignedInteger d = 0; d < 2; ++ d)
      maxAbs = std::max(maxAbs, std::abs(vertices(i, d)));
  const Scalar tolerance = ResourceMap::GetAsScalar("Mesh-WeldEpsilon") * (vertices.computeRange().norm() + maxAbs);
  // radius neighbours via nanoflann when available, brute force otherwise
  // (minimal configurations build without nanoflann, where queryRadius
  // throws NotYetImplementedException)
  if (PlatformInfo::HasFeature("nanoflann"))
  {
    const KDTree tree(vertices);
    for (UnsignedInteger i = 0; i < fullSize; ++ i)
    {
      Point distance;
      const Indices nearest(tree.queryRadius(vertices[i], tolerance, distance));
      for (UnsignedInteger k = 0; k < nearest.getSize(); ++ k)
      {
        const UnsignedInteger j = nearest[k];
        if (j == i)
          continue;
        const UnsignedInteger rootI = find(i);
        const UnsignedInteger rootJ = find(j);
        if (rootI != rootJ)
          parent[rootI] = rootJ;
      }
    }
  }
  else
  {
    // Sorted sweep: only vertices whose x coordinate differs by at most the
    // tolerance can be welded, so ordering by x and stopping the inner loop
    // at that distance replaces the all-pairs scan with a near-linear one on
    // meshes with well-separated vertices.
    Indices order(fullSize);
    order.fill();
    std::sort(order.begin(), order.end(), [&](const UnsignedInteger a, const UnsignedInteger b)
    {
      return vertices(a, 0) < vertices(b, 0);
    });
    for (UnsignedInteger p = 0; p < fullSize; ++ p)
    {
      const UnsignedInteger i = order[p];
      for (UnsignedInteger q = p + 1; (q < fullSize) && (vertices(order[q], 0) - vertices(i, 0) <= tolerance); ++ q)
      {
        const UnsignedInteger j = order[q];
        Scalar squaredDistance = 0.0;
        for (UnsignedInteger k = 0; k < 2; ++ k)
        {
          const Scalar delta = vertices(i, k) - vertices(j, k);
          squaredDistance += delta * delta;
        }
        if (squaredDistance <= tolerance * tolerance)
        {
          const UnsignedInteger rootI = find(i);
          const UnsignedInteger rootJ = find(j);
          if (rootI != rootJ)
            parent[rootI] = rootJ;
        }
      }
    }
  }
  Indices compressedVertexMap(fullSize, fullSize);
  UnsignedInteger nRoots = 0;
  for (UnsignedInteger i = 0; i < fullSize; ++ i)
  {
    const UnsignedInteger r = find(i);
    if (compressedVertexMap[r] >= fullSize)
    {
      compressedVertexMap[r] = nRoots;
      ++ nRoots;
    }
  }
  Sample verticesCompressed(nRoots, 2);
  Indices sizes(nRoots, 0);
  for (UnsignedInteger i = 0; i < fullSize; ++ i)
  {
    const UnsignedInteger idx = compressedVertexMap[find(i)];
    for (UnsignedInteger d = 0; d < 2; ++ d)
      verticesCompressed(idx, d) += vertices(i, d);
    sizes[idx] += 1;
  }
  for (UnsignedInteger i = 0; i < nRoots; ++ i)
  {
    const Scalar invSize = 1.0 / sizes[i];
    for (UnsignedInteger d = 0; d < 2; ++ d)
      verticesCompressed(i, d) *= invSize;
  }
  for (UnsignedInteger i = 0; i < fullSize; ++ i)
    compressedVertexMap[i] = compressedVertexMap[find(i)];
  // remap simplices, dropping degenerate ones created by the merge
  Collection<Indices> weldedSimplices;
  for (UnsignedInteger i = 0; i < simplices.getSize(); ++ i)
  {
    const UnsignedInteger v0 = compressedVertexMap[simplices[i][0]];
    const UnsignedInteger v1 = compressedVertexMap[simplices[i][1]];
    const UnsignedInteger v2 = compressedVertexMap[simplices[i][2]];
    if ((v0 == v1) || (v1 == v2) || (v0 == v2))
      continue;
    Indices simplex(3);
    simplex[0] = v0;
    simplex[1] = v1;
    simplex[2] = v2;
    weldedSimplices.add(simplex);
  }
  // compact vertices left unused by degenerate removal
  Indices usedVertex(nRoots, 0);
  for (UnsignedInteger i = 0; i < weldedSimplices.getSize(); ++ i)
    for (UnsignedInteger j = 0; j < 3; ++ j)
      usedVertex[weldedSimplices[i][j]] = 1;
  Indices compactMap(nRoots, nRoots);
  UnsignedInteger compactSize = 0;
  for (UnsignedInteger i = 0; i < nRoots; ++ i)
    if (usedVertex[i])
      compactMap[i] = compactSize++;
  Sample compactVertices(compactSize, 2);
  for (UnsignedInteger i = 0; i < nRoots; ++ i)
    if (usedVertex[i])
      compactVertices[compactMap[i]] = verticesCompressed[i];
  IndicesCollection simplices2(weldedSimplices.getSize(), 3);
  for (UnsignedInteger i = 0; i < weldedSimplices.getSize(); ++ i)
    for (UnsignedInteger j = 0; j < 3; ++ j)
      simplices2(i, j) = compactMap[weldedSimplices[i][j]];
  Mesh result(compactVertices, simplices2);
  if (isConvex() && other.isConvex())
    result.setIsConvex(true);
  return result;
}

Mesh Mesh::getSubMesh(const Indices & simplicesIndices) const
{
  if (!simplicesIndices.check(simplices_.getSize()))
    throw InvalidArgumentException(HERE) << "Simplices indices must be in [0, " << simplices_.getSize() << "[";
  const UnsignedInteger simplexSize = getDimension() + 1;
  IndicesCollection simplices(simplicesIndices.getSize(), simplexSize);
  Sample vertices(0, getDimension());
  std::map <UnsignedInteger, UnsignedInteger> usedVertices;
  for (UnsignedInteger i = 0; i < simplicesIndices.getSize(); ++ i)
    for (UnsignedInteger j = 0; j < simplexSize; ++ j)
    {
      const UnsignedInteger vertexIndex = simplices_(simplicesIndices[i], j);
      UnsignedInteger newVertexIndex = vertices.getSize();
      if (usedVertices.count(vertexIndex))
        newVertexIndex = usedVertices.at(vertexIndex);
      else
      {
        usedVertices[vertexIndex] = newVertexIndex;
        vertices.add(vertices_[vertexIndex]);
      }
      simplices(i, j) = newVertexIndex;
    }
  const Mesh result(vertices, simplices);
  return result;
}

/* Convex flag */
void Mesh::setIsConvex(const Bool isConvex)
{
  isConvex_ = isConvex;
}

Bool Mesh::isConvex() const
{
  return isConvex_;
}

/* Method save() stores the object through the StorageManager */
void Mesh::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("dimension_", dimension_);
  adv.saveAttribute("hasBeenChecked_", hasBeenChecked_);
  adv.saveAttribute("vertices_", vertices_);
  adv.saveAttribute("simplices_", simplices_);
  adv.saveAttribute("isConvex_", isConvex_);
}

/* Method load() reloads the object from the StorageManager */
void Mesh::load(Advocate & adv)
{
  PersistentObject::load(adv);
  adv.loadAttribute("dimension_", dimension_);
  adv.loadAttribute("hasBeenChecked_", hasBeenChecked_);
  adv.loadAttribute("vertices_", vertices_);
  adv.loadAttribute("simplices_", simplices_);
  if (adv.hasAttribute("isConvex_"))
    adv.loadAttribute("isConvex_", isConvex_);
}

END_NAMESPACE_OPENTURNS
