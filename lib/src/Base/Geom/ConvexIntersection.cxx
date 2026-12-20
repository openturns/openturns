//                                               -*- C++ -*-
/**
 *  @brief Internal convex mesh intersection kernel
 *
 *  License-compatible arbitrary-dimension mesh intersection kernel used by
 *  Mesh::intersect() for full-dimensional meshes.  The convex path extracts
 *  the mesh boundary as a flat sorted facet table, converts it to a half-space
 *  description in double precision, intersects by incremental
 *  double-description clipping that maintains explicit vertex/facet incidence
 *  and edge adjacency, and triangulates by a memoized pulling recursion.
 *  A conservative numerical filter sends ambiguous cases to an exact rational
 *  fallback that reuses the combinatorial topology and the double-precision
 *  facet grouping, verifies merged coplanar groups exactly and splits wrong
 *  merges instead of trusting them.
 *
 *  The non-convex path intersects face-to-face simplex pairs with the same
 *  double-first, exact-rational-fallback clipping kernel and assembles the
 *  cells into a conforming triangulation.  Overlay vertices are identified by
 *  exact canonical provenance (the minimal input faces containing the vertex)
 *  and each cell is pull-triangulated in one global vertex order, so shared
 *  faces get identical triangulations without proximity welding.
 *
 *  References:
 *  - T. S. Motzkin, H. Raiffa, G. L. Thompson and R. M. Thrall,
 *    "The double description method", Contributions to the Theory of Games,
 *    II, Annals of Mathematics Studies 28 (1953), pp. 51-73.  Incremental
 *    vertex clipping by half-spaces.
 *  - K. Fukuda and A. Prodon, "Double description method revisited",
 *    Combinatorics and Computer Science, Lecture Notes in Computer Science
 *    1120 (1996), pp. 91-111.  Combinatorial description-vertex adjacency.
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
#include <exception>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <type_traits>
#include <unordered_map>

#include "ConvexIntersection.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Indices.hxx"
#include "openturns/IndicesCollection.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/TBBImplementation.hxx"

#ifdef OPENTURNS_HAVE_BOOST
#include <boost/multiprecision/cpp_int.hpp>
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace
{

// The double-precision path uses two scale-relative thresholds throughout:
// 100.0 * SpecFunc::ScalarEpsilon as the rounding-noise floor, below which a
// residual is treated as exact zero, and sqrt(SpecFunc::ScalarEpsilon) as the
// uncertainty threshold beyond which a double decision is trusted.  A value in
// between, or a pivot below the uncertainty threshold, returns Uncertain and
// restarts the computation in exact rational arithmetic.
enum class Sign
{
  Negative,
  Zero,
  Positive,
  Uncertain
};

enum class MatrixStatus
{
  Success,
  Singular,
  Uncertain
};

enum class DeterminantStatus
{
  Zero,
  NonZero,
  Uncertain
};

const UnsignedInteger NoIndex = std::numeric_limits<UnsignedInteger>::max();

template <typename Field>
struct HalfSpace
{
  // Coefficients c_0, ..., c_{d-1}, c_d of the inequality
  // c_0 x_0 + ... + c_{d-1} x_{d-1} + c_d >= 0.
  Collection<Field> terms;
};

template <typename Field>
struct ConvexPolytopeDescription
{
  Collection<Collection<Field>> vertices;
  Collection<Indices> activeConstraints;
  Collection<HalfSpace<Field>> constraints;
};

struct BoundaryFacet
{
  UnsignedInteger simplexIndex = 0;
  UnsignedInteger localFacetIndex = 0;
};

struct ConvexMeshTopology
{
  UnsignedInteger dimension = 0;
  UnsignedInteger vertexCount = 0;
  // Boundary facets grouped by simplex: simplex s owns the range
  // [boundaryOffsets[s], boundaryOffsets[s + 1]).
  Collection<UnsignedInteger> boundaryOffsets;
  Collection<BoundaryFacet> boundaryFacets;
};

struct DoubleGrouping
{
  Bool complete = false;
  Collection<HalfSpace<Scalar>> constraints;
  Collection<UnsignedInteger> facetConstraint;
  Collection<UnsignedInteger> groupRepresentative;
};

template <typename Field>
Field AbsValue(const Field & value)
{
  Field result = value;
  if (result < Field(0)) result = -result;
  return result;
}

inline Sign ClassifySlack(const Scalar value, const Scalar scale)
{
  const Scalar noiseTolerance = 100.0 * SpecFunc::ScalarEpsilon * scale;
  const Scalar tolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
  if (value > tolerance) return Sign::Positive;
  if (value < -tolerance) return Sign::Negative;
  if ((value >= -noiseTolerance) && (value <= noiseTolerance)) return Sign::Zero;
  return Sign::Uncertain;
}

template <typename Field>
Sign ClassifySlack(const Field & value, const Field &)
{
  if (value > Field(0)) return Sign::Positive;
  if (value < Field(0)) return Sign::Negative;
  return Sign::Zero;
}

template <typename Field>
Field EvaluateConstraint(const HalfSpace<Field> & halfSpace,
                         const Collection<Field> & point)
{
  const UnsignedInteger dimension = point.getSize();
  Field value = halfSpace.terms[dimension];
  for (UnsignedInteger i = 0; i < dimension; ++i)
    value += halfSpace.terms[i] * point[i];
  return value;
}

template <typename Field>
Field ConstraintScale(const HalfSpace<Field> & halfSpace,
                      const Collection<Field> & point)
{
  const UnsignedInteger dimension = point.getSize();
  Field scale = AbsValue(halfSpace.terms[dimension]);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    scale += AbsValue(halfSpace.terms[i]) * AbsValue(point[i]);
  return scale;
}

template <typename Field>
struct FieldConverter
{
  static Field Convert(const Scalar value)
  {
    return Field(value);
  }
};

template <>
struct FieldConverter<Scalar>
{
  static Scalar Convert(const Scalar value)
  {
    return value;
  }
};

#ifdef OPENTURNS_HAVE_BOOST
using Rational = boost::multiprecision::cpp_rational;

Rational ToRational(const Scalar value)
{
  if (!std::isfinite(value))
    throw InvalidArgumentException(HERE) << "Cannot intersect meshes with non-finite vertex coordinates";
  if (value == 0.0) return Rational(0);
  // Exact conversion of an IEEE-754 double to a dyadic rational.  std::frexp
  // takes an int exponent by specification.
  int binaryExponent = 0;
  const Scalar fraction = std::frexp(value, &binaryExponent);
  const Scalar scaledFraction = std::ldexp(fraction, 53);
  const SignedInteger integerMantissa = static_cast<SignedInteger>(scaledFraction);
  boost::multiprecision::cpp_int numerator(integerMantissa);
  boost::multiprecision::cpp_int denominator(1);
  const SignedInteger exponent = static_cast<SignedInteger>(binaryExponent) - 53;
  if (exponent >= 0) numerator <<= static_cast<Unsigned64BitsInteger>(exponent);
  else denominator <<= static_cast<Unsigned64BitsInteger>(-exponent);
  return Rational(numerator) / Rational(denominator);
}

template <>
struct FieldConverter<Rational>
{
  static Rational Convert(const Scalar value)
  {
    return ToRational(value);
  }
};
#endif

template <typename Field>
Scalar ConvertToScalar(const Field & value)
{
  return value.template convert_to<Scalar>();
}

inline Scalar ConvertToScalar(const Scalar value)
{
  return value;
}

// Flat vertex-coordinate table, converted once per precision level.
template <typename Field>
class VertexCache
{
public:
  VertexCache(const Sample & vertices)
    : dimension_(vertices.getDimension())
    , data_(vertices.getSize() * dimension_)
  {
    const Scalar * vertexData = vertices.data();
    for (UnsignedInteger vertex = 0; vertex < vertices.getSize(); ++vertex)
      for (UnsignedInteger k = 0; k < dimension_; ++k)
        data_[vertex * dimension_ + k] = FieldConverter<Field>::Convert(vertexData[vertex * dimension_ + k]);
  }

  UnsignedInteger GetDimension() const
  {
    return dimension_;
  }

  UnsignedInteger GetSize() const
  {
    return dimension_ ? data_.getSize() / dimension_ : 0;
  }

  const Field & operator()(const UnsignedInteger vertex,
                           const UnsignedInteger coordinate) const
  {
    return data_[vertex * dimension_ + coordinate];
  }

  Collection<Field> Point(const UnsignedInteger vertex) const
  {
    Collection<Field> point(dimension_);
    for (UnsignedInteger k = 0; k < dimension_; ++k)
      point[k] = (*this)(vertex, k);
    return point;
  }

private:
  UnsignedInteger dimension_ = 0;
  Collection<Field> data_;
};

template <typename Field>
MatrixStatus InvertMatrix(const Collection<Field> & matrix,
                          const UnsignedInteger size,
                          Collection<Field> & inverse)
{
  const UnsignedInteger stride = 2 * size;
  Collection<Field> a(stride * size);
  Field scale = Field(0);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    for (UnsignedInteger j = 0; j < size; ++j)
    {
      const Field entry = matrix[i * size + j];
      a[i * stride + j] = entry;
      const Field magnitude = AbsValue(entry);
      if (magnitude > scale) scale = magnitude;
      a[i * stride + size + j] = (i == j) ? Field(1) : Field(0);
    }
  }
  if (scale == Field(0)) return MatrixStatus::Singular;

  for (UnsignedInteger k = 0; k < size; ++k)
  {
    UnsignedInteger pivotRow = k;
    Field best = AbsValue(a[k * stride + k]);
    for (UnsignedInteger i = k + 1; i < size; ++i)
    {
      const Field candidate = AbsValue(a[i * stride + k]);
      if (candidate > best)
      {
        best = candidate;
        pivotRow = i;
      }
    }
    if constexpr (std::is_same<Field, Scalar>::value)
    {
      const Scalar tolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
      if (best <= tolerance) return MatrixStatus::Uncertain;
    }
    else
    {
      if (best == Field(0)) return MatrixStatus::Singular;
    }
    if (pivotRow != k)
      for (UnsignedInteger j = 0; j < stride; ++j)
        std::swap(a[k * stride + j], a[pivotRow * stride + j]);
    const Field pivot = a[k * stride + k];
    for (UnsignedInteger j = 0; j < stride; ++j)
      a[k * stride + j] /= pivot;
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      if (i == k) continue;
      const Field factor = a[i * stride + k];
      if (factor == Field(0)) continue;
      for (UnsignedInteger j = 0; j < stride; ++j)
        a[i * stride + j] -= factor * a[k * stride + j];
    }
  }
  inverse = Collection<Field>(size * size);
  for (UnsignedInteger i = 0; i < size; ++i)
    for (UnsignedInteger j = 0; j < size; ++j)
      inverse[i * size + j] = a[i * stride + size + j];
  return MatrixStatus::Success;
}

template <typename Field>
MatrixStatus ComputeRank(const Collection<Collection<Field>> & rows,
                         const UnsignedInteger dimension,
                         UnsignedInteger & rank)
{
  const UnsignedInteger rowCount = rows.getSize();
  if ((rowCount == 0) || (dimension == 0))
  {
    rank = 0;
    return MatrixStatus::Success;
  }
  Collection<Field> a(rowCount * dimension);
  Field scale = Field(0);
  for (UnsignedInteger i = 0; i < rowCount; ++i)
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const Field entry = rows[i][j];
      a[i * dimension + j] = entry;
      const Field magnitude = AbsValue(entry);
      if (magnitude > scale) scale = magnitude;
    }
  if (scale == Field(0))
  {
    rank = 0;
    return MatrixStatus::Success;
  }
  Scalar noiseTolerance = 0.0;
  Scalar uncertaintyTolerance = 0.0;
  if constexpr (std::is_same<Field, Scalar>::value)
  {
    noiseTolerance = 100.0 * SpecFunc::ScalarEpsilon * scale;
    uncertaintyTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
  }
  rank = 0;
  for (UnsignedInteger col = 0; (col < dimension) && (rank < rowCount); ++col)
  {
    UnsignedInteger pivotRow = rank;
    Field best = AbsValue(a[rank * dimension + col]);
    for (UnsignedInteger i = rank + 1; i < rowCount; ++i)
    {
      const Field candidate = AbsValue(a[i * dimension + col]);
      if (candidate > best)
      {
        best = candidate;
        pivotRow = i;
      }
    }
    if constexpr (std::is_same<Field, Scalar>::value)
    {
      if (best <= noiseTolerance) continue;
      if (best <= uncertaintyTolerance) return MatrixStatus::Uncertain;
    }
    else
    {
      if (best == Field(0)) continue;
    }
    if (pivotRow != rank)
      for (UnsignedInteger j = 0; j < dimension; ++j)
        std::swap(a[rank * dimension + j], a[pivotRow * dimension + j]);
    const Field pivot = a[rank * dimension + col];
    for (UnsignedInteger i = rank + 1; i < rowCount; ++i)
    {
      const Field factor = a[i * dimension + col] / pivot;
      if (factor == Field(0)) continue;
      for (UnsignedInteger j = col; j < dimension; ++j)
        a[i * dimension + j] -= factor * a[rank * dimension + j];
    }
    ++rank;
  }
  return MatrixStatus::Success;
}

Bool ContainsIndex(const Indices & sortedIndices,
                   const UnsignedInteger value)
{
  return std::binary_search(sortedIndices.begin(), sortedIndices.end(), value);
}

Bool ContainsAll(const Indices & superset,
                 const Indices & subset)
{
  if (subset.getSize() > superset.getSize()) return false;
  UnsignedInteger i = 0;
  UnsignedInteger j = 0;
  while ((i < subset.getSize()) && (j < superset.getSize()))
  {
    if (subset[i] == superset[j])
    {
      ++i;
      ++j;
    }
    else if (subset[i] > superset[j])
      ++j;
    else
      return false;
  }
  return i == subset.getSize();
}

Indices IntersectSorted(const Indices & first,
                        const Indices & second)
{
  Indices result(0);
  UnsignedInteger i = 0;
  UnsignedInteger j = 0;
  while ((i < first.getSize()) && (j < second.getSize()))
  {
    if (first[i] == second[j])
    {
      result.add(first[i]);
      ++i;
      ++j;
    }
    else if (first[i] < second[j])
      ++i;
    else
      ++j;
  }
  return result;
}

Indices UnionSorted(const Indices & first,
                    const Indices & second)
{
  Indices result(0);
  UnsignedInteger i = 0;
  UnsignedInteger j = 0;
  while ((i < first.getSize()) || (j < second.getSize()))
  {
    if (j == second.getSize())
    {
      result.add(first[i]);
      ++i;
    }
    else if (i == first.getSize())
    {
      result.add(second[j]);
      ++j;
    }
    else if (first[i] < second[j])
    {
      result.add(first[i]);
      ++i;
    }
    else if (second[j] < first[i])
    {
      result.add(second[j]);
      ++j;
    }
    else
    {
      result.add(first[i]);
      ++i;
      ++j;
    }
  }
  return result;
}

template <typename Field>
Collection<Field> NormalizeTerms(const Collection<Field> & terms)
{
  const UnsignedInteger size = terms.getSize();
  UnsignedInteger pivot = 0;
  while ((pivot < size) && (terms[pivot] == Field(0)))
    ++pivot;
  if (pivot == size)
    throw InvalidArgumentException(HERE) << "Convex mesh produced a zero boundary inequality";
  const Field magnitude = AbsValue(terms[pivot]);
  Collection<Field> normalized(size);
  for (UnsignedInteger k = 0; k < size; ++k)
    normalized[k] = terms[k] / magnitude;
  return normalized;
}

struct FacetSortEntry
{
  UnsignedInteger key0 = 0;
  UnsignedInteger key1 = 0;
  UnsignedInteger key2 = 0;
  UnsignedInteger code = 0;
};

Bool FacetKeyEqual(const FacetSortEntry & left,
                   const FacetSortEntry & right,
                   const UnsignedInteger dimension)
{
  if (left.key0 != right.key0) return false;
  if ((dimension >= 2) && (left.key1 != right.key1)) return false;
  if ((dimension >= 3) && (left.key2 != right.key2)) return false;
  return true;
}

UnsignedInteger FacetKeyValue(const FacetSortEntry & entry,
                              const UnsignedInteger keyIndex)
{
  if (keyIndex == 0) return entry.key0;
  if (keyIndex == 1) return entry.key1;
  return entry.key2;
}

// Linear-time facet extraction for dimensions 1 to 3.  The facet keys are
// sorted by a stable least-significant-digit counting sort over the vertex
// indices instead of the comparison sort used in higher dimensions.  The
// boundary facets are emitted in the same order as the generic path (by
// simplex index, then by omitted vertex descending) so the public result and
// the exact-rational fallback keep their deterministic ordering.
ConvexMeshTopology BuildMeshTopologySmallDimension(const Mesh & mesh)
{
  const UnsignedInteger dimension = mesh.getDimension();
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();

  ConvexMeshTopology topology;
  topology.dimension = dimension;
  topology.vertexCount = mesh.getVertices().getSize();

  const UnsignedInteger entryCount = simplicesNumber * simplexSize;
  Collection<FacetSortEntry> entries(entryCount);
  UnsignedInteger maxVertex = 0;
  UnsignedInteger entryIndex = 0;
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
    UnsignedInteger originalRow[4] = {0, 0, 0, 0};
    UnsignedInteger sortedRow[4] = {0, 0, 0, 0};
    for (UnsignedInteger j = 0; j < simplexSize; ++j)
    {
      originalRow[j] = simplexRow[j];
      sortedRow[j] = simplexRow[j];
    }
    for (UnsignedInteger j = 1; j < simplexSize; ++j)
    {
      const UnsignedInteger value = sortedRow[j];
      UnsignedInteger position = j;
      while ((position > 0) && (sortedRow[position - 1] > value))
      {
        sortedRow[position] = sortedRow[position - 1];
        --position;
      }
      sortedRow[position] = value;
    }
    for (UnsignedInteger j = 1; j < simplexSize; ++j)
      if (sortedRow[j] == sortedRow[j - 1])
        throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;
    if (sortedRow[simplexSize - 1] > maxVertex)
      maxVertex = sortedRow[simplexSize - 1];

    for (UnsignedInteger skipped = 0; skipped < simplexSize; ++skipped)
    {
      const UnsignedInteger omittedVertex = sortedRow[skipped];
      UnsignedInteger localFacet = 0;
      while (originalRow[localFacet] != omittedVertex)
        ++localFacet;
      FacetSortEntry entry;
      UnsignedInteger keyPosition = 0;
      for (UnsignedInteger j = 0; j < simplexSize; ++j)
      {
        if (j == skipped) continue;
        if (keyPosition == 0) entry.key0 = sortedRow[j];
        else if (keyPosition == 1) entry.key1 = sortedRow[j];
        else entry.key2 = sortedRow[j];
        ++keyPosition;
      }
      // dimension <= 3: skipped and localFacet each fit in two bits.
      entry.code = (simplexIndex << 4) | (skipped << 2) | localFacet;
      entries[entryIndex++] = entry;
    }
  }

  Collection<FacetSortEntry> buffer(entryCount);
  Collection<UnsignedInteger> counts(maxVertex + 2, 0);
  Collection<FacetSortEntry> * source = &entries;
  Collection<FacetSortEntry> * destination = &buffer;
  for (UnsignedInteger pass = 0; pass < dimension; ++pass)
  {
    const UnsignedInteger keyIndex = dimension - 1 - pass;
    std::fill(counts.begin(), counts.end(), 0);
    for (UnsignedInteger i = 0; i < entryCount; ++i)
      ++counts[FacetKeyValue((*source)[i], keyIndex) + 1];
    for (UnsignedInteger i = 1; i < counts.getSize(); ++i)
      counts[i] += counts[i - 1];
    for (UnsignedInteger i = 0; i < entryCount; ++i)
    {
      const FacetSortEntry & entry = (*source)[i];
      const UnsignedInteger key = FacetKeyValue(entry, keyIndex);
      (*destination)[counts[key]++] = entry;
    }
    std::swap(source, destination);
  }

  Collection<UnsignedInteger> boundarySlot(simplicesNumber * simplexSize, NoIndex);
  for (UnsignedInteger begin = 0; begin < entryCount;)
  {
    UnsignedInteger end = begin + 1;
    while ((end < entryCount) && FacetKeyEqual((*source)[begin], (*source)[end], dimension))
      ++end;
    const UnsignedInteger count = end - begin;
    if (count > 2)
      throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
    if (count == 1)
    {
      const UnsignedInteger code = (*source)[begin].code;
      const UnsignedInteger simplexIndex = code >> 4;
      const UnsignedInteger skipped = (code >> 2) & 3;
      const UnsignedInteger localFacet = code & 3;
      boundarySlot[simplexIndex * simplexSize + skipped] = localFacet;
    }
    begin = end;
  }

  topology.boundaryOffsets = Collection<UnsignedInteger>(simplicesNumber + 1, 0);
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    UnsignedInteger boundaryCount = 0;
    for (UnsignedInteger skipped = 0; skipped < simplexSize; ++skipped)
      if (boundarySlot[simplexIndex * simplexSize + skipped] != NoIndex)
        ++boundaryCount;
    topology.boundaryOffsets[simplexIndex + 1] = boundaryCount;
  }
  for (UnsignedInteger simplexIndex = 1; simplexIndex <= simplicesNumber; ++simplexIndex)
    topology.boundaryOffsets[simplexIndex] += topology.boundaryOffsets[simplexIndex - 1];
  const UnsignedInteger boundaryFacetCount = topology.boundaryOffsets[simplicesNumber];
  topology.boundaryFacets = Collection<BoundaryFacet>(boundaryFacetCount);
  Collection<UnsignedInteger> cursor(topology.boundaryOffsets);
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    for (UnsignedInteger position = simplexSize; position > 0; --position)
    {
      const UnsignedInteger skipped = position - 1;
      const UnsignedInteger localFacet = boundarySlot[simplexIndex * simplexSize + skipped];
      if (localFacet == NoIndex) continue;
      BoundaryFacet facet;
      facet.simplexIndex = simplexIndex;
      facet.localFacetIndex = localFacet;
      topology.boundaryFacets[cursor[simplexIndex]++] = facet;
    }
  }
  return topology;
}

ConvexMeshTopology BuildMeshTopology(const Mesh & mesh)
{
  const UnsignedInteger dimension = mesh.getDimension();
  if ((dimension >= 1) && (dimension <= 3))
    return BuildMeshTopologySmallDimension(mesh);
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();

  ConvexMeshTopology topology;
  topology.dimension = dimension;
  topology.vertexCount = mesh.getVertices().getSize();

  Collection<BoundaryFacet> rawBoundary(0);
  {
    // The facet key is a sorted subset of the sorted simplex vertices.  Rather
    // than storing M facet keys, store the sorted simplex rows and one packed
    // entry per (simplex, omitted vertex) pair.
    Collection<UnsignedInteger> sortedVertices(simplicesNumber * simplexSize);
    UnsignedInteger skipBits = 1;
    while ((UnsignedInteger(1) << skipBits) < simplexSize)
      ++skipBits;
    const UnsignedInteger skipMask = (UnsignedInteger(1) << skipBits) - 1;
    Collection<UnsignedInteger> entries(simplicesNumber * simplexSize);
    for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
    {
      const UnsignedInteger rowOffset = simplexIndex * simplexSize;
      for (UnsignedInteger j = 0; j < simplexSize; ++j)
        sortedVertices[rowOffset + j] = simplices(simplexIndex, j);
      UnsignedInteger * row = &sortedVertices[rowOffset];
      std::sort(row, row + simplexSize);
      for (UnsignedInteger j = 1; j < simplexSize; ++j)
        if (row[j] == row[j - 1])
          throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;
      for (UnsignedInteger skipped = 0; skipped < simplexSize; ++skipped)
        entries[rowOffset + skipped] = (simplexIndex << skipBits) | skipped;
    }

    const UnsignedInteger * sortedData = &sortedVertices[0];
    const auto facetLess = [&](const UnsignedInteger leftCode, const UnsignedInteger rightCode)
    {
      const UnsignedInteger leftSimplex = leftCode >> skipBits;
      const UnsignedInteger leftSkip = leftCode & skipMask;
      const UnsignedInteger rightSimplex = rightCode >> skipBits;
      const UnsignedInteger rightSkip = rightCode & skipMask;
      const UnsignedInteger * leftRow = sortedData + leftSimplex * simplexSize;
      const UnsignedInteger * rightRow = sortedData + rightSimplex * simplexSize;
      UnsignedInteger leftPosition = 0;
      UnsignedInteger rightPosition = 0;
      for (UnsignedInteger k = 0; k < dimension; ++k)
      {
        if (leftPosition == leftSkip) ++leftPosition;
        if (rightPosition == rightSkip) ++rightPosition;
        const UnsignedInteger leftValue = leftRow[leftPosition++];
        const UnsignedInteger rightValue = rightRow[rightPosition++];
        if (leftValue < rightValue) return true;
        if (leftValue > rightValue) return false;
      }
      return false;
    };
    const auto facetEqual = [&](const UnsignedInteger leftCode, const UnsignedInteger rightCode)
    {
      const UnsignedInteger leftSimplex = leftCode >> skipBits;
      const UnsignedInteger leftSkip = leftCode & skipMask;
      const UnsignedInteger rightSimplex = rightCode >> skipBits;
      const UnsignedInteger rightSkip = rightCode & skipMask;
      const UnsignedInteger * leftRow = sortedData + leftSimplex * simplexSize;
      const UnsignedInteger * rightRow = sortedData + rightSimplex * simplexSize;
      UnsignedInteger leftPosition = 0;
      UnsignedInteger rightPosition = 0;
      for (UnsignedInteger k = 0; k < dimension; ++k)
      {
        if (leftPosition == leftSkip) ++leftPosition;
        if (rightPosition == rightSkip) ++rightPosition;
        const UnsignedInteger leftValue = leftRow[leftPosition++];
        const UnsignedInteger rightValue = rightRow[rightPosition++];
        if (leftValue != rightValue) return false;
      }
      return true;
    };
    std::sort(entries.begin(), entries.end(), facetLess);
    const UnsignedInteger entryCount = entries.getSize();
    for (UnsignedInteger begin = 0; begin < entryCount;)
    {
      UnsignedInteger end = begin + 1;
      while ((end < entryCount) && facetEqual(entries[begin], entries[end]))
        ++end;
      const UnsignedInteger count = end - begin;
      if (count > 2)
        throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
      if (count == 1)
      {
        const UnsignedInteger simplexIndex = entries[begin] >> skipBits;
        const UnsignedInteger skipPosition = entries[begin] & skipMask;
        const UnsignedInteger vertex = sortedData[simplexIndex * simplexSize + skipPosition];
        UnsignedInteger localFacet = 0;
        while (simplices(simplexIndex, localFacet) != vertex)
          ++localFacet;
        BoundaryFacet facet;
        facet.simplexIndex = simplexIndex;
        facet.localFacetIndex = localFacet;
        rawBoundary.add(facet);
      }
      begin = end;
    }
  }

  // Counting sort the boundary facets by simplex index so that each simplex
  // range owns its boundary facets contiguously.
  Collection<UnsignedInteger> offsets(simplicesNumber + 1, 0);
  for (UnsignedInteger b = 0; b < rawBoundary.getSize(); ++b)
    ++offsets[rawBoundary[b].simplexIndex + 1];
  for (UnsignedInteger s = 1; s <= simplicesNumber; ++s)
    offsets[s] += offsets[s - 1];
  Collection<UnsignedInteger> cursor(offsets);
  topology.boundaryFacets = Collection<BoundaryFacet>(rawBoundary.getSize());
  for (UnsignedInteger b = 0; b < rawBoundary.getSize(); ++b)
  {
    const UnsignedInteger simplexIndex = rawBoundary[b].simplexIndex;
    topology.boundaryFacets[cursor[simplexIndex]++] = rawBoundary[b];
  }
  topology.boundaryOffsets = offsets;
  return topology;
}

template <typename Field>
class PointHashTable
{
public:
  PointHashTable()
    : slots_(16, 0)
  {
  }

  Bool Find(const Collection<Collection<Field>> & points,
            const Collection<Field> & point,
            UnsignedInteger & foundIndex) const
  {
    const UnsignedInteger mask = slots_.getSize() - 1;
    UnsignedInteger position = HashPoint(point) & mask;
    while (slots_[position] != 0)
    {
      const UnsignedInteger candidate = slots_[position] - 1;
      if (points[candidate] == point)
      {
        foundIndex = candidate;
        return true;
      }
      position = (position + 1) & mask;
    }
    return false;
  }

  void Insert(const Collection<Collection<Field>> & points,
              const UnsignedInteger index)
  {
    if ((count_ + 1) * 10 >= slots_.getSize() * 7)
      Rehash(points, 2 * slots_.getSize());
    const UnsignedInteger mask = slots_.getSize() - 1;
    UnsignedInteger position = HashPoint(points[index]) & mask;
    while (slots_[position] != 0)
      position = (position + 1) & mask;
    slots_[position] = index + 1;
    ++count_;
  }

private:
  static std::size_t HashPoint(const Collection<Field> & point)
  {
    std::size_t result = 1469598103934665603ULL;
    for (UnsignedInteger k = 0; k < point.getSize(); ++k)
    {
      const std::size_t valueHash = std::hash<Field>()(point[k]);
      result ^= valueHash + 0x9e3779b97f4a7c15ULL + (result << 6) + (result >> 2);
    }
    return result;
  }

  void Rehash(const Collection<Collection<Field>> & points,
              const UnsignedInteger newCapacity)
  {
    Collection<UnsignedInteger> newSlots(newCapacity, 0);
    const UnsignedInteger mask = newCapacity - 1;
    for (UnsignedInteger position = 0; position < slots_.getSize(); ++position)
    {
      if (slots_[position] == 0) continue;
      const UnsignedInteger index = slots_[position] - 1;
      UnsignedInteger destination = HashPoint(points[index]) & mask;
      while (newSlots[destination] != 0)
        destination = (destination + 1) & mask;
      newSlots[destination] = index + 1;
    }
    slots_ = newSlots;
  }

  Collection<UnsignedInteger> slots_;
  UnsignedInteger count_ = 0;
};

MatrixStatus BuildDoubleConstraints(const Mesh & mesh,
                                    const ConvexMeshTopology & topology,
                                    const VertexCache<Scalar> & vertexCache,
                                    DoubleGrouping & grouping)
{
  const UnsignedInteger dimension = topology.dimension;
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();
  const UnsignedInteger boundaryFacetCount = topology.boundaryFacets.getSize();

  grouping.complete = false;
  grouping.constraints = Collection<HalfSpace<Scalar>>();
  grouping.facetConstraint = Collection<UnsignedInteger>(boundaryFacetCount, NoIndex);
  grouping.groupRepresentative = Collection<UnsignedInteger>();

  // Quantized-key open-addressing table over the normalized double
  // constraints.  One entry per unique facet group plus a linked list for the
  // rare case of two groups sharing the same quantized cell.
  const Scalar quantizationScale = 1099511627776.0;
  const Scalar mergeTolerance = 1024.0 * SpecFunc::ScalarEpsilon;
  Collection<UnsignedInteger> table(16, NoIndex);
  Collection<SignedInteger> quantizedKeys(0);
  Collection<Scalar> storedNormalized(0);
  Collection<UnsignedInteger> nextGroup(0);

  const auto hashQuantized = [&](const SignedInteger * key)
  {
    std::size_t result = 1469598103934665603ULL;
    for (UnsignedInteger k = 0; k < simplexSize; ++k)
    {
      const std::size_t valueHash = std::hash<SignedInteger>()(key[k]);
      result ^= valueHash + 0x9e3779b97f4a7c15ULL + (result << 6) + (result >> 2);
    }
    return result;
  };

  const auto rebuildTable = [&](const UnsignedInteger newCapacity)
  {
    Collection<UnsignedInteger> newTable(newCapacity, NoIndex);
    const UnsignedInteger mask = newCapacity - 1;
    const UnsignedInteger groups = nextGroup.getSize();
    for (UnsignedInteger g = 0; g < groups; ++g)
      nextGroup[g] = NoIndex;
    for (UnsignedInteger g = 0; g < groups; ++g)
    {
      const SignedInteger * key = &quantizedKeys[0] + g * simplexSize;
      UnsignedInteger position = hashQuantized(key) & mask;
      while (newTable[position] != NoIndex)
      {
        const UnsignedInteger head = newTable[position];
        const SignedInteger * headKey = &quantizedKeys[0] + head * simplexSize;
        Bool sameKey = true;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          if (headKey[k] != key[k])
          {
            sameKey = false;
            break;
          }
        if (sameKey) break;
        position = (position + 1) & mask;
      }
      if (newTable[position] == NoIndex)
        newTable[position] = g;
      else
      {
        nextGroup[g] = newTable[position];
        newTable[position] = g;
      }
    }
    table = newTable;
  };

  Collection<Scalar> matrix(simplexSize * simplexSize);
  Collection<Scalar> inverse;
  Collection<Scalar> rawTerms(simplexSize);
  Collection<Scalar> normalized(simplexSize);
  Collection<SignedInteger> quantizedKey(simplexSize);

  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
    const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
    if (begin == end) continue;

    for (UnsignedInteger row = 0; row < dimension; ++row)
      for (UnsignedInteger column = 0; column < simplexSize; ++column)
        matrix[row * simplexSize + column] = vertexCache(simplices(simplexIndex, column), row);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
      matrix[dimension * simplexSize + column] = 1.0;

    const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse);
    if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (inversionStatus == MatrixStatus::Singular)
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
    {
      const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
      Scalar magnitude = 0.0;
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        rawTerms[k] = inverse[localFacet * simplexSize + k];
        magnitude = std::max(magnitude, AbsValue(rawTerms[k]));
      }
      if (!(magnitude > 0.0))
        throw InvalidArgumentException(HERE) << "Convex mesh produced a zero boundary inequality";
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        normalized[k] = rawTerms[k] / magnitude;
        quantizedKey[k] = static_cast<SignedInteger>(std::llround(normalized[k] * quantizationScale));
      }

      if ((nextGroup.getSize() + 1) * 10 >= table.getSize() * 7)
        rebuildTable(2 * table.getSize());
      const UnsignedInteger mask = table.getSize() - 1;
      UnsignedInteger position = hashQuantized(&quantizedKey[0]) & mask;
      UnsignedInteger foundGroup = NoIndex;
      while (true)
      {
        if (table[position] == NoIndex)
        {
          const UnsignedInteger newGroup = nextGroup.getSize();
          HalfSpace<Scalar> halfSpace;
          halfSpace.terms = rawTerms;
          quantizedKeys.add(quantizedKey);
          storedNormalized.add(normalized);
          nextGroup.add(NoIndex);
          grouping.constraints.add(halfSpace);
          grouping.groupRepresentative.add(facetIndex);
          table[position] = newGroup;
          grouping.facetConstraint[facetIndex] = newGroup;
          break;
        }
        const UnsignedInteger head = table[position];
        const SignedInteger * headKey = &quantizedKeys[0] + head * simplexSize;
        Bool sameKey = true;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          if (headKey[k] != quantizedKey[k])
          {
            sameKey = false;
            break;
          }
        if (!sameKey)
        {
          position = (position + 1) & mask;
          continue;
        }
        for (UnsignedInteger candidate = head; candidate != NoIndex; candidate = nextGroup[candidate])
        {
          const Scalar * stored = &storedNormalized[0] + candidate * simplexSize;
          Scalar maximumDifference = 0.0;
          for (UnsignedInteger k = 0; k < simplexSize; ++k)
            maximumDifference = std::max(maximumDifference, AbsValue(stored[k] - normalized[k]));
          if (maximumDifference <= mergeTolerance)
          {
            foundGroup = candidate;
            break;
          }
        }
        if (foundGroup != NoIndex)
        {
          grouping.facetConstraint[facetIndex] = foundGroup;
        }
        else
        {
          const UnsignedInteger newGroup = nextGroup.getSize();
          HalfSpace<Scalar> halfSpace;
          halfSpace.terms = rawTerms;
          quantizedKeys.add(quantizedKey);
          storedNormalized.add(normalized);
          nextGroup.add(head);
          grouping.constraints.add(halfSpace);
          grouping.groupRepresentative.add(facetIndex);
          table[position] = newGroup;
          grouping.facetConstraint[facetIndex] = newGroup;
        }
        break;
      }
    }
  }
  grouping.complete = true;
  return MatrixStatus::Success;
}

template <typename Field>
MatrixStatus BuildRationalConstraints(const Mesh & mesh,
                                      const ConvexMeshTopology & topology,
                                      const VertexCache<Field> & vertexCache,
                                      const DoubleGrouping * grouping,
                                      Collection<HalfSpace<Field>> & constraints,
                                      Collection<UnsignedInteger> & facetConstraint)
{
  const UnsignedInteger dimension = topology.dimension;
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();
  const UnsignedInteger boundaryFacetCount = topology.boundaryFacets.getSize();
  const UnsignedInteger vertexCount = topology.vertexCount;

  constraints = Collection<HalfSpace<Field>>();
  facetConstraint = Collection<UnsignedInteger>(boundaryFacetCount, NoIndex);

  std::map<Collection<Field>, UnsignedInteger> uniqueByNormalizedTerms;
  const auto addConstraint = [&](const Collection<Field> & rawTerms)
  {
    const Collection<Field> normalized = NormalizeTerms(rawTerms);
    const auto found = uniqueByNormalizedTerms.find(normalized);
    if (found != uniqueByNormalizedTerms.end())
      return found->second;
    const UnsignedInteger newIndex = constraints.getSize();
    HalfSpace<Field> halfSpace;
    halfSpace.terms = normalized;
    constraints.add(halfSpace);
    uniqueByNormalizedTerms.emplace(normalized, newIndex);
    return newIndex;
  };

  Collection<Field> matrix(simplexSize * simplexSize);
  Collection<Field> inverse;
  Collection<Field> rawTerms(simplexSize);
  const auto fillMatrix = [&](const UnsignedInteger simplexIndex)
  {
    for (UnsignedInteger row = 0; row < dimension; ++row)
      for (UnsignedInteger column = 0; column < simplexSize; ++column)
        matrix[row * simplexSize + column] = vertexCache(simplices(simplexIndex, column), row);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
      matrix[dimension * simplexSize + column] = Field(1);
  };

  const Bool useGrouping = (grouping != nullptr) && grouping->complete;
  if (useGrouping)
  {
    const UnsignedInteger groupCount = grouping->groupRepresentative.getSize();
    Collection<UnsignedInteger> groupConstraint(groupCount, NoIndex);

    // Recompute exact coefficients only for one representative facet per
    // double-precision constraint group.  All facets of one simplex share the
    // same inverse matrix, so invert each needed simplex only once.
    for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
    {
      const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
      const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
      Bool hasRepresentative = false;
      for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
      {
        const UnsignedInteger group = grouping->facetConstraint[facetIndex];
        if ((group < groupCount) && (grouping->groupRepresentative[group] == facetIndex))
        {
          hasRepresentative = true;
          break;
        }
      }
      if (!hasRepresentative) continue;

      fillMatrix(simplexIndex);
      const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse);
      if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
      if (inversionStatus == MatrixStatus::Singular)
        throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

      for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
      {
        const UnsignedInteger group = grouping->facetConstraint[facetIndex];
        if ((group >= groupCount) || (grouping->groupRepresentative[group] != facetIndex)) continue;
        const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          rawTerms[k] = inverse[localFacet * simplexSize + k];
        groupConstraint[group] = addConstraint(rawTerms);
      }
    }
    for (UnsignedInteger group = 0; group < groupCount; ++group)
      if (groupConstraint[group] == NoIndex)
        throw InternalException(HERE) << "Missing representative facet for a convex mesh constraint group";

    // Group the boundary facets by their double-precision group so that exact
    // coplanarity verification can cache vertex evaluations within each group.
    Collection<UnsignedInteger> groupOffsets(groupCount + 1, 0);
    for (UnsignedInteger facetIndex = 0; facetIndex < boundaryFacetCount; ++facetIndex)
      ++groupOffsets[grouping->facetConstraint[facetIndex] + 1];
    for (UnsignedInteger group = 1; group <= groupCount; ++group)
      groupOffsets[group] += groupOffsets[group - 1];
    Collection<UnsignedInteger> groupFacets(boundaryFacetCount);
    Collection<UnsignedInteger> cursor(groupOffsets);
    for (UnsignedInteger facetIndex = 0; facetIndex < boundaryFacetCount; ++facetIndex)
    {
      const UnsignedInteger group = grouping->facetConstraint[facetIndex];
      groupFacets[cursor[group]++] = facetIndex;
    }

    Collection<Field> cachedValue(vertexCount);
    Collection<UnsignedInteger> cachedStamp(vertexCount, 0);
    UnsignedInteger stamp = 0;
    for (UnsignedInteger group = 0; group < groupCount; ++group)
    {
      ++stamp;
      if (stamp == 0)
      {
        cachedStamp = Collection<UnsignedInteger>(vertexCount, 0);
        stamp = 1;
      }
      const HalfSpace<Field> & representative = constraints[groupConstraint[group]];
      const auto vertexValue = [&](const UnsignedInteger vertex) -> const Field &
      {
        if (cachedStamp[vertex] != stamp)
        {
          Field value = representative.terms[dimension];
          for (UnsignedInteger k = 0; k < dimension; ++k)
            value += representative.terms[k] * vertexCache(vertex, k);
          cachedValue[vertex] = value;
          cachedStamp[vertex] = stamp;
        }
        return cachedValue[vertex];
      };
      for (UnsignedInteger index = groupOffsets[group]; index < groupOffsets[group + 1]; ++index)
      {
        const UnsignedInteger facetIndex = groupFacets[index];
        const BoundaryFacet & facet = topology.boundaryFacets[facetIndex];
        const UnsignedInteger simplexIndex = facet.simplexIndex;
        Bool valid = true;
        for (UnsignedInteger j = 0; j < simplexSize; ++j)
        {
          if (j == facet.localFacetIndex) continue;
          const UnsignedInteger vertex = simplices(simplexIndex, j);
          if (vertexValue(vertex) != Field(0))
          {
            valid = false;
            break;
          }
        }
        if (valid)
        {
          const UnsignedInteger excluded = simplices(simplexIndex, facet.localFacetIndex);
          if (!(vertexValue(excluded) > Field(0)))
            valid = false;
        }
        if (valid)
          facetConstraint[facetIndex] = groupConstraint[group];
      }
    }

    // Any facet whose double-precision group was not exactly coplanar with the
    // representative (wrong quantization merge) gets its own exact constraint.
    for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
    {
      const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
      const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
      Bool needsSplit = false;
      for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
        if (facetConstraint[facetIndex] == NoIndex)
        {
          needsSplit = true;
          break;
        }
      if (!needsSplit) continue;

      fillMatrix(simplexIndex);
      const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse);
      if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
      if (inversionStatus == MatrixStatus::Singular)
        throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

      for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
      {
        if (facetConstraint[facetIndex] != NoIndex) continue;
        const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          rawTerms[k] = inverse[localFacet * simplexSize + k];
        facetConstraint[facetIndex] = addConstraint(rawTerms);
      }
    }
    return MatrixStatus::Success;
  }

  // No reliable double-precision grouping (the double inversion itself was
  // ambiguous): reconstruct all exact constraints from the shared topology.
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
    const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
    if (begin == end) continue;

    fillMatrix(simplexIndex);
    const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse);
    if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (inversionStatus == MatrixStatus::Singular)
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
    {
      const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
        rawTerms[k] = inverse[localFacet * simplexSize + k];
      facetConstraint[facetIndex] = addConstraint(rawTerms);
    }
  }
  return MatrixStatus::Success;
}

template <typename Field>
MatrixStatus BuildExtremeVertices(const Mesh & mesh,
                                  const ConvexMeshTopology & topology,
                                  const VertexCache<Field> & vertexCache,
                                  const Collection<HalfSpace<Field>> & constraints,
                                  const Collection<UnsignedInteger> & facetConstraint,
                                  ConvexPolytopeDescription<Field> & description)
{
  const UnsignedInteger dimension = topology.dimension;
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();
  const UnsignedInteger vertexCount = topology.vertexCount;
  const UnsignedInteger constraintCount = constraints.getSize();

  description.vertices = Collection<Collection<Field>>();
  description.activeConstraints = Collection<Indices>();

  Collection<Indices> vertexIncidence(vertexCount);
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
    const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
    {
      const UnsignedInteger constraintIndex = facetConstraint[facetIndex];
      const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
      for (UnsignedInteger j = 0; j < simplexSize; ++j)
      {
        if (j == localFacet) continue;
        vertexIncidence[simplices(simplexIndex, j)].add(constraintIndex);
      }
    }
  }
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    Indices & incidence = vertexIncidence[vertex];
    if (!incidence.getSize()) continue;
    std::sort(incidence.begin(), incidence.end());
    Indices uniqueIncidence(0);
    for (UnsignedInteger k = 0; k < incidence.getSize(); ++k)
      if ((k == 0) || (incidence[k] != incidence[k - 1]))
        uniqueIncidence.add(incidence[k]);
    incidence = uniqueIncidence;
  }

  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    const Indices & incidence = vertexIncidence[vertex];
    if (!incidence.getSize()) continue;

    Collection<Collection<Field>> normalRows(incidence.getSize());
    for (UnsignedInteger c = 0; c < incidence.getSize(); ++c)
    {
      Collection<Field> normal(dimension);
      const HalfSpace<Field> & halfSpace = constraints[incidence[c]];
      for (UnsignedInteger k = 0; k < dimension; ++k)
        normal[k] = halfSpace.terms[k];
      normalRows[c] = normal;
    }
    UnsignedInteger rank = 0;
    const MatrixStatus rankStatus = ComputeRank(normalRows, dimension, rank);
    if (rankStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (rank < dimension) continue;

    const Collection<Field> point = vertexCache.Point(vertex);
    Indices activeConstraints(0);
    for (UnsignedInteger c = 0; c < constraintCount; ++c)
    {
      const HalfSpace<Field> & halfSpace = constraints[c];
      const Field value = EvaluateConstraint(halfSpace, point);
      if constexpr (std::is_same<Field, Scalar>::value)
      {
        const Scalar scalarValue = ConvertToScalar(value);
        const Scalar scale = ConstraintScale(halfSpace, point);
        const Scalar magnitude = AbsValue(scalarValue);
        const Scalar noiseTolerance = 100.0 * SpecFunc::ScalarEpsilon * scale;
        const Scalar filterTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
        if (magnitude <= noiseTolerance)
          activeConstraints.add(c);
        else if (scalarValue > filterTolerance)
          continue;
        else
          return MatrixStatus::Uncertain;
      }
      else
      {
        if (value > Field(0)) continue;
        if (value < Field(0))
          throw InvalidArgumentException(HERE) << "Mesh flagged as convex violates a boundary facet inequality at vertex " << vertex;
        activeConstraints.add(c);
      }
    }
    description.vertices.add(point);
    description.activeConstraints.add(activeConstraints);
  }
  return MatrixStatus::Success;
}

void InsertSortedUnique(Indices & sortedIndices,
                        const UnsignedInteger value)
{
  const UnsignedInteger size = sortedIndices.getSize();
  if (size == 0)
  {
    sortedIndices.add(value);
    return;
  }
  if (sortedIndices[size - 1] < value)
  {
    sortedIndices.add(value);
    return;
  }
  const auto position = std::lower_bound(sortedIndices.begin(), sortedIndices.end(), value);
  if ((position != sortedIndices.end()) && (*position == value)) return;
  // The insertion offset must be computed before add() may reallocate the
  // underlying array, which would invalidate the position iterator.
  const UnsignedInteger offset = static_cast<UnsignedInteger>(position - sortedIndices.begin());
  sortedIndices.add(value);
  for (UnsignedInteger i = size; i > offset; --i)
    sortedIndices[i] = sortedIndices[i - 1];
  sortedIndices[offset] = value;
}

// Append the adjacency edges of the convex face whose sorted vertex list is
// face to neighbors (indexed by global vertex index).  Two vertices of a
// convex polytope are adjacent when the set C of their common active
// constraints defines a face containing exactly those two vertices.  A lower
// bound on C's size is dimension - 1: fewer common constraints define a face
// of dimension >= 2, which has at least three vertices.  Candidates are
// inspected only inside face, which is valid when face is the complete vertex
// set of that face (the full polytope initially, then the cut face during
// clipping).
void AppendFaceAdjacency(const Collection<Indices> & activeConstraints,
                         const UnsignedInteger dimension,
                         const Indices & face,
                         Collection<Indices> & neighbors)
{
  const UnsignedInteger faceSize = face.getSize();
  if (faceSize < 2) return;

  std::map<UnsignedInteger, Indices> constraintVertices;
  for (UnsignedInteger position = 0; position < faceSize; ++position)
  {
    const Indices & active = activeConstraints[face[position]];
    for (UnsignedInteger k = 0; k < active.getSize(); ++k)
      constraintVertices[active[k]].add(position);
  }

  const UnsignedInteger minimumCommon = (dimension > 1) ? (dimension - 1) : 0;
  for (UnsignedInteger left = 0; left < faceSize; ++left)
  {
    const Indices & leftActive = activeConstraints[face[left]];
    for (UnsignedInteger right = left + 1; right < faceSize; ++right)
    {
      const Indices common = IntersectSorted(leftActive, activeConstraints[face[right]]);
      if (common.getSize() < minimumCommon) continue;
      Bool hasThirdVertex = false;
      if (common.getSize() == 0)
        hasThirdVertex = (faceSize > 2);
      else
      {
        UnsignedInteger smallestList = NoIndex;
        const Indices * witnessList = nullptr;
        for (UnsignedInteger k = 0; k < common.getSize(); ++k)
        {
          const auto found = constraintVertices.find(common[k]);
          if (found == constraintVertices.end())
          {
            witnessList = nullptr;
            break;
          }
          if (found->second.getSize() < smallestList)
          {
            smallestList = found->second.getSize();
            witnessList = &found->second;
          }
        }
        if (witnessList != nullptr)
        {
          for (UnsignedInteger p = 0; p < witnessList->getSize(); ++p)
          {
            const UnsignedInteger candidate = (*witnessList)[p];
            if ((candidate == left) || (candidate == right)) continue;
            if (ContainsAll(activeConstraints[face[candidate]], common))
            {
              hasThirdVertex = true;
              break;
            }
          }
        }
      }
      if (hasThirdVertex) continue;
      neighbors[face[left]].add(face[right]);
      neighbors[face[right]].add(face[left]);
    }
  }
}

template <typename Field>
Bool ClipPolytopeState(const HalfSpace<Field> & halfSpace,
                       const UnsignedInteger newConstraintIndex,
                       const UnsignedInteger dimension,
                       Collection<Collection<Field>> & vertices,
                       Collection<Indices> & activeConstraints,
                       Collection<Indices> & neighbors)
{
  const UnsignedInteger vertexCount = vertices.getSize();
  if (!vertexCount) return true;

  Collection<Field> slacks(vertexCount);
  Collection<Sign> signs(vertexCount);
  Bool hasPositive = false;
  Bool hasNegative = false;
  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    slacks[i] = EvaluateConstraint(halfSpace, vertices[i]);
    const Field scale = ConstraintScale(halfSpace, vertices[i]);
    signs[i] = ClassifySlack(slacks[i], scale);
    if (signs[i] == Sign::Uncertain) return false;
    if (signs[i] == Sign::Positive) hasPositive = true;
    if (signs[i] == Sign::Negative) hasNegative = true;
  }

  // No vertex is cut away.  The constraint is either redundant or supports
  // the polytope at a face; existing vertices and adjacencies are unchanged,
  // only the active sets of vertices on the supporting face gain the new
  // constraint.
  if (!hasNegative)
  {
    if (!hasPositive)
    {
      // All vertices are on the new hyperplane: the new constraint is
      // already satisfied with equality everywhere.
      for (UnsignedInteger i = 0; i < vertexCount; ++i)
        InsertSortedUnique(activeConstraints[i], newConstraintIndex);
      return true;
    }
    for (UnsignedInteger i = 0; i < vertexCount; ++i)
      if (signs[i] == Sign::Zero)
        InsertSortedUnique(activeConstraints[i], newConstraintIndex);
    return true;
  }

  // Every vertex is on the non-positive side: the intersection is the face
  // supported by the new hyperplane, whose edges are edges of the original
  // polytope restricted to its vertices on that hyperplane.
  if (!hasPositive)
  {
    Collection<UnsignedInteger> oldToNew(vertexCount, NoIndex);
    Collection<Collection<Field>> nextVertices(0);
    Collection<Indices> nextActiveConstraints(0);
    for (UnsignedInteger i = 0; i < vertexCount; ++i)
    {
      if (signs[i] != Sign::Zero) continue;
      oldToNew[i] = nextVertices.getSize();
      nextVertices.add(vertices[i]);
      Indices active = activeConstraints[i];
      InsertSortedUnique(active, newConstraintIndex);
      nextActiveConstraints.add(active);
    }
    const UnsignedInteger nextCount = nextVertices.getSize();
    Collection<Indices> nextNeighbors(nextCount);
    for (UnsignedInteger i = 0; i < vertexCount; ++i)
    {
      if (oldToNew[i] == NoIndex) continue;
      const UnsignedInteger mapped = oldToNew[i];
      const Indices & oldNeighbors = neighbors[i];
      for (UnsignedInteger k = 0; k < oldNeighbors.getSize(); ++k)
      {
        const UnsignedInteger other = oldNeighbors[k];
        if (other >= vertexCount) continue;
        if (oldToNew[other] == NoIndex) continue;
        if (other < i) continue;
        nextNeighbors[mapped].add(oldToNew[other]);
        nextNeighbors[oldToNew[other]].add(mapped);
      }
    }
    for (UnsignedInteger i = 0; i < nextCount; ++i)
    {
      Indices & list = nextNeighbors[i];
      std::sort(list.begin(), list.end());
      Indices uniqueList(0);
      for (UnsignedInteger k = 0; k < list.getSize(); ++k)
        if ((k == 0) || (list[k] != list[k - 1]))
          uniqueList.add(list[k]);
      list = uniqueList;
    }
    vertices = nextVertices;
    activeConstraints = nextActiveConstraints;
    neighbors = nextNeighbors;
    return true;
  }

  // Strict clipping.  Kept old vertices retain their relative adjacency; each
  // crossing edge yields one new vertex, connected to its positive endpoint
  // and to the other vertices of the cut face.
  Collection<UnsignedInteger> oldToNew(vertexCount, NoIndex);
  Collection<Collection<Field>> nextVertices(0);
  Collection<Indices> nextActiveConstraints(0);
  Collection<Indices> nextNeighbors(0);
  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    if (signs[i] == Sign::Negative) continue;
    oldToNew[i] = nextVertices.getSize();
    nextVertices.add(vertices[i]);
    Indices active = activeConstraints[i];
    if (signs[i] == Sign::Zero)
      InsertSortedUnique(active, newConstraintIndex);
    nextActiveConstraints.add(active);
    nextNeighbors.add(Indices(0));
  }

  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    if (oldToNew[i] == NoIndex) continue;
    const UnsignedInteger mapped = oldToNew[i];
    const Indices & oldNeighbors = neighbors[i];
    for (UnsignedInteger k = 0; k < oldNeighbors.getSize(); ++k)
    {
      const UnsignedInteger other = oldNeighbors[k];
      if (other >= vertexCount) continue;
      if (other < i) continue;
      if (oldToNew[other] == NoIndex) continue;
      const UnsignedInteger otherMapped = oldToNew[other];
      nextNeighbors[mapped].add(otherMapped);
      nextNeighbors[otherMapped].add(mapped);
    }
  }

#ifdef OPENTURNS_HAVE_BOOST
  PointHashTable<Field> nextPointTable;
  if constexpr (!std::is_same<Field, Scalar>::value)
  {
    for (UnsignedInteger v = 0; v < nextVertices.getSize(); ++v)
      nextPointTable.Insert(nextVertices, v);
  }
#endif

  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    const Indices & oldNeighbors = neighbors[i];
    for (UnsignedInteger k = 0; k < oldNeighbors.getSize(); ++k)
    {
      const UnsignedInteger j = oldNeighbors[k];
      if (j >= vertexCount) continue;
      if (j <= i) continue;
      const Bool crosses = ((signs[i] == Sign::Positive) && (signs[j] == Sign::Negative))
                           || ((signs[i] == Sign::Negative) && (signs[j] == Sign::Positive));
      if (!crosses) continue;
      const UnsignedInteger positive = (signs[i] == Sign::Positive) ? i : j;
      const UnsignedInteger negative = (signs[i] == Sign::Positive) ? j : i;
      const Field positiveSlack = slacks[positive];
      const Field negativeSlack = slacks[negative];
      const Field denominator = positiveSlack - negativeSlack;
      if constexpr (std::is_same<Field, Scalar>::value)
        if (!(denominator > 0.0)) return false;
      Collection<Field> point(dimension);
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        point[coordinate] = (positiveSlack * vertices[negative][coordinate]
                             - negativeSlack * vertices[positive][coordinate]) / denominator;
      Indices active = IntersectSorted(activeConstraints[positive],
                                       activeConstraints[negative]);
      InsertSortedUnique(active, newConstraintIndex);

      UnsignedInteger newVertex = NoIndex;
#ifdef OPENTURNS_HAVE_BOOST
      if constexpr (!std::is_same<Field, Scalar>::value)
      {
        UnsignedInteger existing = NoIndex;
        if (nextPointTable.Find(nextVertices, point, existing))
        {
          nextActiveConstraints[existing] = UnionSorted(nextActiveConstraints[existing], active);
          newVertex = existing;
        }
      }
#endif
      if (newVertex == NoIndex)
      {
        newVertex = nextVertices.getSize();
        nextVertices.add(point);
        nextActiveConstraints.add(active);
        nextNeighbors.add(Indices(0));
#ifdef OPENTURNS_HAVE_BOOST
        if constexpr (!std::is_same<Field, Scalar>::value)
          nextPointTable.Insert(nextVertices, newVertex);
#endif
      }
      const UnsignedInteger positiveMapped = oldToNew[positive];
      nextNeighbors[newVertex].add(positiveMapped);
      nextNeighbors[positiveMapped].add(newVertex);
    }
  }

  const UnsignedInteger nextCount = nextVertices.getSize();
  Indices cutVertexIndices(0);
  for (UnsignedInteger v = 0; v < nextCount; ++v)
    if (ContainsIndex(nextActiveConstraints[v], newConstraintIndex))
      cutVertexIndices.add(v);

  if (cutVertexIndices.getSize() >= 2)
    AppendFaceAdjacency(nextActiveConstraints, dimension, cutVertexIndices, nextNeighbors);

  for (UnsignedInteger v = 0; v < nextCount; ++v)
  {
    Indices & list = nextNeighbors[v];
    std::sort(list.begin(), list.end());
    Indices uniqueList(0);
    for (UnsignedInteger k = 0; k < list.getSize(); ++k)
      if (((k == 0) || (list[k] != list[k - 1])) && (list[k] != v))
        uniqueList.add(list[k]);
    list = uniqueList;
  }

  vertices = nextVertices;
  activeConstraints = nextActiveConstraints;
  neighbors = nextNeighbors;
  return true;
}

template <typename Field>
DeterminantStatus ComputeSimplexDeterminant(const Collection<Collection<Field>> & vertices,
                                            const Indices & simplex,
                                            const UnsignedInteger dimension)
{
  const UnsignedInteger size = dimension + 1;
  Collection<Field> matrix(size * size);
  Field scale = Field(0);
  for (UnsignedInteger row = 0; row < dimension; ++row)
    for (UnsignedInteger column = 0; column < size; ++column)
    {
      const Field entry = vertices[simplex[column]][row];
      matrix[row * size + column] = entry;
      const Field magnitude = AbsValue(entry);
      if (magnitude > scale) scale = magnitude;
    }
  for (UnsignedInteger column = 0; column < size; ++column)
  {
    matrix[dimension * size + column] = Field(1);
    const Field one = Field(1);
    if (one > scale) scale = one;
  }
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    UnsignedInteger pivotRow = k;
    Field best = AbsValue(matrix[k * size + k]);
    for (UnsignedInteger i = k + 1; i < size; ++i)
    {
      const Field candidate = AbsValue(matrix[i * size + k]);
      if (candidate > best)
      {
        best = candidate;
        pivotRow = i;
      }
    }
    if constexpr (std::is_same<Field, Scalar>::value)
    {
      const Scalar tolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
      if (best <= tolerance) return DeterminantStatus::Uncertain;
    }
    else
    {
      if (best == Field(0)) return DeterminantStatus::Zero;
    }
    if (pivotRow != k)
      for (UnsignedInteger j = 0; j < size; ++j)
        std::swap(matrix[k * size + j], matrix[pivotRow * size + j]);
    const Field pivot = matrix[k * size + k];
    for (UnsignedInteger i = k + 1; i < size; ++i)
    {
      const Field factor = matrix[i * size + k] / pivot;
      if (factor == Field(0)) continue;
      for (UnsignedInteger j = k; j < size; ++j)
        matrix[i * size + j] -= factor * matrix[k * size + j];
    }
  }
  return DeterminantStatus::NonZero;
}

template <typename Field>
Bool VerifyPolytopeState(const Collection<Collection<Field>> & vertices,
                         const Collection<Indices> & activeConstraints,
                         const Collection<HalfSpace<Field>> & constraints,
                         const UnsignedInteger dimension)
{
  const UnsignedInteger vertexCount = vertices.getSize();
  if (activeConstraints.getSize() != vertexCount) return false;

  // Reject duplicate vertices explicitly: every retained point must be a
  // distinct extreme vertex.  In the scalar path a duplicate indicates a
  // numerical degeneracy and triggers the exact path, where clipping dedups.
  {
    PointHashTable<Field> pointTable;
    for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
    {
      UnsignedInteger duplicate = NoIndex;
      if (pointTable.Find(vertices, vertices[vertex], duplicate)) return false;
      pointTable.Insert(vertices, vertex);
    }
  }

  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    const Indices & active = activeConstraints[vertex];
    for (UnsignedInteger k = 0; k < active.getSize(); ++k)
    {
      if (active[k] >= constraints.getSize()) return false;
      if ((k > 0) && !(active[k - 1] < active[k])) return false;
    }
    if (active.getSize() < dimension) return false;
    Collection<Collection<Field>> normalRows(active.getSize());
    for (UnsignedInteger row = 0; row < active.getSize(); ++row)
    {
      normalRows[row] = Collection<Field>(dimension);
      const HalfSpace<Field> & halfSpace = constraints[active[row]];
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        normalRows[row][coordinate] = halfSpace.terms[coordinate];
    }
    UnsignedInteger rank = 0;
    const MatrixStatus rankStatus = ComputeRank(normalRows, dimension, rank);
    if (rankStatus == MatrixStatus::Uncertain) return false;
    if (rank < dimension) return false;

    const Collection<Field> & point = vertices[vertex];
    for (UnsignedInteger constraint = 0; constraint < constraints.getSize(); ++constraint)
    {
      const HalfSpace<Field> & halfSpace = constraints[constraint];
      const Field value = EvaluateConstraint(halfSpace, point);
      const Bool isActive = ContainsIndex(active, constraint);
      if constexpr (std::is_same<Field, Scalar>::value)
      {
        const Scalar scalarValue = ConvertToScalar(value);
        const Scalar scale = ConstraintScale(halfSpace, point);
        const Scalar noiseTolerance = 100.0 * SpecFunc::ScalarEpsilon * scale;
        const Scalar filterTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
        if (AbsValue(scalarValue) <= noiseTolerance)
        {
          if (!isActive) return false;
        }
        else if (scalarValue > filterTolerance)
        {
          if (isActive) return false;
        }
        else
          return false;
      }
      else
      {
        if (value == Field(0))
        {
          if (!isActive) return false;
        }
        else if (value > Field(0))
        {
          if (isActive) return false;
        }
        else
          return false;
      }
    }
  }
  return true;
}

struct IndicesLexicographicLess
{
  Bool operator()(const Indices & left, const Indices & right) const
  {
    return std::lexicographical_compare(left.begin(), left.end(),
                                        right.begin(), right.end());
  }
};

template <typename Field>
class PolytopeTriangulator
{
public:
  PolytopeTriangulator(const Collection<Collection<Field>> & vertices,
                       const Collection<Indices> & activeConstraints,
                       const UnsignedInteger dimension)
    : vertices_(vertices)
    , activeConstraints_(activeConstraints)
    , dimension_(dimension)
    , candidate_(dimension + 1)
  {
  }

  Bool triangulate(Collection<UnsignedInteger> & flatSimplices,
                   UnsignedInteger & simplexCount)
  {
    flatSimplices = Collection<UnsignedInteger>(0);
    simplexCount = 0;
    const UnsignedInteger vertexCount = vertices_.getSize();
    if (vertexCount == 0) return true;
    if (dimension_ == 0)
    {
      for (UnsignedInteger v = 0; v < vertexCount; ++v)
      {
        flatSimplices.add(v);
        ++simplexCount;
      }
      return true;
    }
    if (vertexCount <= dimension_) return true;

    Collection<Collection<Field>> differences(vertexCount - 1);
    for (UnsignedInteger vertex = 1; vertex < vertexCount; ++vertex)
    {
      differences[vertex - 1] = Collection<Field>(dimension_);
      for (UnsignedInteger coordinate = 0; coordinate < dimension_; ++coordinate)
        differences[vertex - 1][coordinate] = vertices_[vertex][coordinate] - vertices_[0][coordinate];
    }
    UnsignedInteger rank = 0;
    const MatrixStatus rankStatus = ComputeRank(differences, dimension_, rank);
    if (rankStatus == MatrixStatus::Uncertain) return false;
    if (rank < dimension_) return true;

    Indices allVertices(vertexCount);
    for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
      allVertices[vertex] = vertex;
    Indices prefix(0);
    return emitFace(allVertices, prefix, flatSimplices, simplexCount);
  }

private:
  const Collection<Indices> & getFacets(const Indices & face)
  {
    const auto cached = facetCache_.find(face);
    if (cached != facetCache_.end()) return cached->second;

    std::map<UnsignedInteger, Indices> subsetByConstraint;
    for (UnsignedInteger position = 0; position < face.getSize(); ++position)
    {
      const UnsignedInteger vertex = face[position];
      const Indices & active = activeConstraints_[vertex];
      for (UnsignedInteger k = 0; k < active.getSize(); ++k)
        subsetByConstraint[active[k]].add(vertex);
    }

    Collection<Indices> candidates(0);
    for (const auto & entry : subsetByConstraint)
    {
      if (entry.second.getSize() == face.getSize()) continue;
      candidates.add(entry.second);
    }
    const IndicesLexicographicLess lexLess;
    std::sort(candidates.begin(), candidates.end(), lexLess);
    Collection<Indices> uniqueCandidates(0);
    for (UnsignedInteger i = 0; i < candidates.getSize(); ++i)
      if ((i == 0) || (candidates[i] != candidates[i - 1]))
        uniqueCandidates.add(candidates[i]);

    // Maximal subsets under inclusion (the facets of face): process larger
    // subsets first, then keep a candidate only if no already kept larger
    // candidate contains it.
    std::sort(uniqueCandidates.begin(), uniqueCandidates.end(),
              [](const Indices & left, const Indices & right)
              {
                if (left.getSize() != right.getSize())
                  return left.getSize() > right.getSize();
                return std::lexicographical_compare(left.begin(), left.end(),
                                                    right.begin(), right.end());
              });
    Collection<Indices> facets(0);
    for (UnsignedInteger i = 0; i < uniqueCandidates.getSize(); ++i)
    {
      Bool included = false;
      for (UnsignedInteger j = 0; j < facets.getSize(); ++j)
      {
        if (facets[j].getSize() <= uniqueCandidates[i].getSize()) continue;
        if (ContainsAll(facets[j], uniqueCandidates[i]))
        {
          included = true;
          break;
        }
      }
      if (!included) facets.add(uniqueCandidates[i]);
    }
    std::sort(facets.begin(), facets.end(), lexLess);
    const auto inserted = facetCache_.emplace(face, facets);
    return inserted.first->second;
  }

  Bool emitFace(const Indices & face,
                Indices & prefix,
                Collection<UnsignedInteger> & flatSimplices,
                UnsignedInteger & simplexCount)
  {
    if (face.getSize() == 1)
    {
      if (prefix.getSize() + 1 == dimension_ + 1)
      {
        for (UnsignedInteger k = 0; k < prefix.getSize(); ++k)
          candidate_[k] = prefix[k];
        candidate_[prefix.getSize()] = face[0];
        const DeterminantStatus determinantStatus =
          ComputeSimplexDeterminant(vertices_, candidate_, dimension_);
        if (determinantStatus == DeterminantStatus::Uncertain) return false;
        if (determinantStatus == DeterminantStatus::NonZero)
        {
          for (UnsignedInteger k = 0; k < candidate_.getSize(); ++k)
            flatSimplices.add(candidate_[k]);
          ++simplexCount;
        }
      }
      return true;
    }

    const Collection<Indices> & facets = getFacets(face);
    const UnsignedInteger apex = face[0];
    prefix.add(apex);
    for (UnsignedInteger i = 0; i < facets.getSize(); ++i)
    {
      const Indices & facet = facets[i];
      if (ContainsIndex(facet, apex)) continue;
      if (!emitFace(facet, prefix, flatSimplices, simplexCount))
        return false;
    }
    prefix.resize(prefix.getSize() - 1);
    return true;
  }

  const Collection<Collection<Field>> & vertices_;
  const Collection<Indices> & activeConstraints_;
  UnsignedInteger dimension_ = 0;
  Indices candidate_;
  std::map<Indices, Collection<Indices>, IndicesLexicographicLess> facetCache_;
};

template <typename Field>
Bool BuildIntersectionPolytope(
  const Mesh & first,
  const ConvexMeshTopology & firstTopology,
  const VertexCache<Field> & firstVertexCache,
  const Collection<HalfSpace<Field>> & firstConstraints,
  const Collection<UnsignedInteger> & firstFacetConstraint,
  const Collection<HalfSpace<Field>> & secondConstraints,
  ConvexPolytopeDescription<Field> & result)
{
  const UnsignedInteger dimension = firstTopology.dimension;
  const UnsignedInteger firstConstraintCount = firstConstraints.getSize();

  const MatrixStatus buildStatus = BuildExtremeVertices<Field>(
    first, firstTopology, firstVertexCache, firstConstraints, firstFacetConstraint, result);
  if (buildStatus != MatrixStatus::Success) return false;

  result.constraints = firstConstraints;
  result.constraints.add(secondConstraints);

  const UnsignedInteger vertexCount = result.vertices.getSize();
  if (!vertexCount) return true;

  Collection<Indices> neighbors(vertexCount);
  {
    Indices allVertices(vertexCount);
    for (UnsignedInteger v = 0; v < vertexCount; ++v)
      allVertices[v] = v;
    AppendFaceAdjacency(result.activeConstraints, dimension, allVertices, neighbors);
  }

  for (UnsignedInteger c = 0; (c < secondConstraints.getSize()) && result.vertices.getSize(); ++c)
  {
    if (!ClipPolytopeState<Field>(secondConstraints[c],
                                  firstConstraintCount + c,
                                  dimension,
                                  result.vertices,
                                  result.activeConstraints,
                                  neighbors))
      return false;
  }

  if (!result.vertices.getSize()) return true;
  return VerifyPolytopeState<Field>(result.vertices,
                                    result.activeConstraints,
                                    result.constraints,
                                    dimension);
}

template <typename Field>
Bool SolveIntersectionPolytope(const Mesh & first,
                               const Mesh & second,
                               const ConvexMeshTopology & firstTopology,
                               const ConvexMeshTopology & secondTopology,
                               DoubleGrouping * firstGrouping,
                               DoubleGrouping * secondGrouping,
                               ConvexPolytopeDescription<Field> & result)
{
  const VertexCache<Field> firstVertexCache(first.getVertices());
  const VertexCache<Field> secondVertexCache(second.getVertices());
  Collection<HalfSpace<Field>> firstConstraints;
  Collection<HalfSpace<Field>> secondConstraints;
  Collection<UnsignedInteger> firstFacetConstraint;
  Collection<UnsignedInteger> secondFacetConstraint;

  if constexpr (std::is_same<Field, Scalar>::value)
  {
    if ((firstGrouping == nullptr) || (secondGrouping == nullptr))
      throw InternalException(HERE) << "Missing double grouping storage for the convex intersection";
    const MatrixStatus firstStatus =
      BuildDoubleConstraints(first, firstTopology, firstVertexCache, *firstGrouping);
    if (firstStatus != MatrixStatus::Success) return false;
    const MatrixStatus secondStatus =
      BuildDoubleConstraints(second, secondTopology, secondVertexCache, *secondGrouping);
    if (secondStatus != MatrixStatus::Success) return false;
    firstConstraints = firstGrouping->constraints;
    firstFacetConstraint = firstGrouping->facetConstraint;
    secondConstraints = secondGrouping->constraints;
    secondFacetConstraint = secondGrouping->facetConstraint;
  }
  else
  {
    const MatrixStatus firstStatus =
      BuildRationalConstraints<Field>(first, firstTopology, firstVertexCache,
                                       firstGrouping, firstConstraints, firstFacetConstraint);
    if (firstStatus != MatrixStatus::Success) return false;
    const MatrixStatus secondStatus =
      BuildRationalConstraints<Field>(second, secondTopology, secondVertexCache,
                                       secondGrouping, secondConstraints, secondFacetConstraint);
    if (secondStatus != MatrixStatus::Success) return false;
  }

  if constexpr (std::is_same<Field, Scalar>::value)
  {
    if (ConstraintsSeparateVertices(firstConstraints, secondVertexCache, firstTopology.dimension)
        || ConstraintsSeparateVertices(secondConstraints, firstVertexCache, firstTopology.dimension))
    {
      result.vertices = Collection<Collection<Field>>(0);
      result.activeConstraints = Collection<Indices>(0);
      result.constraints = firstConstraints;
      result.constraints.add(secondConstraints);
      return true;
    }
  }

  return BuildIntersectionPolytope<Field>(first,
                                          firstTopology,
                                          firstVertexCache,
                                          firstConstraints,
                                          firstFacetConstraint,
                                          secondConstraints,
                                          result);
}

Mesh MakeEmptyMesh(const UnsignedInteger dimension)
{
  const Sample vertices(0, dimension);
  const IndicesCollection simplices(0, dimension + 1);
  Mesh result(vertices, simplices);
  result.setIsConvex(true);
  return result;
}

// Fast path for a full-dimensional convex 1D mesh.  A conforming convex
// interval mesh has exactly two boundary vertices and every other vertex is
// shared by two intervals; its convex hull is simply the segment between its
// extreme simplex vertices.  The incidence scan also reproduces the generic
// topology validation (degenerate simplex, facet shared by more than two
// simplices) and falls back to the generic kernel for any non-conforming
// input so that invalid-mesh behaviour is unchanged.  The returned segment has
// its endpoints copied verbatim from the input coordinates and its vertices
// ordered increasingly; the generic kernel obtains the same endpoints from a
// linear solve, so it may round them by one ulp and emit them in either order.
// The intersected set and its measure are identical.
Bool ComputeConvexInterval(const Mesh & mesh,
                           Scalar & lower,
                           Scalar & upper)
{
  const Sample vertices = mesh.getVertices();
  const IndicesCollection simplices = mesh.getSimplices();
  const UnsignedInteger vertexCount = vertices.getSize();
  const UnsignedInteger simplexCount = mesh.getSimplicesNumber();
  const Scalar * vertexData = vertices.data();
  Collection<UnsignedInteger> incidence(vertexCount, 0);
  Bool hasSimplexVertex = false;
  Scalar simplexLower = 0.0;
  Scalar simplexUpper = 0.0;
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplexCount; ++simplexIndex)
  {
    const IndicesCollection::const_iterator row = simplices.cbegin_at(simplexIndex);
    const UnsignedInteger firstVertex = row[0];
    const UnsignedInteger secondVertex = row[1];
    if (firstVertex == secondVertex)
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;
    if ((incidence[firstVertex] >= 2) || (incidence[secondVertex] >= 2))
      throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
    ++incidence[firstVertex];
    ++incidence[secondVertex];
    const Scalar firstCoordinate = vertexData[firstVertex];
    const Scalar secondCoordinate = vertexData[secondVertex];
    if (!hasSimplexVertex)
    {
      simplexLower = std::min(firstCoordinate, secondCoordinate);
      simplexUpper = std::max(firstCoordinate, secondCoordinate);
      hasSimplexVertex = true;
    }
    else
    {
      simplexLower = std::min(simplexLower, std::min(firstCoordinate, secondCoordinate));
      simplexUpper = std::max(simplexUpper, std::max(firstCoordinate, secondCoordinate));
    }
  }
  if (!hasSimplexVertex) return false;
  UnsignedInteger boundaryVertices = 0;
  Bool hasBoundaryVertex = false;
  Scalar boundaryLower = 0.0;
  Scalar boundaryUpper = 0.0;
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    if (incidence[vertex] != 1) continue;
    ++boundaryVertices;
    const Scalar coordinate = vertexData[vertex];
    if (!hasBoundaryVertex)
    {
      boundaryLower = coordinate;
      boundaryUpper = coordinate;
      hasBoundaryVertex = true;
    }
    else
    {
      boundaryLower = std::min(boundaryLower, coordinate);
      boundaryUpper = std::max(boundaryUpper, coordinate);
    }
  }
  if ((boundaryVertices != 2) || (boundaryLower != simplexLower) || (boundaryUpper != simplexUpper))
    return false;
  lower = boundaryLower;
  upper = boundaryUpper;
  return true;
}

template <typename Field>
Bool BuildMeshFromPolytope(const ConvexPolytopeDescription<Field> & polytope,
                           const UnsignedInteger dimension,
                           Mesh & result)
{
  if (!polytope.vertices.getSize())
  {
    result = MakeEmptyMesh(dimension);
    return true;
  }

  PolytopeTriangulator<Field> triangulator(polytope.vertices,
                                           polytope.activeConstraints,
                                           dimension);
  Collection<UnsignedInteger> flatSimplices;
  UnsignedInteger simplexCount = 0;
  if (!triangulator.triangulate(flatSimplices, simplexCount)) return false;
  if (!simplexCount)
  {
    result = MakeEmptyMesh(dimension);
    return true;
  }

  const UnsignedInteger vertexCount = polytope.vertices.getSize();
  Collection<UnsignedInteger> used(vertexCount, 0);
  for (UnsignedInteger k = 0; k < flatSimplices.getSize(); ++k)
    used[flatSimplices[k]] = 1;
  Collection<UnsignedInteger> compactMap(vertexCount, vertexCount);
  UnsignedInteger compactCount = 0;
  for (UnsignedInteger v = 0; v < vertexCount; ++v)
    if (used[v]) compactMap[v] = compactCount++;
  Sample outputVertices(compactCount, dimension);
  for (UnsignedInteger v = 0; v < vertexCount; ++v)
  {
    if (!used[v]) continue;
    const UnsignedInteger newIndex = compactMap[v];
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      outputVertices(newIndex, coordinate) = ConvertToScalar(polytope.vertices[v][coordinate]);
  }
  IndicesCollection outputSimplices(simplexCount, dimension + 1);
  const UnsignedInteger simplexSize = dimension + 1;
  for (UnsignedInteger i = 0; i < simplexCount; ++i)
    for (UnsignedInteger j = 0; j < simplexSize; ++j)
      outputSimplices(i, j) = compactMap[flatSimplices[i * simplexSize + j]];
  result = Mesh(outputVertices, outputSimplices);
  result.setIsConvex(true);
  return true;
}

template <typename Field>
ConvexIntersection::ConvexPolytope ConvertToPublicPolytope(const ConvexPolytopeDescription<Field> & description,
                                       const UnsignedInteger dimension)
{
  ConvexIntersection::ConvexPolytope result;
  result.dimension = dimension;
  const UnsignedInteger vertexCount = description.vertices.getSize();
  result.vertices = Sample(vertexCount, dimension);
  for (UnsignedInteger v = 0; v < vertexCount; ++v)
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      result.vertices(v, coordinate) = ConvertToScalar(description.vertices[v][coordinate]);
  const UnsignedInteger constraintCount = description.constraints.getSize();
  result.halfSpaces = Collection<Collection<Scalar>>(constraintCount);
  for (UnsignedInteger c = 0; c < constraintCount; ++c)
  {
    Collection<Scalar> terms(dimension + 1);
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      terms[k] = ConvertToScalar(description.constraints[c].terms[k]);
    result.halfSpaces[c] = terms;
  }
  result.activeHalfSpaces = description.activeConstraints;
  return result;
}

Bool ValidateIntersectionInputs(const Mesh & first,
                                const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (second.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Cannot intersect meshes of different dimensions ("
                                          << dimension << " and " << second.getDimension() << ")";
  if ((first.getSimplicesNumber() == 0) || (second.getSimplicesNumber() == 0))
    return true;
  if ((first.getIntrinsicDimension() != dimension) || (second.getIntrinsicDimension() != dimension))
    throw NotYetImplementedException(HERE) << "Intersection of lower-dimensional convex meshes is not yet implemented";

  const Sample firstVertices = first.getVertices();
  const Sample secondVertices = second.getVertices();
  const Scalar * firstData = firstVertices.data();
  const Scalar * secondData = secondVertices.data();
  for (UnsignedInteger i = 0; i < firstVertices.getSize() * dimension; ++i)
    if (!std::isfinite(firstData[i]))
      throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";
  for (UnsignedInteger i = 0; i < secondVertices.getSize() * dimension; ++i)
    if (!std::isfinite(secondData[i]))
      throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";
  return false;
}


//----------------------------------------------------------------------
// Non-convex assembly: direct simplex-pair clipping with canonical
// vertex identity and globally ordered pulling triangulation.
//----------------------------------------------------------------------

struct CanonicalVertexKey
{
  Indices firstFace;
  Indices secondFace;
};

struct CanonicalVertexKeyLess
{
  Bool operator()(const CanonicalVertexKey & left,
                  const CanonicalVertexKey & right) const
  {
    if (std::lexicographical_compare(left.firstFace.begin(), left.firstFace.end(),
                                     right.firstFace.begin(), right.firstFace.end()))
      return true;
    if (std::lexicographical_compare(right.firstFace.begin(), right.firstFace.end(),
                                     left.firstFace.begin(), left.firstFace.end()))
      return false;
    return std::lexicographical_compare(left.secondFace.begin(), left.secondFace.end(),
                                        right.secondFace.begin(), right.secondFace.end());
  }
};

Bool SameCanonicalVertexKey(const CanonicalVertexKey & left,
                            const CanonicalVertexKey & right)
{
  if (left.firstFace.getSize() != right.firstFace.getSize()) return false;
  if (left.secondFace.getSize() != right.secondFace.getSize()) return false;
  return std::equal(left.firstFace.begin(), left.firstFace.end(), right.firstFace.begin())
         && std::equal(left.secondFace.begin(), left.secondFace.end(), right.secondFace.begin());
}

// Per-pair triangulation result, kept independent of the global vertex table
// so that candidate pairs can be solved concurrently.  An error is stored
// instead of propagated from the worker so that the first failing pair in
// candidate order is reported deterministically after the parallel region.
struct SimplexPairIntersection
{
  Collection<UnsignedInteger> flatSimplices;
  UnsignedInteger simplexCount = 0;
  Collection<CanonicalVertexKey> sortedKeys;
  std::exception_ptr error;
};

// Conservative floating-point separability tests used as a pre-test ahead of
// the clipping kernel.  They only report a separation when a strict gap is
// proven beyond a scale-relative rounding bound, so unproven pairs fall through
// to the exact kernel.
Bool ConstraintSeparatesVertices(const HalfSpace<Scalar> & halfSpace,
                                 const Indices & globalVertices,
                                 const VertexCache<Scalar> & vertexCache,
                                 const UnsignedInteger dimension)
{
  // The constraint coefficients come from a double matrix inversion, so the
  // uncertainty threshold of the clipping filter is used for the evaluation.
  const Scalar relativeTolerance = 16.0 * std::sqrt(SpecFunc::ScalarEpsilon);
  for (UnsignedInteger local = 0; local < globalVertices.getSize(); ++local)
  {
    const UnsignedInteger vertex = globalVertices[local];
    Scalar value = halfSpace.terms[dimension];
    Scalar scale = std::abs(halfSpace.terms[dimension]);
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      const Scalar coordinate = vertexCache(vertex, k);
      value += halfSpace.terms[k] * coordinate;
      scale += std::abs(halfSpace.terms[k]) * std::abs(coordinate);
    }
    if (!(value < -relativeTolerance * scale))
      return false;
  }
  return true;
}

Bool ConstraintsSeparateSimplex(const Collection<HalfSpace<Scalar>> & constraints,
                                const Indices & otherGlobalVertices,
                                const VertexCache<Scalar> & otherVertexCache,
                                const UnsignedInteger dimension)
{
  for (UnsignedInteger constraint = 0; constraint < constraints.getSize(); ++constraint)
    if (ConstraintSeparatesVertices(constraints[constraint],
                                    otherGlobalVertices,
                                    otherVertexCache,
                                    dimension))
      return true;
  return false;
}

Bool ConstraintsSeparateVertices(const Collection<HalfSpace<Scalar>> & constraints,
                                 const VertexCache<Scalar> & vertexCache,
                                 const UnsignedInteger dimension)
{
  const UnsignedInteger vertexCount = vertexCache.GetSize();
  if (!vertexCount) return false;
  const Scalar relativeTolerance = 16.0 * std::sqrt(SpecFunc::ScalarEpsilon);
  for (UnsignedInteger constraint = 0; constraint < constraints.getSize(); ++constraint)
  {
    const HalfSpace<Scalar> & halfSpace = constraints[constraint];
    Bool allOutside = true;
    for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
    {
      Scalar value = halfSpace.terms[dimension];
      Scalar scale = std::abs(halfSpace.terms[dimension]);
      for (UnsignedInteger k = 0; k < dimension; ++k)
      {
        const Scalar coordinate = vertexCache(vertex, k);
        value += halfSpace.terms[k] * coordinate;
        scale += std::abs(halfSpace.terms[k]) * std::abs(coordinate);
      }
      if (!(value < -relativeTolerance * scale))
      {
        allOutside = false;
        break;
      }
    }
    if (allOutside) return true;
  }
  return false;
}

// Complete separating-axis test for two tetrahedra in dimension 3: facet
// normals are checked by ConstraintsSeparateSimplex, and this helper adds the
// 36 edge-edge axes.  Coordinates are shifted by a common origin to limit
// cancellation in the projections.
Bool EdgeAxesSeparateTetrahedra(const Indices & firstGlobalVertices,
                                const VertexCache<Scalar> & firstVertexCache,
                                const Indices & secondGlobalVertices,
                                const VertexCache<Scalar> & secondVertexCache)
{
  const UnsignedInteger simplexSize = 4;
  const UnsignedInteger dimension = 3;
  const Scalar origin[3] = {firstVertexCache(firstGlobalVertices[0], 0),
                            firstVertexCache(firstGlobalVertices[0], 1),
                            firstVertexCache(firstGlobalVertices[0], 2)};
  Scalar coordinates[8][3];
  Scalar maxAbs = 0.0;
  for (UnsignedInteger local = 0; local < simplexSize; ++local)
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      const Scalar value = firstVertexCache(firstGlobalVertices[local], k) - origin[k];
      coordinates[local][k] = value;
      maxAbs = std::max(maxAbs, std::abs(value));
      const Scalar secondValue = secondVertexCache(secondGlobalVertices[local], k) - origin[k];
      coordinates[simplexSize + local][k] = secondValue;
      maxAbs = std::max(maxAbs, std::abs(secondValue));
    }
  if (!(maxAbs > 0.0)) return false;
  // Generous multiple of the scalar epsilon covering the cross product and
  // the dot products evaluated below.
  const Scalar tolerance = 2048.0 * SpecFunc::ScalarEpsilon * maxAbs;
  static const UnsignedInteger edgeVertices[6][2] = {{0, 1}, {0, 2}, {0, 3},
                                                     {1, 2}, {1, 3}, {2, 3}};
  Scalar firstEdges[6][3];
  Scalar secondEdges[6][3];
  for (UnsignedInteger edge = 0; edge < 6; ++edge)
  {
    const UnsignedInteger start = edgeVertices[edge][0];
    const UnsignedInteger end = edgeVertices[edge][1];
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      firstEdges[edge][k] = coordinates[end][k] - coordinates[start][k];
      secondEdges[edge][k] = coordinates[simplexSize + end][k]
                             - coordinates[simplexSize + start][k];
    }
  }
  for (UnsignedInteger firstEdge = 0; firstEdge < 6; ++firstEdge)
  {
    const Scalar firstLengthSquared = firstEdges[firstEdge][0] * firstEdges[firstEdge][0]
                                      + firstEdges[firstEdge][1] * firstEdges[firstEdge][1]
                                      + firstEdges[firstEdge][2] * firstEdges[firstEdge][2];
    if (!(firstLengthSquared > 0.0)) continue;
    for (UnsignedInteger secondEdge = 0; secondEdge < 6; ++secondEdge)
    {
      const Scalar secondLengthSquared = secondEdges[secondEdge][0] * secondEdges[secondEdge][0]
                                         + secondEdges[secondEdge][1] * secondEdges[secondEdge][1]
                                         + secondEdges[secondEdge][2] * secondEdges[secondEdge][2];
      if (!(secondLengthSquared > 0.0)) continue;
      const Scalar axisX = firstEdges[firstEdge][1] * secondEdges[secondEdge][2]
                           - firstEdges[firstEdge][2] * secondEdges[secondEdge][1];
      const Scalar axisY = firstEdges[firstEdge][2] * secondEdges[secondEdge][0]
                           - firstEdges[firstEdge][0] * secondEdges[secondEdge][2];
      const Scalar axisZ = firstEdges[firstEdge][0] * secondEdges[secondEdge][1]
                           - firstEdges[firstEdge][1] * secondEdges[secondEdge][0];
      const Scalar axisLengthSquared = axisX * axisX + axisY * axisY + axisZ * axisZ;
      // Near-parallel edges define an ill-conditioned axis; skip it rather
      // than normalising an almost-zero cross product.  The threshold requires
      // the sine of the edge angle to exceed 1e-12.
      if (!(axisLengthSquared > 1.0e-24 * firstLengthSquared * secondLengthSquared))
        continue;
      const Scalar inverseLength = 1.0 / std::sqrt(axisLengthSquared);
      const Scalar unitX = axisX * inverseLength;
      const Scalar unitY = axisY * inverseLength;
      const Scalar unitZ = axisZ * inverseLength;
      Scalar minimumFirst = unitX * coordinates[0][0] + unitY * coordinates[0][1]
                            + unitZ * coordinates[0][2];
      Scalar maximumFirst = minimumFirst;
      Scalar minimumSecond = unitX * coordinates[simplexSize][0]
                             + unitY * coordinates[simplexSize][1]
                             + unitZ * coordinates[simplexSize][2];
      Scalar maximumSecond = minimumSecond;
      for (UnsignedInteger local = 1; local < simplexSize; ++local)
      {
        const Scalar projectionFirst = unitX * coordinates[local][0]
                                       + unitY * coordinates[local][1]
                                       + unitZ * coordinates[local][2];
        minimumFirst = std::min(minimumFirst, projectionFirst);
        maximumFirst = std::max(maximumFirst, projectionFirst);
        const Scalar projectionSecond = unitX * coordinates[simplexSize + local][0]
                                        + unitY * coordinates[simplexSize + local][1]
                                        + unitZ * coordinates[simplexSize + local][2];
        minimumSecond = std::min(minimumSecond, projectionSecond);
        maximumSecond = std::max(maximumSecond, projectionSecond);
      }
      if ((maximumFirst < minimumSecond - tolerance)
          || (maximumSecond < minimumFirst - tolerance))
        return true;
    }
  }
  return false;
}

template <typename Field>
MatrixStatus ComputeSimplexConstraints(const Indices & globalVertices,
                                       const VertexCache<Field> & vertexCache,
                                       const UnsignedInteger dimension,
                                       Collection<HalfSpace<Field>> & halfSpaces)
{
  const UnsignedInteger simplexSize = dimension + 1;
  Collection<Collection<Field>> simplexVertices(simplexSize);
  for (UnsignedInteger local = 0; local < simplexSize; ++local)
    simplexVertices[local] = vertexCache.Point(globalVertices[local]);

  Collection<Field> matrix(simplexSize * simplexSize);
  for (UnsignedInteger row = 0; row < dimension; ++row)
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
      matrix[row * simplexSize + column] = simplexVertices[column][row];
  for (UnsignedInteger column = 0; column < simplexSize; ++column)
    matrix[dimension * simplexSize + column] = Field(1);

  Collection<Field> inverse;
  const MatrixStatus status = InvertMatrix(matrix, simplexSize, inverse);
  if (status != MatrixStatus::Success) return status;
  halfSpaces = Collection<HalfSpace<Field>>(simplexSize);
  for (UnsignedInteger local = 0; local < simplexSize; ++local)
  {
    halfSpaces[local].terms = Collection<Field>(simplexSize);
    for (UnsignedInteger term = 0; term < simplexSize; ++term)
      halfSpaces[local].terms[term] = inverse[local * simplexSize + term];
  }
  return MatrixStatus::Success;
}

struct SimplexConstraintCache
{
  Collection<UnsignedInteger> ready;
  Collection<Collection<HalfSpace<Scalar>>> constraints;
};

SimplexConstraintCache BuildScalarSimplexConstraintCache(const Mesh & mesh,
                                                        const VertexCache<Scalar> & vertexCache,
                                                        const UnsignedInteger dimension)
{
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const IndicesCollection simplices = mesh.getSimplices();
  SimplexConstraintCache cache;
  cache.ready = Collection<UnsignedInteger>(simplicesNumber, 0);
  cache.constraints = Collection<Collection<HalfSpace<Scalar>>>(simplicesNumber);
  const auto processSimplexRange = [&](const TBBImplementation::BlockedRange<UnsignedInteger> & range)
  {
    for (UnsignedInteger simplexIndex = range.begin(); simplexIndex != range.end(); ++simplexIndex)
    {
      Indices globalVertices(dimension + 1);
      for (UnsignedInteger local = 0; local <= dimension; ++local)
        globalVertices[local] = simplices(simplexIndex, local);
      Collection<HalfSpace<Scalar>> constraints;
      if (ComputeSimplexConstraints(globalVertices, vertexCache, dimension, constraints)
          == MatrixStatus::Success)
      {
        cache.ready[simplexIndex] = 1;
        cache.constraints[simplexIndex] = constraints;
      }
    }
  };
  // Fixed work-size cutoff below which per-simplex matrix inversions are
  // cheaper to run sequentially than to schedule through TBB.
  const UnsignedInteger parallelSimplexThreshold = 128;
  if ((simplicesNumber >= parallelSimplexThreshold)
      && (TBBImplementation::GetThreadsNumber() > 1))
    TBBImplementation::ParallelFor(0, simplicesNumber, processSimplexRange, 16);
  else
    processSimplexRange(TBBImplementation::BlockedRange<UnsignedInteger>(0, simplicesNumber));
  return cache;
}

template <typename Field>
Bool SolveSimplexPair(const Indices & firstGlobalVertices,
                      const VertexCache<Field> & firstVertexCache,
                      const Collection<HalfSpace<Field>> & firstConstraints,
                      const Collection<HalfSpace<Field>> & secondConstraints,
                      const UnsignedInteger dimension,
                      ConvexPolytopeDescription<Field> & result)
{
  const UnsignedInteger simplexSize = dimension + 1;
  result.vertices = Collection<Collection<Field>>(simplexSize);
  result.activeConstraints = Collection<Indices>(simplexSize);
  result.constraints = firstConstraints;
  result.constraints.add(secondConstraints);

  Collection<Indices> neighbors(simplexSize);
  for (UnsignedInteger local = 0; local < simplexSize; ++local)
  {
    result.vertices[local] = firstVertexCache.Point(firstGlobalVertices[local]);
    Indices active(0);
    for (UnsignedInteger omitted = 0; omitted < simplexSize; ++omitted)
      if (omitted != local)
        active.add(omitted);
    result.activeConstraints[local] = active;
    neighbors[local] = Indices(0);
  }
  for (UnsignedInteger left = 0; left < simplexSize; ++left)
    for (UnsignedInteger right = left + 1; right < simplexSize; ++right)
    {
      neighbors[left].add(right);
      neighbors[right].add(left);
    }

  for (UnsignedInteger constraint = 0; constraint < simplexSize; ++constraint)
  {
    if (!ClipPolytopeState(secondConstraints[constraint],
                           simplexSize + constraint,
                           dimension,
                           result.vertices,
                           result.activeConstraints,
                           neighbors))
      return false;
    if (!result.vertices.getSize()) break;
  }
  if (!result.vertices.getSize()) return true;
  return VerifyPolytopeState(result.vertices,
                             result.activeConstraints,
                             result.constraints,
                             dimension);
}

// Intersect a full-dimensional simplex with a simplex of intrinsic dimension
// q < D.  The lower-dimensional simplex is parametrised by its barycentric
// coordinates lambda in the standard q-simplex, and the facet half-spaces of
// the full-dimensional simplex are pulled back to that coordinate system.  The
// result is described and triangulated in the q-dimensional barycentric
// coordinates with the same clipping, rank and triangulation code as the
// full-dimensional case, so the only new piece is the affine pull-back.  A
// return value of Singular means that the lower-dimensional simplex is
// geometrically degenerate (its vertices do not span dimension q); Uncertain
// means that the double-precision filter could not decide and the caller must
// restart in exact arithmetic.
template <typename Field>
MatrixStatus SolveEmbeddedSimplexPair(const Collection<HalfSpace<Field>> & volumeConstraints,
                                      const Indices & lowerGlobalVertices,
                                      const VertexCache<Field> & lowerVertexCache,
                                      const UnsignedInteger dimension,
                                      const UnsignedInteger intrinsicDimension,
                                      ConvexPolytopeDescription<Field> & result)
{
  const UnsignedInteger volumeConstraintCount = dimension + 1;
  const UnsignedInteger lowerVertexCount = intrinsicDimension + 1;

  // Affine parametrisation of the lower-dimensional simplex:
  // x(lambda) = origin + sum_{i=1..q} lambda_i (v_i - v_0).
  const Collection<Field> origin = lowerVertexCache.Point(lowerGlobalVertices[0]);
  Collection<Collection<Field>> offsets(intrinsicDimension);
  for (UnsignedInteger i = 0; i < intrinsicDimension; ++i)
  {
    offsets[i] = Collection<Field>(dimension);
    const Collection<Field> target = lowerVertexCache.Point(lowerGlobalVertices[i + 1]);
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      offsets[i][coordinate] = target[coordinate] - origin[coordinate];
  }
  UnsignedInteger lowerRank = 0;
  const MatrixStatus lowerRankStatus = ComputeRank(offsets, dimension, lowerRank);
  if (lowerRankStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
  if (lowerRank < intrinsicDimension) return MatrixStatus::Singular;

  // Separating-axis pre-test in the ambient space: a volume facet half-space
  // violated by every vertex of the lower-dimensional simplex proves that the
  // two simplices are disjoint without clipping.  Running after the rank check
  // keeps the degenerate-simplex error behaviour unchanged.
  if constexpr (std::is_same<Field, Scalar>::value)
  {
    for (UnsignedInteger constraint = 0; constraint < volumeConstraints.getSize(); ++constraint)
      if (ConstraintSeparatesVertices(volumeConstraints[constraint],
                                      lowerGlobalVertices,
                                      lowerVertexCache,
                                      dimension))
      {
        result.vertices = Collection<Collection<Field>>(0);
        result.activeConstraints = Collection<Indices>(0);
        result.constraints = volumeConstraints;
        return MatrixStatus::Success;
      }
  }

  // Standard q-simplex in barycentric coordinates: v_0 = 0, v_i = e_i.
  result.vertices = Collection<Collection<Field>>(lowerVertexCount);
  result.vertices[0] = Collection<Field>(intrinsicDimension, Field(0));
  for (UnsignedInteger i = 0; i < intrinsicDimension; ++i)
  {
    result.vertices[i + 1] = Collection<Field>(intrinsicDimension, Field(0));
    result.vertices[i + 1][i] = Field(1);
  }

  // Facet half-spaces of the standard simplex, in the same order as the
  // vertices: constraint local is the facet opposite local vertex, with the
  // barycentric coordinate lambda_0 = 1 - sum_{i>0} lambda_i.
  //
  // Constraint layout of the description: the full-dimensional facet
  // constraints come first (indices 0 .. D), followed by the standard simplex
  // facet constraints (indices D+1 .. D+1+q).  This matches the canonical
  // provenance convention: constraint i < firstFacetCount is opposite the
  // i-th full-dimensional vertex, and constraint firstFacetCount + j is
  // opposite the j-th lower-dimensional vertex.
  result.constraints = volumeConstraints;
  {
    HalfSpace<Field> firstFacet;
    firstFacet.terms = Collection<Field>(intrinsicDimension + 1, Field(0));
    for (UnsignedInteger i = 0; i < intrinsicDimension; ++i)
      firstFacet.terms[i] = Field(-1);
    firstFacet.terms[intrinsicDimension] = Field(1);
    result.constraints.add(firstFacet);
  }
  for (UnsignedInteger i = 0; i < intrinsicDimension; ++i)
  {
    HalfSpace<Field> facet;
    facet.terms = Collection<Field>(intrinsicDimension + 1, Field(0));
    facet.terms[i] = Field(1);
    result.constraints.add(facet);
  }

  // Pull the full-dimensional facet inequalities n . x + c >= 0 back to
  // n . origin + c + sum_i lambda_i n . offsets_i >= 0.
  for (UnsignedInteger constraint = 0; constraint < volumeConstraintCount; ++constraint)
  {
    const HalfSpace<Field> & volumeConstraint = volumeConstraints[constraint];
    HalfSpace<Field> pulled;
    pulled.terms = Collection<Field>(intrinsicDimension + 1, Field(0));
    Field constant = volumeConstraint.terms[dimension];
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      constant += volumeConstraint.terms[coordinate] * origin[coordinate];
    pulled.terms[intrinsicDimension] = constant;
    for (UnsignedInteger i = 0; i < intrinsicDimension; ++i)
    {
      Field coefficient = Field(0);
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        coefficient += volumeConstraint.terms[coordinate] * offsets[i][coordinate];
      pulled.terms[i] = coefficient;
    }
    result.constraints[constraint] = pulled;
  }

  result.activeConstraints = Collection<Indices>(lowerVertexCount);
  Collection<Indices> neighbors(lowerVertexCount);
  for (UnsignedInteger local = 0; local < lowerVertexCount; ++local)
  {
    Indices active(0);
    for (UnsignedInteger omitted = 0; omitted < lowerVertexCount; ++omitted)
      if (omitted != local)
        InsertSortedUnique(active, volumeConstraintCount + omitted);
    result.activeConstraints[local] = active;
    neighbors[local] = Indices(0);
  }
  for (UnsignedInteger left = 0; left < lowerVertexCount; ++left)
    for (UnsignedInteger right = left + 1; right < lowerVertexCount; ++right)
    {
      neighbors[left].add(right);
      neighbors[right].add(left);
    }

  for (UnsignedInteger constraint = 0; constraint < volumeConstraintCount; ++constraint)
  {
    if (!ClipPolytopeState(result.constraints[constraint],
                           constraint,
                           intrinsicDimension,
                           result.vertices,
                           result.activeConstraints,
                           neighbors))
      return MatrixStatus::Uncertain;
    if (!result.vertices.getSize()) break;
  }
  if (!result.vertices.getSize()) return MatrixStatus::Success;
  if (!VerifyPolytopeState(result.vertices,
                           result.activeConstraints,
                           result.constraints,
                           intrinsicDimension))
    return MatrixStatus::Uncertain;
  return MatrixStatus::Success;
}

Bool BuildCanonicalVertexKey(const Indices & activeConstraints,
                             const Indices & firstGlobalVertices,
                             const Indices & secondGlobalVertices,
                             const UnsignedInteger firstFacetCount,
                             CanonicalVertexKey & key)
{
  key.firstFace = Indices(0);
  key.secondFace = Indices(0);
  for (UnsignedInteger local = 0; local < firstFacetCount; ++local)
    if (!ContainsIndex(activeConstraints, local))
      key.firstFace.add(firstGlobalVertices[local]);
  for (UnsignedInteger local = 0; local < secondGlobalVertices.getSize(); ++local)
    if (!ContainsIndex(activeConstraints, firstFacetCount + local))
      key.secondFace.add(secondGlobalVertices[local]);
  if (!key.firstFace.getSize() || !key.secondFace.getSize()) return false;
  std::sort(key.firstFace.begin(), key.firstFace.end());
  std::sort(key.secondFace.begin(), key.secondFace.end());
  return true;
}

template <typename Field>
Bool TriangulateWithCanonicalOrder(const ConvexPolytopeDescription<Field> & description,
                                   const Indices & firstGlobalVertices,
                                   const Indices & secondGlobalVertices,
                                   const UnsignedInteger dimension,
                                   const UnsignedInteger firstFacetCount,
                                   Collection<UnsignedInteger> & flatSimplices,
                                   UnsignedInteger & simplexCount,
                                   Collection<CanonicalVertexKey> & sortedKeys,
                                   Bool & duplicateKey)
{
  duplicateKey = false;
  flatSimplices = Collection<UnsignedInteger>(0);
  simplexCount = 0;
  const UnsignedInteger vertexCount = description.vertices.getSize();
  sortedKeys = Collection<CanonicalVertexKey>(vertexCount);
  if (!vertexCount) return true;

  // A lower-dimensional intersection (a touching face or edge, for example)
  // carries zero volume and must be discarded before canonical keys are
  // inspected: every vertex of a coplanar overlap can share the same pair of
  // minimal input faces.  Rank is decided with the same conservative scalar
  // filter / exact rational fallback as the clipping kernel.  The vertices
  // live in the q-dimensional working coordinates in which the description was
  // built; an affine map into the ambient space preserves affine rank.
  if (vertexCount <= dimension) return true;
  Collection<Collection<Field>> differences(vertexCount - 1);
  for (UnsignedInteger vertex = 1; vertex < vertexCount; ++vertex)
  {
    differences[vertex - 1] = Collection<Field>(dimension);
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      differences[vertex - 1][coordinate] =
        description.vertices[vertex][coordinate] - description.vertices[0][coordinate];
  }
  UnsignedInteger affineRank = 0;
  const MatrixStatus rankStatus = ComputeRank(differences, dimension, affineRank);
  if (rankStatus == MatrixStatus::Uncertain) return false;
  if (affineRank < dimension) return true;

  Collection<CanonicalVertexKey> keys(vertexCount);
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
    if (!BuildCanonicalVertexKey(description.activeConstraints[vertex],
                                 firstGlobalVertices,
                                 secondGlobalVertices,
                                 firstFacetCount,
                                 keys[vertex]))
      return false;

  Indices order(vertexCount);
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
    order[vertex] = vertex;
  const CanonicalVertexKeyLess keyLess;
  std::sort(order.begin(), order.end(),
            [&](const UnsignedInteger left, const UnsignedInteger right)
            {
              return keyLess(keys[left], keys[right]);
            });
  for (UnsignedInteger position = 1; position < vertexCount; ++position)
    if (SameCanonicalVertexKey(keys[order[position - 1]], keys[order[position]]))
    {
      duplicateKey = true;
      return false;
    }

  Collection<Collection<Field>> sortedVertices(vertexCount);
  Collection<Indices> sortedActiveConstraints(vertexCount);
  for (UnsignedInteger position = 0; position < vertexCount; ++position)
  {
    const UnsignedInteger source = order[position];
    sortedVertices[position] = description.vertices[source];
    sortedActiveConstraints[position] = description.activeConstraints[source];
    sortedKeys[position] = keys[source];
  }

  PolytopeTriangulator<Field> triangulator(sortedVertices,
                                           sortedActiveConstraints,
                                           dimension);
  return triangulator.triangulate(flatSimplices, simplexCount);
}

template <typename Field>
MatrixStatus SolveCanonicalPoint(const CanonicalVertexKey & key,
                                 const VertexCache<Field> & firstVertexCache,
                                 const VertexCache<Field> & secondVertexCache,
                                 const UnsignedInteger dimension,
                                 Collection<Field> & point)
{
  const UnsignedInteger firstCount = key.firstFace.getSize();
  const UnsignedInteger secondCount = key.secondFace.getSize();
  if (!firstCount || !secondCount) return MatrixStatus::Singular;
  if (firstCount == 1)
  {
    point = firstVertexCache.Point(key.firstFace[0]);
    return MatrixStatus::Success;
  }
  if (secondCount == 1)
  {
    point = secondVertexCache.Point(key.secondFace[0]);
    return MatrixStatus::Success;
  }

  const UnsignedInteger firstFree = firstCount - 1;
  const UnsignedInteger secondFree = secondCount - 1;
  const UnsignedInteger unknownCount = firstFree + secondFree;
  if (unknownCount > dimension) return MatrixStatus::Singular;
  const UnsignedInteger stride = unknownCount + 1;
  Collection<Field> augmented(dimension * stride, Field(0));
  const Collection<Field> firstOrigin = firstVertexCache.Point(key.firstFace[0]);
  const Collection<Field> secondOrigin = secondVertexCache.Point(key.secondFace[0]);

  Scalar coordinateScale = 0.0;
  if constexpr (std::is_same<Field, Scalar>::value)
  {
    for (UnsignedInteger i = 0; i < firstCount; ++i)
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        coordinateScale = std::max(coordinateScale,
                                   ConvertToScalar(AbsValue(firstVertexCache(key.firstFace[i], coordinate))));
    for (UnsignedInteger i = 0; i < secondCount; ++i)
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        coordinateScale = std::max(coordinateScale,
                                   ConvertToScalar(AbsValue(secondVertexCache(key.secondFace[i], coordinate))));
  }

  for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
  {
    augmented[coordinate * stride + unknownCount] = secondOrigin[coordinate] - firstOrigin[coordinate];
    for (UnsignedInteger i = 1; i < firstCount; ++i)
      augmented[coordinate * stride + (i - 1)] =
        firstVertexCache(key.firstFace[i], coordinate) - firstOrigin[coordinate];
    for (UnsignedInteger j = 1; j < secondCount; ++j)
      augmented[coordinate * stride + firstFree + (j - 1)] =
        -(secondVertexCache(key.secondFace[j], coordinate) - secondOrigin[coordinate]);
  }

  Scalar matrixScale = 0.0;
  if constexpr (std::is_same<Field, Scalar>::value)
    for (UnsignedInteger index = 0; index < augmented.getSize(); ++index)
      matrixScale = std::max(matrixScale, ConvertToScalar(AbsValue(augmented[index])));
  if constexpr (std::is_same<Field, Scalar>::value)
  {
    if (matrixScale == 0.0)
    {
      point = firstOrigin;
      return MatrixStatus::Success;
    }
  }

  for (UnsignedInteger column = 0; column < unknownCount; ++column)
  {
    UnsignedInteger pivotRow = column;
    Field best = AbsValue(augmented[column * stride + column]);
    for (UnsignedInteger row = column + 1; row < dimension; ++row)
    {
      const Field candidate = AbsValue(augmented[row * stride + column]);
      if (candidate > best)
      {
        best = candidate;
        pivotRow = row;
      }
    }
    if constexpr (std::is_same<Field, Scalar>::value)
    {
      if (ConvertToScalar(best) <= std::sqrt(SpecFunc::ScalarEpsilon) * matrixScale)
        return MatrixStatus::Uncertain;
    }
    else
    {
      if (best == Field(0)) return MatrixStatus::Singular;
    }
    if (pivotRow != column)
      for (UnsignedInteger j = column; j < stride; ++j)
        std::swap(augmented[column * stride + j], augmented[pivotRow * stride + j]);
    const Field pivot = augmented[column * stride + column];
    for (UnsignedInteger row = column + 1; row < dimension; ++row)
    {
      const Field factor = augmented[row * stride + column] / pivot;
      if (factor == Field(0)) continue;
      for (UnsignedInteger j = column; j < stride; ++j)
        augmented[row * stride + j] -= factor * augmented[column * stride + j];
    }
  }

  if constexpr (std::is_same<Field, Scalar>::value)
  {
    const Scalar residualTolerance = 100.0 * SpecFunc::ScalarEpsilon * coordinateScale;
    for (UnsignedInteger row = unknownCount; row < dimension; ++row)
      if (ConvertToScalar(AbsValue(augmented[row * stride + unknownCount])) > residualTolerance)
        return MatrixStatus::Uncertain;
  }
  else
  {
    for (UnsignedInteger row = unknownCount; row < dimension; ++row)
      if (augmented[row * stride + unknownCount] != Field(0))
        return MatrixStatus::Singular;
  }

  Collection<Field> coefficients(unknownCount, Field(0));
  for (UnsignedInteger position = unknownCount; position > 0; --position)
  {
    const UnsignedInteger row = position - 1;
    Field value = augmented[row * stride + unknownCount];
    for (UnsignedInteger column = row + 1; column < unknownCount; ++column)
      value -= augmented[row * stride + column] * coefficients[column];
    coefficients[row] = value / augmented[row * stride + row];
  }
  point = firstOrigin;
  for (UnsignedInteger i = 1; i < firstCount; ++i)
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      point[coordinate] += coefficients[i - 1]
                           * (firstVertexCache(key.firstFace[i], coordinate) - firstOrigin[coordinate]);
  if constexpr (std::is_same<Field, Scalar>::value)
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      if (!std::isfinite(ConvertToScalar(point[coordinate])))
        return MatrixStatus::Uncertain;
  return MatrixStatus::Success;
}

Bool ComputeMeshBounds(const Mesh & mesh,
                       Point & lower,
                       Point & upper)
{
  const UnsignedInteger dimension = mesh.getDimension();
  const Sample vertices = mesh.getVertices();
  if (!vertices.getSize()) return false;
  const Scalar * vertexData = vertices.data();
  lower = Point(dimension);
  upper = Point(dimension);
  for (UnsignedInteger k = 0; k < dimension; ++k)
  {
    lower[k] = vertexData[k];
    upper[k] = vertexData[k];
  }
  for (UnsignedInteger i = 1; i < vertices.getSize(); ++i)
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      const Scalar value = vertexData[i * dimension + k];
      if (value < lower[k]) lower[k] = value;
      if (value > upper[k]) upper[k] = value;
    }
  return true;
}

Bool BoundsSeparated(const Point & lowerFirst,
                     const Point & upperFirst,
                     const Point & lowerSecond,
                     const Point & upperSecond,
                     const UnsignedInteger dimension)
{
  for (UnsignedInteger k = 0; k < dimension; ++k)
    if ((upperFirst[k] < lowerSecond[k]) || (upperSecond[k] < lowerFirst[k]))
      return true;
  return false;
}

Bool OverlapAabb(const Sample & lowerFirst,
                 const Sample & upperFirst,
                 const UnsignedInteger firstIndex,
                 const Sample & lowerSecond,
                 const Sample & upperSecond,
                 const UnsignedInteger secondIndex,
                 const UnsignedInteger dimension)
{
  for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
  {
    if (upperFirst(firstIndex, coordinate) < lowerSecond(secondIndex, coordinate)) return false;
    if (upperSecond(secondIndex, coordinate) < lowerFirst(firstIndex, coordinate)) return false;
  }
  return true;
}

struct AabbNode
{
  Point lower;
  Point upper;
  UnsignedInteger left = NoIndex;
  UnsignedInteger right = NoIndex;
  UnsignedInteger begin = 0;
  UnsignedInteger end = 0;
};

Collection<Indices> BuildCandidatePairs(const Mesh & first,
                                        const Mesh & second,
                                        const UnsignedInteger dimension)
{
  const UnsignedInteger firstCount = first.getSimplicesNumber();
  const UnsignedInteger secondCount = second.getSimplicesNumber();
  Collection<Indices> pairs;
  if (!firstCount || !secondCount) return pairs;

  const IndicesCollection firstSimplices = first.getSimplices();
  const IndicesCollection secondSimplices = second.getSimplices();
  const Sample firstVertices = first.getVertices();
  const Sample secondVertices = second.getVertices();
  // Each mesh is scanned over its own intrinsic dimension: a mesh of intrinsic
  // dimension q < D stores q+1 distinct vertex indices followed by padding.
  const UnsignedInteger firstSimplexSize = first.getIntrinsicDimension() + 1;
  const UnsignedInteger secondSimplexSize = second.getIntrinsicDimension() + 1;

  Sample firstLower(firstCount, dimension);
  Sample firstUpper(firstCount, dimension);
  for (UnsignedInteger simplex = 0; simplex < firstCount; ++simplex)
  {
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
    {
      Scalar lower = firstVertices(firstSimplices(simplex, 0), coordinate);
      Scalar upper = lower;
      for (UnsignedInteger local = 1; local < firstSimplexSize; ++local)
      {
        const Scalar value = firstVertices(firstSimplices(simplex, local), coordinate);
        lower = std::min(lower, value);
        upper = std::max(upper, value);
      }
      firstLower(simplex, coordinate) = lower;
      firstUpper(simplex, coordinate) = upper;
    }
  }

  Sample secondLower(secondCount, dimension);
  Sample secondUpper(secondCount, dimension);
  for (UnsignedInteger simplex = 0; simplex < secondCount; ++simplex)
  {
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
    {
      Scalar lower = secondVertices(secondSimplices(simplex, 0), coordinate);
      Scalar upper = lower;
      for (UnsignedInteger local = 1; local < secondSimplexSize; ++local)
      {
        const Scalar value = secondVertices(secondSimplices(simplex, local), coordinate);
        lower = std::min(lower, value);
        upper = std::max(upper, value);
      }
      secondLower(simplex, coordinate) = lower;
      secondUpper(simplex, coordinate) = upper;
    }
  }

  Collection<Unsigned64BitsInteger> keys;
  const UnsignedInteger gridThreshold = ResourceMap::GetAsUnsignedInteger("Mesh-GridThreshold");
  const Bool exhaustive = (secondCount <= gridThreshold)
                          && (firstCount <= gridThreshold / std::max<UnsignedInteger>(secondCount, 1));
  if (exhaustive)
  {
    for (UnsignedInteger firstIndex = 0; firstIndex < firstCount; ++firstIndex)
      for (UnsignedInteger secondIndex = 0; secondIndex < secondCount; ++secondIndex)
        if (OverlapAabb(firstLower, firstUpper, firstIndex,
                        secondLower, secondUpper, secondIndex, dimension))
          keys.add((static_cast<Unsigned64BitsInteger>(firstIndex) << 32)
                   | static_cast<Unsigned64BitsInteger>(secondIndex));
  }
  else
  {
    Collection<UnsignedInteger> order(secondCount);
    for (UnsignedInteger index = 0; index < secondCount; ++index) order[index] = index;
    Collection<AabbNode> nodes;
    const auto center = [&](const UnsignedInteger index, const UnsignedInteger coordinate)
    {
      return 0.5 * (secondLower(index, coordinate) + secondUpper(index, coordinate));
    };
    const auto buildNode = [&](auto & self,
                               const UnsignedInteger begin,
                               const UnsignedInteger end) -> UnsignedInteger
    {
      Point nodeLower(dimension, 0.0);
      Point nodeUpper(dimension, 0.0);
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      {
        nodeLower[coordinate] = secondLower(order[begin], coordinate);
        nodeUpper[coordinate] = secondUpper(order[begin], coordinate);
      }
      for (UnsignedInteger position = begin + 1; position < end; ++position)
      {
        const UnsignedInteger index = order[position];
        for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        {
          nodeLower[coordinate] = std::min(nodeLower[coordinate], secondLower(index, coordinate));
          nodeUpper[coordinate] = std::max(nodeUpper[coordinate], secondUpper(index, coordinate));
        }
      }
      AabbNode node;
      node.lower = nodeLower;
      node.upper = nodeUpper;
      node.begin = begin;
      node.end = end;
      const UnsignedInteger nodeIndex = nodes.getSize();
      nodes.add(node);
      if (end - begin <= 8)
        return nodeIndex;

      UnsignedInteger splitAxis = 0;
      Scalar largestExtent = nodeUpper[0] - nodeLower[0];
      for (UnsignedInteger coordinate = 1; coordinate < dimension; ++coordinate)
      {
        const Scalar extent = nodeUpper[coordinate] - nodeLower[coordinate];
        if (extent > largestExtent)
        {
          largestExtent = extent;
          splitAxis = coordinate;
        }
      }
      const UnsignedInteger middle = begin + (end - begin) / 2;
      std::nth_element(order.begin() + begin, order.begin() + middle, order.begin() + end,
                       [&](const UnsignedInteger left, const UnsignedInteger right)
                       {
                         const Scalar leftCenter = center(left, splitAxis);
                         const Scalar rightCenter = center(right, splitAxis);
                         if (leftCenter < rightCenter) return true;
                         if (leftCenter > rightCenter) return false;
                         return left < right;
                       });
      const UnsignedInteger leftChild = self(self, begin, middle);
      const UnsignedInteger rightChild = self(self, middle, end);
      nodes[nodeIndex].left = leftChild;
      nodes[nodeIndex].right = rightChild;
      return nodeIndex;
    };
    const UnsignedInteger root = buildNode(buildNode, 0, secondCount);

    Collection<UnsignedInteger> stack;
    for (UnsignedInteger firstIndex = 0; firstIndex < firstCount; ++firstIndex)
    {
      stack = Collection<UnsignedInteger>(0);
      stack.add(root);
      while (stack.getSize())
      {
        const UnsignedInteger nodeIndex = stack[stack.getSize() - 1];
        stack.resize(stack.getSize() - 1);
        const AabbNode & node = nodes[nodeIndex];
        Bool disjoint = false;
        for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
          if ((firstUpper(firstIndex, coordinate) < node.lower[coordinate])
              || (node.upper[coordinate] < firstLower(firstIndex, coordinate)))
          {
            disjoint = true;
            break;
          }
        if (disjoint) continue;
        if (node.left == NoIndex)
        {
          for (UnsignedInteger position = node.begin; position < node.end; ++position)
          {
            const UnsignedInteger secondIndex = order[position];
            if (OverlapAabb(firstLower, firstUpper, firstIndex,
                            secondLower, secondUpper, secondIndex, dimension))
              keys.add((static_cast<Unsigned64BitsInteger>(firstIndex) << 32)
                       | static_cast<Unsigned64BitsInteger>(secondIndex));
          }
        }
        else
        {
          stack.add(node.left);
          stack.add(node.right);
        }
      }
    }
  }

  std::sort(keys.begin(), keys.end());
  keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
  pairs = Collection<Indices>(keys.getSize());
  for (UnsignedInteger index = 0; index < keys.getSize(); ++index)
  {
    Indices pair(2);
    pair[0] = static_cast<UnsignedInteger>(keys[index] >> 32);
    pair[1] = static_cast<UnsignedInteger>(keys[index] & 0xffffffffULL);
    pairs[index] = pair;
  }
  return pairs;
}

} // anonymous namespace

namespace ConvexIntersection
{

ConvexPolytope IntersectPolytope(const Mesh & first,
                                 const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (ValidateIntersectionInputs(first, second))
  {
    ConvexPolytope emptyPolytope;
    emptyPolytope.dimension = dimension;
    emptyPolytope.vertices = Sample(0, dimension);
    emptyPolytope.halfSpaces = Collection<Collection<Scalar>>(0);
    emptyPolytope.activeHalfSpaces = Collection<Indices>(0);
    return emptyPolytope;
  }

  Point firstLower;
  Point firstUpper;
  Point secondLower;
  Point secondUpper;
  if (ComputeMeshBounds(first, firstLower, firstUpper)
      && ComputeMeshBounds(second, secondLower, secondUpper)
      && BoundsSeparated(firstLower, firstUpper, secondLower, secondUpper, dimension))
  {
    ConvexPolytope emptyPolytope;
    emptyPolytope.dimension = dimension;
    emptyPolytope.vertices = Sample(0, dimension);
    emptyPolytope.halfSpaces = Collection<Collection<Scalar>>(0);
    emptyPolytope.activeHalfSpaces = Collection<Indices>(0);
    return emptyPolytope;
  }

  const ConvexMeshTopology firstTopology = BuildMeshTopology(first);
  const ConvexMeshTopology secondTopology = BuildMeshTopology(second);
  DoubleGrouping firstGrouping;
  DoubleGrouping secondGrouping;

  ConvexPolytopeDescription<Scalar> scalarDescription;
  if (SolveIntersectionPolytope<Scalar>(first, second,
                                        firstTopology, secondTopology,
                                        &firstGrouping, &secondGrouping,
                                        scalarDescription))
    return ConvertToPublicPolytope<Scalar>(scalarDescription, dimension);

#ifdef OPENTURNS_HAVE_BOOST
  ConvexPolytopeDescription<Rational> exactDescription;
  if (SolveIntersectionPolytope<Rational>(first, second,
                                          firstTopology, secondTopology,
                                          &firstGrouping, &secondGrouping,
                                          exactDescription))
    return ConvertToPublicPolytope<Rational>(exactDescription, dimension);
  throw InternalException(HERE) << "Exact convex mesh intersection failed to converge";
#else
  throw NotYetImplementedException(HERE) << "Exact convex mesh intersection requires Boost.Multiprecision";
#endif
}

Mesh Intersect(const Mesh & first,
               const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (ValidateIntersectionInputs(first, second))
    return MakeEmptyMesh(dimension);

  Point firstLower;
  Point firstUpper;
  Point secondLower;
  Point secondUpper;
  if (ComputeMeshBounds(first, firstLower, firstUpper)
      && ComputeMeshBounds(second, secondLower, secondUpper)
      && BoundsSeparated(firstLower, firstUpper, secondLower, secondUpper, dimension))
    return MakeEmptyMesh(dimension);

  if (dimension == 1)
  {
    Scalar firstIntervalLower = 0.0;
    Scalar firstIntervalUpper = 0.0;
    Scalar secondIntervalLower = 0.0;
    Scalar secondIntervalUpper = 0.0;
    if (ComputeConvexInterval(first, firstIntervalLower, firstIntervalUpper)
        && ComputeConvexInterval(second, secondIntervalLower, secondIntervalUpper))
    {
      const Scalar intersectionLower = std::max(firstIntervalLower, secondIntervalLower);
      const Scalar intersectionUpper = std::min(firstIntervalUpper, secondIntervalUpper);
      if (!(intersectionUpper > intersectionLower))
        return MakeEmptyMesh(1);
      Sample resultVertices(2, 1);
      resultVertices(0, 0) = intersectionLower;
      resultVertices(1, 0) = intersectionUpper;
      IndicesCollection resultSimplices(1, 2);
      resultSimplices(0, 0) = 0;
      resultSimplices(0, 1) = 1;
      Mesh result(resultVertices, resultSimplices);
      result.setIsConvex(true);
      return result;
    }
  }

  const ConvexMeshTopology firstTopology = BuildMeshTopology(first);
  const ConvexMeshTopology secondTopology = BuildMeshTopology(second);
  DoubleGrouping firstGrouping;
  DoubleGrouping secondGrouping;

  ConvexPolytopeDescription<Scalar> scalarDescription;
  Mesh result;
  if (SolveIntersectionPolytope<Scalar>(first, second,
                                        firstTopology, secondTopology,
                                        &firstGrouping, &secondGrouping,
                                        scalarDescription))
  {
    if (BuildMeshFromPolytope<Scalar>(scalarDescription, dimension, result))
      return result;
  }

#ifdef OPENTURNS_HAVE_BOOST
  ConvexPolytopeDescription<Rational> exactDescription;
  if (SolveIntersectionPolytope<Rational>(first, second,
                                          firstTopology, secondTopology,
                                          &firstGrouping, &secondGrouping,
                                          exactDescription))
  {
    if (BuildMeshFromPolytope<Rational>(exactDescription, dimension, result))
      return result;
    throw InternalException(HERE) << "Exact convex mesh intersection triangulation failed";
  }
  throw InternalException(HERE) << "Exact convex mesh intersection failed to converge";
#else
  throw NotYetImplementedException(HERE) << "Exact convex mesh intersection requires Boost.Multiprecision";
#endif
}


Mesh IntersectGeneral(const Mesh & first,
                      const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (second.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Cannot intersect meshes of different dimensions ("
                                          << dimension << " and " << second.getDimension() << ")";
  if (dimension == 0)
    throw NotYetImplementedException(HERE) << "Intersection of zero-dimensional meshes is not implemented";
  if ((first.getSimplicesNumber() == 0) || (second.getSimplicesNumber() == 0))
  {
    Mesh result = MakeEmptyMesh(dimension);
    result.setIsConvex(first.isConvex() && second.isConvex());
    return result;
  }
  const UnsignedInteger firstIntrinsicDimension = first.getIntrinsicDimension();
  const UnsignedInteger secondIntrinsicDimension = second.getIntrinsicDimension();
  const Bool firstIsFullDimension = (firstIntrinsicDimension == dimension);
  const Bool secondIsFullDimension = (secondIntrinsicDimension == dimension);
  if (!firstIsFullDimension && !secondIsFullDimension)
    throw NotYetImplementedException(HERE) << "Intersection of two lower-dimensional meshes is not yet implemented";
  if ((firstIntrinsicDimension == 0) || (secondIntrinsicDimension == 0))
    throw NotYetImplementedException(HERE) << "Intersection with a zero-dimensional mesh is not implemented";

  // Mixed intrinsic dimensions: one operand is full-dimensional and the other
  // is a pure q-dimensional mesh embedded in the same ambient space.  The
  // full-dimensional operand always plays the volume role, so the result is
  // symmetric regardless of the argument order.  The result is a pure
  // q-dimensional embedded mesh: lower-dimensional contacts (isolated points,
  // tangencies, coincident boundaries) have zero q-measure and are discarded.
  const Bool mixedDimension = !(firstIsFullDimension && secondIsFullDimension);
  const UnsignedInteger resultIntrinsicDimension =
    mixedDimension ? std::min(firstIntrinsicDimension, secondIntrinsicDimension) : dimension;
  const Mesh & volumeMesh = (mixedDimension && !firstIsFullDimension) ? second : first;
  const Mesh & lowerMesh = (mixedDimension && !firstIsFullDimension) ? first : second;

  const Sample volumeSamples = volumeMesh.getVertices();
  const Sample lowerSamples = lowerMesh.getVertices();
  for (UnsignedInteger i = 0; i < volumeSamples.getSize(); ++i)
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      if (!std::isfinite(volumeSamples(i, coordinate)))
        throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";
  for (UnsignedInteger i = 0; i < lowerSamples.getSize(); ++i)
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      if (!std::isfinite(lowerSamples(i, coordinate)))
        throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";

  const IndicesCollection volumeSimplices = volumeMesh.getSimplices();
  const IndicesCollection lowerSimplices = lowerMesh.getSimplices();
  const UnsignedInteger resultSimplexSize = resultIntrinsicDimension + 1;
  const VertexCache<Scalar> volumeScalarCache(volumeSamples);
  const VertexCache<Scalar> lowerScalarCache(lowerSamples);
  const SimplexConstraintCache volumeScalarConstraints =
    BuildScalarSimplexConstraintCache(volumeMesh, volumeScalarCache, dimension);
  SimplexConstraintCache lowerScalarConstraints;
  if (!mixedDimension)
    lowerScalarConstraints = BuildScalarSimplexConstraintCache(lowerMesh, lowerScalarCache, dimension);

#ifdef OPENTURNS_HAVE_BOOST
  std::unique_ptr<VertexCache<Rational>> volumeRationalCache;
  std::unique_ptr<VertexCache<Rational>> lowerRationalCache;
  std::once_flag rationalCacheFlag;
  const auto ensureRationalCaches = [&]()
  {
    std::call_once(rationalCacheFlag, [&]()
    {
      volumeRationalCache.reset(new VertexCache<Rational>(volumeSamples));
      lowerRationalCache.reset(new VertexCache<Rational>(lowerSamples));
    });
  };
#endif

  std::map<CanonicalVertexKey, UnsignedInteger, CanonicalVertexKeyLess> vertexIndexByKey;
  Sample outputVertices(0, dimension);
  Collection<Indices> outputSimplices;

  const auto resolveCanonicalPoint = [&](const CanonicalVertexKey & key) -> Point
  {
    Collection<Scalar> scalarPoint;
    MatrixStatus scalarStatus =
      SolveCanonicalPoint<Scalar>(key, volumeScalarCache, lowerScalarCache, dimension, scalarPoint);
    Point result(dimension);
    if (scalarStatus == MatrixStatus::Success)
    {
      for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
        result[coordinate] = ConvertToScalar(scalarPoint[coordinate]);
      return result;
    }
#ifdef OPENTURNS_HAVE_BOOST
    ensureRationalCaches();
    Collection<Rational> exactPoint;
    const MatrixStatus exactStatus =
      SolveCanonicalPoint<Rational>(key, *volumeRationalCache, *lowerRationalCache,
                                    dimension, exactPoint);
    if (exactStatus != MatrixStatus::Success)
      throw InternalException(HERE) << "Inconsistent canonical vertex provenance during mesh intersection ("
                                    << key.firstFace << " / " << key.secondFace << ")";
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      result[coordinate] = ConvertToScalar(exactPoint[coordinate]);
    return result;
#else
    throw NotYetImplementedException(HERE) << "Exact mesh intersection requires Boost.Multiprecision";
#endif
  };

  const auto getGlobalVertexIndex = [&](const CanonicalVertexKey & key) -> UnsignedInteger
  {
    const auto found = vertexIndexByKey.find(key);
    if (found != vertexIndexByKey.end()) return found->second;
    const Point coordinate = resolveCanonicalPoint(key);
    const UnsignedInteger index = outputVertices.getSize();
    outputVertices.add(coordinate);
    vertexIndexByKey.emplace(key, index);
    return index;
  };

  // Two full-dimensional simplices sharing a facet can both produce the same
  // intersection piece when the lower-dimensional simplex lies entirely in
  // that shared facet.  Canonical vertex identity and the ordered pulling
  // triangulation make those pieces identical, so they are merged here by
  // their sorted vertex set; otherwise the shared contact would be counted
  // twice in the intrinsic volume of the result.
  std::set<Indices> emittedMixedSimplices;

  const auto appendPolytope = [&](const Collection<UnsignedInteger> & flatSimplices,
                                  const UnsignedInteger simplexCount,
                                  const Collection<CanonicalVertexKey> & sortedKeys)
  {
    if (!simplexCount) return;
    const UnsignedInteger vertexCount = sortedKeys.getSize();
    Collection<UnsignedInteger> localToGlobal(vertexCount, NoIndex);
    for (UnsignedInteger index = 0; index < flatSimplices.getSize(); ++index)
    {
      const UnsignedInteger local = flatSimplices[index];
      if (localToGlobal[local] != NoIndex) continue;
      localToGlobal[local] = getGlobalVertexIndex(sortedKeys[local]);
    }
    const UnsignedInteger simplexSize = dimension + 1;
    for (UnsignedInteger simplex = 0; simplex < simplexCount; ++simplex)
    {
      Indices outputSimplex(simplexSize);
      for (UnsignedInteger local = 0; local < resultSimplexSize; ++local)
        outputSimplex[local] = localToGlobal[flatSimplices[simplex * resultSimplexSize + local]];
      // A lower-dimensional result uses the mesh convention of the leading
      // distinct vertex indices followed by padding equal to the last distinct
      // vertex index, so that the mesh reports its intrinsic dimension.
      for (UnsignedInteger local = resultSimplexSize; local < simplexSize; ++local)
        outputSimplex[local] = outputSimplex[resultSimplexSize - 1];
      if (mixedDimension)
      {
        const Indices simplexKey(outputSimplex.begin(),
                                 outputSimplex.begin() + resultSimplexSize);
        Indices sortedKey(simplexKey);
        std::sort(sortedKey.begin(), sortedKey.end());
        if (!emittedMixedSimplices.insert(sortedKey).second) continue;
      }
      outputSimplices.add(outputSimplex);
    }
  };

  const Collection<Indices> candidatePairs = BuildCandidatePairs(volumeMesh, lowerMesh, dimension);
  const auto computeSimplexPair = [&](const UnsignedInteger pairIndex,
                                      SimplexPairIntersection & pairResult)
  {
    try
    {
      const UnsignedInteger volumeSimplex = candidatePairs[pairIndex][0];
      const UnsignedInteger lowerSimplex = candidatePairs[pairIndex][1];
      Indices volumeGlobalVertices(dimension + 1);
      Indices lowerGlobalVertices(resultSimplexSize);
      for (UnsignedInteger local = 0; local <= dimension; ++local)
        volumeGlobalVertices[local] = volumeSimplices(volumeSimplex, local);
      for (UnsignedInteger local = 0; local < resultSimplexSize; ++local)
        lowerGlobalVertices[local] = lowerSimplices(lowerSimplex, local);

      const auto storeTriangulation = [&](const auto & description,
                                          Bool & duplicateKey) -> Bool
      {
        Collection<UnsignedInteger> flatSimplices;
        UnsignedInteger simplexCount = 0;
        Collection<CanonicalVertexKey> sortedKeys;
        duplicateKey = false;
        if (!TriangulateWithCanonicalOrder(description,
                                           volumeGlobalVertices,
                                           lowerGlobalVertices,
                                           resultIntrinsicDimension,
                                           dimension + 1,
                                           flatSimplices,
                                           simplexCount,
                                           sortedKeys,
                                           duplicateKey))
          return false;
        if (duplicateKey) return false;
        pairResult.flatSimplices = flatSimplices;
        pairResult.simplexCount = simplexCount;
        pairResult.sortedKeys = sortedKeys;
        return true;
      };

      if (mixedDimension)
      {
        ConvexPolytopeDescription<Scalar> scalarDescription;
        const MatrixStatus scalarStatus =
          SolveEmbeddedSimplexPair<Scalar>(volumeScalarConstraints.constraints[volumeSimplex],
                                           lowerGlobalVertices,
                                           lowerScalarCache,
                                           dimension,
                                           resultIntrinsicDimension,
                                           scalarDescription);
        if (scalarStatus == MatrixStatus::Singular)
          throw InvalidArgumentException(HERE) << "Lower-dimensional mesh has a degenerate simplex at index " << lowerSimplex;
        if (scalarStatus == MatrixStatus::Success)
        {
          Bool duplicateKey = false;
          if (storeTriangulation(scalarDescription, duplicateKey)) return;
        }
      }
      else if (volumeScalarConstraints.ready[volumeSimplex]
               && lowerScalarConstraints.ready[lowerSimplex])
      {
        // Separating-axis pre-test: facet normals of both simplices, plus the
        // edge-edge axes in dimension 3 (where facet normals alone are not
        // complete).  Rejected pairs leave pairResult empty and skip both the
        // double clipping and the rational fallback.
        if (ConstraintsSeparateSimplex(volumeScalarConstraints.constraints[volumeSimplex],
                                       lowerGlobalVertices,
                                       lowerScalarCache,
                                       dimension)
            || ConstraintsSeparateSimplex(lowerScalarConstraints.constraints[lowerSimplex],
                                          volumeGlobalVertices,
                                          volumeScalarCache,
                                          dimension)
            || ((dimension == 3)
                && EdgeAxesSeparateTetrahedra(volumeGlobalVertices,
                                              volumeScalarCache,
                                              lowerGlobalVertices,
                                              lowerScalarCache)))
          return;
        ConvexPolytopeDescription<Scalar> scalarDescription;
        if (SolveSimplexPair(volumeGlobalVertices,
                             volumeScalarCache,
                             volumeScalarConstraints.constraints[volumeSimplex],
                             lowerScalarConstraints.constraints[lowerSimplex],
                             dimension,
                             scalarDescription))
        {
          Bool duplicateKey = false;
          if (storeTriangulation(scalarDescription, duplicateKey)) return;
        }
      }

#ifdef OPENTURNS_HAVE_BOOST
      ensureRationalCaches();
      Collection<HalfSpace<Rational>> volumeRationalConstraints;
      Collection<HalfSpace<Rational>> lowerRationalConstraints;
      const MatrixStatus volumeConstraintStatus =
        ComputeSimplexConstraints(volumeGlobalVertices, *volumeRationalCache,
                                  dimension, volumeRationalConstraints);
      if (volumeConstraintStatus == MatrixStatus::Singular)
        throw InvalidArgumentException(HERE) << "First mesh has a degenerate simplex at index " << volumeSimplex;
      if (volumeConstraintStatus != MatrixStatus::Success)
        throw InternalException(HERE) << "Failed to build exact constraints for first simplex " << volumeSimplex;
      if (!mixedDimension)
      {
        const MatrixStatus lowerConstraintStatus =
          ComputeSimplexConstraints(lowerGlobalVertices, *lowerRationalCache,
                                    dimension, lowerRationalConstraints);
        if (lowerConstraintStatus == MatrixStatus::Singular)
          throw InvalidArgumentException(HERE) << "Second mesh has a degenerate simplex at index " << lowerSimplex;
        if (lowerConstraintStatus != MatrixStatus::Success)
          throw InternalException(HERE) << "Failed to build exact constraints for second simplex " << lowerSimplex;
      }

      ConvexPolytopeDescription<Rational> exactDescription;
      if (mixedDimension)
      {
        const MatrixStatus pairStatus =
          SolveEmbeddedSimplexPair<Rational>(volumeRationalConstraints,
                                             lowerGlobalVertices,
                                             *lowerRationalCache,
                                             dimension,
                                             resultIntrinsicDimension,
                                             exactDescription);
        if (pairStatus == MatrixStatus::Singular)
          throw InvalidArgumentException(HERE) << "Lower-dimensional mesh has a degenerate simplex at index " << lowerSimplex;
        if (pairStatus != MatrixStatus::Success)
          throw InternalException(HERE) << "Exact rational simplex intersection failed to converge";
      }
      else if (!SolveSimplexPair(volumeGlobalVertices,
                                 *volumeRationalCache,
                                 volumeRationalConstraints,
                                 lowerRationalConstraints,
                                 dimension,
                                 exactDescription))
        throw InternalException(HERE) << "Exact rational simplex intersection failed to converge";
      Bool duplicateKey = false;
      if (!storeTriangulation(exactDescription, duplicateKey))
      {
        if (duplicateKey)
          throw InvalidArgumentException(HERE) << "Non-conforming input mesh produced repeated canonical vertex identity";
        throw InternalException(HERE) << "Exact rational polytope triangulation failed";
      }
      return;
#else
      throw NotYetImplementedException(HERE) << "Exact mesh intersection requires Boost.Multiprecision";
#endif
    }
    catch (...)
    {
      pairResult.error = std::current_exception();
    }
  };

  const UnsignedInteger pairCount = candidatePairs.getSize();
  Collection<SimplexPairIntersection> pairResults(pairCount);
  const auto processPairRange = [&](const TBBImplementation::BlockedRange<UnsignedInteger> & range)
  {
    for (UnsignedInteger pairIndex = range.begin(); pairIndex != range.end(); ++pairIndex)
      computeSimplexPair(pairIndex, pairResults[pairIndex]);
  };
  // Fixed scheduler work-size cutoff: below this candidate count the serial
  // loop avoids TBB startup cost that can exceed the pair work.
  const UnsignedInteger parallelPairThreshold = 16;
  if ((pairCount >= parallelPairThreshold) && (TBBImplementation::GetThreadsNumber() > 1))
    TBBImplementation::ParallelFor(0, pairCount, processPairRange, 1);
  else
    processPairRange(TBBImplementation::BlockedRange<UnsignedInteger>(0, pairCount));

  for (UnsignedInteger pairIndex = 0; pairIndex < pairCount; ++pairIndex)
  {
    const SimplexPairIntersection & pairResult = pairResults[pairIndex];
    if (pairResult.error) std::rethrow_exception(pairResult.error);
    appendPolytope(pairResult.flatSimplices, pairResult.simplexCount, pairResult.sortedKeys);
  }

  IndicesCollection finalSimplices(outputSimplices.getSize(), dimension + 1);
  for (UnsignedInteger simplex = 0; simplex < outputSimplices.getSize(); ++simplex)
    for (UnsignedInteger local = 0; local <= dimension; ++local)
      finalSimplices(simplex, local) = outputSimplices[simplex][local];
  Mesh result(outputVertices, finalSimplices);
  // A lower-dimensional intersection is not a convex domain in the ambient
  // space, so the convex flag is only propagated for full-dimensional results.
  result.setIsConvex(!mixedDimension && first.isConvex() && second.isConvex());
  return result;
}

} // namespace ConvexIntersection

END_NAMESPACE_OPENTURNS
