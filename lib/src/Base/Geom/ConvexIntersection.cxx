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
#include <array>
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
#include "openturns/ConvexPolytope.hxx"
#include "openturns/Exception.hxx"
#include "openturns/KDTree.hxx"
#include "openturns/Log.hxx"
#include "openturns/PlatformInfo.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/Indices.hxx"
#include "openturns/IndicesCollection.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/TBBImplementation.hxx"

#ifdef OPENTURNS_HAVE_BOOST
#include <boost/multiprecision/cpp_int.hpp>
#endif

#if defined(__GNUC__) || defined(__clang__)
#define OT_CONVEX_RESTRICT __restrict__
#elif defined(_MSC_VER)
#define OT_CONVEX_RESTRICT __restrict
#else
#define OT_CONVEX_RESTRICT
#endif

BEGIN_NAMESPACE_OPENTURNS

namespace
{

// The double-precision path uses two scale-relative thresholds: values with
// magnitude above sqrt(SpecFunc::ScalarEpsilon) * scale are trusted, while any
// other value (including a small nonzero residual below the rounding-noise
// floor) returns Uncertain and restarts the computation in exact rational
// arithmetic.  Only an exact zero certifies boundary incidence; a small nonzero
// residual never does.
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

template <>
inline Scalar AbsValue<Scalar>(const Scalar & value)
{
  return std::abs(value);
}

// Restricted row kernels let the compiler vectorize the independent element
// updates while preserving the scalar operation order of every element.
template <typename Field>
inline void ScaleRow(Field * OT_CONVEX_RESTRICT row,
                     const Field pivot,
                     const UnsignedInteger begin,
                     const UnsignedInteger end)
{
  for (UnsignedInteger j = begin; j < end; ++j)
    row[j] /= pivot;
}

template <typename Field>
inline void SubtractScaledRow(Field * OT_CONVEX_RESTRICT row,
                              const Field * OT_CONVEX_RESTRICT source,
                              const Field factor,
                              const UnsignedInteger begin,
                              const UnsignedInteger end)
{
  for (UnsignedInteger j = begin; j < end; ++j)
    row[j] -= factor * source[j];
}

template <typename Field>
inline void SwapRowRange(Field * OT_CONVEX_RESTRICT left,
                         Field * OT_CONVEX_RESTRICT right,
                         const UnsignedInteger begin,
                         const UnsignedInteger end)
{
  for (UnsignedInteger j = begin; j < end; ++j)
    std::swap(left[j], right[j]);
}

// Exact half-away-from-zero rounding for scaled values in the quantisation
// range (below 2^53).  It matches std::llround bitwise but avoids the libm call
// on every boundary facet coefficient.
inline Signed64BitsInteger RoundHalfAwayFromZero(const Scalar value)
{
  const Scalar magnitude = std::abs(value);
  const Signed64BitsInteger truncated = static_cast<Signed64BitsInteger>(magnitude);
  const Scalar fraction = magnitude - 1.0 * truncated;
  const Signed64BitsInteger rounded = truncated + ((fraction >= 0.5) ? 1 : 0);
  return (value < 0.0) ? -rounded : rounded;
}

inline Sign ClassifySlack(const Scalar value, const Scalar scale)
{
  const Scalar tolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
  if (value > tolerance) return Sign::Positive;
  if (value < -tolerance) return Sign::Negative;
  if (value == 0.0) return Sign::Zero;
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
  const Signed64BitsInteger integerMantissa = static_cast<Signed64BitsInteger>(scaledFraction);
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

  const Field * Data() const
  {
    return data_.data();
  }

  const Field & operator()(const UnsignedInteger vertex,
                           const UnsignedInteger coordinate) const
  {
    return data_.data()[vertex * dimension_ + coordinate];
  }

  Collection<Field> Point(const UnsignedInteger vertex) const
  {
    Collection<Field> point(dimension_);
    const Field * data = Data();
    for (UnsignedInteger k = 0; k < dimension_; ++k)
      point[k] = data[vertex * dimension_ + k];
    return point;
  }

private:
  UnsignedInteger dimension_ = 0;
  Collection<Field> data_;
};

// When neededRows is non-null, only rows whose flag is non-zero are guaranteed
// to contain the corresponding inverse row; the other rows are skipped after
// their pivot step because no later operation reads them.
template <typename Field>
MatrixStatus InvertMatrix(const Collection<Field> & matrix,
                          const UnsignedInteger size,
                          Collection<Field> & inverse,
                          Collection<Field> & workspace,
                          const UnsignedInteger * neededRows = nullptr)
{
  const UnsignedInteger stride = 2 * size;
  const UnsignedInteger workSize = stride * size;
  if (workspace.getSize() != workSize)
    workspace = Collection<Field>(workSize);
  Field * a = &workspace[0];
  const Field * matrixData = matrix.data();
  Field scale = Field(0);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    Field * OT_CONVEX_RESTRICT row = a + i * stride;
    const Field * OT_CONVEX_RESTRICT sourceRow = matrixData + i * size;
    std::copy(sourceRow, sourceRow + size, row);
    std::fill(row + size, row + stride, Field(0));
    row[size + i] = Field(1);
    for (UnsignedInteger j = 0; j < size; ++j)
    {
      const Field magnitude = AbsValue(sourceRow[j]);
      if (magnitude > scale) scale = magnitude;
    }
  }
  if (scale == Field(0)) return MatrixStatus::Singular;

  // Gauss-Jordan elimination.  Columns left of the current pivot are already
  // zero in every remaining row (and in the pivot row after row swaps), so
  // the row operations start at column k without changing any result.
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
      SwapRowRange(a + k * stride, a + pivotRow * stride, k, stride);
    Field * pivotRowData = a + k * stride;
    const Field pivot = pivotRowData[k];
    ScaleRow(pivotRowData, pivot, k + 1, stride);
    const Field * pivotValues = pivotRowData;
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      if (i == k) continue;
      // Rows already used as a pivot keep their final position.  When only a
      // subset of inverse rows is requested, such a row can be dropped unless
      // it is still needed as a target; rows below the pivot are always kept
      // because they still participate in pivot selection and later updates.
      if ((i < k) && (neededRows != nullptr) && (neededRows[i] == 0)) continue;
      Field * row = a + i * stride;
      const Field factor = row[k];
      if (factor == Field(0)) continue;
      SubtractScaledRow(row, pivotValues, factor, k + 1, stride);
    }
  }
  if (inverse.getSize() != size * size)
    inverse = Collection<Field>(size * size);
  Field * inverseData = &inverse[0];
  // Only rows marked in neededRows are valid when a mask is supplied.
  for (UnsignedInteger i = 0; i < size; ++i)
    std::copy(a + i * stride + size, a + i * stride + stride, inverseData + i * size);
  return MatrixStatus::Success;
}

template <typename Field>
MatrixStatus InvertMatrix(const Collection<Field> & matrix,
                          const UnsignedInteger size,
                          Collection<Field> & inverse)
{
  Collection<Field> workspace;
  return InvertMatrix(matrix, size, inverse, workspace);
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
  const UnsignedInteger subsetSize = subset.getSize();
  const UnsignedInteger supersetSize = superset.getSize();
  if (subsetSize > supersetSize) return false;
  const UnsignedInteger * subsetData = subset.data();
  const UnsignedInteger * supersetData = superset.data();
  UnsignedInteger i = 0;
  UnsignedInteger j = 0;
  while ((i < subsetSize) && (j < supersetSize))
  {
    if (subsetData[i] == supersetData[j])
    {
      ++i;
      ++j;
    }
    else if (subsetData[i] > supersetData[j])
      ++j;
    else
      return false;
  }
  return i == subsetSize;
}

Indices IntersectSorted(const Indices & first,
                        const Indices & second)
{
  const UnsignedInteger firstSize = first.getSize();
  const UnsignedInteger secondSize = second.getSize();
  const UnsignedInteger * firstData = first.data();
  const UnsignedInteger * secondData = second.data();
  Indices result(0);
  UnsignedInteger i = 0;
  UnsignedInteger j = 0;
  while ((i < firstSize) && (j < secondSize))
  {
    if (firstData[i] == secondData[j])
    {
      result.add(firstData[i]);
      ++i;
      ++j;
    }
    else if (firstData[i] < secondData[j])
      ++i;
    else
      ++j;
  }
  return result;
}

#ifdef OPENTURNS_HAVE_BOOST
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
#endif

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
    const UnsignedInteger entryCount = simplicesNumber * simplexSize;
    Collection<UnsignedInteger> sortedVertices(entryCount);
    UnsignedInteger skipBits = 1;
    while ((UnsignedInteger(1) << skipBits) < simplexSize)
      ++skipBits;
    const UnsignedInteger skipMask = (UnsignedInteger(1) << skipBits) - 1;
    UnsignedInteger maxVertex = 0;
    UnsignedInteger * sortedData = entryCount ? &sortedVertices[0] : nullptr;

    // The packed 32-bit entry code (simplex << skipBits | omitted vertex) can
    // be combined with a 32-bit order-independent facet hash (XOR of mixed
    // vertex hashes) into one 64-bit record.  Three LSD radix passes over the
    // hash detect duplicate facets after exact comparison, without indirect
    // lookups into the sorted vertex rows during the sort.  Meshes too large
    // for a 32-bit entry code fall back to the full-key radix sort below.
    const Bool useHashSort = (simplicesNumber > 0)
      && ((((static_cast<Unsigned64BitsInteger>(simplicesNumber - 1) << skipBits) | skipMask))
          < (Unsigned64BitsInteger(1) << 32));
    Collection<Unsigned64BitsInteger> vertexHashes;
    Collection<Unsigned64BitsInteger> packedEntries;
    Collection<UnsignedInteger> entries;
    Unsigned64BitsInteger * vertexHashData = nullptr;
    Unsigned64BitsInteger * packedData = nullptr;
    UnsignedInteger * entriesData = nullptr;
    if (useHashSort)
    {
      vertexHashes = Collection<Unsigned64BitsInteger>(topology.vertexCount);
      if (topology.vertexCount)
        vertexHashData = &vertexHashes[0];
      for (UnsignedInteger vertex = 0; vertex < topology.vertexCount; ++vertex)
      {
        Unsigned64BitsInteger mixed = static_cast<Unsigned64BitsInteger>(vertex) + 0x9e3779b97f4a7c15ULL;
        mixed = (mixed ^ (mixed >> 30)) * 0xbf58476d1ce4e5b9ULL;
        mixed = (mixed ^ (mixed >> 27)) * 0x94d049bb133111ebULL;
        mixed ^= mixed >> 31;
        vertexHashData[vertex] = mixed & 0xffffffffULL;
      }
      packedEntries = Collection<Unsigned64BitsInteger>(entryCount);
      packedData = &packedEntries[0];
    }
    else
    {
      entries = Collection<UnsignedInteger>(entryCount);
      entriesData = entryCount ? &entries[0] : nullptr;
    }

    for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
    {
      const UnsignedInteger rowOffset = simplexIndex * simplexSize;
      const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
      UnsignedInteger * row = sortedData + rowOffset;
      for (UnsignedInteger j = 0; j < simplexSize; ++j)
        row[j] = simplexRow[j];
      for (UnsignedInteger j = 1; j < simplexSize; ++j)
      {
        const UnsignedInteger value = row[j];
        UnsignedInteger k = j;
        while ((k > 0) && (row[k - 1] > value))
        {
          row[k] = row[k - 1];
          --k;
        }
        row[k] = value;
      }
      for (UnsignedInteger j = 1; j < simplexSize; ++j)
        if (row[j] == row[j - 1])
          throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;
      if (row[simplexSize - 1] > maxVertex)
        maxVertex = row[simplexSize - 1];
      if (useHashSort)
      {
        Unsigned64BitsInteger rowHash = 0;
        for (UnsignedInteger j = 0; j < simplexSize; ++j)
          rowHash ^= vertexHashData[row[j]];
        for (UnsignedInteger skipped = 0; skipped < simplexSize; ++skipped)
        {
          const Unsigned64BitsInteger facetHash = (rowHash ^ vertexHashData[row[skipped]]) & 0xffffffffULL;
          const Unsigned64BitsInteger code =
            (static_cast<Unsigned64BitsInteger>(simplexIndex) << skipBits) | skipped;
          packedData[rowOffset + skipped] = (facetHash << 32) | code;
        }
      }
      else
      {
        for (UnsignedInteger skipped = 0; skipped < simplexSize; ++skipped)
          entriesData[rowOffset + skipped] = (simplexIndex << skipBits) | skipped;
      }
    }

    const UnsignedInteger * sortedDataConst = sortedData;
    const auto facetEqual = [&](const UnsignedInteger leftCode, const UnsignedInteger rightCode)
    {
      const UnsignedInteger leftSimplex = leftCode >> skipBits;
      const UnsignedInteger leftSkip = leftCode & skipMask;
      const UnsignedInteger rightSimplex = rightCode >> skipBits;
      const UnsignedInteger rightSkip = rightCode & skipMask;
      const UnsignedInteger * leftRow = sortedDataConst + leftSimplex * simplexSize;
      const UnsignedInteger * rightRow = sortedDataConst + rightSimplex * simplexSize;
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

    if (useHashSort)
    {
      Collection<Unsigned64BitsInteger> packedBuffer(entryCount);
      Unsigned64BitsInteger * source = packedData;
      Unsigned64BitsInteger * destination = &packedBuffer[0];
      Collection<UnsignedInteger> counts(2048, 0);
      UnsignedInteger * countsData = &counts[0];
      for (UnsignedInteger pass = 0; pass < 3; ++pass)
      {
        const UnsignedInteger shift = 32 + 11 * pass;
        const UnsignedInteger digitCount = (pass < 2) ? 2048 : 1024;
        const UnsignedInteger digitMask = digitCount - 1;
        std::fill(countsData, countsData + digitCount, 0);
        for (UnsignedInteger i = 0; i < entryCount; ++i)
          ++countsData[(source[i] >> shift) & digitMask];
        UnsignedInteger sum = 0;
        for (UnsignedInteger digit = 0; digit < digitCount; ++digit)
        {
          const UnsignedInteger count = countsData[digit];
          countsData[digit] = sum;
          sum += count;
        }
        for (UnsignedInteger i = 0; i < entryCount; ++i)
        {
          const Unsigned64BitsInteger record = source[i];
          destination[countsData[(record >> shift) & digitMask]++] = record;
        }
        std::swap(source, destination);
      }

      // Equal hashes are adjacent; compare exact facet keys inside each hash
      // group so that the rare hash collision leaves both facets as boundary.
      Collection<UnsignedInteger> boundaryCodes(0);
      for (UnsignedInteger begin = 0; begin < entryCount;)
      {
        const Unsigned64BitsInteger hash = source[begin] >> 32;
        UnsignedInteger end = begin + 1;
        while ((end < entryCount) && ((source[end] >> 32) == hash))
          ++end;
        const UnsignedInteger groupSize = end - begin;
        if (groupSize == 1)
        {
          boundaryCodes.add(static_cast<UnsignedInteger>(source[begin] & 0xffffffffULL));
        }
        else if (groupSize == 2)
        {
          const UnsignedInteger leftCode = static_cast<UnsignedInteger>(source[begin] & 0xffffffffULL);
          const UnsignedInteger rightCode = static_cast<UnsignedInteger>(source[begin + 1] & 0xffffffffULL);
          if (!facetEqual(leftCode, rightCode))
          {
            boundaryCodes.add(leftCode);
            boundaryCodes.add(rightCode);
          }
        }
        else
        {
          for (UnsignedInteger i = begin; i < end; ++i)
          {
            const UnsignedInteger code = static_cast<UnsignedInteger>(source[i] & 0xffffffffULL);
            UnsignedInteger matchCount = 1;
            for (UnsignedInteger j = begin; j < end; ++j)
            {
              if (j == i) continue;
              const UnsignedInteger otherCode = static_cast<UnsignedInteger>(source[j] & 0xffffffffULL);
              if (facetEqual(code, otherCode))
              {
                ++matchCount;
                if (matchCount > 2)
                  throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
              }
            }
            if (matchCount == 1)
              boundaryCodes.add(code);
          }
        }
        begin = end;
      }

      const UnsignedInteger boundaryCount = boundaryCodes.getSize();
      topology.boundaryOffsets = Collection<UnsignedInteger>(simplicesNumber + 1, 0);
      topology.boundaryFacets = Collection<BoundaryFacet>(boundaryCount);
      if (boundaryCount)
      {
        // Within one simplex, lexicographic facet order is decreasing order of
        // the omitted vertex index.  Two stable counting passes (omitted
        // vertex descending, then simplex index) therefore reproduce the exact
        // order of the full-key lexicographic sort and its simplex counting
        // sort, while remaining linear and deterministic.
        Collection<UnsignedInteger> bySkipped(boundaryCount);
        Collection<UnsignedInteger> skippedCounts(simplexSize, 0);
        UnsignedInteger * skippedCountData = &skippedCounts[0];
        const UnsignedInteger * boundaryData = boundaryCodes.data();
        for (UnsignedInteger i = 0; i < boundaryCount; ++i)
          ++skippedCountData[boundaryData[i] & skipMask];
        UnsignedInteger start = 0;
        for (UnsignedInteger skipped = simplexSize; skipped > 0; --skipped)
        {
          const UnsignedInteger count = skippedCountData[skipped - 1];
          skippedCountData[skipped - 1] = start;
          start += count;
        }
        UnsignedInteger * bySkippedData = &bySkipped[0];
        for (UnsignedInteger i = 0; i < boundaryCount; ++i)
        {
          const UnsignedInteger code = boundaryData[i];
          bySkippedData[skippedCountData[code & skipMask]++] = code;
        }

        Collection<UnsignedInteger> offsets(simplicesNumber + 1, 0);
        UnsignedInteger * offsetsData = &offsets[0];
        for (UnsignedInteger i = 0; i < boundaryCount; ++i)
          ++offsetsData[(bySkippedData[i] >> skipBits) + 1];
        for (UnsignedInteger s = 1; s <= simplicesNumber; ++s)
          offsetsData[s] += offsetsData[s - 1];
        Collection<UnsignedInteger> cursor(offsets);
        UnsignedInteger * cursorData = &cursor[0];
        UnsignedInteger * finalCodesData = &boundaryCodes[0];
        for (UnsignedInteger i = 0; i < boundaryCount; ++i)
        {
          const UnsignedInteger code = bySkippedData[i];
          finalCodesData[cursorData[code >> skipBits]++] = code;
        }
        topology.boundaryOffsets = offsets;
        for (UnsignedInteger b = 0; b < boundaryCount; ++b)
        {
          const UnsignedInteger code = finalCodesData[b];
          const UnsignedInteger simplexIndex = code >> skipBits;
          const UnsignedInteger skipped = code & skipMask;
          const UnsignedInteger vertex = sortedData[simplexIndex * simplexSize + skipped];
          const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
          UnsignedInteger localFacet = 0;
          while (simplexRow[localFacet] != vertex)
            ++localFacet;
          BoundaryFacet facet;
          facet.simplexIndex = simplexIndex;
          facet.localFacetIndex = localFacet;
          topology.boundaryFacets[b] = facet;
        }
      }
      return topology;
    }

    // Stable least-significant-digit counting sort of the facet keys over the
    // retained vertex coordinates, used when the packed hash representation
    // does not fit in a 32-bit entry code.
    Collection<UnsignedInteger> buffer(entryCount);
    Collection<UnsignedInteger> counts(maxVertex + 2, 0);
    UnsignedInteger * countsData = &counts[0];
    const UnsignedInteger countsSize = counts.getSize();
    UnsignedInteger * source = entriesData;
    UnsignedInteger * destination = &buffer[0];
    for (UnsignedInteger pass = 0; pass < dimension; ++pass)
    {
      const UnsignedInteger keyIndex = dimension - 1 - pass;
      std::fill(countsData, countsData + countsSize, 0);
      for (UnsignedInteger i = 0; i < entryCount; ++i)
      {
        const UnsignedInteger code = source[i];
        const UnsignedInteger simplexIndex = code >> skipBits;
        const UnsignedInteger skipped = code & skipMask;
        const UnsignedInteger position = keyIndex + ((keyIndex >= skipped) ? 1 : 0);
        ++countsData[sortedDataConst[simplexIndex * simplexSize + position] + 1];
      }
      for (UnsignedInteger i = 1; i < countsSize; ++i)
        countsData[i] += countsData[i - 1];
      for (UnsignedInteger i = 0; i < entryCount; ++i)
      {
        const UnsignedInteger code = source[i];
        const UnsignedInteger simplexIndex = code >> skipBits;
        const UnsignedInteger skipped = code & skipMask;
        const UnsignedInteger position = keyIndex + ((keyIndex >= skipped) ? 1 : 0);
        const UnsignedInteger key = sortedDataConst[simplexIndex * simplexSize + position];
        destination[countsData[key]++] = code;
      }
      std::swap(source, destination);
    }
    for (UnsignedInteger begin = 0; begin < entryCount;)
    {
      UnsignedInteger end = begin + 1;
      while ((end < entryCount) && facetEqual(source[begin], source[end]))
        ++end;
      const UnsignedInteger count = end - begin;
      if (count > 2)
        throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
      if (count == 1)
      {
        const UnsignedInteger simplexIndex = source[begin] >> skipBits;
        const UnsignedInteger skipPosition = source[begin] & skipMask;
        const UnsignedInteger vertex = sortedDataConst[simplexIndex * simplexSize + skipPosition];
        const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
        UnsignedInteger localFacet = 0;
        while (simplexRow[localFacet] != vertex)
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
  Collection<Signed64BitsInteger> quantizedKeys(0);
  Collection<Scalar> storedNormalized(0);
  Collection<UnsignedInteger> nextGroup(0);
  Collection<Unsigned64BitsInteger> groupHashes(0);

  const auto rebuildTable = [&](const UnsignedInteger newCapacity)
  {
    Collection<UnsignedInteger> newTable(newCapacity, NoIndex);
    const UnsignedInteger mask = newCapacity - 1;
    const UnsignedInteger groups = nextGroup.getSize();
    for (UnsignedInteger g = 0; g < groups; ++g)
      nextGroup[g] = NoIndex;
    const Unsigned64BitsInteger * groupHashData = groupHashes.data();
    for (UnsignedInteger g = 0; g < groups; ++g)
    {
      const Unsigned64BitsInteger hash = groupHashData[g];
      UnsignedInteger position = static_cast<UnsignedInteger>(hash) & mask;
      while (newTable[position] != NoIndex)
      {
        const UnsignedInteger head = newTable[position];
        Bool sameKey = groupHashData[head] == hash;
        if (sameKey)
        {
          const Signed64BitsInteger * key = &quantizedKeys[0] + g * simplexSize;
          const Signed64BitsInteger * headKey = &quantizedKeys[0] + head * simplexSize;
          for (UnsignedInteger k = 0; k < simplexSize; ++k)
            if (headKey[k] != key[k])
            {
              sameKey = false;
              break;
            }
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
  Collection<Scalar> inversionWorkspace(2 * simplexSize * simplexSize);
  Collection<UnsignedInteger> neededInverseRows(simplexSize, 0);
  UnsignedInteger * neededInverseRowsData = &neededInverseRows[0];
  Collection<Scalar> rawTerms(simplexSize);
  Collection<Scalar> normalized(simplexSize);
  Collection<Signed64BitsInteger> quantizedKey(simplexSize);
  Scalar * matrixData = &matrix[0];
  const Scalar * vertexData = vertexCache.Data();
  Scalar * rawTermsData = &rawTerms[0];
  Scalar * normalizedData = &normalized[0];
  Signed64BitsInteger * quantizedKeyData = &quantizedKey[0];

  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    const UnsignedInteger begin = topology.boundaryOffsets[simplexIndex];
    const UnsignedInteger end = topology.boundaryOffsets[simplexIndex + 1];
    if (begin == end) continue;

    const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
    {
      const UnsignedInteger vertex = simplexRow[column];
      const Scalar * vertexRow = vertexData + vertex * dimension;
      Scalar * cell = matrixData + column;
      for (UnsignedInteger row = 0; row < dimension; ++row)
      {
        *cell = vertexRow[row];
        cell += simplexSize;
      }
      matrixData[dimension * simplexSize + column] = 1.0;
    }

    for (UnsignedInteger k = 0; k < simplexSize; ++k)
      neededInverseRowsData[k] = 0;
    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
      neededInverseRowsData[topology.boundaryFacets[facetIndex].localFacetIndex] = 1;
    const MatrixStatus inversionStatus = InvertMatrix(
      matrix, simplexSize, inverse, inversionWorkspace, neededInverseRowsData);
    if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (inversionStatus == MatrixStatus::Singular)
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

    const Scalar * inverseData = inverse.data();
    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
    {
      const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
      Scalar magnitude = 0.0;
      const Scalar * inverseRow = inverseData + localFacet * simplexSize;
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        rawTermsData[k] = inverseRow[k];
        magnitude = std::max(magnitude, AbsValue(rawTermsData[k]));
      }
      if (!(magnitude > 0.0))
        throw InvalidArgumentException(HERE) << "Convex mesh produced a zero boundary inequality";
      Unsigned64BitsInteger quantizedHash = 1469598103934665603ULL;
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        normalizedData[k] = rawTermsData[k] / magnitude;
        const Signed64BitsInteger quantized =
          RoundHalfAwayFromZero(normalizedData[k] * quantizationScale);
        quantizedKeyData[k] = quantized;
        quantizedHash = (quantizedHash ^ static_cast<Unsigned64BitsInteger>(quantized))
                        * 0x100000001b3ULL;
      }

      if ((nextGroup.getSize() + 1) * 10 >= table.getSize() * 7)
        rebuildTable(2 * table.getSize());
      UnsignedInteger * tableData = &table[0];
      const UnsignedInteger mask = table.getSize() - 1;
      UnsignedInteger position = quantizedHash & mask;
      UnsignedInteger foundGroup = NoIndex;
      while (true)
      {
        if (tableData[position] == NoIndex)
        {
          const UnsignedInteger newGroup = nextGroup.getSize();
          HalfSpace<Scalar> halfSpace;
          halfSpace.terms = rawTerms;
          quantizedKeys.add(quantizedKey);
          storedNormalized.add(normalized);
          nextGroup.add(NoIndex);
          groupHashes.add(quantizedHash);
          grouping.constraints.add(halfSpace);
          grouping.groupRepresentative.add(facetIndex);
          tableData[position] = newGroup;
          grouping.facetConstraint[facetIndex] = newGroup;
          break;
        }
        const UnsignedInteger head = tableData[position];
        if (groupHashes[head] != quantizedHash)
        {
          position = (position + 1) & mask;
          continue;
        }
        const Signed64BitsInteger * headKey = &quantizedKeys[0] + head * simplexSize;
        Bool sameKey = true;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          if (headKey[k] != quantizedKeyData[k])
          {
            sameKey = false;
            break;
          }
        if (!sameKey)
        {
          position = (position + 1) & mask;
          continue;
        }
        const UnsignedInteger * nextGroupData = nextGroup.data();
        for (UnsignedInteger candidate = head; candidate != NoIndex; candidate = nextGroupData[candidate])
        {
          const Scalar * stored = &storedNormalized[0] + candidate * simplexSize;
          Scalar maximumDifference = 0.0;
          for (UnsignedInteger k = 0; k < simplexSize; ++k)
            maximumDifference = std::max(maximumDifference, AbsValue(stored[k] - normalizedData[k]));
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
          groupHashes.add(quantizedHash);
          grouping.constraints.add(halfSpace);
          grouping.groupRepresentative.add(facetIndex);
          tableData = &table[0];
          tableData[position] = newGroup;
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
  Collection<Field> inversionWorkspace(2 * simplexSize * simplexSize);
  Collection<Field> rawTerms(simplexSize);
  const auto fillMatrix = [&](const UnsignedInteger simplexIndex)
  {
    const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
    {
      const UnsignedInteger vertex = simplexRow[column];
      for (UnsignedInteger row = 0; row < dimension; ++row)
        matrix[row * simplexSize + column] = vertexCache(vertex, row);
      matrix[dimension * simplexSize + column] = Field(1);
    }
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
      const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse, inversionWorkspace);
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
        const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
        Bool valid = true;
        for (UnsignedInteger j = 0; j < simplexSize; ++j)
        {
          if (j == facet.localFacetIndex) continue;
          const UnsignedInteger vertex = simplexRow[j];
          if (vertexValue(vertex) != Field(0))
          {
            valid = false;
            break;
          }
        }
        if (valid)
        {
          const UnsignedInteger excluded = simplexRow[facet.localFacetIndex];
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
      const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse, inversionWorkspace);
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
    const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse, inversionWorkspace);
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
    const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
    for (UnsignedInteger facetIndex = begin; facetIndex < end; ++facetIndex)
    {
      const UnsignedInteger constraintIndex = facetConstraint[facetIndex];
      const UnsignedInteger localFacet = topology.boundaryFacets[facetIndex].localFacetIndex;
      for (UnsignedInteger j = 0; j < simplexSize; ++j)
      {
        if (j == localFacet) continue;
        vertexIncidence[simplexRow[j]].add(constraintIndex);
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
        const Scalar filterTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
        if (scalarValue == 0.0)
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
DeterminantStatus ComputeSimplexDeterminant(const Collection<const Field *> & vertexPointers,
                                            const UnsignedInteger * simplexVertices,
                                            const UnsignedInteger dimension,
                                            Collection<Field> & workspace)
{
  const UnsignedInteger size = dimension + 1;
  if (workspace.getSize() != size * size)
    workspace = Collection<Field>(size * size);
  Field * matrixData = &workspace[0];
  Field scale = Field(0);
  for (UnsignedInteger column = 0; column < size; ++column)
  {
    const Field * vertex = vertexPointers[simplexVertices[column]];
    Field * cell = matrixData + column;
    for (UnsignedInteger row = 0; row < dimension; ++row)
    {
      const Field entry = vertex[row];
      *cell = entry;
      cell += size;
      const Field magnitude = AbsValue(entry);
      if (magnitude > scale) scale = magnitude;
    }
  }
  const Field one = Field(1);
  std::fill(matrixData + dimension * size, matrixData + (dimension + 1) * size, one);
  if (one > scale) scale = one;
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    UnsignedInteger pivotRow = k;
    Field * rowK = matrixData + k * size;
    Field best = AbsValue(rowK[k]);
    for (UnsignedInteger i = k + 1; i < size; ++i)
    {
      const Field candidate = AbsValue(matrixData[i * size + k]);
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
      SwapRowRange(rowK, matrixData + pivotRow * size, k, size);
    const Field pivot = rowK[k];
    const Field * pivotValues = rowK;
    for (UnsignedInteger i = k + 1; i < size; ++i)
    {
      Field * row = matrixData + i * size;
      const Field factor = row[k] / pivot;
      if (factor == Field(0)) continue;
      SubtractScaledRow(row, pivotValues, factor, k + 1, size);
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
        const Scalar filterTolerance = std::sqrt(SpecFunc::ScalarEpsilon) * scale;
        if (scalarValue == 0.0)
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

struct IndicesHash
{
  std::size_t operator()(const Indices & indices) const
  {
    const UnsignedInteger size = indices.getSize();
    const UnsignedInteger * data = indices.data();
    std::size_t seed = size;
    for (UnsignedInteger i = 0; i < size; ++i)
      seed = data[i] + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
    return seed;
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
    vertexPointers_ = Collection<const Field *>(vertices_.getSize());
    for (UnsignedInteger vertex = 0; vertex < vertices_.getSize(); ++vertex)
      vertexPointers_[vertex] = vertices_[vertex].data();
    for (UnsignedInteger vertex = 0; vertex < activeConstraints_.getSize(); ++vertex)
    {
      const Indices & active = activeConstraints_[vertex];
      for (UnsignedInteger k = 0; k < active.getSize(); ++k)
        if (active[k] + 1 > constraintCount_)
          constraintCount_ = active[k] + 1;
    }
    subsetStamp_ = Collection<UnsignedInteger>(constraintCount_, 0);
    subsetVertices_ = Collection<Indices>(constraintCount_);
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

    const Collection<Indices> & rootFacets = getFacets(allVertices);
    const UnsignedInteger rootApex = allVertices[0];
    Collection<UnsignedInteger> facetTasks(0);
    for (UnsignedInteger i = 0; i < rootFacets.getSize(); ++i)
      if (!ContainsIndex(rootFacets[i], rootApex))
        facetTasks.add(i);
    const UnsignedInteger taskCount = facetTasks.getSize();
    if ((TBBImplementation::GetThreadsNumber() > 1)
        && (taskCount >= 2)
        && (vertexCount * dimension_ >= 2048))
    {
      Collection<Collection<UnsignedInteger>> flatParts(taskCount);
      Collection<UnsignedInteger> partCounts(taskCount, 0);
      Collection<UnsignedInteger> success(taskCount, 1);
      const auto processFacetRange = [&](const TBBImplementation::BlockedRange<UnsignedInteger> & range)
      {
        for (UnsignedInteger task = range.begin(); task != range.end(); ++task)
        {
          PolytopeTriangulator<Field> local(vertices_, activeConstraints_, dimension_);
          Indices localPrefix(dimension_ + 1);
          localPrefix[0] = rootApex;
          if (!local.emitFace(rootFacets[facetTasks[task]], localPrefix, 1, flatParts[task], partCounts[task]))
            success[task] = 0;
        }
      };
      TBBImplementation::ParallelFor(0, taskCount, processFacetRange, 1);
      for (UnsignedInteger task = 0; task < taskCount; ++task)
        if (!success[task]) return false;
      UnsignedInteger totalCount = 0;
      UnsignedInteger totalEntries = 0;
      for (UnsignedInteger task = 0; task < taskCount; ++task)
      {
        totalCount += partCounts[task];
        totalEntries += flatParts[task].getSize();
      }
      flatSimplices = Collection<UnsignedInteger>(totalEntries);
      UnsignedInteger * target = totalEntries ? &flatSimplices[0] : nullptr;
      UnsignedInteger cursor = 0;
      for (UnsignedInteger task = 0; task < taskCount; ++task)
      {
        const Collection<UnsignedInteger> & part = flatParts[task];
        const UnsignedInteger * partData = part.data();
        for (UnsignedInteger k = 0; k < part.getSize(); ++k)
          target[cursor++] = partData[k];
      }
      simplexCount = totalCount;
      return true;
    }

    Indices prefix(dimension_ + 1);
    return emitFace(allVertices, prefix, 0, flatSimplices, simplexCount);
  }

private:
  const Collection<Indices> & getFacets(const Indices & face)
  {
    const auto cached = facetCache_.find(face);
    if (cached != facetCache_.end()) return cached->second;

    ++stamp_;
    if (stamp_ == 0)
    {
      std::fill(subsetStamp_.begin(), subsetStamp_.end(), 0);
      stamp_ = 1;
    }
    touchedConstraints_.clear();
    for (UnsignedInteger position = 0; position < face.getSize(); ++position)
    {
      const UnsignedInteger vertex = face[position];
      const Indices & active = activeConstraints_[vertex];
      for (UnsignedInteger k = 0; k < active.getSize(); ++k)
      {
        const UnsignedInteger constraint = active[k];
        if (subsetStamp_[constraint] != stamp_)
        {
          subsetStamp_[constraint] = stamp_;
          subsetVertices_[constraint].clear();
          touchedConstraints_.add(constraint);
        }
        subsetVertices_[constraint].add(vertex);
      }
    }

    Collection<Indices> candidates(0);
    for (UnsignedInteger t = 0; t < touchedConstraints_.getSize(); ++t)
    {
      const Indices & subset = subsetVertices_[touchedConstraints_[t]];
      if (subset.getSize() == face.getSize()) continue;
      candidates.add(subset);
    }
    // Sort once by decreasing size then lexicographically: duplicates become
    // adjacent and can be removed immediately, and the remaining inclusion
    // filter sees facets in non-increasing size order.
    std::sort(candidates.begin(), candidates.end(),
              [](const Indices & left, const Indices & right)
              {
                if (left.getSize() != right.getSize())
                  return left.getSize() > right.getSize();
                return std::lexicographical_compare(left.begin(), left.end(),
                                                    right.begin(), right.end());
              });
    auto uniqueEnd = std::unique(candidates.begin(), candidates.end());
    candidates.resize(static_cast<UnsignedInteger>(uniqueEnd - candidates.begin()));

    // Maximal subsets under inclusion (the facets of face): keep a candidate
    // only if no already kept larger candidate contains it.
    Collection<Indices> facets(0);
    for (UnsignedInteger i = 0; i < candidates.getSize(); ++i)
    {
      Bool included = false;
      for (UnsignedInteger j = 0; j < facets.getSize(); ++j)
      {
        if (facets[j].getSize() <= candidates[i].getSize()) break;
        if (ContainsAll(facets[j], candidates[i]))
        {
          included = true;
          break;
        }
      }
      if (!included) facets.add(candidates[i]);
    }
    std::sort(facets.begin(), facets.end(), IndicesLexicographicLess());
    const auto inserted = facetCache_.emplace(face, facets);
    return inserted.first->second;
  }

  Bool emitFace(const Indices & face,
                Indices & prefix,
                const UnsignedInteger depth,
                Collection<UnsignedInteger> & flatSimplices,
                UnsignedInteger & simplexCount)
  {
    if (face.getSize() == 1)
    {
      if (depth == dimension_)
      {
        const UnsignedInteger * prefixData = prefix.data();
        UnsignedInteger * candidateData = &candidate_[0];
        std::copy(prefixData, prefixData + depth, candidateData);
        candidateData[depth] = face[0];
        const DeterminantStatus determinantStatus =
          ComputeSimplexDeterminant(vertexPointers_, candidateData, dimension_, determinantWorkspace_);
        if (determinantStatus == DeterminantStatus::Uncertain) return false;
        if (determinantStatus == DeterminantStatus::NonZero)
        {
          for (UnsignedInteger k = 0; k <= dimension_; ++k)
            flatSimplices.add(candidateData[k]);
          ++simplexCount;
        }
      }
      return true;
    }

    const Collection<Indices> & facets = getFacets(face);
    const UnsignedInteger apex = face[0];
    if (depth <= dimension_)
      prefix[depth] = apex;
    for (UnsignedInteger i = 0; i < facets.getSize(); ++i)
    {
      const Indices & facet = facets[i];
      if (ContainsIndex(facet, apex)) continue;
      if (!emitFace(facet, prefix, depth + 1, flatSimplices, simplexCount))
        return false;
    }
    return true;
  }

  const Collection<Collection<Field>> & vertices_;
  const Collection<Indices> & activeConstraints_;
  UnsignedInteger dimension_ = 0;
  Indices candidate_;
  Collection<const Field *> vertexPointers_;
  Collection<Field> determinantWorkspace_;
  UnsignedInteger constraintCount_ = 0;
  Collection<UnsignedInteger> subsetStamp_;
  Collection<Indices> subsetVertices_;
  Indices touchedConstraints_;
  UnsignedInteger stamp_ = 0;
  std::unordered_map<Indices, Collection<Indices>, IndicesHash> facetCache_;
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
  {
    const IndicesCollection::iterator row = outputSimplices.begin_at(i);
    const UnsignedInteger offset = i * simplexSize;
    for (UnsignedInteger j = 0; j < simplexSize; ++j)
      row[j] = compactMap[flatSimplices[offset + j]];
  }
  result = Mesh(outputVertices, outputSimplices);
  result.fixOrientation();
  result.setIsConvex(true);
  return true;
}

ConvexIntersection::ConvexPolytope MakeEmptyPolytope(const UnsignedInteger dimension)
{
  ConvexIntersection::ConvexPolytope emptyPolytope;
  emptyPolytope.dimension = dimension;
  emptyPolytope.vertices = Sample(0, dimension);
  emptyPolytope.halfSpaces = Collection<Collection<Scalar>>(0);
  emptyPolytope.activeHalfSpaces = Collection<Indices>(0);
  return emptyPolytope;
}

template <typename Field>
MatrixStatus ComputePolytopeAffineDimension(const ConvexPolytopeDescription<Field> & description,
                                            const UnsignedInteger dimension,
                                            UnsignedInteger & affineDimension)
{
  const UnsignedInteger vertexCount = description.vertices.getSize();
  Collection<Collection<Field>> differences(vertexCount ? vertexCount - 1 : 0);
  for (UnsignedInteger vertex = 1; vertex < vertexCount; ++vertex)
  {
    differences[vertex - 1] = Collection<Field>(dimension);
    for (UnsignedInteger coordinate = 0; coordinate < dimension; ++coordinate)
      differences[vertex - 1][coordinate] =
        description.vertices[vertex][coordinate] - description.vertices[0][coordinate];
  }
  return ComputeRank(differences, dimension, affineDimension);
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

void ValidatePublicPolytope(const OT::ConvexPolytope & polytope)
{
  const UnsignedInteger dimension = polytope.getDimension();
  const Sample vertices = polytope.getVertices();
  const Sample halfSpaces = polytope.getHalfSpaces();
  const Collection<Indices> activeHalfSpaces = polytope.getActiveHalfSpaces();
  if (vertices.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "The vertices have dimension " << vertices.getDimension() << " instead of " << dimension;
  if (halfSpaces.getDimension() != dimension + 1)
    throw InvalidArgumentException(HERE) << "The half-spaces have " << halfSpaces.getDimension() << " coefficients instead of " << dimension + 1;
  if (activeHalfSpaces.getSize() != vertices.getSize())
    throw InvalidArgumentException(HERE) << "The active half-space sets have size " << activeHalfSpaces.getSize() << " instead of " << vertices.getSize();

  const Scalar * vertexData = vertices.data();
  for (UnsignedInteger i = 0; i < vertices.getSize() * dimension; ++i)
    if (!std::isfinite(vertexData[i]))
      throw InvalidArgumentException(HERE) << "Convex polytope vertices must have finite coordinates";

  const Scalar * halfSpaceData = halfSpaces.data();
  for (UnsignedInteger c = 0; c < halfSpaces.getSize(); ++c)
  {
    Bool hasNormal = false;
    for (UnsignedInteger k = 0; k <= dimension; ++k)
    {
      const Scalar value = halfSpaceData[c * (dimension + 1) + k];
      if (!std::isfinite(value))
        throw InvalidArgumentException(HERE) << "Convex polytope half-space " << c << " has a non-finite coefficient";
      if ((k < dimension) && (value != 0.0))
        hasNormal = true;
    }
    if (!hasNormal)
      throw InvalidArgumentException(HERE) << "Convex polytope half-space " << c << " has a zero normal vector";
  }

  for (UnsignedInteger v = 0; v < activeHalfSpaces.getSize(); ++v)
  {
    const Indices & active = activeHalfSpaces[v];
    for (UnsignedInteger k = 0; k < active.getSize(); ++k)
      if (active[k] >= halfSpaces.getSize())
        throw InvalidArgumentException(HERE) << "Convex polytope vertex " << v << " references half-space " << active[k] << " but only " << halfSpaces.getSize() << " half-spaces are defined";
  }
}

void ValidateInputHalfSpaces(const Sample & halfSpaces,
                             const UnsignedInteger dimension,
                             Collection<HalfSpace<Scalar>> & constraints,
                             Bool & isImmediatelyEmpty)
{
  constraints = Collection<HalfSpace<Scalar>>();
  isImmediatelyEmpty = false;
  const UnsignedInteger count = halfSpaces.getSize();
  const UnsignedInteger rowDimension = halfSpaces.getDimension();
  if (count == 0)
    return;
  if (rowDimension != dimension + 1)
    throw InvalidArgumentException(HERE) << "Half-spaces have " << rowDimension << " coefficients instead of " << dimension + 1;

  const Scalar * data = halfSpaces.data();
  for (UnsignedInteger i = 0; i < count; ++i)
  {
    Bool hasNormal = false;
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      const Scalar value = data[i * rowDimension + k];
      if (!std::isfinite(value))
        throw InvalidArgumentException(HERE) << "Half-space " << i << " has a non-finite coefficient at coordinate " << k;
      if (value != 0.0)
        hasNormal = true;
    }
    const Scalar constant = data[i * rowDimension + dimension];
    if (!std::isfinite(constant))
      throw InvalidArgumentException(HERE) << "Half-space " << i << " has a non-finite constant coefficient";
    if (!hasNormal)
    {
      if (constant < 0.0)
        isImmediatelyEmpty = true;
      continue;
    }
    HalfSpace<Scalar> halfSpace;
    halfSpace.terms = Collection<Scalar>(dimension + 1);
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      halfSpace.terms[k] = data[i * rowDimension + k];
    constraints.add(halfSpace);
  }
  if (isImmediatelyEmpty)
    constraints = Collection<HalfSpace<Scalar>>();
}

Bool SameConstraintTerms(const Collection<Scalar> & left,
                         const Collection<Scalar> & right)
{
  const UnsignedInteger size = left.getSize();
  if (right.getSize() != size) return false;
  Scalar leftScale = 0.0;
  Scalar rightScale = 0.0;
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    leftScale = std::max(leftScale, std::abs(left[k]));
    rightScale = std::max(rightScale, std::abs(right[k]));
  }
  if (!(leftScale > 0.0) || !(rightScale > 0.0)) return false;
  const Scalar tolerance = 1024.0 * SpecFunc::ScalarEpsilon;
  for (UnsignedInteger k = 0; k < size; ++k)
    if (std::abs(left[k] / leftScale - right[k] / rightScale) > tolerance)
      return false;
  return true;
}

#ifdef OPENTURNS_HAVE_BOOST
Bool SameConstraintTerms(const Collection<Rational> & left,
                         const Collection<Rational> & right)
{
  const UnsignedInteger size = left.getSize();
  if (right.getSize() != size) return false;
  Rational leftScale = 0;
  Rational rightScale = 0;
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    leftScale = std::max(leftScale, AbsValue(left[k]));
    rightScale = std::max(rightScale, AbsValue(right[k]));
  }
  if (!(leftScale > Rational(0)) || !(rightScale > Rational(0))) return false;
  for (UnsignedInteger k = 0; k < size; ++k)
    if (left[k] * rightScale != right[k] * leftScale)
      return false;
  return true;
}
#endif

template <typename Field>
UnsignedInteger FindConstraint(const Collection<HalfSpace<Field>> & constraints,
                               const HalfSpace<Field> & candidate)
{
  for (UnsignedInteger c = 0; c < constraints.getSize(); ++c)
    if (SameConstraintTerms(constraints[c].terms, candidate.terms))
      return c;
  return NoIndex;
}

template <typename Field>
Bool ClipPolytopeDescription(
  const Collection<Collection<Field>> & initialVertices,
  const Collection<Indices> & initialActiveConstraints,
  const Collection<HalfSpace<Field>> & initialConstraints,
  const Collection<HalfSpace<Field>> & addedConstraints,
  const UnsignedInteger dimension,
  ConvexPolytopeDescription<Field> & result)
{
  result = ConvexPolytopeDescription<Field>();
  Collection<HalfSpace<Field>> constraints;
  Collection<UnsignedInteger> initialToUnique(initialConstraints.getSize(), NoIndex);
  for (UnsignedInteger c = 0; c < initialConstraints.getSize(); ++c)
  {
    const UnsignedInteger existing = FindConstraint(constraints, initialConstraints[c]);
    if (existing != NoIndex)
      initialToUnique[c] = existing;
    else
    {
      initialToUnique[c] = constraints.getSize();
      constraints.add(initialConstraints[c]);
    }
  }

  Collection<Indices> activeConstraints(initialActiveConstraints.getSize());
  for (UnsignedInteger v = 0; v < initialActiveConstraints.getSize(); ++v)
  {
    const Indices & oldActive = initialActiveConstraints[v];
    Indices mappedActive(0);
    for (UnsignedInteger k = 0; k < oldActive.getSize(); ++k)
    {
      if (oldActive[k] >= initialToUnique.getSize()) return false;
      InsertSortedUnique(mappedActive, initialToUnique[oldActive[k]]);
    }
    activeConstraints[v] = mappedActive;
  }

  Collection<Collection<Field>> vertices = initialVertices;
  if (vertices.getSize() == 0)
  {
    result.vertices = vertices;
    result.activeConstraints = activeConstraints;
    result.constraints = constraints;
    return true;
  }

  Collection<Indices> neighbors(vertices.getSize());
  {
    Indices allVertices(vertices.getSize());
    for (UnsignedInteger v = 0; v < vertices.getSize(); ++v)
      allVertices[v] = v;
    AppendFaceAdjacency(activeConstraints, dimension, allVertices, neighbors);
  }

  for (UnsignedInteger c = 0; c < addedConstraints.getSize(); ++c)
  {
    UnsignedInteger constraintIndex = FindConstraint(constraints, addedConstraints[c]);
    if (constraintIndex == NoIndex)
    {
      constraintIndex = constraints.getSize();
      constraints.add(addedConstraints[c]);
    }
    if (!ClipPolytopeState<Field>(constraints[constraintIndex],
                                  constraintIndex,
                                  dimension,
                                  vertices,
                                  activeConstraints,
                                  neighbors))
      return false;
    if (vertices.getSize() == 0) break;
  }

  result.vertices = vertices;
  result.activeConstraints = activeConstraints;
  result.constraints = constraints;
  if (vertices.getSize() == 0) return true;
  return VerifyPolytopeState<Field>(vertices, activeConstraints, constraints, dimension);
}

template <typename Field>
void LoadPolytopeDescription(const OT::ConvexPolytope & polytope,
                             ConvexPolytopeDescription<Field> & description)
{
  const UnsignedInteger dimension = polytope.getDimension();
  const Sample vertices = polytope.getVertices();
  description.vertices = Collection<Collection<Field>>(vertices.getSize());
  for (UnsignedInteger v = 0; v < vertices.getSize(); ++v)
  {
    description.vertices[v] = Collection<Field>(dimension);
    for (UnsignedInteger k = 0; k < dimension; ++k)
      description.vertices[v][k] = FieldConverter<Field>::Convert(vertices(v, k));
  }
  const Sample halfSpaces = polytope.getHalfSpaces();
  description.constraints = Collection<HalfSpace<Field>>(halfSpaces.getSize());
  for (UnsignedInteger c = 0; c < halfSpaces.getSize(); ++c)
  {
    description.constraints[c].terms = Collection<Field>(dimension + 1);
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      description.constraints[c].terms[k] = FieldConverter<Field>::Convert(halfSpaces(c, k));
  }
  description.activeConstraints = polytope.getActiveHalfSpaces();
}

template <typename Field>
Collection<HalfSpace<Field>> ConvertConstraints(
  const Collection<HalfSpace<Scalar>> & constraints)
{
  Collection<HalfSpace<Field>> converted(constraints.getSize());
  for (UnsignedInteger c = 0; c < constraints.getSize(); ++c)
  {
    const UnsignedInteger size = constraints[c].terms.getSize();
    converted[c].terms = Collection<Field>(size);
    for (UnsignedInteger k = 0; k < size; ++k)
      converted[c].terms[k] = FieldConverter<Field>::Convert(constraints[c].terms[k]);
  }
  return converted;
}

template <typename Field>
void BuildBoxDescription(const Point & lowerBound,
                         const Point & upperBound,
                         const UnsignedInteger dimension,
                         Collection<Collection<Field>> & vertices,
                         Collection<Indices> & activeConstraints,
                         Collection<HalfSpace<Field>> & constraints)
{
  constraints = Collection<HalfSpace<Field>>(2 * dimension);
  for (UnsignedInteger k = 0; k < dimension; ++k)
  {
    HalfSpace<Field> lower;
    lower.terms = Collection<Field>(dimension + 1);
    for (UnsignedInteger j = 0; j <= dimension; ++j)
      lower.terms[j] = Field(0);
    lower.terms[k] = Field(1);
    lower.terms[dimension] = -FieldConverter<Field>::Convert(lowerBound[k]);
    constraints[2 * k] = lower;

    HalfSpace<Field> upper;
    upper.terms = Collection<Field>(dimension + 1);
    for (UnsignedInteger j = 0; j <= dimension; ++j)
      upper.terms[j] = Field(0);
    upper.terms[k] = Field(-1);
    upper.terms[dimension] = FieldConverter<Field>::Convert(upperBound[k]);
    constraints[2 * k + 1] = upper;
  }

  const UnsignedInteger vertexCount = UnsignedInteger(1) << dimension;
  vertices = Collection<Collection<Field>>(vertexCount);
  activeConstraints = Collection<Indices>(vertexCount);
  for (UnsignedInteger mask = 0; mask < vertexCount; ++mask)
  {
    vertices[mask] = Collection<Field>(dimension);
    Indices active(dimension);
    for (UnsignedInteger k = 0; k < dimension; ++k)
    {
      const Bool useUpper = ((mask >> k) & 1) != 0;
      const Scalar bound = useUpper ? upperBound[k] : lowerBound[k];
      vertices[mask][k] = FieldConverter<Field>::Convert(bound);
      active[k] = 2 * k + (useUpper ? 1 : 0);
    }
    activeConstraints[mask] = active;
  }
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
      const IndicesCollection::const_iterator simplexRow = simplices.cbegin_at(simplexIndex);
      for (UnsignedInteger local = 0; local <= dimension; ++local)
        globalVertices[local] = simplexRow[local];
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

Mesh IntersectLegacy2D(const Mesh & first,
                        const Mesh & second)
{
  const Sample firstVertices(first.getVertices());
  const IndicesCollection firstSimplices(first.getSimplices());
  const Sample secondVertices(second.getVertices());
  const IndicesCollection secondSimplices(second.getSimplices());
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

  const UnsignedInteger simplicesNumber = first.getSimplicesNumber();
  const UnsignedInteger otherSimplicesNumber = second.getSimplicesNumber();
  // Precompute triangle bounding boxes to reject disjoint pairs without overlay
  Sample lower1(simplicesNumber, 2);
  Sample upper1(simplicesNumber, 2);
  for (UnsignedInteger i1 = 0; i1 < simplicesNumber; ++ i1)
  {
    Point minTri(2, SpecFunc::Infinity);
    Point maxTri(2, -SpecFunc::Infinity);
    for (UnsignedInteger j1 = 0; j1 < 3; ++ j1)
    {
      const Point vertex(firstVertices[firstSimplices(i1, j1)]);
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
      const Point vertex(secondVertices[secondSimplices(i2, j2)]);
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

          const Point s0(firstVertices[firstSimplices(i1, 0)]);
          const Point s1(firstVertices[firstSimplices(i1, 1)]);
          const Point s2(firstVertices[firstSimplices(i1, 2)]);
          std::array<Scalar, 3> subjectX = {s0[0], s1[0], s2[0]};
          std::array<Scalar, 3> subjectY = {s0[1], s1[1], s2[1]};
          if ((s1[0] - s0[0]) * (s2[1] - s0[1]) - (s1[1] - s0[1]) * (s2[0] - s0[0]) < 0.0)
          {
            subjectX[1] = s2[0];
            subjectY[1] = s2[1];
            subjectX[2] = s1[0];
            subjectY[2] = s1[1];
          }
          const Point c0(secondVertices[secondSimplices(i2, 0)]);
          const Point c1(secondVertices[secondSimplices(i2, 1)]);
          const Point c2(secondVertices[secondSimplices(i2, 2)]);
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
  const Bool resultIsConvex = first.isConvex() && second.isConvex();
  if (!fullSize)
  {
    const IndicesCollection simplices2(0, 3);
    Mesh result(vertices, simplices2);
    result.setIsConvex(resultIsConvex);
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
  result.setIsConvex(resultIsConvex);
  return result;
}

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
  {
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(scalarDescription, dimension, affineDimension);
    if (rankStatus == MatrixStatus::Success)
    {
      if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
      return ConvertToPublicPolytope<Scalar>(scalarDescription, dimension);
    }
  }

#ifdef OPENTURNS_HAVE_BOOST
  ConvexPolytopeDescription<Rational> exactDescription;
  if (SolveIntersectionPolytope<Rational>(first, second,
                                          firstTopology, secondTopology,
                                          &firstGrouping, &secondGrouping,
                                          exactDescription))
  {
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(exactDescription, dimension, affineDimension);
    if (rankStatus != MatrixStatus::Success)
      throw InternalException(HERE) << "Exact convex polytope affine rank computation failed";
    if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
    return ConvertToPublicPolytope<Rational>(exactDescription, dimension);
  }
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
        if (volumeScalarConstraints.ready[volumeSimplex])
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
  {
    const UnsignedInteger * source = outputSimplices[simplex].data();
    const IndicesCollection::iterator row = finalSimplices.begin_at(simplex);
    for (UnsignedInteger local = 0; local <= dimension; ++local)
      row[local] = source[local];
  }
  Mesh result(outputVertices, finalSimplices);
  // A lower-dimensional intersection is not a convex domain in the ambient
  // space, so the convex flag is only propagated for full-dimensional results.
  result.setIsConvex(!mixedDimension && first.isConvex() && second.isConvex());
  return result;
}

ConvexIntersection::ConvexPolytope BoxPolytope(const Interval & box,
                                               const Sample & halfSpaces)
{
  const UnsignedInteger dimension = box.getDimension();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "The box dimension must be positive";
  if (dimension >= std::numeric_limits<UnsignedInteger>::digits)
    throw NotYetImplementedException(HERE) << "Convex polytope box construction does not support dimension " << dimension;

  const Point lowerBound = box.getLowerBound();
  const Point upperBound = box.getUpperBound();
  Bool emptyBox = false;
  for (UnsignedInteger k = 0; k < dimension; ++k)
  {
    const Scalar lower = lowerBound[k];
    const Scalar upper = upperBound[k];
    if (!std::isfinite(lower))
      throw InvalidArgumentException(HERE) << "The box lower bound at coordinate " << k << " is not finite";
    if (!std::isfinite(upper))
      throw InvalidArgumentException(HERE) << "The box upper bound at coordinate " << k << " is not finite";
    if (!(lower < upper)) emptyBox = true;
  }

  Collection<HalfSpace<Scalar>> addedConstraints;
  Bool emptyConstraints = false;
  ValidateInputHalfSpaces(halfSpaces, dimension, addedConstraints, emptyConstraints);
  if (emptyBox || emptyConstraints)
    return MakeEmptyPolytope(dimension);

  Collection<Collection<Scalar>> scalarVertices;
  Collection<Indices> scalarActiveConstraints;
  Collection<HalfSpace<Scalar>> scalarConstraints;
  BuildBoxDescription<Scalar>(lowerBound, upperBound, dimension,
                              scalarVertices, scalarActiveConstraints, scalarConstraints);
  ConvexPolytopeDescription<Scalar> scalarDescription;
  if (ClipPolytopeDescription<Scalar>(scalarVertices,
                                      scalarActiveConstraints,
                                      scalarConstraints,
                                      addedConstraints,
                                      dimension,
                                      scalarDescription))
  {
    if (scalarDescription.vertices.getSize() == 0)
      return MakeEmptyPolytope(dimension);
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(scalarDescription, dimension, affineDimension);
    if (rankStatus == MatrixStatus::Success)
    {
      if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
      return ConvertToPublicPolytope<Scalar>(scalarDescription, dimension);
    }
  }

#ifdef OPENTURNS_HAVE_BOOST
  Collection<Collection<Rational>> exactVertices;
  Collection<Indices> exactActiveConstraints;
  Collection<HalfSpace<Rational>> exactConstraints;
  BuildBoxDescription<Rational>(lowerBound, upperBound, dimension,
                                exactVertices, exactActiveConstraints, exactConstraints);
  const Collection<HalfSpace<Rational>> exactAdded = ConvertConstraints<Rational>(addedConstraints);
  ConvexPolytopeDescription<Rational> exactDescription;
  if (ClipPolytopeDescription<Rational>(exactVertices,
                                        exactActiveConstraints,
                                        exactConstraints,
                                        exactAdded,
                                        dimension,
                                        exactDescription))
  {
    if (exactDescription.vertices.getSize() == 0)
      return MakeEmptyPolytope(dimension);
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(exactDescription, dimension, affineDimension);
    if (rankStatus != MatrixStatus::Success)
      throw InternalException(HERE) << "Exact convex polytope affine rank computation failed for dimension " << dimension << " with " << addedConstraints.getSize() << " half-space constraint(s)";
    if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
    return ConvertToPublicPolytope<Rational>(exactDescription, dimension);
  }
  throw InternalException(HERE) << "Exact convex polytope clipping failed to converge for dimension " << dimension << " with " << addedConstraints.getSize() << " half-space constraint(s)";
#else
  throw NotYetImplementedException(HERE) << "Exact convex polytope clipping requires Boost.Multiprecision for dimension " << dimension << " with " << addedConstraints.getSize() << " half-space constraint(s)";
#endif
}

ConvexIntersection::ConvexPolytope ClipPolytope(const OT::ConvexPolytope & polytope,
                                                const Sample & halfSpaces)
{
  ValidatePublicPolytope(polytope);
  const UnsignedInteger dimension = polytope.getDimension();
  Collection<HalfSpace<Scalar>> addedConstraints;
  Bool emptyConstraints = false;
  ValidateInputHalfSpaces(halfSpaces, dimension, addedConstraints, emptyConstraints);
  if (emptyConstraints || polytope.isEmpty())
    return MakeEmptyPolytope(dimension);

  ConvexPolytopeDescription<Scalar> initialDescription;
  LoadPolytopeDescription<Scalar>(polytope, initialDescription);
  ConvexPolytopeDescription<Scalar> scalarDescription;
  if (ClipPolytopeDescription<Scalar>(initialDescription.vertices,
                                      initialDescription.activeConstraints,
                                      initialDescription.constraints,
                                      addedConstraints,
                                      dimension,
                                      scalarDescription))
  {
    if (scalarDescription.vertices.getSize() == 0)
      return MakeEmptyPolytope(dimension);
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(scalarDescription, dimension, affineDimension);
    if (rankStatus == MatrixStatus::Success)
    {
      if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
      return ConvertToPublicPolytope<Scalar>(scalarDescription, dimension);
    }
  }

#ifdef OPENTURNS_HAVE_BOOST
  ConvexPolytopeDescription<Rational> exactInitial;
  LoadPolytopeDescription<Rational>(polytope, exactInitial);
  const Collection<HalfSpace<Rational>> exactAdded = ConvertConstraints<Rational>(addedConstraints);
  ConvexPolytopeDescription<Rational> exactDescription;
  if (ClipPolytopeDescription<Rational>(exactInitial.vertices,
                                        exactInitial.activeConstraints,
                                        exactInitial.constraints,
                                        exactAdded,
                                        dimension,
                                        exactDescription))
  {
    if (exactDescription.vertices.getSize() == 0)
      return MakeEmptyPolytope(dimension);
    UnsignedInteger affineDimension = 0;
    const MatrixStatus rankStatus = ComputePolytopeAffineDimension(exactDescription, dimension, affineDimension);
    if (rankStatus != MatrixStatus::Success)
      throw InternalException(HERE) << "Exact convex polytope affine rank computation failed for dimension " << dimension << " with " << addedConstraints.getSize() << " added half-space constraint(s)";
    if (affineDimension < dimension) return MakeEmptyPolytope(dimension);
    return ConvertToPublicPolytope<Rational>(exactDescription, dimension);
  }
  throw InternalException(HERE) << "Exact convex polytope clipping failed to converge for dimension " << dimension << " with " << addedConstraints.getSize() << " added half-space constraint(s)";
#else
  throw NotYetImplementedException(HERE) << "Exact convex polytope clipping requires Boost.Multiprecision for dimension " << dimension << " with " << addedConstraints.getSize() << " added half-space constraint(s)";
#endif
}

Mesh TriangulatePolytope(const OT::ConvexPolytope & polytope)
{
  ValidatePublicPolytope(polytope);
  const UnsignedInteger dimension = polytope.getDimension();
  if (polytope.isEmpty())
    return MakeEmptyMesh(dimension);

  ConvexPolytopeDescription<Scalar> scalarDescription;
  LoadPolytopeDescription<Scalar>(polytope, scalarDescription);
  Mesh result;
  if (BuildMeshFromPolytope<Scalar>(scalarDescription, dimension, result))
    return result;

#ifdef OPENTURNS_HAVE_BOOST
  ConvexPolytopeDescription<Rational> exactDescription;
  LoadPolytopeDescription<Rational>(polytope, exactDescription);
  if (BuildMeshFromPolytope<Rational>(exactDescription, dimension, result))
    return result;
  throw InternalException(HERE) << "Exact convex polytope triangulation failed for dimension " << dimension << " with " << polytope.getVertices().getSize() << " vertices and " << polytope.getHalfSpaces().getSize() << " half-spaces";
#else
  throw NotYetImplementedException(HERE) << "Exact convex polytope triangulation requires Boost.Multiprecision for dimension " << dimension << " with " << polytope.getVertices().getSize() << " vertices and " << polytope.getHalfSpaces().getSize() << " half-spaces";
#endif
}

} // namespace ConvexIntersection

#undef OT_CONVEX_RESTRICT

END_NAMESPACE_OPENTURNS
