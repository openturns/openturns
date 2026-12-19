//                                               -*- C++ -*-
/**
 *  @brief Internal convex mesh intersection kernel
 *
 *  First implementation of the license-compatible convex polytope kernel used
 *  by Mesh::intersect() when both meshes are full-dimensional convex meshes.
 *  The mesh is converted to a half-space representation using its boundary
 *  simplices, the half-space descriptions are intersected by an incremental
 *  double-description clipping in double precision, and a conservative
 *  numerical filter sends ambiguous cases to an exact rational fallback.
 *
 *  References:
 *  - T. S. Motzkin, H. Raiffa, G. L. Thompson and R. M. Thrall,
 *    "The double description method", Contributions to the Theory of Games,
 *    II, Annals of Mathematics Studies 28 (1953), pp. 51-73.  Incremental
 *    vertex clipping by half-spaces.
 *  - K. Fukuda and A. Prodon, "Double description method revisited",
 *    Combinatorics and Computer Science, Lecture Notes in Computer Science
 *    1120 (1996), pp. 91-111.  Combinatorial adjacency test used to update
 *    the rays without maintaining the face lattice explicitly.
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
#include <map>
#include <set>
#include <type_traits>

#include "ConvexIntersection.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Indices.hxx"
#include "openturns/IndicesCollection.hxx"
#include "openturns/Sample.hxx"
#include "openturns/SpecFunc.hxx"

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
// restarts the whole computation in exact rational arithmetic.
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

template <typename Field>
struct HalfSpace
{
  // Coefficients c_0, ..., c_{d-1}, c_d of the inequality
  // c_0 x_0 + ... + c_{d-1} x_{d-1} + c_d >= 0.
  Collection<Field> terms;
};

template <typename Field>
struct ConvexMeshDescription
{
  Collection<HalfSpace<Field>> constraints;
  Collection<Collection<Field>> extremeVertices;
  Collection<Indices> extremeActiveConstraints;
};

struct FacetRecord
{
  UnsignedInteger count = 0;
  UnsignedInteger simplexIndex = 0;
  UnsignedInteger localFacetIndex = 0;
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
  // A deliberately conservative floating-point filter: values whose sign is
  // separated from zero by many orders of magnitude above the rounding error
  // are decided in double precision.  Values within the rounding-error band
  // are treated as zero so that a vertex lying on a supporting hyperplane,
  // or a duplicated coplanar facet constraint, remains active; the narrow
  // band in between is sent to the exact rational fallback.  The filter
  // tolerance is not an output tolerance: the fallback path is
  // decision-exact.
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
  // scaledFraction is an integer in (-2^53, 2^53), exactly representable in
  // a double and in a signed 64-bit integer.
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

Indices BuildFacetKey(const IndicesCollection & simplices,
                      const UnsignedInteger simplexIndex,
                      const UnsignedInteger localFacetIndex,
                      const UnsignedInteger dimension)
{
  Indices key(dimension);
  UnsignedInteger position = 0;
  for (UnsignedInteger j = 0; j <= dimension; ++j)
  {
    if (j == localFacetIndex) continue;
    key[position] = simplices(simplexIndex, j);
    ++position;
  }
  std::sort(key.begin(), key.end());
  for (UnsignedInteger j = 1; j < dimension; ++j)
    if (key[j] == key[j - 1])
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;
  return key;
}

Bool AreAdjacent(const UnsignedInteger first,
                 const UnsignedInteger second,
                 const Collection<Indices> & activeConstraints,
                 const UnsignedInteger vertexCount)
{
  const Indices common = IntersectSorted(activeConstraints[first],
                                         activeConstraints[second]);
  for (UnsignedInteger k = 0; k < vertexCount; ++k)
  {
    if ((k == first) || (k == second)) continue;
    if (ContainsAll(activeConstraints[k], common)) return false;
  }
  return true;
}

template <typename Field>
MatrixStatus BuildConvexDescription(const Mesh & mesh,
                                    const Bool buildVertices,
                                    ConvexMeshDescription<Field> & description)
{
  const UnsignedInteger dimension = mesh.getDimension();
  const UnsignedInteger simplexSize = dimension + 1;
  const UnsignedInteger simplicesNumber = mesh.getSimplicesNumber();
  const Sample meshVertices = mesh.getVertices();
  const IndicesCollection simplices = mesh.getSimplices();

  struct IndicesLess
  {
    Bool operator()(const Indices & left, const Indices & right) const
    {
      return std::lexicographical_compare(left.begin(), left.end(),
                                          right.begin(), right.end());
    }
  };

  std::map<Indices, FacetRecord, IndicesLess> facetRecords;
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    for (UnsignedInteger localFacet = 0; localFacet <= dimension; ++localFacet)
    {
      const Indices key = BuildFacetKey(simplices, simplexIndex, localFacet, dimension);
      const auto found = facetRecords.find(key);
      if (found == facetRecords.end())
      {
        FacetRecord record;
        record.count = 1;
        record.simplexIndex = simplexIndex;
        record.localFacetIndex = localFacet;
        facetRecords.emplace(key, record);
      }
      else
      {
        ++found->second.count;
        if (found->second.count > 2)
          throw InvalidArgumentException(HERE) << "Convex mesh is not a valid manifold mesh: facet shared by more than two simplices";
      }
    }
  }

  description.constraints = Collection<HalfSpace<Field>>();
  description.extremeVertices = Collection<Collection<Field>>();
  description.extremeActiveConstraints = Collection<Indices>();
  const UnsignedInteger vertexCount = meshVertices.getSize();
  Collection<Collection<Field>> convertedVertices(vertexCount);
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    Collection<Field> point(dimension);
    for (UnsignedInteger k = 0; k < dimension; ++k)
      point[k] = FieldConverter<Field>::Convert(meshVertices(vertex, k));
    convertedVertices[vertex] = point;
  }

  Collection<HalfSpace<Field>> rawConstraints(0);
  Collection<Indices> rawConstraintVertices(0);
  for (UnsignedInteger simplexIndex = 0; simplexIndex < simplicesNumber; ++simplexIndex)
  {
    Indices boundaryLocals(0);
    for (UnsignedInteger localFacet = 0; localFacet <= dimension; ++localFacet)
    {
      const Indices key = BuildFacetKey(simplices, simplexIndex, localFacet, dimension);
      if (facetRecords.find(key)->second.count == 1)
        boundaryLocals.add(localFacet);
    }
    if (!boundaryLocals.getSize()) continue;

    Collection<Field> matrix(simplexSize * simplexSize);
    for (UnsignedInteger row = 0; row < dimension; ++row)
      for (UnsignedInteger column = 0; column < simplexSize; ++column)
        matrix[row * simplexSize + column] = convertedVertices[simplices(simplexIndex, column)][row];
    for (UnsignedInteger column = 0; column < simplexSize; ++column)
      matrix[dimension * simplexSize + column] = Field(1);

    Collection<Field> inverse;
    const MatrixStatus inversionStatus = InvertMatrix(matrix, simplexSize, inverse);
    if (inversionStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (inversionStatus == MatrixStatus::Singular)
      throw InvalidArgumentException(HERE) << "Convex mesh has a degenerate simplex at index " << simplexIndex;

    for (UnsignedInteger b = 0; b < boundaryLocals.getSize(); ++b)
    {
      const UnsignedInteger localFacet = boundaryLocals[b];
      HalfSpace<Field> halfSpace;
      halfSpace.terms = Collection<Field>(simplexSize);
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
        halfSpace.terms[k] = inverse[localFacet * simplexSize + k];
      rawConstraints.add(halfSpace);
      rawConstraintVertices.add(BuildFacetKey(simplices, simplexIndex, localFacet, dimension));
    }
  }

  // Several boundary simplices may lie in the same supporting hyperplane: a
  // polytope facet triangulated into several (d-1)-simplices yields one
  // inequality per simplex.  Keeping all those copies would bloat every
  // active set and the adjacency tests, so coplanar facets are merged here.
  // The exact path groups proportional rational vectors exactly; the double
  // path uses a normalized vector quantized on a grid coarser than the merge
  // tolerance, and only merges candidates already in the same grid cell.
  Indices rawToUnique(rawConstraints.getSize(), 0);
  if constexpr (std::is_same<Field, Scalar>::value)
  {
    // 2^40: a grid cell is about 9e-13, comfortably above the rounding error
    // of a normalized coefficient and far below any meaningful geometry.
    const Scalar quantizationScale = 1099511627776.0;
    const Scalar mergeTolerance = 1024.0 * SpecFunc::ScalarEpsilon;
    Collection<Collection<Scalar>> normalizedTerms(0);
    std::map<Collection<SignedInteger>, Collection<UnsignedInteger>> buckets;
    for (UnsignedInteger r = 0; r < rawConstraints.getSize(); ++r)
    {
      const Collection<Scalar> & terms = rawConstraints[r].terms;
      Scalar magnitude = 0.0;
      for (UnsignedInteger k = 0; k < terms.getSize(); ++k)
        magnitude = std::max(magnitude, AbsValue(terms[k]));
      if (!(magnitude > 0.0))
        throw InvalidArgumentException(HERE) << "Convex mesh produced a zero boundary inequality";
      Collection<Scalar> normalized(simplexSize);
      Collection<SignedInteger> bucketKey(simplexSize);
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
      {
        normalized[k] = terms[k] / magnitude;
        bucketKey[k] = static_cast<SignedInteger>(std::llround(normalized[k] * quantizationScale));
      }
      Collection<UnsignedInteger> & bucket = buckets[bucketKey];
      Bool merged = false;
      for (UnsignedInteger b = 0; b < bucket.getSize(); ++b)
      {
        const UnsignedInteger candidate = bucket[b];
        Scalar maximumDifference = 0.0;
        for (UnsignedInteger k = 0; k < simplexSize; ++k)
          maximumDifference = std::max(maximumDifference,
                                       AbsValue(normalizedTerms[candidate][k] - normalized[k]));
        if (maximumDifference <= mergeTolerance)
        {
          rawToUnique[r] = candidate;
          merged = true;
          break;
        }
      }
      if (!merged)
      {
        const UnsignedInteger newIndex = description.constraints.getSize();
        description.constraints.add(rawConstraints[r]);
        normalizedTerms.add(normalized);
        bucket.add(newIndex);
        rawToUnique[r] = newIndex;
      }
    }
  }
  else
  {
    std::map<Collection<Field>, UnsignedInteger> uniqueByNormalizedTerms;
    for (UnsignedInteger r = 0; r < rawConstraints.getSize(); ++r)
    {
      const Collection<Field> & terms = rawConstraints[r].terms;
      UnsignedInteger pivot = 0;
      while ((pivot < simplexSize) && (terms[pivot] == Field(0)))
        ++pivot;
      if (pivot == simplexSize)
        throw InvalidArgumentException(HERE) << "Convex mesh produced a zero boundary inequality";
      const Field magnitude = AbsValue(terms[pivot]);
      Collection<Field> normalized(simplexSize);
      for (UnsignedInteger k = 0; k < simplexSize; ++k)
        normalized[k] = terms[k] / magnitude;
      const auto found = uniqueByNormalizedTerms.find(normalized);
      if (found == uniqueByNormalizedTerms.end())
      {
        const UnsignedInteger newIndex = description.constraints.getSize();
        description.constraints.add(rawConstraints[r]);
        uniqueByNormalizedTerms.emplace(normalized, newIndex);
        rawToUnique[r] = newIndex;
      }
      else
        rawToUnique[r] = found->second;
    }
  }

  Collection<Indices> vertexIncidence(vertexCount);
  for (UnsignedInteger r = 0; r < rawConstraints.getSize(); ++r)
  {
    const UnsignedInteger constraintIndex = rawToUnique[r];
    const Indices & key = rawConstraintVertices[r];
    for (UnsignedInteger v = 0; v < key.getSize(); ++v)
      vertexIncidence[key[v]].add(constraintIndex);
  }
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    Indices & incidence = vertexIncidence[vertex];
    if (!incidence.getSize()) continue;
    std::sort(incidence.begin(), incidence.end());
    Indices sortedUnique(0);
    for (UnsignedInteger k = 0; k < incidence.getSize(); ++k)
      if ((k == 0) || (incidence[k] != incidence[k - 1]))
        sortedUnique.add(incidence[k]);
    incidence = sortedUnique;
  }

  if (!buildVertices) return MatrixStatus::Success;

  const UnsignedInteger constraintCount = description.constraints.getSize();
  for (UnsignedInteger vertex = 0; vertex < vertexCount; ++vertex)
  {
    const Indices & incidence = vertexIncidence[vertex];
    if (!incidence.getSize()) continue;

    Collection<Collection<Field>> normalRows(incidence.getSize());
    for (UnsignedInteger c = 0; c < incidence.getSize(); ++c)
    {
      Collection<Field> normal(dimension);
      const HalfSpace<Field> & halfSpace = description.constraints[incidence[c]];
      for (UnsignedInteger k = 0; k < dimension; ++k)
        normal[k] = halfSpace.terms[k];
      normalRows[c] = normal;
    }
    UnsignedInteger rank = 0;
    const MatrixStatus rankStatus = ComputeRank(normalRows, dimension, rank);
    if (rankStatus == MatrixStatus::Uncertain) return MatrixStatus::Uncertain;
    if (rank < dimension) continue;

    const Collection<Field> & point = convertedVertices[vertex];
    Indices activeConstraints(0);
    for (UnsignedInteger c = 0; c < constraintCount; ++c)
    {
      const HalfSpace<Field> & halfSpace = description.constraints[c];
      const Field value = EvaluateConstraint(halfSpace, point);
      if constexpr (std::is_same<Field, Scalar>::value)
      {
        const Scalar scalarValue = ConvertToScalar(value);
        const Scalar scale = ConstraintScale(halfSpace, point);
        const Scalar magnitude = AbsValue(scalarValue);
        // Same rounding-error band as the clipping sign filter: a residual
        // below 100 machine-epsilon multiples of the evaluation scale is
        // treated as an active constraint, while the band up to the
        // conservative uncertainty threshold triggers the exact fallback.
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
    description.extremeVertices.add(point);
    description.extremeActiveConstraints.add(activeConstraints);
  }
  return MatrixStatus::Success;
}

template <typename Field>
Bool ClipPolytope(const HalfSpace<Field> & halfSpace,
                  const UnsignedInteger newConstraintIndex,
                  Collection<Collection<Field>> & vertices,
                  Collection<Indices> & activeConstraints)
{
  const UnsignedInteger vertexCount = vertices.getSize();
  if (!vertexCount) return true;
  const UnsignedInteger dimension = vertices[0].getSize();
  Collection<Field> slacks(vertexCount);
  Collection<Sign> signs(vertexCount);
  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    slacks[i] = EvaluateConstraint(halfSpace, vertices[i]);
    const Field scale = ConstraintScale(halfSpace, vertices[i]);
    signs[i] = ClassifySlack(slacks[i], scale);
    if (signs[i] == Sign::Uncertain) return false;
  }

  Collection<Collection<Field>> nextVertices(0);
  Collection<Indices> nextActiveConstraints(0);
  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    if (signs[i] == Sign::Negative) continue;
    nextVertices.add(vertices[i]);
    Indices active = activeConstraints[i];
    if (signs[i] == Sign::Zero) active.add(newConstraintIndex);
    nextActiveConstraints.add(active);
  }

  for (UnsignedInteger i = 0; i < vertexCount; ++i)
  {
    for (UnsignedInteger j = i + 1; j < vertexCount; ++j)
    {
      const Bool crosses = ((signs[i] == Sign::Positive) && (signs[j] == Sign::Negative))
                           || ((signs[i] == Sign::Negative) && (signs[j] == Sign::Positive));
      if (!crosses) continue;
      if (!AreAdjacent(i, j, activeConstraints, vertexCount)) continue;
      const UnsignedInteger positive = (signs[i] == Sign::Positive) ? i : j;
      const UnsignedInteger negative = (signs[i] == Sign::Positive) ? j : i;
      const Field positiveSlack = slacks[positive];
      const Field negativeSlack = slacks[negative];
      const Field denominator = positiveSlack - negativeSlack;
      if constexpr (std::is_same<Field, Scalar>::value)
        if (!(denominator > 0.0)) return false;
      Collection<Field> point(dimension);
      for (UnsignedInteger k = 0; k < dimension; ++k)
        point[k] = (positiveSlack * vertices[negative][k] - negativeSlack * vertices[positive][k]) / denominator;
      Indices active = IntersectSorted(activeConstraints[positive],
                                       activeConstraints[negative]);
      active.add(newConstraintIndex);
      if constexpr (!std::is_same<Field, Scalar>::value)
      {
        Bool merged = false;
        for (UnsignedInteger existing = 0; existing < nextVertices.getSize(); ++existing)
        {
          if (nextVertices[existing] == point)
          {
            nextActiveConstraints[existing] = UnionSorted(nextActiveConstraints[existing], active);
            merged = true;
            break;
          }
        }
        if (merged) continue;
      }
      nextVertices.add(point);
      nextActiveConstraints.add(active);
    }
  }
  vertices = nextVertices;
  activeConstraints = nextActiveConstraints;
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
class PolytopeTriangulator
{
public:
  PolytopeTriangulator(const Collection<Collection<Field>> & vertices,
                       const Collection<Indices> & activeConstraints,
                       const UnsignedInteger dimension)
    : vertices_(vertices)
    , activeConstraints_(activeConstraints)
    , dimension_(dimension)
  {
    for (UnsignedInteger v = 0; v < activeConstraints_.getSize(); ++v)
      for (UnsignedInteger k = 0; k < activeConstraints_[v].getSize(); ++k)
        constraintIds_.insert(activeConstraints_[v][k]);
  }

  Bool triangulate(Collection<Indices> & simplices) const
  {
    simplices = Collection<Indices>(0);
    std::set<UnsignedInteger> allVertices;
    for (UnsignedInteger v = 0; v < vertices_.getSize(); ++v)
      allVertices.insert(v);
    const Collection<Indices> rawSimplices = triangulateFace(allVertices);
    for (UnsignedInteger i = 0; i < rawSimplices.getSize(); ++i)
    {
      const Indices & simplex = rawSimplices[i];
      if (simplex.getSize() != dimension_ + 1) continue;
      const DeterminantStatus determinantStatus = ComputeSimplexDeterminant(vertices_, simplex, dimension_);
      if (determinantStatus == DeterminantStatus::Uncertain) return false;
      if (determinantStatus == DeterminantStatus::Zero) continue;
      simplices.add(simplex);
    }
    return true;
  }

private:
  Collection<Indices> triangulateFace(const std::set<UnsignedInteger> & face) const
  {
    Collection<Indices> result(0);
    if (face.empty()) return result;
    if (face.size() == 1)
    {
      Indices simplex(1);
      simplex[0] = *face.begin();
      result.add(simplex);
      return result;
    }

    std::set<std::set<UnsignedInteger>> candidates;
    for (const UnsignedInteger constraintId : constraintIds_)
    {
      std::set<UnsignedInteger> subset;
      for (const UnsignedInteger vertex : face)
        if (ContainsIndex(activeConstraints_[vertex], constraintId))
          subset.insert(vertex);
      if (!subset.empty() && (subset.size() < face.size()))
        candidates.insert(subset);
    }

    std::set<std::set<UnsignedInteger>> facets;
    for (const std::set<UnsignedInteger> & candidate : candidates)
    {
      Bool included = false;
      for (const std::set<UnsignedInteger> & other : candidates)
      {
        if (other.size() <= candidate.size()) continue;
        if (std::includes(other.begin(), other.end(), candidate.begin(), candidate.end()))
        {
          included = true;
          break;
        }
      }
      if (!included) facets.insert(candidate);
    }

    const UnsignedInteger apex = *face.begin();
    for (const std::set<UnsignedInteger> & facet : facets)
    {
      if (facet.count(apex)) continue;
      const Collection<Indices> subSimplices = triangulateFace(facet);
      for (UnsignedInteger i = 0; i < subSimplices.getSize(); ++i)
      {
        const Indices & sub = subSimplices[i];
        Indices simplex(sub.getSize() + 1);
        simplex[0] = apex;
        for (UnsignedInteger k = 0; k < sub.getSize(); ++k)
          simplex[k + 1] = sub[k];
        result.add(simplex);
      }
    }
    return result;
  }

  const Collection<Collection<Field>> & vertices_;
  const Collection<Indices> & activeConstraints_;
  UnsignedInteger dimension_ = 0;
  std::set<UnsignedInteger> constraintIds_;
};

Mesh MakeEmptyMesh(const UnsignedInteger dimension)
{
  const Sample vertices(0, dimension);
  const IndicesCollection simplices(0, dimension + 1);
  return Mesh(vertices, simplices);
}

template <typename Field>
Bool IntersectWithField(const Mesh & first,
                        const Mesh & second,
                        Mesh & result)
{
  const UnsignedInteger dimension = first.getDimension();

  ConvexMeshDescription<Field> firstDescription;
  MatrixStatus status = BuildConvexDescription<Field>(first, true, firstDescription);
  if (status != MatrixStatus::Success) return false;

  ConvexMeshDescription<Field> secondDescription;
  status = BuildConvexDescription<Field>(second, false, secondDescription);
  if (status != MatrixStatus::Success) return false;

  Collection<Collection<Field>> vertices = firstDescription.extremeVertices;
  Collection<Indices> activeConstraints = firstDescription.extremeActiveConstraints;
  const UnsignedInteger firstConstraintCount = firstDescription.constraints.getSize();
  for (UnsignedInteger c = 0; (c < secondDescription.constraints.getSize()) && vertices.getSize(); ++c)
  {
    if (!ClipPolytope(secondDescription.constraints[c],
                      firstConstraintCount + c,
                      vertices,
                      activeConstraints))
      return false;
  }

  if (!vertices.getSize())
  {
    result = MakeEmptyMesh(dimension);
    return true;
  }

  PolytopeTriangulator<Field> triangulator(vertices, activeConstraints, dimension);
  Collection<Indices> simplices;
  if (!triangulator.triangulate(simplices))
    return false;

  if (!simplices.getSize())
  {
    result = MakeEmptyMesh(dimension);
    return true;
  }

  Indices used(vertices.getSize(), 0);
  for (UnsignedInteger i = 0; i < simplices.getSize(); ++i)
    for (UnsignedInteger j = 0; j < simplices[i].getSize(); ++j)
      used[simplices[i][j]] = 1;
  Indices compactMap(vertices.getSize(), vertices.getSize());
  UnsignedInteger compactCount = 0;
  for (UnsignedInteger v = 0; v < vertices.getSize(); ++v)
    if (used[v]) compactMap[v] = compactCount++;
  Sample outputVertices(compactCount, dimension);
  for (UnsignedInteger v = 0; v < vertices.getSize(); ++v)
  {
    if (!used[v]) continue;
    const UnsignedInteger newIndex = compactMap[v];
    for (UnsignedInteger k = 0; k < dimension; ++k)
      outputVertices(newIndex, k) = ConvertToScalar(vertices[v][k]);
  }
  IndicesCollection outputSimplices(simplices.getSize(), dimension + 1);
  for (UnsignedInteger i = 0; i < simplices.getSize(); ++i)
    for (UnsignedInteger j = 0; j < dimension + 1; ++j)
      outputSimplices(i, j) = compactMap[simplices[i][j]];
  result = Mesh(outputVertices, outputSimplices);
  result.setIsConvex(true);
  return true;
}

} // anonymous namespace

namespace ConvexIntersection
{

Mesh Intersect(const Mesh & first,
               const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (first.getSimplicesNumber() == 0 || second.getSimplicesNumber() == 0)
    return MakeEmptyMesh(dimension);
  if ((first.getIntrinsicDimension() != dimension) || (second.getIntrinsicDimension() != dimension))
    throw NotYetImplementedException(HERE) << "Intersection of lower-dimensional convex meshes is not yet implemented";

  const Sample firstVertices = first.getVertices();
  const Sample secondVertices = second.getVertices();
  for (UnsignedInteger i = 0; i < firstVertices.getSize(); ++i)
    for (UnsignedInteger k = 0; k < dimension; ++k)
      if (!std::isfinite(firstVertices(i, k)))
        throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";
  for (UnsignedInteger i = 0; i < secondVertices.getSize(); ++i)
    for (UnsignedInteger k = 0; k < dimension; ++k)
      if (!std::isfinite(secondVertices(i, k)))
        throw InvalidArgumentException(HERE) << "Mesh vertices must have finite coordinates";

  Mesh result;
  if (IntersectWithField<Scalar>(first, second, result))
    return result;

#ifdef OPENTURNS_HAVE_BOOST
  if (IntersectWithField<Rational>(first, second, result))
    return result;
  throw InternalException(HERE) << "Exact convex mesh intersection failed to converge";
#else
  throw NotYetImplementedException(HERE) << "Exact convex mesh intersection requires Boost.Multiprecision";
#endif
}

}

END_NAMESPACE_OPENTURNS
