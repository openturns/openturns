//                                               -*- C++ -*-
/**
 *  @brief Tensor quadrature of the N-dimensional Normal distribution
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
#include <cmath>
#include <algorithm>
#include <limits>

#include "openturns/NormalNDQuadrature.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/GaussKronrodRule.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* Distance, in marginal standard deviations, beyond which the standard normal
   density is below 1e-9 and its tail carries less than 1e-9 per coordinate. The
   tensor quadrature restricts the box to that support, and the width guard
   measures the width of the restricted box, so that the domain the guard admits
   and the domain the rule integrates always coincide: measuring the support
   while integrating the raw box made the result depend on the empty part of the
   box (with a correlation of 0.01 in dimension 6, enlarging the box from
   [-6, 3] to [-7.65, 3] per coordinate changed the probability by 1.4e-5). */
static const Scalar SignificantSupport = 6.0;

Scalar NormalNDSignificantSupport()
{
  return SignificantSupport;
}

/* Relative mass which the restriction to the significant support may discard:
   the rule is accepted when the discarded mass is at most this fraction of the
   probability it computed. The restriction discards at most d times a six sigma
   tail, i.e. about 4e-9 in dimension 4, so an event below 4e-4 is left to the
   estimator, whose relative accuracy in the tail is the one it had before the
   quadrature existed, whereas a larger event keeps the accuracy of the rule.
   The fraction is the relative accuracy the rule itself reaches on a strongly
   correlated matrix: above it the truncation would dominate the error of the
   rule, and the estimator is both more accurate and, in that tail, as fast. */
static const Scalar RelativeTolerance = 1.0e-5;

Scalar NormalNDRelativeTolerance()
{
  return RelativeTolerance;
}

/* Bounds of the box in the standardized coordinates of the standard
   representative N(0, R): the box cut at the numerical range of the
   distribution and at the SignificantSupport of its density. The three
   consumers of the rule, the width guard, the integration and the
   discarded-mass check, apply exactly these bounds, so that the guard admits
   the domain integrated and the mass check measures the domain discarded.
   Returns false when the restrictions leave an empty box. A CDF is a one-sided
   box spanning from the lower end of the support to the point, i.e. the widest
   box the width guard can admit: on a dimension 6 correlation matrix whose only
   non-zero entry is 0.01 between the first two coordinates, the rule differs
   from the Genz estimator by 2e-9, 5e-8 and 1.1e-6 in absolute value for a
   point at one, two and three standard deviations, the last one spanning nine
   marginal standard deviations and reaching the width guard, beyond which the
   estimator is used. The estimator is itself only accurate to about 1e-8 on
   such a box, so these differences bound the error of the rule from above while
   showing that the one-sided boxes a CDF requests are the least accurate ones. */
Bool NormalNDEffectiveBox(const Point & lowerBound,
                          const Point & upperBound,
                          const Point & mean,
                          const Point & scale,
                          const Point & rangeLower,
                          const Point & rangeUpper,
                          Point & lower,
                          Point & upper)
{
  const UnsignedInteger dimension = lowerBound.getSize();
  lower = Point(dimension);
  upper = Point(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    const Scalar standardizedLower = (std::max(lowerBound[j], rangeLower[j]) - mean[j]) / scale[j];
    const Scalar standardizedUpper = (std::min(upperBound[j], rangeUpper[j]) - mean[j]) / scale[j];
    lower[j] = std::max(standardizedLower, -SignificantSupport);
    upper[j] = std::min(standardizedUpper, SignificantSupport);
    if (!(upper[j] > lower[j])) return false;
  }
  return true;
}

/* Rule of the tensor quadrature in the given dimension */
static GaussKronrodRule getQuadratureRule(const UnsignedInteger dimension)
{
  switch (dimension)
  {
    case 4:
      return GaussKronrodRule::G15K31;
    case 5:
      return GaussKronrodRule::G11K23;
    case 6:
    default:
      return GaussKronrodRule::G7K15;
  }
}

/* Threshold of the smallest eigenvalue of the correlation matrix above which
   the tensor quadrature is trusted in the given dimension */
Scalar NormalNDMinimumEigenvalue(const UnsignedInteger dimension)
{
  return ResourceMap::GetAsScalar(dimension <= 5 ? "Normal-QuadratureMinimumEigenvalue" : "Normal-QuadratureMinimumEigenvalueDimension6");
}

/* Number of nodes of the tensor rule in the given dimension, or zero when the
   count does not fit in the index type. The count is the power of the number of
   marginal nodes, 31 in dimension 4, 23 in dimension 5 and 15 above: it exceeds
   the largest 64-bit UnsignedInteger from dimension 17 on, and the largest
   32-bit one from dimension 9 on. */
UnsignedInteger NormalNDNodeNumber(const UnsignedInteger dimension)
{
  const UnsignedInteger marginalNodesNumber = 2 * getQuadratureRule(dimension).getOtherKronrodNodes().getDimension() + 1;
  UnsignedInteger nodeNumber = 1;
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    // Check before multiplying: the result is the bound of the node loop, and an
    // overflow would turn it into a small count or into zero
    if (nodeNumber > std::numeric_limits<UnsignedInteger>::max() / marginalNodesNumber) return 0;
    nodeNumber *= marginalNodesNumber;
  }
  return nodeNumber;
}

/* Largest dimension in which the tensor quadrature is measured. The guards of
   the rule, the positive definiteness and the conditioning of the correlation
   matrix and the width of the box, are necessary conditions, not an error
   bound: inside them the rule returned 1.00015 on an equicorrelated box of
   width nine in dimension 5 and 1.00001 in dimension 6, and it can return a
   value above the smallest marginal probability of the box, both rejected by
   the acceptance checks. The benchmark behind those thresholds stops at
   dimension 6, so the rule is not selected above it whatever
   Normal-SmallDimension says: the key can lower the limit, not raise it into a
   dimension where no measurement supports the answer */
static const UnsignedInteger maximumQuadratureDimension = 6;

UnsignedInteger NormalNDMaximumDimension()
{
  return maximumQuadratureDimension;
}

/* Largest dimension in which the tensor quadrature may be selected */
static UnsignedInteger getQuadratureDimensionLimit()
{
  return std::min(ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension"), maximumQuadratureDimension);
}

/* Whether the tensor quadrature is affordable in the given dimension,
   independently of the conditioning of the correlation matrix and of the width
   of the box: the rule is only used up to the dimension limit, which
   Normal-SmallDimension can lower but not raise above the largest measured
   dimension, and while its nodes fit in the node budget */
Bool NormalNDAffordable(const UnsignedInteger dimension)
{
  if (dimension > getQuadratureDimensionLimit()) return false;
  const UnsignedInteger nodeNumber = NormalNDNodeNumber(dimension);
  return (nodeNumber != 0) && (nodeNumber <= ResourceMap::GetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber"));
}

/* Largest width, in marginal standard deviations, of the given standardized
   box */
Scalar NormalNDMaximumWidth(const Point & lower, const Point & upper)
{
  Scalar maximumWidth = 0.0;
  for (UnsignedInteger j = 0; j < lower.getSize(); ++j)
    maximumWidth = std::max(maximumWidth, upper[j] - lower[j]);
  return maximumWidth;
}

/* Mass of the event which the restrictions of the quadrature on the box
   discard: the part of each marginal event outside the effective bounds
   returned by NormalNDEffectiveBox. The rule integrates the box cut at the
   numerical range of the distribution and at six marginal standard deviations,
   where the standard normal density falls below 1e-9: discarding the far tail
   is harmless for an event which carries a probability of the order of one, and
   wrong for an event which lives there. The numerical-range cut is not
   count-free either: near a mean of 1e17 the range stops one representable
   value from the mean, i.e. at 5.5 marginal standard deviations for a scale of
   16/5.5, and the rule then loses the mass between the request and that cut.
   The mass is bounded by the sum over the coordinates of the marginal tails
   beyond the effective bounds, on each side. */
Scalar NormalNDTruncatedMass(const Interval & interval,
                             const Point & mean,
                             const Point & scale,
                             const Point & lower,
                             const Point & upper)
{
  const UnsignedInteger dimension = interval.getDimension();
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  const Point lowerBound(interval.getLowerBound());
  const Point upperBound(interval.getUpperBound());
  Scalar truncatedMass = 0.0;
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    if (scale[j] == 0.0) continue;
    // The requested bounds, before the restrictions, so that the mass lost to
    // the numerical-range cut is counted as well as the mass lost to the clip
    const Scalar requestedLower = finiteLower[j] ? (lowerBound[j] - mean[j]) / scale[j] : -SpecFunc::MaxScalar;
    const Scalar requestedUpper = finiteUpper[j] ? (upperBound[j] - mean[j]) / scale[j] : SpecFunc::MaxScalar;
    if (lower[j] > requestedLower)
      truncatedMass += DistFunc::pNormal(lower[j]) - DistFunc::pNormal(requestedLower);
    if (upper[j] < requestedUpper)
      truncatedMass += DistFunc::pNormal(upper[j], true) - DistFunc::pNormal(requestedUpper, true);
  }
  return truncatedMass;
}

/* Largest probability an event contained in the box can carry: the smallest of
   the marginal probabilities of the box. The probability of an intersection is
   at most the probability of any of its members, so that a quadrature answer
   above this bound is not the probability of the event, whatever the error of
   the rule. The box is the effective one of NormalNDEffectiveBox, whose
   bounds are finite and expressed in the standardized coordinates. */
Scalar NormalNDMarginalBound(const Point & lower,
                             const Point & upper)
{
  const UnsignedInteger dimension = lower.getSize();
  Scalar bound = 1.0;
  for (UnsignedInteger j = 0; j < dimension; ++j)
    bound = std::min(bound, DistFunc::pNormal(upper[j]) - DistFunc::pNormal(lower[j]));
  return bound;
}

/* Probability content of a finite box by tensor Gauss-Kronrod quadrature */
Scalar NormalNDQuadrature(const Point & lower,
                          const Point & upper,
                          const CorrelationMatrix & correlation)
{
  const UnsignedInteger dimension = lower.getSize();
  // The quadrature needs a finite, non-empty box: it is the effective box of
  // NormalNDEffectiveBox, in the standardized coordinates of the standard
  // representative N(0, R), restricted to the numerical range of the
  // distribution, whose tails carry less than 1e-14 of the total mass, then to
  // the support where its density exceeds 1e-9. The second truncation discards
  // at most d times the standard normal tail beyond six standard deviations,
  // i.e. 6e-9 in dimension 6, which is the accuracy of the rule itself. The
  // change of variable is exact, and it keeps the nodes, the weights and the
  // normalization of the integrand bounded, whereas the raw bounds lose the
  // width of the box for a large mean, and the raw weights and density
  // normalization overflow or underflow for extreme standard deviations
  GaussKronrodRule rule;
  // The rule is measured from dimension 4 to dimension 6: a direct caller
  // outside that range gets the marginal rule of the closest measured
  // dimension, with the cost and the accuracy that it implies. The strict entry
  // DistFunc::pNormalNDQuadrature rejects those dimensions instead, and
  // Normal::useQuadrature never selects them
  if ((dimension != 4) && (dimension != 5) && (dimension != 6))
    LOGWARN(OSS() << "The dimension=" << dimension << " of the Normal tensor quadrature is outside the measured range 4 to 6: expect a high computational cost and a reduced accuracy.");
  rule = getQuadratureRule(dimension);
  Point kronrodWeights(1, rule.getZeroKronrodWeight());
  kronrodWeights.add(rule.getOtherKronrodWeights());
  kronrodWeights.add(rule.getOtherKronrodWeights());
  Point kronrodNodes(1, 0.0);
  kronrodNodes.add(rule.getOtherKronrodNodes());
  kronrodNodes.add(rule.getOtherKronrodNodes() * (-1.0));
  // The integrand is the density of the standard representative N(0, R), whose
  // normalization is the inverse of the determinant of the Cholesky factor of
  // the correlation matrix; the power of 2 pi is in the density generator
  const TriangularMatrix choleskyStandard(correlation.computeCholesky());
  Scalar normalizationStandard = 1.0;
  for (UnsignedInteger j = 0; j < dimension; ++j)
    normalizationStandard /= choleskyStandard(j, j);
  // The density generator of the standard representative N(0, R) is
  // exp(logNormalizationFactor - betaSquare / 2): the dimension-dependent
  // normalization of a standard Normal distribution is rebuilt from SpecFunc
  // rather than read from a Normal instance, which this rule does not need
  const Scalar logNormalizationFactor = (-1.0 * dimension) * SpecFunc::LOGSQRT2PI;
  Point middle(dimension);
  Point halfWidth(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    middle[j] = 0.5 * (upper[j] + lower[j]);
    halfWidth[j] = 0.5 * (upper[j] - lower[j]);
  }
  // Lower triangular entries of the Cholesky factor, copied once in row-major
  // order: the forward substitution of the node loop then reads a contiguous
  // buffer instead of the out-of-line TriangularMatrix accessor, which checks
  // both indices and converts the position on every call and measured as the
  // largest remaining cost of the rule once the LAPACK solve was removed
  Point lowerCholesky(dimension * dimension, 0.0);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    for (UnsignedInteger k = 0; k <= j; ++k)
      lowerCholesky[j * dimension + k] = choleskyStandard(j, k);
  const Scalar *lowerData = lowerCholesky.data();
  // The node loop reads the marginal abscissae and weights, the box and its own
  // state through raw pointers: Point::operator[] has a bounds check under
  // _GLIBCXX_ASSERTIONS, and it measured as a visible part of the loop
  const Scalar *kronrodNodeData = kronrodNodes.data();
  const Scalar *kronrodWeightData = kronrodWeights.data();
  const Scalar *middleData = middle.data();
  const Scalar *halfWidthData = halfWidth.data();
  // Perform the integration
  const UnsignedInteger marginalNodesNumber = kronrodNodes.getDimension();
  // The last coordinate varies fastest. The solution of L z = x, with L the
  // lower Cholesky factor, is itself lower triangular: z_0, ..., z_{d-2} and
  // the partial squared norm betaPrefix only depend on the first d - 1
  // coordinates, so they are computed once per run of marginalNodesNumber nodes
  // and only
  //   z_{d-1} = (x_{d-1} - sum_{k < d-1} L_{d-1,k} z_k) / L_{d-1,d-1}
  // is computed per node. The forward substitution then costs one division and
  // one product per node instead of d divisions and d(d+1)/2 products, which
  // callgrind measured as 61% of the arithmetic of the rule. The generic
  // TriangularMatrix::solveLinearSystem, which copies the matrix, wraps the
  // point into a matrix and calls LAPACK on every node, was removed before
  // this change; the factor is copied once into a flat buffer and the loops
  // read it and their state through raw pointers, so that no bounds check,
  // accessor call or allocation enters them. The nodes are visited in a
  // different order, so the sum of the positive terms is accumulated in a
  // different order; every term itself is unchanged.
  const UnsignedInteger innerDimension = dimension - 1;
  // The outer odometer runs over the first d - 1 coordinates, whose marginal
  // counts are all marginalNodesNumber. The count is smaller than the node
  // number of the dimension, checked against the node budget by the callers, so
  // the product cannot overflow here; it is not read from NormalNDNodeNumber,
  // whose marginal count depends on the rule of the dimension it is given.
  UnsignedInteger outerNodeNumber = 1;
  for (UnsignedInteger j = 0; j < innerDimension; ++j)
    outerNodeNumber *= marginalNodesNumber;
  // One index more than the outer dimensions, so that the buffer is never empty
  Indices indices(innerDimension + 1, 0);
  UnsignedInteger *indexData = &indices[0];
  Scalar probability = 0.0;
  // The solution of the triangular system is reused across the nodes:
  // allocating it inside the loop made the allocation itself a measurable part
  // of the cost
  Point solution(dimension);
  Scalar *solutionData = &solution[0];
  const Scalar innerMiddle = middleData[innerDimension];
  const Scalar innerHalfWidth = halfWidthData[innerDimension];
  const Scalar *lastRow = lowerData + innerDimension * dimension;
  const Scalar innerDiagonal = lastRow[innerDimension];
  for (UnsignedInteger outerIndex = 0; outerIndex < outerNodeNumber; ++outerIndex)
  {
    // Prefix of the substitution, solved once per run of the last coordinate
    Scalar weightPrefix = 1.0;
    Scalar betaPrefix = 0.0;
    for (UnsignedInteger j = 0; j < innerDimension; ++j)
    {
      const UnsignedInteger indiceJ = indexData[j];
      const Scalar *row = lowerData + j * dimension;
      Scalar residual = middleData[j] + halfWidthData[j] * kronrodNodeData[indiceJ];
      for (UnsignedInteger k = 0; k < j; ++k)
        residual -= row[k] * solutionData[k];
      const Scalar value = residual / row[j];
      solutionData[j] = value;
      betaPrefix += value * value;
      weightPrefix *= halfWidthData[j] * kronrodWeightData[indiceJ];
    }
    // Contribution of the prefix to the residual of the last coordinate
    Scalar offset = 0.0;
    for (UnsignedInteger k = 0; k < innerDimension; ++k)
      offset += lastRow[k] * solutionData[k];
    // Nodes of the last coordinate, which vary fastest
    for (UnsignedInteger k = 0; k < marginalNodesNumber; ++k)
    {
      const Scalar residual = innerMiddle + innerHalfWidth * kronrodNodeData[k] - offset;
      const Scalar value = residual / innerDiagonal;
      const Scalar betaSquare = betaPrefix + value * value;
      const Scalar weight = weightPrefix * (innerHalfWidth * kronrodWeightData[k]);
      probability += weight * normalizationStandard * std::exp(logNormalizationFactor - 0.5 * betaSquare);
    }
    /* Increment the odometer of the first d - 1 coordinates and propagate the
       carry. The last index cannot overflow: the loop runs over the product of
       the marginal counts, so the count is bounded by the marginalNodesNumber
       before the last iteration. The carry replaces the modulo of an earlier
       version, whose integer division was a visible part of the loop. */
    ++indexData[0];
    for (UnsignedInteger j = 0; j + 1 < innerDimension; ++j)
    {
      if (indexData[j] < marginalNodesNumber) break;
      indexData[j] = 0;
      ++indexData[j + 1];
    }
  } // Loop over the n-D nodes
  return probability;
}

END_NAMESPACE_OPENTURNS
