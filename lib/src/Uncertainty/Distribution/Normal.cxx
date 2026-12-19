//                                               -*- C++ -*-
/**
 *  @brief The Normal distribution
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

#include "openturns/Normal.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/ChiSquare.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/NormalNDQuadrature.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/MatrixImplementation.hxx"
#include "openturns/NormalCopula.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/RandomGenerator.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Normal)

static const Factory<Normal> Factory_Normal;

/* Constructor for multiD standard normal distribution */
Normal::Normal(const UnsignedInteger dimension)
  : EllipticalDistribution(Point(dimension, 0.0)
                           , Point(dimension, 1.0)
                           , CorrelationMatrix(dimension),
                           1.0)
  , logNormalizationFactor_((-1.0 * dimension) * SpecFunc::LOGSQRT2PI)
  , hasIndependentCopula_(true)
{
  setName("Normal");
  // Compute the range, the upper class cannot do it.
  computeRange();
}

/* Constructor for 1D normal distribution */
Normal::Normal(const Scalar mu,
               const Scalar sd)
  : EllipticalDistribution(Point(1, mu)
                           , Point(1, sd)
                           , CorrelationMatrix(1)
                           , 1.0)
  , logNormalizationFactor_(-SpecFunc::LOGSQRT2PI)
  , hasIndependentCopula_(true)
{
  setName("Normal");
  // Compute the range, the upper class cannot do it.
  computeRange();
}

/* Constructor for multiD normal distribution */
Normal::Normal(const Point & mean,
               const Point & sigma,
               const CorrelationMatrix & R)
  : EllipticalDistribution(mean
                           , sigma
                           , R
                           , 1.0)
  , logNormalizationFactor_((-1.0 * mean.getDimension()) * SpecFunc::LOGSQRT2PI)
{
  setName("Normal");
  // Compute the range, the upper class cannot do it.
  computeRange();
  checkIndependentCopula();
}

Normal::Normal(const Point & mean,
               const Point & sigma)
  : Normal(mean, sigma, CorrelationMatrix(mean.getDimension()))
{
  // Nothing to do
}

Normal::Normal(const Point & mean,
               const CovarianceMatrix & C)
  : EllipticalDistribution(mean
                           , Point(mean.getDimension(), 1.0)
                           , CorrelationMatrix(mean.getDimension())
                           , 1.0)
  , logNormalizationFactor_((-1.0 * mean.getDimension()) * SpecFunc::LOGSQRT2PI)
{
  setName("Normal");
  UnsignedInteger dimension = mean.getDimension();
  if (C.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "The mean vector and the covariance matrix have incompatible dimensions";
  Point sigma(dimension);
  CorrelationMatrix R(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar cii = C(i, i);
    if (!(cii > 0.0))
    {
      sigma[i] = 0.0;
      // throw InvalidArgumentException(HERE) << "Diagonal elements of covariance matrix must be strictly positive";
    }
    else
    {
      sigma[i] = std::sqrt(cii);
      if (sigma[i] > 0.0)
        for (UnsignedInteger j = 0; j < i; ++ j)
          if (sigma[j] > 0.0)
            R(i, j) = C(i, j) / (sigma[i] * sigma[j]);
    }
  }
  *this = Normal(mean, sigma, R);
}

/* Comparison operator */
Bool Normal::operator ==(const Normal & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && EllipticalDistribution::equals(other);
}

/* String converter */
String Normal::__repr__() const
{
  OSS oss;
  oss << "class=" << Normal::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " mean=" << mean_
      << " sigma=" << sigma_
      << " correlationMatrix=" << R_.__repr__();
  return oss;
}

String Normal::__str__(const String & offset) const
{
  OSS oss;
  oss << getClassName();
  if (getDimension() == 1) oss << "(mu = " << getMean()[0] << ", sigma = " << getSigma()[0] << ")";
  else oss << "(mu = " << getMean().__str__() << ", sigma = " << getSigma().__str__() << ", R = " << getR().__str__(offset) << ")";
  return oss;
}

/* Virtual constructor */
Normal * Normal::clone() const
{
  return new Normal(*this);
}

/* Get one realization of the distribution */
Point Normal::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  if (dimension == 1) return Point(1, mean_[0] + sigma_[0] * DistFunc::rNormal());
  // First, a realization of independent standard coordinates
  Point value(DistFunc::rNormal(dimension));
  // Then, transform the independent standard coordinates into the needed ones
  if (hasIndependentCopula_)
  {
    for (UnsignedInteger i = 0; i < dimension; i++)
    {
      value[i] *= sigma_[i];
      value[i] += mean_[i];
    }
    return value;
  }
  // General case: use Cholesky factor directly to handle degenerate dimensions
  return getCholesky() * value + mean_;
}

Sample Normal::getSample(const UnsignedInteger size) const
{
  const UnsignedInteger dimension = getDimension();
  Sample result(size, dimension);
  if (dimension == 1)
    result.getImplementation()->setData(sigma_[0] * DistFunc::rNormal(size));
  else
  {
    result.getImplementation()->setData(DistFunc::rNormal(size * dimension));
    if (hasIndependentCopula_) result *= sigma_;
    else
    {
      const TriangularMatrix cholesky(getCholesky());
      result = cholesky.getImplementation()->genSampleProd(result, true, false, 'R');
    }
  }
  result += mean_;
  result.setName(getName());
  result.setDescription(getDescription());
  return result;
}

/* Compute the density generator of the ellipticalal generator, i.e.
 *  the function phi such that the density of the distribution can
 *  be written as p(x) = phi(t(x-mu)S^(-1)(x-mu))                      */
Scalar Normal::computeDensityGenerator(const Scalar betaSquare) const
{
  return std::exp(logNormalizationFactor_ - 0.5 * betaSquare);
}

Scalar Normal::computeLogDensityGenerator(const Scalar betaSquare) const
{
  return logNormalizationFactor_ - 0.5 * betaSquare;
}

/* Compute the derivative of the density generator */
Scalar Normal::computeDensityGeneratorDerivative(const Scalar betaSquare) const
{
  return -0.5 * std::exp(logNormalizationFactor_ - 0.5 * betaSquare);
}

/* Compute the seconde derivative of the density generator */
Scalar Normal::computeDensityGeneratorSecondDerivative(const Scalar betaSquare) const
{
  return 0.25 * std::exp(logNormalizationFactor_ - 0.5 * betaSquare);
}

/* Get the PDF of the distribution */
Scalar Normal::computePDF(const Scalar x) const
{
  if (sigma_[0] == 0.0) return 0.0;
  const Scalar y = (x - mean_[0]) / sigma_[0];
  return DistFunc::dNormal(y) / sigma_[0];
}

Scalar Normal::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point has a dimension (" << point.getDimension()
        << ") incompatible with the distribution (" << dimension << ").";
  // Special case for dimension 1
  if (dimension == 1) return computePDF(point[0]);
  return EllipticalDistribution::computePDF(point);
}

/* Whether the tensor quadrature can be trusted for the given box. Three
   conditions are needed. The correlation matrix must be positive definite,
   because the rule evaluates the density through its Cholesky factor, and well
   enough conditioned, because a fixed product rule cannot follow the direction
   carried by the eigenvector of the smallest eigenvalue; the first condition is
   mathematical and independent of the ResourceMap threshold, which a user can
   lower to a negative value. The box must also be narrow enough, in units of
   the marginal standard deviations, for the fixed number of nodes to resolve
   the marginal densities. The two thresholds are necessary conditions, not an
   error bound. Their measured accuracy, on equicorrelated matrices whose
   smallest eigenvalue is just above the conditioning threshold and on centered
   boxes expressed in marginal standard deviations: the rule is exact to
   rounding for independent coordinates, with a relative error of 1e-13; the
   error is below 1e-9 at a width of six, it reaches 2e-7 at seven and 9e-6 in
   dimension 5 and 3e-6 in dimension 6 at eight; at a width of 8.8 it reaches
   3e-5 in dimension 6, and at the width threshold of nine the rule returns
   1.00015 in dimension 5 and 1.00001 in dimension 6, above one, which the
   acceptance checks reject. The error is not signed: it is negative in
   dimension 4 at a width of six and positive at eight. On a one-sided box it is
   about 4e-9 in absolute value, and 1.1e-6 at the width guard for a matrix
   whose only correlation is 0.01. Since the estimator is at least as accurate
   as the rule on those boxes, a slightly larger box routed to the estimator can
   receive a smaller probability than a smaller box routed to the rule, by at
   most the accuracy above: the dispatch is a choice between two approximations,
   and only an error bound would make it monotone. */
Bool Normal::useQuadrature(const Point & lowerBound,
                           const Point & upperBound) const
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger requestedDimension = ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension");
  if (dimension > std::min(requestedDimension, NormalNDMaximumDimension()))
  {
    // Surface the key which asked for a dimension above the measured range:
    // the estimator answers instead of the rule the key selected
    if (dimension <= requestedDimension)
      LOGWARN(OSS() << "Warning, in Normal::computeCDF() and Normal::computeProbability(), the tensor-product quadrature is not used above dimension " << NormalNDMaximumDimension() << ", the largest dimension where its accuracy is measured, even though Normal-SmallDimension=" << requestedDimension << ": using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
    return false;
  }
  // The rule integrates every coordinate on a fixed number of nodes, so the
  // count is the power of that number: check it before selecting the rule, a
  // dimension above the index range would otherwise wrap around to a small or
  // zero count
  if (!NormalNDAffordable(dimension))
  {
    const UnsignedInteger nodeNumber = NormalNDNodeNumber(dimension);
    String nodeDescription;
    if (nodeNumber == 0)
      nodeDescription = "more nodes than can be indexed";
    else
      nodeDescription = OSS() << nodeNumber << " nodes";
    LOGWARN(OSS() << "Warning, in Normal::computeCDF() and Normal::computeProbability(), the tensor-product quadrature is not affordable: dimension=" << dimension << " needs " << nodeDescription << " against the " << ResourceMap::GetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber") << " nodes of Normal-QuadratureMaximumNodeNumber, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
    return false;
  }
  // The thresholds are ResourceMap values, and a comparison with a NaN is
  // false: the affirmative form below rejects a non-finite threshold instead of
  // letting it accept every matrix or every box
  const Scalar smallestEigenvalue = R_.computeEigenValues()[0];
  if (!(smallestEigenvalue > 0.0))
  {
    LOGWARN(OSS() << "Warning, in Normal::computeCDF() and Normal::computeProbability(), the correlation matrix is singular for the tensor quadrature: smallest eigenvalue=" << smallestEigenvalue << " <= 0, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
    return false;
  }
  const Scalar minimumEigenvalue = NormalNDMinimumEigenvalue(dimension);
  if (!(smallestEigenvalue >= minimumEigenvalue))
  {
    LOGWARN(OSS() << "Warning, in Normal::computeCDF() and Normal::computeProbability(), the correlation matrix is too ill-conditioned for the tensor quadrature: smallest eigenvalue=" << smallestEigenvalue << " < minimum eigenvalue=" << minimumEigenvalue << ", using the fallback algorithm instead: either the conditioned quadrature or the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm.");
    return false;
  }
  // The rule factorizes R_ itself, and the eigenvalue above is the computed
  // one: a matrix whose smallest computed eigenvalue is positive but at the
  // rounding level can still fail the raw Cholesky factorization. The selector
  // must reject what the factorization rejects, otherwise the exception of the
  // rule reaches the caller instead of the fallback algorithm
  if (!R_.isPositiveDefinite()) return false;
  // A degenerate coordinate has no density to integrate
  for (UnsignedInteger j = 0; j < dimension; ++j)
    if (sigma_[j] == 0.0) return false;
  Point lower;
  Point upper;
  const Point rangeLower(getRange().getLowerBound());
  const Point rangeUpper(getRange().getUpperBound());
  if (!NormalNDEffectiveBox(lowerBound, upperBound, mean_, sigma_, rangeLower, rangeUpper, lower, upper))
    return false;
  const Scalar maximumScaledWidth = NormalNDMaximumWidth(lower, upper);
  const Scalar maximumWidth = ResourceMap::GetAsScalar("Normal-QuadratureMaximumWidth");
  if (!(maximumScaledWidth <= maximumWidth))
  {
    LOGWARN(OSS() << "Warning, in Normal::computeCDF() and Normal::computeProbability(), the integration domain is too wide for the tensor quadrature: largest width=" << maximumScaledWidth << " marginal standard deviations > " << maximumWidth << ", using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
    return false;
  }
  return true;
}

/* Whether the conditioned quadrature of NormalNDQuadrature replaces the
   estimator on this correlation matrix and this integration domain. The kernel
   removes the ill conditioning by conditioning on the weakest direction, so it
   is selected where the tensor quadrature was rejected for its conditioning,
   and only there: the width and support restrictions of the tensor quadrature
   also bound the part of the event which the kernels truncate, and the
   estimator remains the answer beyond them. Its dimension limit is a
   ResourceMap value: a measured call takes 12 ms in dimension 4, 0.5 s in
   dimension 5 and minutes in dimension 6, so dimension 4 is the default and the
   other dimensions are an explicit opt-in. */
Bool Normal::useConditionedQuadrature(const Point & lowerBound,
                                      const Point & upperBound) const
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger largestDimension = std::min(ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension"), std::min(ResourceMap::GetAsUnsignedInteger("Normal-ConditionedQuadratureMaximumDimension"), NormalNDMaximumDimension()));
  if ((dimension < 4) || (dimension > largestDimension)) return false;
  const Scalar smallestEigenvalue = R_.computeEigenValues()[0];
  // The tensor quadrature is the cheaper answer when it applies, and a singular
  // matrix carries no weak direction to peel: the exact merge answers there. A
  // non-finite threshold rejects every deterministic rule, as it rejects the
  // tensor quadrature
  if (!(smallestEigenvalue > 0.0)) return false;
  const Scalar minimumEigenvalue = NormalNDMinimumEigenvalue(dimension);
  if (!std::isfinite(minimumEigenvalue)) return false;
  if (smallestEigenvalue >= minimumEigenvalue) return false;
  // The recursion conditions on a coordinate and divides by the conditional
  // scale of the others, which needs the Cholesky factor of the raw correlation
  // matrix: the evaluator requires a positive definite matrix for that reason.
  // The constructor regularizes the factor it keeps for the estimators, so a
  // correlation matrix whose smallest eigenvalue is positive but below the
  // rounding level of its largest one reaches this point, and the triple of a
  // leaf is then the rounding of a singular one: measured on a four-dimensional
  // rank three matrix whose smallest eigenvalue is 4e-17, the leaf satisfies
  // delta = 1 + 1 ulp and the evaluator rejects it. Such a matrix is numerically
  // singular, the estimators are its only route, as in the non-finite fallback
  // below, which tests the same property of the full matrix.
  if (!R_.isPositiveDefinite()) return false;
  // A degenerate coordinate has no density to integrate
  for (UnsignedInteger j = 0; j < dimension; ++j)
    if (sigma_[j] == 0.0) return false;
  Point lower;
  Point upper;
  const Point rangeLower(getRange().getLowerBound());
  const Point rangeUpper(getRange().getUpperBound());
  if (!NormalNDEffectiveBox(lowerBound, upperBound, mean_, sigma_, rangeLower, rangeUpper, lower, upper))
    return false;
  const Scalar maximumScaledWidth = NormalNDMaximumWidth(lower, upper);
  if (!(maximumScaledWidth <= ResourceMap::GetAsScalar("Normal-QuadratureMaximumWidth")))
    return false;
  return true;
}

/* Get the CDF of the distribution */
Scalar Normal::computeCDF(const Scalar x) const
{
  if (sigma_[0] == 0.0) return (x >= mean_[0] ? 1.0 : 0.0);
  return DistFunc::pNormal((x - mean_[0]) / sigma_[0]);
}

/* Get the CDF of the distribution.  The multivariate routes are:
     - deterministic bivariate and trivariate routines, translated from
       Genz's bvnl and tvnl routines and based on Plackett's reduction
       formula and Drezner's quadrature:
       A. Genz, "Numerical computation of rectangular bivariate and
       trivariate normal and t probabilities", Statistics and Computing,
       14(3), 251-260, 2004, DOI: 10.1023/b:stco.0000035304.20635.31;
       R. L. Plackett, "A reduction formula for normal multivariate
       integrals", Biometrika, 41(3-4), 351-360, 1954,
       DOI: 10.1093/biomet/41.3-4.351;
       Z. Drezner, "Computation of the trivariate normal integral",
       Mathematics of Computation, 62(205), 289-294, 1994,
       DOI: 10.1090/s0025-5718-1994-1185242-8;
     - tensor Gauss-Kronrod quadrature in dimensions four to six:
       A. S. Kronrod, "Nodes and weights of quadrature formulas. Sixteen-place
       tables", Consultants Bureau, New York, 1965;
     - conditioned quadrature, using Plackett's reduction and Drezner's
       trivariate leaf;
     - quasi-Monte Carlo estimator:
       A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
       Journal of Computational and Graphical Statistics, 1(2), 141-149,
       1992, DOI: 10.1080/10618600.1992.10477010;
     - sequential Monte Carlo orthant estimator:
       J. Ridgway, "Computation of Gaussian orthant probabilities in high
       dimension", Statistics and Computing, 26(4), 899-916, 2016,
       DOI: 10.1007/s11222-015-9578-1. */
Scalar Normal::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point has a dimension (" << point.getDimension()
        << ") incompatible with the distribution (" << dimension << ").";
  // Special case for dimension 1
  if (dimension == 1) return computeCDF(point[0]);
  // Normalize the point to use the standard form of the multivariate normal distribution
  Point u(normalize(point));
  /* Special treatment for independent components */
  if (hasIndependentCopula_)
  {
    Scalar value = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        if (point[i] < mean_[i]) return 0.0;
      }
      else
      {
        value *= DistFunc::pNormal(u[i]);
      }
    }
    return value;
  }
  // General multivariate case
  const Point lowerBounds(getRange().getLowerBound());
  const Point upperBounds(getRange().getUpperBound());
  // Indices of the components to take into account in the computation
  Indices toKeep(0);
  Point reducedPoint(0);
  for (UnsignedInteger k = 0; k < dimension; ++ k)
  {
    const Scalar xK = point[k];
    if (sigma_[k] == 0.0)
    {
      // Degenerate dimension: Dirac at mean_[k]
      if (xK < mean_[k]) return 0.0;
      // If xK >= mean_[k], marginalize (always satisfied)
      continue;
    }
    // Early exit if one component is less than its corresponding range lower bound
    if (xK <= lowerBounds[k]) return 0.0;
    // Keep only the indices for which xK is less than its corresponding range upper bound
    // Marginalize the others
    if (xK < upperBounds[k])
    {
      toKeep.add(k);
      reducedPoint.add(xK);
    }
  } // k
  // The point has all its components greater than the corresponding range upper bound
  LOGINFO(OSS() << "In Normal::computeCDF, point=" << point << ", toKeep=" << toKeep << ", dimension=" << dimension << ", reducedPoint=" << reducedPoint);
  if (toKeep.getSize() == 0) return 1.0;
  // The point has some components greater than the corresponding range upper bound
  if (toKeep.getSize() != dimension) return getMarginal(toKeep).computeCDF(reducedPoint);
  /* General case */
  // The event is the one-sided box bounded by the point, with no lower bound
  const Interval cdfInterval(Point(dimension, SpecFunc::LowestScalar), reducedPoint, Interval::BoolCollection(dimension, false), Interval::BoolCollection(dimension, true));
  // Merge the coordinates that are perfectly correlated. This is an identity
  // which reduces the dimension of an exactly singular correlation matrix, on
  // which neither the tensor quadrature nor the estimators are reliable. The
  // reduced interval is evaluated on the standardized marginal: the map back to
  // the raw scale would round its bound away when the mean is large.
  Interval reducedInterval;
  Indices keptIndices;
  if (reducePerfectlyCorrelatedCoordinates(cdfInterval, keptIndices, reducedInterval))
  {
    const UnsignedInteger reducedDimension = keptIndices.getSize();
    const Normal standardizedMarginal(Point(reducedDimension, 0.0), Point(reducedDimension, 1.0), getMarginalCorrelation(keptIndices));
    return standardizedMarginal.computeProbability(reducedInterval);
  }
  // For the bidimensional case, use specialized high precision routine
  if (dimension == 2) return DistFunc::pNormal2D(u[0], u[1], R_(0, 1));
  // For the tridimensional case, use specialized high precision routine
  if (dimension == 3) return DistFunc::pNormal3D(u[0], u[1], u[2], R_(0, 1), R_(0, 2), R_(1, 2));
  // For moderate dimension, use a Gauss-Kronrod integration. We use a non-adaptive
  // integration based on Kronrod's nodes only, and only when the correlation
  // matrix is well enough conditioned and the box narrow enough for the rule to
  // resolve the density.
  if (useQuadrature(lowerBounds, reducedPoint))
  {
    // useQuadrature has already checked that the restricted box is not empty.
    // The event is one-sided, so its lower bound is the lower end of the range,
    // which is also the lower bound the restriction starts from
    Point effectiveLower;
    Point effectiveUpper;
    NormalNDEffectiveBox(lowerBounds, reducedPoint, mean_, sigma_, lowerBounds, upperBounds, effectiveLower, effectiveUpper);
    const Scalar probability = NormalNDQuadrature(effectiveLower, effectiveUpper, R_);
    // A deterministic rule is not a bound: at the limit of the width threshold
    // it can overshoot one, as it returned 1.0000136 on a six-dimensional
    // equicorrelated matrix with a width of nine. A value outside [0, 1] is not
    // a probability and is left to the estimator. Inside, the probability of the
    // event cannot exceed the probability of any of its marginal events, so a
    // value above the smallest of them is not the probability of the event
    // either; the bound is a difference of two CDF values, accurate to a few
    // times the machine precision, hence the roundoff allowance. The rule
    // answers only if the restriction of the domain discards a negligible part
    // of the event
    const Scalar marginalBound = NormalNDMarginalBound(effectiveLower, effectiveUpper);
    if ((probability >= 0.0) && (probability <= 1.0))
    {
      if (probability > marginalBound + 2.0 * SpecFunc::Precision)
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the tensor quadrature returned " << probability << ", above the " << marginalBound << " probability of the smallest marginal event, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      else
      {
        const Scalar truncatedMass = NormalNDTruncatedMass(cdfInterval, mean_, sigma_, effectiveLower, effectiveUpper);
        if (truncatedMass <= NormalNDRelativeTolerance() * probability)
          return probability;
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the event carries a probability of " << probability << ", and restricting the domain to the numerical range and to the " << NormalNDSignificantSupport() << " standard deviations where the density is not negligible would discard a mass of " << truncatedMass << ": using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      }
    }
    else
      LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the tensor quadrature returned " << probability << ", outside [0, 1], using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
  }
  // A correlation matrix too ill-conditioned for the tensor quadrature is
  // exactly the regime of the conditioned quadrature: it conditions on the weak
  // direction instead of resolving it on a fixed product rule. The same
  // acceptance checks apply, as the kernel truncates the domain at the
  // significant support of the density as well
  if (useConditionedQuadrature(lowerBounds, reducedPoint))
  {
    Point effectiveLower;
    Point effectiveUpper;
    NormalNDEffectiveBox(lowerBounds, reducedPoint, mean_, sigma_, lowerBounds, upperBounds, effectiveLower, effectiveUpper);
    const Scalar probability = NormalNDConditionedQuadrature(effectiveLower, effectiveUpper, R_);
    const Scalar marginalBound = NormalNDMarginalBound(effectiveLower, effectiveUpper);
    if ((probability >= 0.0) && (probability <= 1.0))
    {
      if (probability > marginalBound + 2.0 * SpecFunc::Precision)
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the conditioned quadrature returned " << probability << ", above the " << marginalBound << " probability of the smallest marginal event, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      else
      {
        const Scalar truncatedMass = NormalNDTruncatedMass(cdfInterval, mean_, sigma_, effectiveLower, effectiveUpper);
        if (truncatedMass <= NormalNDRelativeTolerance() * probability)
        {
          LOGINFO(OSS() << "In Normal::computeCDF(), using the conditioned quadrature on a correlation matrix whose smallest eigenvalue is " << R_.computeEigenValues()[0]);
          return probability;
        }
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the conditioned quadrature returned " << probability << ", and restricting the domain to the numerical range and to the " << NormalNDSignificantSupport() << " standard deviations where the density is not negligible would discard a mass of " << truncatedMass << ": using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      }
    }
    else
      LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the conditioned quadrature returned " << probability << ", which is not a probability in [0, 1], using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
  }
  // For very large dimension, use a quasi-Monte Carlo algorithm (Genz) or a sequential Monte Carlo algorithm (Ridgway)
  if (dimension > ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension"))
    LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the dimension is very high.");
  const Point lowestBounds(dimension, SpecFunc::LowestScalar);
  const String algorithm(ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm"));
  Scalar probability = 0.0;
  if (algorithm == "Genz")
  {
    LOGWARN(OSS() << "We will use a quasi-Monte Carlo method (Genz algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Genz-DefaultSampleSize") << " Sobol' realizations.");
    probability = DistFunc::pNormalND(lowestBounds, point, mean_, cholesky_);
  }
  else if (algorithm == "Ridgway")
  {
    LOGWARN(OSS() << "We will use a sequential Monte Carlo method (Ridgway algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Ridgway-DefaultParticleNumber") << " particles.");
    probability = DistFunc::pNormalOrthantND(lowestBounds, point, mean_, cholesky_);
  }
  else throw InvalidArgumentException(HERE) << "Error: unknown rectangular probability algorithm=" << algorithm << ", expected Genz or Ridgway";
  // A non-finite value is not an answer: the conditional recursion of the
  // estimators multiplies an entry of the Cholesky factor by a quantile that
  // saturates when two coordinates are nearly tied, which happens on the nearly
  // singular correlation matrices of SystemFORM. The deterministic rule is what
  // this code used before the conditioning test and it never returns a nan, so
  // use it and say that the accuracy is the one of the rule. The rule is the
  // last resort of the estimator, not a general answer: it is used only where
  // its nodes are affordable, so that a fallback above the dimension limit of
  // the quadrature does not run 15^d evaluations
  if (!std::isfinite(probability))
  {
    // The rule needs the Cholesky factor of the correlation matrix, which
    // exists only when the matrix is positive definite, independently of the
    // conditioning threshold, and a box which the restriction to the support
    // where the density is not negligible leaves non empty: on an event which
    // lives beyond that support the restriction discards the whole event, and
    // the zero of the rule is the mass of an empty domain, not the probability
    // of the event
    Point effectiveLower;
    Point effectiveUpper;
    if (NormalNDAffordable(dimension)
        && R_.isPositiveDefinite()
        && NormalNDEffectiveBox(lowerBounds, reducedPoint, mean_, sigma_, lowerBounds, upperBounds, effectiveLower, effectiveUpper))
    {
      // The rule is a last resort, so it must still be an answer: on an
      // ill-conditioned matrix it can return a value above one, as it did for
      // the eps=1e-6 CDF of #3475, where it returned 7.5. A value outside
      // [0, 1] is not a probability and replaces nothing, and the value of the
      // rule is not a bounded approximation of the event either: it is used
      // because it is finite where the estimator is not. Its value is still
      // subject to the bounds every probability satisfies: on the
      // four-dimensional matrix whose smallest eigenvalue is 3.2e-16, it
      // answers 0.0 for the CDF of [1, 1, 1, 1], where a 1e7-sample simulation
      // of the regularized Cholesky factor gives 0.497 and the union bound
      // proves at least 0.365. Such a value is rejected below, and the
      // non-finite estimator value is returned instead of a plausible zero
      const Scalar quadratureProbability = NormalNDQuadrature(effectiveLower, effectiveUpper, R_);
      // The bounds and the location and scale are the raw ones of the
      // distribution: the standard-normal coordinates of this guard describe a
      // different event as soon as the mean or the scale is not the unit one
      const Scalar unionLowerBound = NormalNDUnionLowerBound(Point(dimension, SpecFunc::LowestScalar), reducedPoint, mean_, sigma_);
      if ((quadratureProbability >= 0.0) && (quadratureProbability <= 1.0)
          && (quadratureProbability >= unionLowerBound - 2.0 * SpecFunc::Precision))
      {
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, using the tensor quadrature instead.");
        return quadratureProbability;
      }
      if ((quadratureProbability >= 0.0) && (quadratureProbability <= 1.0))
        LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, and the tensor quadrature returned " << quadratureProbability << ", below the union-bound lower bound " << unionLowerBound << " of the event: the non-finite value is returned as is.");
    }
    LOGWARN(OSS() << "Warning, in Normal::computeCDF(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, and the tensor quadrature is either not affordable, not applicable or not reliable on this event: the non-finite value is returned as is.");
  }
  return probability;
} // computeCDF

Sample Normal::computeCDF(const Sample & sample) const
{
  // The sequential routine leaves the dimension of the sample unchecked, while
  // the parallel one validates it: reject a wrong dimension even when the
  // sample is empty and the sequential routine is selected.
  if (sample.getDimension() != dimension_)
    throw InvalidArgumentException(HERE) << "Error: the given sample has an invalid dimension. Expect a dimension " << dimension_ << ", got " << sample.getDimension();
  // The Ridgway estimator draws from the global random generator, which is not
  // thread-safe: keep the evaluation sequential when it may be reached
  if (dimension_ <= ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension")
      && ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") != "Ridgway")
    return DistributionImplementation::computeCDFParallel(sample);
  return DistributionImplementation::computeCDFSequential(sample);
}

Scalar Normal::computeComplementaryCDF(const Scalar x) const
{
  if (sigma_[0] == 0.0) return (x < mean_[0] ? 1.0 : 0.0);
  return DistFunc::pNormal((x - mean_[0]) / sigma_[0], true);
}

Scalar Normal::computeComplementaryCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point has a dimension (" << point.getDimension()
        << ") incompatible with the distribution (" << dimension << ").";
  // Special case for dimension 1
  if (dimension == 1) return computeComplementaryCDF(point[0]);
  return EllipticalDistribution::computeComplementaryCDF(point);
} // computeComplementaryCDF

/* Compute the entropy of the distribution */
Scalar Normal::computeEntropy() const
{
  // The entropy is equal to (see https://statproofbook.github.io/P/mvn-dent):
  // (dim/2)*(log(2pi))+(1/2)*log(det(Sigma))+(1/2)*dim
  // We reuse the normalization factors to avoid the recomputation of
  // the most costly parts:
  // EllipticalDistribution::normalizationFactor_ == 1/sqrt(det(Sigma))
  // logNormalizationFactor_ == log(1/sqrt(2*Pi)^dim)
  // Degenerate dimensions give infinite entropy
  for (UnsignedInteger i = 0; i < getDimension(); ++i)
    if (sigma_[i] == 0.0) return SpecFunc::LowestScalar;
  return 0.5 * getDimension() - std::log(EllipticalDistribution::normalizationFactor_) - logNormalizationFactor_;
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex Normal::computeCharacteristicFunction(const Scalar x) const
{
  return std::exp(computeLogCharacteristicFunction(x));
}

Complex Normal::computeCharacteristicFunction(const Point & x) const
{
  return std::exp(computeLogCharacteristicFunction(x));
}

Complex Normal::computeLogCharacteristicFunction(const Scalar x) const
{
  if (dimension_ != 1) throw InvalidDimensionException(HERE) << "Normal: cannot use computeCharacteristicFunction with dimension > 1";
  return Complex(-0.5 * sigma_[0] * sigma_[0] * x * x, mean_[0] * x);
}

Complex Normal::computeLogCharacteristicFunction(const Point & x) const
{
  if (x.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << getDimension() << ", here dimension=" << x.getDimension();
  return Complex(-0.5 * x.dot(getCovariance() * x), x.dot(mean_));
}

/* Compute the probability content of an interval.  The multivariate routes
   are the deterministic bivariate and trivariate routines translated from
   Genz's bvnl and tvnl routines:
     A. Genz, "Numerical computation of rectangular bivariate and trivariate
     normal and t probabilities", Statistics and Computing, 14(3), 251-260,
     2004, DOI: 10.1023/b:stco.0000035304.20635.31;
     R. L. Plackett, "A reduction formula for normal multivariate integrals",
     Biometrika, 41(3-4), 351-360, 1954, DOI: 10.1093/biomet/41.3-4.351;
     Z. Drezner, "Computation of the trivariate normal integral", Mathematics
     of Computation, 62(205), 289-294, 1994,
     DOI: 10.1090/s0025-5718-1994-1185242-8;
   the tensor Gauss-Kronrod quadrature:
     A. S. Kronrod, "Nodes and weights of quadrature formulas. Sixteen-place
     tables", Consultants Bureau, New York, 1965;
   the conditioned quadrature using Plackett's reduction and Drezner's
   trivariate leaf; the quasi-Monte Carlo estimator:
     A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
     Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
     DOI: 10.1080/10618600.1992.10477010;
   and the sequential Monte Carlo orthant estimator:
     J. Ridgway, "Computation of Gaussian orthant probabilities in high
     dimension", Statistics and Computing, 26(4), 899-916, 2016,
     DOI: 10.1007/s11222-015-9578-1. */
Scalar Normal::computeProbability(const Interval & interval) const
{
  if (interval.isEmpty()) return 0.0;
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "computeProbability expected an interval of dimension=" << dimension_ << ", got dimension=" << interval.getDimension();

  if (dimension == 1)
    return computeProbabilityGeneral1D(interval);

  // Decompose and normalize the interval
  Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  Point rawLower(interval.getLowerBound());
  Point rawUpper(interval.getUpperBound());
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (!finiteLower[i]) rawLower[i] = SpecFunc::LowestScalar;
    if (!finiteUpper[i]) rawUpper[i] = SpecFunc::MaxScalar;
  }
  Point lower(normalize(rawLower));
  Point upper(normalize(rawUpper));
  /* Special treatment for independent components */
  if (hasIndependentCopula_)
  {
    Scalar value = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        // Degenerate dimension: Dirac at mean_[i]
        if ((finiteLower[i] && rawLower[i] > mean_[i]) || (finiteUpper[i] && rawUpper[i] < mean_[i])) return 0.0;
        // Interval contains mean, this dimension contributes factor 1
        continue;
      }
      Scalar lowerCDF = 0.0;
      if (finiteLower[i]) lowerCDF = DistFunc::pNormal(lower[i]);
      Scalar upperCDF = 1.0;
      if (finiteUpper[i]) upperCDF = DistFunc::pNormal(upper[i]);
      value *= upperCDF - lowerCDF;
    }
    return value;
  }
  /* General case */
  // A zero standard deviation gives a Dirac factor at the mean: marginalize
  // these degenerate coordinates out before the correlated computation, as the
  // specialized routines would return zero for a zero-width interval.
  Indices nonDegenerate(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if ((finiteLower[i] && rawLower[i] > mean_[i]) || (finiteUpper[i] && rawUpper[i] < mean_[i])) return 0.0;
    }
    else nonDegenerate.add(i);
  }
  if (nonDegenerate.getSize() == 0) return 1.0;
  if (nonDegenerate.getSize() < dimension)
    return getMarginal(nonDegenerate).computeProbability(interval.getMarginal(nonDegenerate));
  // Merge the coordinates that are perfectly correlated: this is an identity
  // which reduces the dimension of an exactly singular correlation matrix, on
  // which neither the tensor quadrature nor the estimators are reliable. The
  // reduced interval is evaluated on the standardized marginal, see computeCDF
  Interval reducedInterval;
  Indices keptIndices;
  if (reducePerfectlyCorrelatedCoordinates(interval, keptIndices, reducedInterval))
  {
    const UnsignedInteger reducedDimension = keptIndices.getSize();
    const Normal standardizedMarginal(Point(reducedDimension, 0.0), Point(reducedDimension, 1.0), getMarginalCorrelation(keptIndices));
    return standardizedMarginal.computeProbability(reducedInterval);
  }
  // For the bidimensional case, use specialized high precision routine
  if (dimension == 2) return DistFunc::pNormal2D(lower[0], lower[1], upper[0], upper[1], R_(0, 1));
  // For the tridimensional case, use specialized high precision routine
  if (dimension == 3) return DistFunc::pNormal3D(lower[0], lower[1], lower[2], upper[0], upper[1], upper[2], R_(0, 1), R_(0, 2), R_(1, 2));
  // For moderate dimension, use the tensor quadrature when the correlation
  // matrix is well enough conditioned and the box narrow enough for the rule to
  // resolve the density
  Point lowerBounds(interval.getLowerBound());
  Point upperBounds(interval.getUpperBound());
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (!finiteLower[i]) lowerBounds[i] = SpecFunc::LowestScalar;
    if (!finiteUpper[i]) upperBounds[i] = SpecFunc::MaxScalar;
  }
  if (useQuadrature(lowerBounds, upperBounds))
  {
    // useQuadrature has already checked that the restricted box is not empty
    Point effectiveLower;
    Point effectiveUpper;
    const Point rangeLower(getRange().getLowerBound());
    const Point rangeUpper(getRange().getUpperBound());
    NormalNDEffectiveBox(lowerBounds, upperBounds, mean_, sigma_, rangeLower, rangeUpper, effectiveLower, effectiveUpper);
    const Scalar probability = NormalNDQuadrature(effectiveLower, effectiveUpper, R_);
    // See the same guard in computeCDF, including the [0, 1] check and the
    // marginal bound: at the limit of the width threshold the rule can overshoot
    // one, and it can return a value above the probability of a marginal event,
    // which no intersection can carry
    const Scalar marginalBound = NormalNDMarginalBound(effectiveLower, effectiveUpper);
    if ((probability >= 0.0) && (probability <= 1.0))
    {
      if (probability > marginalBound + 2.0 * SpecFunc::Precision)
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the tensor quadrature returned " << probability << ", above the " << marginalBound << " probability of the smallest marginal event, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      else
      {
        const Scalar truncatedMass = NormalNDTruncatedMass(interval, mean_, sigma_, effectiveLower, effectiveUpper);
        if (truncatedMass <= NormalNDRelativeTolerance() * probability)
          return probability;
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the event carries a probability of " << probability << ", and restricting the domain to the numerical range and to the " << NormalNDSignificantSupport() << " standard deviations where the density is not negligible would discard a mass of " << truncatedMass << ": using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      }
    }
    else
      LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the tensor quadrature returned " << probability << ", outside [0, 1], using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
  }
  // See the same block in computeCDF: the conditioned quadrature answers where
  // the tensor quadrature was rejected for the conditioning of the correlation
  // matrix, with the same acceptance checks
  if (useConditionedQuadrature(lowerBounds, upperBounds))
  {
    Point effectiveLower;
    Point effectiveUpper;
    const Point rangeLower(getRange().getLowerBound());
    const Point rangeUpper(getRange().getUpperBound());
    NormalNDEffectiveBox(lowerBounds, upperBounds, mean_, sigma_, rangeLower, rangeUpper, effectiveLower, effectiveUpper);
    const Scalar probability = NormalNDConditionedQuadrature(effectiveLower, effectiveUpper, R_);
    const Scalar marginalBound = NormalNDMarginalBound(effectiveLower, effectiveUpper);
    if ((probability >= 0.0) && (probability <= 1.0))
    {
      if (probability > marginalBound + 2.0 * SpecFunc::Precision)
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the conditioned quadrature returned " << probability << ", above the " << marginalBound << " probability of the smallest marginal event, using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      else
      {
        const Scalar truncatedMass = NormalNDTruncatedMass(interval, mean_, sigma_, effectiveLower, effectiveUpper);
        if (truncatedMass <= NormalNDRelativeTolerance() * probability)
        {
          LOGINFO(OSS() << "In Normal::computeProbability(), using the conditioned quadrature on a correlation matrix whose smallest eigenvalue is " << R_.computeEigenValues()[0]);
          return probability;
        }
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the conditioned quadrature returned " << probability << ", and restricting the domain to the numerical range and to the " << NormalNDSignificantSupport() << " standard deviations where the density is not negligible would discard a mass of " << truncatedMass << ": using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
      }
    }
    else
      LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the conditioned quadrature returned " << probability << ", which is not a probability in [0, 1], using the " << ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm") << " algorithm instead.");
  }
  // For very large dimension or an ill-conditioned correlation matrix, use a
  // quasi-Monte Carlo algorithm (Genz) or a sequential Monte Carlo algorithm (Ridgway)
  if (dimension > ResourceMap::GetAsUnsignedInteger("Normal-SmallDimension"))
    LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the dimension is large.");
  const String algorithm(ResourceMap::GetAsString("Normal-RectangularProbabilityAlgorithm"));
  Scalar probability = 0.0;
  if (algorithm == "Genz")
  {
    LOGWARN(OSS() << "We will use a quasi-Monte Carlo method (Genz algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Genz-DefaultSampleSize") << " Sobol' realizations.");
    probability = DistFunc::pNormalND(lowerBounds, upperBounds, mean_, cholesky_);
  }
  else if (algorithm == "Ridgway")
  {
    LOGWARN(OSS() << "We will use a sequential Monte Carlo method (Ridgway algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Ridgway-DefaultParticleNumber") << " particles.");
    probability = DistFunc::pNormalOrthantND(lowerBounds, upperBounds, mean_, cholesky_);
  }
  else throw InvalidArgumentException(HERE) << "Error: unknown rectangular probability algorithm=" << algorithm << ", expected Genz or Ridgway";
  // See the same guard in computeCDF: the estimator must never return a
  // non-finite probability, the deterministic rule answers instead where its
  // nodes are affordable
  if (!std::isfinite(probability))
  {
    // The rule needs the Cholesky factor of the correlation matrix, which
    // exists only when the matrix is positive definite, independently of the
    // conditioning threshold, and a box which the restriction to the support
    // where the density is not negligible leaves non empty: see computeCDF
    Point effectiveLower;
    Point effectiveUpper;
    const Point rangeLower(getRange().getLowerBound());
    const Point rangeUpper(getRange().getUpperBound());
    if (NormalNDAffordable(dimension)
        && R_.isPositiveDefinite()
        && NormalNDEffectiveBox(lowerBounds, upperBounds, mean_, sigma_, rangeLower, rangeUpper, effectiveLower, effectiveUpper))
    {
      // See the same guard in computeCDF, including the [0, 1] check and the
      // union-bound lower bound: the rule returned 7.4 for the eps=1e-6 matrix
      // of #3475, which is not a probability and must not replace the
      // non-finite estimator value, and it can return zero on an event which a
      // dependence-free bound proves carries mass
      const Scalar quadratureProbability = NormalNDQuadrature(effectiveLower, effectiveUpper, R_);
      const Scalar unionLowerBound = NormalNDUnionLowerBound(lowerBounds, upperBounds, mean_, sigma_);
      if ((quadratureProbability >= 0.0) && (quadratureProbability <= 1.0)
          && (quadratureProbability >= unionLowerBound - 2.0 * SpecFunc::Precision))
      {
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, using the tensor quadrature instead.");
        return quadratureProbability;
      }
      if ((quadratureProbability >= 0.0) && (quadratureProbability <= 1.0))
        LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, and the tensor quadrature returned " << quadratureProbability << ", below the union-bound lower bound " << unionLowerBound << " of the event: the non-finite value is returned as is.");
    }
    LOGWARN(OSS() << "Warning, in Normal::computeProbability(), the " << algorithm << " algorithm returned a non-finite value on a nearly singular correlation matrix, and the tensor quadrature is either not affordable, not applicable or not reliable on this event: the non-finite value is returned as is.");
  }
  return probability;
}

/* Get the CDF gradient of the distribution */
Point Normal::computeCDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  Point gradientCDF(2 * dimension);
  if (dimension == 1)
  {
    Scalar pdf = computePDF(point);
    gradientCDF[0] = -pdf;
    gradientCDF[1] = (sigma_[0] > 0.0) ? (-pdf * (point[0] - mean_[0]) / sigma_[0]) : 0.0;
    return gradientCDF;
  }
  else
    gradientCDF = EllipticalDistribution::computeCDFGradient(point);
  return gradientCDF;
}

/* Compute the scalar quantile of the 1D normal distribution */
Scalar Normal::computeScalarQuantile(const Scalar prob,
                                     const Bool tail) const
{
  if (dimension_ != 1) throw InvalidDimensionException(HERE) << "Error: the method computeScalarQuantile is only defined for 1D distributions";
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  if (sigma_[0] == 0.0) return mean_[0];
  return mean_[0] + sigma_[0] * DistFunc::qNormal(prob, tail);
} // computeScalarQuantile

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1)
   For Normal distribution, the conditional distribution is also Normal, with mean and covariance
   such as:
   mean_cond = mean(x) + cov(x, y).cov(y, y)^(-1)(y - mean(y))
   cov_cond = cov(x, x) - cov(x, y).cov(y, y)^(-1)cov(x, y)
   This expression simplifies if we use the inverse of the Cholesky factor of the covariance matrix.
   See [Lebrun, Dutfoy, "Rosenblatt and Nataf transformation"]
*/
Scalar Normal::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return 0.0;
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || (hasIndependentCopula()))
  {
    const Scalar z = (xj - mean_[conditioningDimension]) / sigma_[conditioningDimension];
    // Interest is to compute \sqrt{\frac{1}{2 \pi}} exp(-z*z/2)
    return DistFunc::dNormal(z) / sigma_[conditioningDimension];
  }
  // General case: use Cholesky factor L, solve L_YY * z = y - mean_y
  Point z(xcond);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (z[i] != mean_[i]) return 0.0;
      z[i] = 0.0;
      continue;
    }
    z[i] -= mean_[i];
    for (UnsignedInteger j = 0; j < i; ++j)
      z[i] -= cholesky_(i, j) * z[j];
    z[i] /= cholesky_(i, i);
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  const Scalar scaledX = (xj - meanRos) / sigmaRos;
  return DistFunc::dNormal(scaledX) / sigmaRos;
}

Point Normal::computeSequentialConditionalPDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional PDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  Point result(dimension_);
  if (hasIndependentCopula())
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        result[i] = 0.0;
        continue;
      }
      const Scalar u = (x[i] - mean_[i]) / sigma_[i];
      result[i] = DistFunc::dNormal(u) / sigma_[i];
    }
  else
  {
    Point u(x - mean_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      for (UnsignedInteger j = 0; j < i; ++j)
        u[i] -= cholesky_(i, j) * u[j];
      if (sigma_[i] > 0.0) u[i] /= cholesky_(i, i);
      else u[i] = 0.0;
    }
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        result[i] = 0.0;
        continue;
      }
      result[i] = DistFunc::dNormal(u[i]) / cholesky_(i, i);
    }
  }
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Normal::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return (xj >= mean_[conditioningDimension] ? 1.0 : 0.0);
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || (hasIndependentCopula()))
    return DistFunc::pNormal((xj - mean_[conditioningDimension]) / sigma_[conditioningDimension]);
  // General case: use Cholesky factor L, solve L_YY * z = y - mean_y
  Point z(xcond);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (z[i] != mean_[i]) return (xj >= mean_[conditioningDimension] ? 1.0 : 0.0);
      z[i] = 0.0;
      continue;
    }
    z[i] -= mean_[i];
    for (UnsignedInteger j = 0; j < i; ++j)
      z[i] -= cholesky_(i, j) * z[j];
    z[i] /= cholesky_(i, i);
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  return DistFunc::pNormal((xj - meanRos) / sigmaRos);
}

Point Normal::computeSequentialConditionalCDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional CDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  if (hasIndependentCopula())
  {
    Point result(dimension_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      if (sigma_[i] == 0.0) result[i] = (x[i] >= mean_[i] ? 1.0 : 0.0);
      else result[i] = DistFunc::pNormal((x[i] - mean_[i]) / sigma_[i]);
    }
    return result;
  }
  Point u(x - mean_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    for (UnsignedInteger j = 0; j < i; ++j)
      u[i] -= cholesky_(i, j) * u[j];
    if (sigma_[i] > 0.0) u[i] /= cholesky_(i, i);
    else u[i] = 0.0;
  }
  Point result(DistFunc::pNormal(u));
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    if (sigma_[i] == 0.0) result[i] = (x[i] >= mean_[i] ? 1.0 : 0.0);
  return result;
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
Scalar Normal::computeConditionalQuantile(const Scalar p, const Point & xcond) const

{

  const UnsignedInteger conditioningDimension = xcond.getDimension();

  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level outside of [0, 1]";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return mean_[conditioningDimension];
  // Special case when no conditioning or independent copula
  if ((conditioningDimension == 0) || hasIndependentCopula()) return mean_[conditioningDimension] + sigma_[conditioningDimension] * DistFunc::qNormal(p);
  // General case: use Cholesky factor L, solve L_YY * z = y - mean_y
  Point z(xcond);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (z[i] != mean_[i]) return mean_[conditioningDimension];
      z[i] = 0.0;
      continue;
    }
    z[i] -= mean_[i];
    for (UnsignedInteger j = 0; j < i; ++j)
      z[i] -= cholesky_(i, j) * z[j];
    z[i] /= cholesky_(i, i);
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  return meanRos + sigmaRos * DistFunc::qNormal(p);
}

Point Normal::computeSequentialConditionalQuantile(const Point & q) const
{
  if (q.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional quantile with an argument of dimension=" << q.getDimension() << " different from distribution dimension=" << dimension_;
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    if (!((q[i] >= 0.0) && (q[i] <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[" << i << "]=" << q[i] << " outside of [0, 1]";
  if (hasIndependentCopula())
  {
    Point result(dimension_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
    {
      if (sigma_[i] == 0.0) result[i] = mean_[i];
      else result[i] = mean_[i] + sigma_[i] * DistFunc::qNormal(q[i]);
    }
    return result;
  }
  return mean_ + getCholesky() * DistFunc::qNormal(q);
}

/* Get the i-th marginal distribution */
Distribution Normal::getMarginal(const UnsignedInteger i) const
{
  const UnsignedInteger dimension = getDimension();
  if (i >= dimension) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  // Special case for dimension 1
  if (dimension == 1) return clone();
  // General case
  CorrelationMatrix R(1);
  Point sigma(1, sigma_[i]);
  Point mean(1, mean_[i]);
  Normal::Implementation marginal(new Normal(mean, sigma, R));
  marginal->setDescription(Description(1, getDescription()[i]));
  return marginal;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution Normal::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  // Special case for dimension 1
  if (dimension == 1) return clone();
  // General case
  const UnsignedInteger outputDimension = indices.getSize();
  CorrelationMatrix R(outputDimension);
  Point sigma(outputDimension);
  Point mean(outputDimension);
  // Extract the correlation matrix, the marginal standard deviations and means
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
  {
    const UnsignedInteger index_i = indices[i];
    sigma[i] = sigma_[index_i];
    mean[i] = mean_[index_i];
    for (UnsignedInteger j = 0; j <= i; ++j)
    {
      R(i, j) = R_(index_i, indices[j]);
    }
  }
  Normal::Implementation marginal(new Normal(mean, sigma, R));
  marginal->setDescription(getDescription().select(indices));
  return marginal;
} // getMarginal(Indices)

/* Get the skewness of the distribution */
Point Normal::getSkewness() const
{
  return Point(getDimension(), 0.0);
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution Normal::getStandardRepresentative() const
{
  Normal standard(getDimension());
  standard.setDescription(getDescription());
  return standard;
}

/* Get the roughness, i.e. the L2-norm of the PDF */
Scalar Normal::getRoughness() const
{
  // 0.2820947917738781434740398 = 1 / (2 * sqrt(Pi))
  if (dimension_ == 1)
  {
    if (sigma_[0] == 0.0) return SpecFunc::MaxScalar;
    return 0.2820947917738781434740398 / sigma_[0];
  }

  // Check for degenerate dimensions
  for (UnsignedInteger d = 0; d < dimension_; ++d)
    if (sigma_[d] == 0.0) return SpecFunc::MaxScalar;

  Scalar roughness = 1.0;
  if (hasIndependentCopula())
  {
    for (UnsignedInteger d = 0; d < dimension_; ++d)
      roughness *= 0.2820947917738781434740398 / sigma_[d];
    return roughness;
  }
  else
  {
    for (UnsignedInteger d = 0; d < dimension_; ++d)
      roughness *= 0.2820947917738781434740398 / cholesky_(d, d);
  }
  return roughness;
}

/* Get the kurtosis of the distribution */
Point Normal::getKurtosis() const
{
  return Point(getDimension(), 3.0);
}

/* Get the copula of the distribution */
Distribution Normal::getCopula() const
{
  return new NormalCopula(R_);
}

/* Compute the radial distribution CDF */
Scalar Normal::computeRadialDistributionCDF(const Scalar radius,
    const Bool tail) const
{
  return tail ? ChiSquare(getDimension()).computeComplementaryCDF(radius * radius) : ChiSquare(getDimension()).computeCDF(radius * radius);
}

/* Correlation matrix accessor */
void Normal::setR(const CorrelationMatrix & R)
{
  // Perform checks at the upper level
  // This call set also the range
  EllipticalDistribution::setR(R);
  // Then check for independence
  checkIndependentCopula();
}

/* Parameters accessors */
void Normal::setParametersCollection(const PointCollection & parametersCollection)
{
  EllipticalDistribution::setParametersCollection(parametersCollection);
  // The upper class updates the shape but not the Normal-specific state,
  // which depends on the dimension and the correlation structure
  logNormalizationFactor_ = (-1.0 * getDimension()) * SpecFunc::LOGSQRT2PI;
  checkIndependentCopula();
}

/* Parameters accessor */
void Normal::setParameter(const Point & parameter)
{
  EllipticalDistribution::setParameter(parameter);
  // The upper class updates the shape but not the Normal-specific state
  logNormalizationFactor_ = (-1.0 * getDimension()) * SpecFunc::LOGSQRT2PI;
  checkIndependentCopula();
}

/* Compute the numerical range of the distribution given the parameters values */
void Normal::computeRange()
{
  const UnsignedInteger dimension = getDimension();
  const Scalar qNorm = DistFunc::qNormal(cdfEpsilon_);
  // qNorm is negative as cdfEpsilon_ < 0
  setRange(Interval(mean_ + qNorm * sigma_, mean_ - qNorm * sigma_, Interval::BoolCollection(dimension, false), Interval::BoolCollection(dimension, false)));
}

/* Tell if the distribution has independent copula */
Bool Normal::hasIndependentCopula() const
{
  return hasIndependentCopula_;
}

/* Check if the distribution has independent copula */
void Normal::checkIndependentCopula()
{
  hasIndependentCopula_ = true;
  const UnsignedInteger dimension = getDimension();
  if (dimension == 1) return;
  for (UnsignedInteger i = 0; i < dimension; i++)
  {
    for (UnsignedInteger j = 0; j < i; j++)
    {
      if (R_(i, j) != 0.0)
      {
        hasIndependentCopula_ = false;
        return;
      }
    }
  }
} // checkIndependentCopula

/* Method save() stores the object through the StorageManager */
void Normal::save(Advocate & adv) const
{
  EllipticalDistribution::save(adv);
  adv.saveAttribute( "logNormalizationFactor", logNormalizationFactor_ );
  // Kept for forward compatibility: load() recomputes this derived flag.
  adv.saveAttribute( "hasIndependentCopula_", hasIndependentCopula_ );
}

/* Method load() reloads the object from the StorageManager */
void Normal::load(Advocate & adv)
{
  EllipticalDistribution::load(adv);
  adv.loadAttribute( "logNormalizationFactor", logNormalizationFactor_ );
  // Recompute the independence status from the correlation matrix: archives
  // written by previous versions may store a stale value when setParameter()
  // changed the shape of an existing distribution.
  checkIndependentCopula();
  computeRange();
}

END_NAMESPACE_OPENTURNS
