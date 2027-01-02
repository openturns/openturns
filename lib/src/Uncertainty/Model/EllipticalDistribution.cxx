//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for elliptical distributions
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
#include "openturns/EllipticalDistribution.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/NormalCopula.hxx"
#include "openturns/NatafEllipticalDistributionEvaluation.hxx"
#include "openturns/NatafEllipticalDistributionGradient.hxx"
#include "openturns/NatafEllipticalDistributionHessian.hxx"
#include "openturns/InverseNatafEllipticalDistributionEvaluation.hxx"
#include "openturns/InverseNatafEllipticalDistributionGradient.hxx"
#include "openturns/InverseNatafEllipticalDistributionHessian.hxx"
#include "openturns/Description.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/TriangularMatrix.hxx"
#include "openturns/IdentityMatrix.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Brent.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(EllipticalDistribution)

static const Factory<EllipticalDistribution> Factory_EllipticalDistribution;

/* Default constructor */
EllipticalDistribution::EllipticalDistribution()
  : DistributionImplementation()
  , sigma_(1, 1.0)
  , R_(1)
{
  // Initialize the cached Cholesky factor (and normalization) so that
  // getCholesky() is consistent with getInverseCholesky() even before any
  // setter is called
  update();
}

/* Parameter constructor */
EllipticalDistribution::EllipticalDistribution(const Point & mu,
    const Point & sigma,
    const CorrelationMatrix & R,
    const Scalar covarianceScalingFactor)
  : DistributionImplementation()
  , sigma_(sigma)
  , R_(R)
  , covarianceScalingFactor_(covarianceScalingFactor)
{
  const UnsignedInteger dimension = R.getDimension();
  // We check if the inputs have the same dimension. If not, we throw an exception
  if ( (dimension != mu.getDimension()) ||
       (dimension != sigma.getDimension()) )
    throw InvalidArgumentException(HERE)
        << "Arguments have incompatible dimensions: R dimension=" << dimension
        << " sigma dimension=" << sigma.getDimension()
        << " mu dimension=" << mu.getDimension();
  // We check that the mean does not contain NaN
  if (SpecFunc::HasNaN(mu)) throw InvalidArgumentException(HERE) << "The mean vector must not contain NaN";
  // We check that the marginal standard deviations are >= 0
  for(UnsignedInteger i = 0; i < dimension; ++i)
    if (!(sigma[i] >= 0.0)) throw InvalidArgumentException(HERE) << "The marginal standard deviations must be >= 0 sigma=" << sigma[i];
  // Then we set the dimension of the Elliptical distribution
  setDimension(dimension);
  // The mean attribute is stored at an upper level
  mean_ = mu;
  // Compute the auxiliary attributes. It also set isAlreadyComputedMean to true
  update();
}


Bool EllipticalDistribution::equals(const DistributionImplementation & other) const
{
  // Check by properties
  // Do they have the same dimension?
  if (dimension_ != other.getDimension()) return false;
  // Can I cast other into an elliptical distribution?
  const EllipticalDistribution * p_other = dynamic_cast<const EllipticalDistribution*>(&other);
  if (p_other) return (mean_ == p_other->mean_) && (sigma_ == p_other->sigma_) && (R_ == p_other->R_);
  // Here, if dimension == 1 no more test can be done
  if (dimension_ == 1) return false;
  // Otherwise, check equality using properties
  // Are they both elliptical?
  if (!other.isElliptical()) return false;
  // The copula...
  if ( !( (hasIndependentCopula() && other.hasIndependentCopula()) || (getCopula() == other.getCopula()) ) ) return false;
  // Then the marginals
  for (UnsignedInteger i = 0; i < dimension_; ++ i)
    if (!(getMarginal(i).operator == (other.getMarginal(i)))) return false;
  return true;
}

/* Centers and reduces a value u = Diag(sigma_)^(-1) * (x - mean_) */
Point EllipticalDistribution::normalize(const Point & x) const
{
  Point u(x - mean_);
  for (UnsignedInteger i = 0; i < getDimension(); ++i)
    if (sigma_[i] > 0.0) u[i] /= sigma_[i];
    else u[i] = 0.0;
  return u;
}

/* Decenters and scales a value x = mean_ + Diag(sigma_) * u */
Point EllipticalDistribution::denormalize(const Point & u) const
{
  Point x(mean_);
  for (UnsignedInteger i = 0; i < getDimension(); ++i) x[i] += sigma_[i] * u[i];
  return x;
}

/* Correlation matrix of the given coordinates, in the given order */
CorrelationMatrix EllipticalDistribution::getMarginalCorrelation(const Indices & indices) const
{
  const UnsignedInteger size = indices.getSize();
  CorrelationMatrix correlation(size);
  for (UnsignedInteger i = 0; i < size; ++i)
    for (UnsignedInteger j = 0; j < i; ++j)
      correlation(i, j) = R_(indices[i], indices[j]);
  return correlation;
}

/* Whether a finite bound which overflowed to an infinity while being
   standardized empties the event: a finite upper bound at -infinity or a finite
   lower bound at +infinity is an empty constraint, whereas a finite lower bound
   at -infinity or a finite upper bound at +infinity is a vacuous one. The
   distinction matters because the Interval constructor turns an infinite bound
   into an unbounded side, which would erase the emptiness: the constraint has to
   be recognized here, before the interval is built */
static Bool isOverflowedConstraintEmpty(const Scalar lower,
                                        const Bool hasFiniteLower,
                                        const Scalar upper,
                                        const Bool hasFiniteUpper)
{
  return (hasFiniteLower && std::isinf(lower) && (lower > 0.0))
         || (hasFiniteUpper && std::isinf(upper) && (upper < 0.0));
}

/* Rewrite the box of an event on the coordinates that are not perfectly
   correlated.  This exact algebraic reduction is specific to this
   implementation and has no published algorithmic source; the probability
   algorithms applied afterwards are cited in the computeCDF and
   computeProbability methods of the derived Normal and Student classes. */
Bool EllipticalDistribution::reducePerfectlyCorrelatedCoordinates(const Interval & interval,
    Indices & keptIndices,
    Interval & standardizedInterval) const
{
  const UnsignedInteger dimension = getDimension();
  if (dimension < 2) return false;
  if (interval.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", here dimension=" << interval.getDimension();
  // A zero-variance coordinate is a Dirac factor: it has no correlation with
  // the other coordinates and the reduction, which divides by the scale, cannot
  // represent it. Both callers check the constraint it carries and marginalize
  // the satisfied ones out before calling this helper, so leave the event
  // untouched as soon as one is present
  for (UnsignedInteger k = 0; k < dimension; ++k)
    if (sigma_[k] <= 0.0) return false;
  // Group the coordinates: the first member of a group is its representative
  // and a member is related to the representative by a correlation of +1 or -1
  Collection<Indices> groups;
  for (UnsignedInteger k = 0; k < dimension; ++k)
  {
    Bool attached = false;
    for (UnsignedInteger g = 0; g < groups.getSize() && !attached; ++g)
    {
      const UnsignedInteger representative = groups[g][0];
      // The candidate is consistent with the group if its correlation with
      // every member is the same sign times the correlation of the member
      // with the representative. The equality must be exact: a correlation of
      // 1 - epsilon describes two distinct coordinates, not two copies of the
      // same one.
      for (UnsignedInteger side = 0; side < 2 && !attached; ++side)
      {
        const Scalar sign = (side == 0 ? 1.0 : -1.0);
        Bool consistent = true;
        for (UnsignedInteger m = 0; m < groups[g].getSize() && consistent; ++m)
          consistent = (R_(k, groups[g][m]) == sign * R_(groups[g][m], representative));
        if (consistent)
        {
          groups[g].add(k);
          attached = true;
        }
      }
    }
    if (!attached)
    {
      Indices group(1, k);
      groups.add(group);
    }
  }
  // Nothing to do if every coordinate is alone in its group
  Bool hasReduction = false;
  for (UnsignedInteger g = 0; g < groups.getSize() && !hasReduction; ++g)
    hasReduction = groups[g].getSize() > 1;
  if (!hasReduction) return false;
  // Merge the bounds of the members of each group on its representative
  const UnsignedInteger reducedDimension = groups.getSize();
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  const Point lowerBound(interval.getLowerBound());
  const Point upperBound(interval.getUpperBound());
  keptIndices = Indices(reducedDimension);
  // Write the representatives before the bound loop: an overflowing bound
  // returns an empty event, and the caller still reads the complete list of the
  // coordinates on which the reduced interval is expressed
  for (UnsignedInteger g = 0; g < reducedDimension; ++g)
    keptIndices[g] = groups[g][0];
  Point reducedLower(reducedDimension);
  Point reducedUpper(reducedDimension);
  Interval::BoolCollection reducedFiniteLower(reducedDimension);
  Interval::BoolCollection reducedFiniteUpper(reducedDimension);
  for (UnsignedInteger g = 0; g < reducedDimension; ++g)
  {
    const Indices & group(groups[g]);
    const UnsignedInteger representative = group[0];
    if (group.getSize() == 1)
    {
      reducedLower[g] = finiteLower[representative] ? (lowerBound[representative] - mean_[representative]) / sigma_[representative] : -SpecFunc::MaxScalar;
      reducedUpper[g] = finiteUpper[representative] ? (upperBound[representative] - mean_[representative]) / sigma_[representative] : SpecFunc::MaxScalar;
      reducedFiniteLower[g] = finiteLower[representative];
      reducedFiniteUpper[g] = finiteUpper[representative];
      if (isOverflowedConstraintEmpty(reducedLower[g], reducedFiniteLower[g],
                                      reducedUpper[g], reducedFiniteUpper[g]))
      {
        standardizedInterval = Interval(Point(reducedDimension, SpecFunc::MaxScalar),
                                        Point(reducedDimension, -SpecFunc::MaxScalar));
        return true;
      }
      continue;
    }
    // Every member m writes Z_m = sign * Z_representative, so its constraint
    // lower_m <= Z_m <= upper_m becomes a constraint on Z_representative
    Scalar lower = -SpecFunc::MaxScalar;
    Scalar upper = SpecFunc::MaxScalar;
    Bool hasFiniteLower = false;
    Bool hasFiniteUpper = false;
    for (UnsignedInteger m = 0; m < group.getSize(); ++m)
    {
      const UnsignedInteger index = group[m];
      const Scalar sign = R_(index, representative);
      const Scalar memberLower = finiteLower[index] ? (lowerBound[index] - mean_[index]) / sigma_[index] : -SpecFunc::MaxScalar;
      const Scalar memberUpper = finiteUpper[index] ? (upperBound[index] - mean_[index]) / sigma_[index] : SpecFunc::MaxScalar;
      const Scalar standardizedLower = (sign > 0.0 ? memberLower : -memberUpper);
      const Scalar standardizedUpper = (sign > 0.0 ? memberUpper : -memberLower);
      const Bool memberFiniteLower = (sign > 0.0 ? finiteLower[index] : finiteUpper[index]);
      const Bool memberFiniteUpper = (sign > 0.0 ? finiteUpper[index] : finiteLower[index]);
      if (memberFiniteLower && (!hasFiniteLower || standardizedLower > lower))
      {
        lower = standardizedLower;
        hasFiniteLower = true;
      }
      if (memberFiniteUpper && (!hasFiniteUpper || standardizedUpper < upper))
      {
        upper = standardizedUpper;
        hasFiniteUpper = true;
      }
    }
    reducedFiniteLower[g] = hasFiniteLower;
    reducedFiniteUpper[g] = hasFiniteUpper;
    reducedLower[g] = hasFiniteLower ? lower : -SpecFunc::MaxScalar;
    reducedUpper[g] = hasFiniteUpper ? upper : SpecFunc::MaxScalar;
    // A finite bound which overflows to the wrong infinity empties the event:
    // the interval built below would turn it into an unbounded side and return
    // the probability of the remaining coordinates instead of zero
    if (isOverflowedConstraintEmpty(reducedLower[g], reducedFiniteLower[g],
                                    reducedUpper[g], reducedFiniteUpper[g]))
    {
      standardizedInterval = Interval(Point(reducedDimension, SpecFunc::MaxScalar),
                                      Point(reducedDimension, -SpecFunc::MaxScalar));
      return true;
    }
  }
  standardizedInterval = Interval(reducedLower, reducedUpper, reducedFiniteLower, reducedFiniteUpper);
  return true;
}

/* String converter */
String EllipticalDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << EllipticalDistribution::GetClassName()
      << "parameters collection=" << getParametersCollection();
  return oss;
}

/* Tell if the distribution is elliptical */
Bool EllipticalDistribution::isElliptical() const
{
  return true;
}

/* Tell if the distribution has elliptical copula */
Bool EllipticalDistribution::hasEllipticalCopula() const
{
  return true;
}


/* Compute the density generator of the elliptical distribution, i.e.
 *  the function phi such that the density of the distribution can
 *  be written as p(x) = phi((x-mean_).C^{-1} * (x-mean_))                      */
Scalar EllipticalDistribution::computeDensityGenerator(const Scalar ) const
{
  throw NotYetImplementedException(HERE) << "In EllipticalDistribution::computeDensityGenerator(const Scalar betaSquare) const";
}

Scalar EllipticalDistribution::computeLogDensityGenerator(const Scalar betaSquare) const
{
  const Scalar densityGenerator = computeDensityGenerator(betaSquare);
  if (densityGenerator == 0.0) return SpecFunc::LowestScalar;
  return std::log(densityGenerator);
}

/* Compute the derivative of the density generator */
Scalar EllipticalDistribution::computeDensityGeneratorDerivative(const Scalar betaSquare) const
{
  // Use centered finite difference
  const Scalar epsilon = std::cbrt(ResourceMap::GetAsScalar("Distribution-DefaultPDFEpsilon"));
  return (computeDensityGenerator(betaSquare + epsilon) - computeDensityGenerator(betaSquare - epsilon)) / (2.0 * epsilon);
}

/* Compute the seconde derivative of the density generator */
Scalar EllipticalDistribution::computeDensityGeneratorSecondDerivative(const Scalar betaSquare) const
{
  // Use centered finite difference
  const Scalar epsilon = std::pow(ResourceMap::GetAsScalar("Distribution-DefaultPDFEpsilon"), 0.25);
  return (computeDensityGenerator(betaSquare + epsilon) - 2.0 * computeDensityGenerator(betaSquare) + computeDensityGenerator(betaSquare - epsilon)) / (epsilon * epsilon);
}

/* Get the DDF of the distribution */
Point EllipticalDistribution::computeDDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  // Check support for degenerate dimensions
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (point[i] != mean_[i]) return Point(dimension, 0.0);
      // Any degenerate dimension makes the DDF singular w.r.t. full Lebesgue measure
      if (dimension > 1) return Point(dimension, 0.0);
    }
  }

  // General case: solve forward L*z = (point - mean_), then back substitute L^T * w = z
  const Point iLx(cholesky_.solveLinearSystem(point - mean_));
  const Scalar betaSquare = iLx.normSquare();
  const Scalar factor = 2.0 * normalizationFactor_ * computeDensityGeneratorDerivative(betaSquare);
  return factor * cholesky_.transpose().solveLinearSystem(iLx);
}

/* Get the PDF of the distribution */
Scalar EllipticalDistribution::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  // Check support for degenerate dimensions
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (point[i] != mean_[i]) return 0.0;
      // Any degenerate dimension makes the PDF singular w.r.t. full Lebesgue measure
      if (dimension > 1) return 0.0;
    }
  }

  switch(dimension)
  {
    case 1:
    {
      if (sigma_[0] == 0.0) return 0.0;
      const Scalar iLx = (point[0] - mean_[0]) / sigma_[0];
      return normalizationFactor_ * computeDensityGenerator(iLx * iLx);
    }
    break;
    case 2:
    {
      const Scalar deltaX = point[0] - mean_[0];
      const Scalar deltaY = point[1] - mean_[1];
      const Scalar z0 = deltaX / cholesky_(0, 0);
      const Scalar z1 = (deltaY - cholesky_(1, 0) * z0) / cholesky_(1, 1);
      const Scalar betaSquare = z0 * z0 + z1 * z1;
      return normalizationFactor_ * computeDensityGenerator(betaSquare);
    }
    break;
    case 3:
    {
      const Scalar deltaX = point[0] - mean_[0];
      const Scalar deltaY = point[1] - mean_[1];
      const Scalar deltaZ = point[2] - mean_[2];
      const Scalar z0 = deltaX / cholesky_(0, 0);
      const Scalar z1 = (deltaY - cholesky_(1, 0) * z0) / cholesky_(1, 1);
      const Scalar z2 = (deltaZ - cholesky_(2, 0) * z0 - cholesky_(2, 1) * z1) / cholesky_(2, 2);
      const Scalar betaSquare = z0 * z0 + z1 * z1 + z2 * z2;
      return normalizationFactor_ * computeDensityGenerator(betaSquare);
    }
    break;
    default:
    {
      const Point iLx(cholesky_.solveLinearSystem(point - mean_));
      const Scalar betaSquare = iLx.normSquare();
      return normalizationFactor_ * computeDensityGenerator(betaSquare);
    }
  }
}

/* Get the log-PDF of the distribution */
Scalar EllipticalDistribution::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  // Check support for degenerate dimensions
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (point[i] != mean_[i]) return SpecFunc::LowestScalar;
      // Any degenerate dimension makes the PDF singular w.r.t. full Lebesgue measure
      if (dimension > 1) return SpecFunc::LowestScalar;
    }
  }

  switch(dimension)
  {
    case 1:
    {
      if (sigma_[0] == 0.0) return SpecFunc::LowestScalar;
      const Scalar iLx = (point[0] - mean_[0]) / sigma_[0];
      const Scalar betaSquare = iLx * iLx;
      const Scalar logDensityGenerator = computeLogDensityGenerator(betaSquare);
      if (!std::isfinite(logDensityGenerator)) return SpecFunc::LowestScalar;
      return std::log(normalizationFactor_) + logDensityGenerator;
    }
    break;
    case 2:
    {
      const Scalar deltaX = point[0] - mean_[0];
      const Scalar deltaY = point[1] - mean_[1];
      const Scalar z0 = deltaX / cholesky_(0, 0);
      const Scalar z1 = (deltaY - cholesky_(1, 0) * z0) / cholesky_(1, 1);
      const Scalar betaSquare = z0 * z0 + z1 * z1;
      const Scalar logDensityGenerator = computeLogDensityGenerator(betaSquare);
      if (!std::isfinite(logDensityGenerator)) return SpecFunc::LowestScalar;
      return std::log(normalizationFactor_) + logDensityGenerator;
    }
    break;
    case 3:
    {
      const Scalar deltaX = point[0] - mean_[0];
      const Scalar deltaY = point[1] - mean_[1];
      const Scalar deltaZ = point[2] - mean_[2];
      const Scalar z0 = deltaX / cholesky_(0, 0);
      const Scalar z1 = (deltaY - cholesky_(1, 0) * z0) / cholesky_(1, 1);
      const Scalar z2 = (deltaZ - cholesky_(2, 0) * z0 - cholesky_(2, 1) * z1) / cholesky_(2, 2);
      const Scalar betaSquare = z0 * z0 + z1 * z1 + z2 * z2;
      const Scalar logDensityGenerator = computeLogDensityGenerator(betaSquare);
      if (!std::isfinite(logDensityGenerator)) return SpecFunc::LowestScalar;
      return std::log(normalizationFactor_) + logDensityGenerator;
    }
    break;
    default:
    {
      const Point iLx(cholesky_.solveLinearSystem(point - mean_));
      const Scalar betaSquare = iLx.normSquare();
      const Scalar logDensityGenerator = computeLogDensityGenerator(betaSquare);
      if (!std::isfinite(logDensityGenerator)) return SpecFunc::LowestScalar;
      return std::log(normalizationFactor_) + logDensityGenerator;
    }
  }
}

/* Get the PDF gradient of the distribution */
Point EllipticalDistribution::computePDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  const Point u(normalize(point));
  Point iRu(u);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
    iRu[i] *= std::max(SpecFunc::Precision, sigma_[i]);
  iRu = cholesky_.transpose().solveLinearSystem(cholesky_.solveLinearSystem(iRu));
  for (UnsignedInteger i = 0; i < dimension; ++ i)
    iRu[i] *= std::max(SpecFunc::Precision, sigma_[i]);
  const Scalar betaSquare = u.dot(iRu);
  const Scalar phi = computeDensityGenerator(betaSquare);
  const Scalar phiDerivative = computeDensityGeneratorDerivative(betaSquare);
  Point pdfGradient(2 * dimension + (dimension > 1 ? ((dimension - 1) * dimension) / 2 : 0));
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] > 0.0)
    {
      const Scalar iSigma = 1.0 / sigma_[i];
      // dPDF / dmu_i
      pdfGradient[2 * i] = -2.0 * normalizationFactor_ * phiDerivative * iRu[i] * iSigma;
      // dPDF / dsigma_i
      pdfGradient[2 * i + 1] = pdfGradient[2 * i] * u[i] - normalizationFactor_ * phi * iSigma;
    }
    else
    {
      pdfGradient[2 * i] = 0.0;
      pdfGradient[2 * i + 1] = 0.0;
    }
  }
  if (getDimension() > 1)
  {
    // use non-centered finite difference for correlation parameters
    const Scalar eps = std::pow(ResourceMap::GetAsScalar("DistFunc-Precision"), 0.5);
    const Scalar centerPDF = computePDF(point);
    Implementation cloneDistribution(clone());
    for (UnsignedInteger i = 2 * dimension; i < pdfGradient.getSize(); ++i)
    {
      Point newParameters(getParameter());
      newParameters[i] += eps;
      cloneDistribution->setParameter(newParameters);
      const Scalar rightPDF = cloneDistribution->computePDF(point);
      pdfGradient[i] = (rightPDF - centerPDF) / eps;
    }
  }
  return pdfGradient;
}

/* Get the survival function of the distribution */
Scalar EllipticalDistribution::computeSurvivalFunction(const Point & point) const
{
  return computeCDF(2.0 * mean_ - point);
}

/* Get the minimum volume level set containing at least a given probability of the distribution.
   The minimum volume level A(p) set is such that A(p)={x\in R^n | y(x) <= y_p}
   where y(x)=-\log X and y_p is the p-quantile of Y=pdf(X)
   In the case of an elliptical distribution, it is the opposite of the value of the log-PDF of the standard representative at any point at distance q from the origin, where q is the prob-quantile of the radial distribution.
*/
LevelSet EllipticalDistribution::computeMinimumVolumeLevelSetWithThreshold(const Scalar prob,
    Scalar & threshold) const
{
  if (!isContinuous()) throw NotYetImplementedException(HERE) << "In DistributionImplementation::computeMinimumVolumeLevelSet()";
  if (getDimension() == 1) return DistributionImplementation::computeMinimumVolumeLevelSetWithThreshold(prob, threshold);
  RadialCDFWrapper radialWrapper(this);
  const Distribution standard(getStandardDistribution());
  // First compute the log normalization factor between the distribution and its standard representative. It is made of two normalization factors:
  // 1) The elliptical one, taking into account the covariance matrix. This coefficient is equal to one for standard representatives.
  // 2) The specific one, taking into account the specific parameters (eg Normal vs Student)
  // This last coefficient is embedded into computeLogDensityGenerator.
  Scalar logThreshold = std::log(normalizationFactor_) + computeLogDensityGenerator(0) - standard.computeLogPDF(Point(dimension_));
  // Then compute the log-pdf iso-value of the level-set
  const Scalar xMax = standard.getRange().getUpperBound().norm();
  Brent solver(quantileEpsilon_, pdfEpsilon_, pdfEpsilon_, quantileIterations_);
  Point point(dimension_);
  point[0] = solver.solve(radialWrapper, prob, 0.0, xMax, 0.0, 1.0);
  logThreshold += standard.computeLogPDF(point);
  // Compute the pdf threshold
  threshold = std::exp(logThreshold);
  // Finally, build the level set
  Function minimumVolumeLevelSetFunction(MinimumVolumeLevelSetEvaluation(clone()).clone());
  minimumVolumeLevelSetFunction.setGradient(MinimumVolumeLevelSetGradient(clone()).clone());
  return LevelSet(minimumVolumeLevelSetFunction, LessOrEqual(), -logThreshold);
}


CovarianceMatrix EllipticalDistribution::getShape() const
{
  const UnsignedInteger dimension = getDimension();
  CovarianceMatrix shape(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j <= i; ++j)
      shape(i, j) = R_(i, j) * sigma_[i] * sigma_[j];
  return shape;
}

/* Update the derivative attributes */
void EllipticalDistribution::update()
{
  const UnsignedInteger dimension = getDimension();
  if (dimension > 1)
  {
    // Build the shape matrix (copy values explicitly to avoid sharing with R_)
    CovarianceMatrix shape(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++ i)
      for (UnsignedInteger j = 0; j <= i; ++ j)
        shape(i, j) = R_(i, j) * sigma_[i] * sigma_[j];

    // Identify non-degenerate dimensions
    Indices nonDegenerate;
    for (UnsignedInteger i = 0; i < dimension; ++ i)
      if (sigma_[i] > 0.0) nonDegenerate.add(i);
    const UnsignedInteger effectiveDimension = nonDegenerate.getSize();

    if (effectiveDimension == dimension)
    {
      // Standard case: all dimensions are non-degenerate
      cholesky_ = shape.computeRegularizedCholesky();
      normalizationFactor_ = 1.0;
      for (UnsignedInteger i = 0; i < dimension; ++ i) normalizationFactor_ /= cholesky_(i, i);
    }
    else if (effectiveDimension == 0)
    {
      // All dimensions degenerate
      cholesky_ = TriangularMatrix(dimension);
      normalizationFactor_ = 1.0;
    }
    else
    {
      // Mixed case: extract submatrix for non-degenerate dimensions
      CovarianceMatrix subShape(effectiveDimension);
      for (UnsignedInteger ii = 0; ii < effectiveDimension; ++ ii)
      {
        const UnsignedInteger i = nonDegenerate[ii];
        for (UnsignedInteger jj = 0; jj <= ii; ++ jj)
        {
          const UnsignedInteger j = nonDegenerate[jj];
          subShape(ii, jj) = sigma_[i] * R_(i, j) * sigma_[j];
        }
      }

      TriangularMatrix subCholesky(subShape.computeRegularizedCholesky());

      // Build the full Cholesky factor (lower triangular) with zeros for degenerate dims
      cholesky_ = TriangularMatrix(dimension);
      for (UnsignedInteger i = 0; i < dimension; ++ i)
      {
        if (sigma_[i] > 0.0)
        {
          const UnsignedInteger ii = nonDegenerate.find(i);
          for (UnsignedInteger j = 0; j <= i; ++ j)
          {
            if (sigma_[j] > 0.0)
            {
              const UnsignedInteger jj = nonDegenerate.find(j);
              cholesky_(i, j) = subCholesky(ii, jj);
            }
            else
              cholesky_(i, j) = 0.0;
          }
        }
        else
        {
          for (UnsignedInteger j = 0; j <= i; ++ j)
            cholesky_(i, j) = 0.0;
        }
      }
      normalizationFactor_ = 1.0;
      for (UnsignedInteger i = 0; i < dimension; ++ i)
        if (sigma_[i] > 0.0) normalizationFactor_ /= cholesky_(i, i);
    }
  } // dimension > 1
  else  // dimension 1
  {
    // Resize also on dimension shrink (e.g. clone staged from a larger
    // dimension), otherwise a stale larger factor would be kept
    if (cholesky_.getDimension() != 1)
    {
      cholesky_ = TriangularMatrix(1);
    }

    if (sigma_[0] > 0.0)
    {
      cholesky_(0, 0) = sigma_[0];
      normalizationFactor_ = 1.0 / sigma_[0];
    }
    else
    {
      cholesky_(0, 0) = 0.0;
      normalizationFactor_ = 1.0;
    }
  } // dimension == 1
  isAlreadyComputedMean_ = true;
}

/* Mu accessor */
void EllipticalDistribution::setMu(const Point & mu)
{
  if (mu.getDimension() != getDimension())
    throw InvalidArgumentException(HERE)
        << "Mean point dimension (" << mu.getDimension()
        << ") differ from distribution dimension(" << getDimension()
        << "). Unable to construct EllipticalDistribution distribution object.";
  if (SpecFunc::HasNaN(mu)) throw InvalidArgumentException(HERE) << "The mean vector must not contain NaN";
  mean_ = mu;
  isAlreadyComputedMean_ = true;
  computeRange();
}

Point EllipticalDistribution::getMu() const
{
  return mean_;
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix EllipticalDistribution::getKendallTau() const
{
  const UnsignedInteger dimension = getDimension();
  CorrelationMatrix tau(dimension);
  for (UnsignedInteger i = 1; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < i; ++j) tau(i, j) = std::asin(R_(i, j)) * 2.0 / M_PI;
  return tau;
}

/* Mean computation */
void EllipticalDistribution::computeMean() const
{
  // Just set the flag as it may have been changed e.g if the integration nodes number has changed
  isAlreadyComputedMean_ = true;
}

/* Covariance matrix computation */
void EllipticalDistribution::computeCovariance() const
{
  // We have to extract the implementation because we know that the result
  // is a valid covariance matrix, but it cannot be inferred by the C++
  // from the operands
  covariance_ = (covarianceScalingFactor_ * getShape()).getImplementation();
  isAlreadyComputedCovariance_ = true;
}

/* Sigma accessor */
void EllipticalDistribution::setSigma(const Point & sigma)
{
  if (sigma.getDimension() != getDimension())
    throw InvalidArgumentException(HERE)
        << "Sigma dimension (" << sigma.getDimension()
        << ") differ from distribution dimension(" << getDimension()
        << "). Unable to construct elliptical distribution object.";

  // We check that the marginal standard deviations are >= 0
  for(UnsignedInteger i = 0; i < sigma.getDimension(); ++i)
    if (!(sigma[i] >= 0.0)) throw InvalidArgumentException(HERE) << "The marginal standard deviations must be >= 0 sigma=" << sigma[i];
  sigma_ = sigma;
  update();
  computeRange();
  isAlreadyComputedCovariance_ = false;
}

/* Sigma accessor */
Point EllipticalDistribution::getSigma() const
{
  return sigma_;
}

/* Get the standard deviation of the distribution.
   Warning! This method MUST be overloaded for elliptical distributions without finite second moment:
   it is possible to have a well-defined sigma vector but no standard deviation, think about Student
   distribution with nu < 2 */
Point EllipticalDistribution::getStandardDeviation() const
{
  return std::sqrt(covarianceScalingFactor_) * sigma_;
}

/* Correlation matrix accessor */
void EllipticalDistribution::setR(const CorrelationMatrix & R)
{
  if (R.getDimension() != getDimension())
    throw InvalidArgumentException(HERE)
        << "Correlation Matrix dimension (" << R.getDimension()
        << ") differ from distribution dimension(" << getDimension()
        << "). Unable to construct elliptical distribution object.";

  R_ = R;
  update();
  isAlreadyComputedCovariance_ = false;
}

/* Correlation matrix accessor */
CorrelationMatrix EllipticalDistribution::getR() const
{
  return R_;
}

/* Cholesky factor of the covariance matrix accessor.
 * The factor is maintained by update(), with zero rows and columns for
 * degenerate dimensions, so it is returned directly without recomputation. */
TriangularMatrix EllipticalDistribution::getCholesky() const
{
  return cholesky_;
}

/* Inverse of the Cholesky factor of the covariance matrix accessor.
 * Degenerate dimensions (zero marginal standard deviation) get zero rows
 * and columns, mirroring getCholesky()/update(): their isoprobabilistic
 * coordinate is deterministically zero and they do not contribute to the
 * other coordinates. */
TriangularMatrix EllipticalDistribution::getInverseCholesky() const
{
  const UnsignedInteger dimension = getDimension();
  if (dimension == 1)
  {
    TriangularMatrix inverseCholesky(1);
    if (sigma_[0] > 0.0) inverseCholesky(0, 0) = 1.0 / sigma_[0];
    return inverseCholesky;
  }
  Indices nonDegenerate;
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (sigma_[i] > 0.0) nonDegenerate.add(i);
  const UnsignedInteger effectiveDimension = nonDegenerate.getSize();
  if (effectiveDimension == 0)
  {
    // All dimensions degenerate
    TriangularMatrix inverseCholesky(dimension);
    return inverseCholesky;
  }
  const TriangularMatrix cholesky(getCholesky());
  if (effectiveDimension == dimension)
  {
    // Standard case: all dimensions are non-degenerate
    const Matrix inverseMatrix(cholesky.solveLinearSystem(IdentityMatrix(dimension)));
    return TriangularMatrix(inverseMatrix.getImplementation(), true);
  }
  // Mixed case: invert the non-degenerate sub-block and embed with zeros
  TriangularMatrix subCholesky(effectiveDimension);
  for (UnsignedInteger ii = 0; ii < effectiveDimension; ++ii)
  {
    const UnsignedInteger i = nonDegenerate[ii];
    for (UnsignedInteger jj = 0; jj <= ii; ++jj)
      subCholesky(ii, jj) = cholesky(i, nonDegenerate[jj]);
  }
  const Matrix inverseSub(subCholesky.solveLinearSystem(IdentityMatrix(effectiveDimension)));
  TriangularMatrix inverseCholesky(dimension);
  for (UnsignedInteger ii = 0; ii < effectiveDimension; ++ii)
  {
    const UnsignedInteger i = nonDegenerate[ii];
    for (UnsignedInteger jj = 0; jj <= ii; ++jj)
      inverseCholesky(i, nonDegenerate[jj]) = inverseSub(ii, jj);
  }
  return inverseCholesky;
}

/* Virtual copy constructor */
EllipticalDistribution * EllipticalDistribution::clone() const
{
  return new EllipticalDistribution(*this);
}

/* Get the isoprobabilist transformation */
EllipticalDistribution::IsoProbabilisticTransformation EllipticalDistribution::getIsoProbabilisticTransformation() const
{
  IsoProbabilisticTransformation transform;
  // Set the parameters values and descriptions
  // The result of parameterGradient is given
  // in the following form:
  // (d/dmu, d/dsigma)
  // The values are built from getMu()/getSigma() rather than from
  // getParametersCollection(), whose marginal blocks are not always
  // of the form [mu, sigma], e.g. [nu, mu, sigma] for Student.
  // The dependence (correlation) parameters are intentionally excluded:
  // the Nataf derivative with respect to them is not implemented.
  const UnsignedInteger dimension = getDimension();
  const Point mu(getMu());
  const Point sigma(getSigma());
  const Description inputDescription(getDescription());
  Point parameters(2 * dimension);
  Description description(2 * dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    parameters[i] = mu[i];
    parameters[dimension + i] = sigma[i];
    description[i] = (OSS() << inputDescription[i] << "_mu_" << i);
    description[dimension + i] = (OSS() << inputDescription[i] << "_sigma_" << i);
  }
  // Record the (mu, sigma) scales at construction so that subsequent
  // setParameter calls rescale the stored maps instead of assuming
  // consistency. This also allows degenerate (zero) scales without throwing.
  const TriangularMatrix inverseCholesky(getInverseCholesky());
  transform.setEvaluation(new NatafEllipticalDistributionEvaluation(mean_, inverseCholesky, parameters));
  transform.setGradient(new NatafEllipticalDistributionGradient(inverseCholesky, parameters));
  transform.setHessian(new NatafEllipticalDistributionHessian(getDimension()));
  transform.setParameter(parameters);
  transform.setParameterDescription(description);
  return transform;
}

/* Get the inverse isoprobabilist transformation */
EllipticalDistribution::InverseIsoProbabilisticTransformation EllipticalDistribution::getInverseIsoProbabilisticTransformation() const
{
  InverseIsoProbabilisticTransformation inverseTransform;
  // Set the parameters values and descriptions
  // The result of parameterGradient is given
  // in the following form:
  // (d/dmu, d/dsigma)
  // The values are built from getMu()/getSigma() rather than from
  // getParametersCollection(), whose marginal blocks are not always
  // of the form [mu, sigma], e.g. [nu, mu, sigma] for Student.
  // The dependence (correlation) parameters are intentionally excluded:
  // the Nataf derivative with respect to them is not implemented.
  const UnsignedInteger dimension = getDimension();
  const Point mu(getMu());
  const Point sigma(getSigma());
  const Description inputDescription(getDescription());
  Point parameters(2 * dimension);
  Description description(2 * dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    parameters[i] = mu[i];
    parameters[dimension + i] = sigma[i];
    description[i] = (OSS() << inputDescription[i] << "_mu_" << i);
    description[dimension + i] = (OSS() << inputDescription[i] << "_sigma_" << i);
  }
  // Record the (mu, sigma) scales at construction, see forward transformation.
  const TriangularMatrix cholesky(getCholesky());
  inverseTransform.setEvaluation(new InverseNatafEllipticalDistributionEvaluation(mean_, cholesky, parameters));
  inverseTransform.setGradient(new InverseNatafEllipticalDistributionGradient(cholesky, parameters));
  inverseTransform.setHessian(new InverseNatafEllipticalDistributionHessian(getDimension()));
  inverseTransform.setParameter(parameters);
  inverseTransform.setParameterDescription(description);
  return inverseTransform;
}

/* Get the standard distribution, i.e. a distribution of the same kind but with zero mean,
 * unit marginal standard distribution and identity correlation */
Distribution EllipticalDistribution::getStandardDistribution() const
{
  EllipticalDistribution * p_standardDistribution(clone());
  const UnsignedInteger dimension = getDimension();
  p_standardDistribution->setMu(Point(dimension, 0.0));
  p_standardDistribution->setSigma(Point(dimension, 1.0));
  p_standardDistribution->setR(CorrelationMatrix(dimension));
  return p_standardDistribution;
}

/* Parameters value and description accessor */
EllipticalDistribution::PointWithDescriptionCollection EllipticalDistribution::getParametersCollection() const
{
  const UnsignedInteger dimension = getDimension();
  PointWithDescriptionCollection parameters(dimension + (dimension > 1 ? 1 : 0));
  // First put the marginal parameters
  const Description description(getDescription());
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++marginalIndex)
  {
    PointWithDescription point(2);
    Description marginalDescription(point.getDimension());
    point[0] = mean_[marginalIndex];
    point[1] = sigma_[marginalIndex];
    marginalDescription[0] = OSS() << "mu_" << marginalIndex;
    marginalDescription[1] = OSS() << "sigma_" << marginalIndex;
    point.setDescription(marginalDescription);
    point.setName(description[marginalIndex]);
    parameters[marginalIndex] = point;
  } // marginalIndex
  if (dimension > 1)
  {
    // Second put the dependence parameters
    PointWithDescription point(dimension * (dimension - 1) / 2);
    Description dependenceDescription(point.getDimension());
    point.setName("dependence");
    UnsignedInteger dependenceIndex = 0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      for (UnsignedInteger j = 0; j < i; ++j)
      {
        point[dependenceIndex] = R_(i, j);
        dependenceDescription[dependenceIndex] = OSS() << "R_" << i << "_" << j;
        ++dependenceIndex;
      }
    }
    point.setDescription(dependenceDescription);
    parameters[dimension] = point;
  } // dimension > 1
  return parameters;
} // getParametersCollection

void EllipticalDistribution::setParametersCollection(const PointCollection & parametersCollection)
{
  const UnsignedInteger size = parametersCollection.getSize();
  if (size == 0) throw InvalidArgumentException(HERE) << "Error: empty parameters collection";
  const UnsignedInteger dimension = size > 1 ? size - 1 : size;
  if (dimension == 0) throw InvalidArgumentException(HERE) << "Error: empty parameters collection";
  Point mean(dimension);
  Point sigma(dimension);
  CorrelationMatrix R(dimension);
  if (dimension == 1)
  {
    if (size != 1) throw InvalidArgumentException(HERE) << "Error: invalid parameters collection size " << size << ", expected 1 for dimension 1";
    if (parametersCollection[0].getDimension() != 2) throw InvalidArgumentException(HERE) << "Error: invalid marginal parameter dimension at index 0, expected 2, got " << parametersCollection[0].getDimension();
    mean[0] = parametersCollection[0][0];
    sigma[0] = parametersCollection[0][1];
    if (!(sigma[0] >= 0.0)) throw InvalidArgumentException(HERE) << "The marginal standard deviations must be >= 0 sigma=" << sigma[0];
  }
  else
  {
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      if (parametersCollection[i].getDimension() != 2) throw InvalidArgumentException(HERE) << "Error: invalid marginal parameter dimension at index " << i << ", expected 2, got " << parametersCollection[i].getDimension();
      mean[i] = parametersCollection[i][0];
      sigma[i] = parametersCollection[i][1];
      if (!(sigma[i] >= 0.0)) throw InvalidArgumentException(HERE) << "The marginal standard deviations must be >= 0 sigma=" << sigma[i];
    }
    const UnsignedInteger dependenceDimension = dimension * (dimension - 1) / 2;
    if (parametersCollection[size - 1].getDimension() != dependenceDimension) throw InvalidArgumentException(HERE) << "Error: invalid dependence parameter dimension, expected " << dependenceDimension << ", got " << parametersCollection[size - 1].getDimension();
    UnsignedInteger parameterIndex = 0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      for (UnsignedInteger j = 0; j < i; ++j)
      {
        R(i, j) = parametersCollection[size - 1][parameterIndex];
        ++parameterIndex;
      }
    }
    // R(i, j) assignment above already checks range, setR checks dimension,
    // so R is valid here and no extra dimension check is needed
  }
  if (SpecFunc::HasNaN(mean)) throw InvalidArgumentException(HERE) << "The mean vector must not contain NaN";
  // All validations passed: stage the commit on a polymorphic clone so that
  // range computation retains the concrete distribution behavior (e.g. Normal::computeRange),
  // no partial update on error.
  // Note: the staged clone is assigned back through EllipticalDistribution::operator=,
  // so derived members are intentionally left untouched here; each derived class
  // (Normal, Student) refreshes its own extra state after the base-class call.
  Implementation stagedImplementation(clone());
  EllipticalDistribution & stagedDistribution = dynamic_cast<EllipticalDistribution&>(*stagedImplementation);
  stagedDistribution.setDimension(dimension);
  stagedDistribution.mean_ = mean;
  stagedDistribution.sigma_ = sigma;
  stagedDistribution.R_ = R;
  stagedDistribution.update();
  stagedDistribution.computeRange();
  stagedDistribution.isAlreadyComputedCovariance_ = false;
  *this = stagedDistribution;
}

Point EllipticalDistribution::getParameter() const
{
  const UnsignedInteger dimension = getDimension();
  Point point(2 * dimension + (dimension > 1 ? ((dimension - 1)*dimension) / 2 : 0));
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    point[2 * i] = mean_[i];
    point[2 * i + 1] = sigma_[i];
  }
  UnsignedInteger index = 2 * dimension;
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    for (UnsignedInteger j = 0; j < i; ++j)
    {
      point[index] = R_(i, j);
      ++ index;
    }
  }
  return point;
}

void EllipticalDistribution::setParameter(const Point & parameters)
{
  // N = 2*d+((d-1)*d)/2
  const UnsignedInteger size = parameters.getSize();
  Scalar dimReal = 0.5 * std::sqrt(9.0 + 8.0 * size) - 1.5;
  if (dimReal != round(dimReal)) throw InvalidArgumentException(HERE) << "Error: invalid parameter number for EllipticalDistribution";
  const UnsignedInteger dimension = dimReal;
  Point mean(dimension);
  Point sigma(dimension);
  CorrelationMatrix R(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    mean[i] = parameters[2 * i];
    sigma[i] = parameters[2 * i + 1];
    if (!(sigma[i] >= 0.0))
      throw InvalidArgumentException(HERE) << "The marginal standard deviations must be >= 0 sigma=" << sigma[i];
  }
  if (dimension > 1)
  {
    UnsignedInteger index = 2 * dimension;
    for (UnsignedInteger i = 0; i < dimension; ++ i)
    {
      for (UnsignedInteger j = 0; j < i; ++ j)
      {
        R(i, j) = parameters[index];
        ++ index;
      }
    }
  }
  if (SpecFunc::HasNaN(mean)) throw InvalidArgumentException(HERE) << "The mean vector must not contain NaN";
  // commit all changes at once, staging on a polymorphic clone so that
  // a dimension change updates dimension_, description and range
  // with the concrete distribution behavior (see setParametersCollection),
  // with no partial update on error.
  // Note: assignment back goes through EllipticalDistribution::operator=,
  // so derived members are intentionally left untouched here; each derived
  // class refreshes its own extra state after the base-class call.
  Implementation stagedImplementation(clone());
  EllipticalDistribution & stagedDistribution = dynamic_cast<EllipticalDistribution&>(*stagedImplementation);
  stagedDistribution.setDimension(dimension);
  stagedDistribution.mean_ = mean;
  stagedDistribution.sigma_ = sigma;
  stagedDistribution.R_ = R;
  stagedDistribution.update();
  stagedDistribution.computeRange();
  stagedDistribution.isAlreadyComputedCovariance_ = false;
  *this = stagedDistribution;
}

Description EllipticalDistribution::getParameterDescription() const
{
  const UnsignedInteger dimension = getDimension();
  Description description(2 * dimension + (dimension > 1 ? ((dimension - 1)*dimension) / 2 : 0));
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    description[2 * i] = OSS() << "mu_" << i;
    description[2 * i + 1] = OSS() << "sigma_" << i;
  }
  UnsignedInteger index = 2 * dimension;
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    for (UnsignedInteger j = 0; j < i; ++ j)
    {
      description[index] = OSS() << "R_" << i << "_" << j;
      ++ index;
    }
  }
  return description;
}


/* Method save() stores the object through the StorageManager */
void EllipticalDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "R_", R_ );
  adv.saveAttribute( "sigma_", sigma_ );
  adv.saveAttribute( "cholesky_", cholesky_ );
  adv.saveAttribute( "normalizationFactor_", normalizationFactor_ );
}

/* Method load() reloads the object from the StorageManager */
void EllipticalDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "R_", R_ );
  adv.loadAttribute( "sigma_", sigma_ );
  if (adv.hasAttribute("cholesky_"))
    adv.loadAttribute( "cholesky_", cholesky_ );
  else
  {
    // Backward compatibility: old format stored inverseCholesky_ instead of cholesky_
    TriangularMatrix inverseCholesky;
    adv.loadAttribute( "inverseCholesky_", inverseCholesky );
    const UnsignedInteger dimension = inverseCholesky.getDimension();
    if (dimension > 0)
    {
      const Matrix cholMat(inverseCholesky.solveLinearSystem(IdentityMatrix(dimension)));
      cholesky_ = TriangularMatrix(cholMat.getImplementation(), true);
    }
  }
  // Archives written before update() was called in the default constructor
  // (or before cholesky_ existed) may carry an empty cache: rebuild it so
  // getCholesky() stays consistent with getInverseCholesky()
  adv.loadAttribute( "normalizationFactor_", normalizationFactor_ );
  if (cholesky_.getDimension() != sigma_.getDimension())
    update();
}

END_NAMESPACE_OPENTURNS
