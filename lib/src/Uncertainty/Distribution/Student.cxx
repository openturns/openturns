//                                               -*- C++ -*-
/**
 *  @brief The Student distribution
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

#include "openturns/Student.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/Log.hxx"
#include "openturns/OSS.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Point.hxx"
#include "openturns/Exception.hxx"

BEGIN_NAMESPACE_OPENTURNS



CLASSNAMEINIT(Student)

static const Factory<Student> Factory_Student;

/* Default constructor */
Student::Student(const Scalar nu,
                 const UnsignedInteger dimension)
  : EllipticalDistribution(Point(dimension, 0.0),
                           Point(dimension, 1.0),
                           CorrelationMatrix(dimension), -1.0)
  , nu_(0.0)
  , studentNormalizationFactor_(0.0)
{
  setName("Student");
  setDimension( dimension );
  // This call set also the range
  setNu(nu);
}

/* Constructor for 1D Student distribution */
Student::Student(const Scalar nu,
                 const Scalar mu,
                 const Scalar sigma)
  : EllipticalDistribution(Point(1, mu), Point(1, sigma), CorrelationMatrix(1), -1.0)
{
  setName("Student");
  setDimension(1);
  // Set nu with checks. This call set also the range.
  setNu(nu);
}

/* Constructor for multiD Student distribution */
Student::Student(const Scalar nu,
                 const Point & mu,
                 const Point & sigma,
                 const CorrelationMatrix & R)
  : EllipticalDistribution(mu, sigma, R, -1.0)
{
  setName("Student");
  setDimension(mu.getDimension());
  // Set nu with checks. This call set also the range.
  setNu(nu);
}

Student::Student(const Scalar nu,
                 const Point & mu,
                 const Point & sigma)
  : Student(nu, mu, sigma, CorrelationMatrix(mu.getDimension()))
{
  // Nothing to do
}

Student::Student(const Scalar nu,
                 const Point & mean,
                 const CovarianceMatrix & C)
  : EllipticalDistribution(mean,
                           Point(mean.getDimension(), 1.0),
                           CorrelationMatrix(mean.getDimension()),
                           1.0)

{
  const UnsignedInteger dimension = mean.getDimension();
  if (C.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "The mean vector and the covariance matrix have incompatible dimensions";
  // C is the covariance matrix: the elliptical scale parameters are obtained
  // by dividing out the covariance scaling factor, which requires nu > 2
  if (!(nu > 2.0))
    throw InvalidArgumentException(HERE) << "Error: cannot build a Student distribution from a covariance matrix with nu <= 2, here nu=" << nu;
  const Scalar inverseScalingFactor = (nu - 2.0) / nu;
  Point sigma(dimension);
  CorrelationMatrix R(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar cii = C(i, i);
    if (!(cii >= 0.0))
      throw InvalidArgumentException(HERE) << "Diagonal elements of covariance matrix must be non-negative";
    // Correlations are scale invariant: use the natural deviations here,
    // the scaling factor is applied to sigma below
    sigma[i] = std::sqrt(cii);
    for (UnsignedInteger j = 0; j < i; ++ j)
      if ((sigma[i] > 0.0) && (sigma[j] > 0.0))
        R(i, j) = C(i, j) / (sigma[i] * sigma[j]);
  }
  for (UnsignedInteger i = 0; i < dimension; ++i)
    sigma[i] *= std::sqrt(inverseScalingFactor);
  *this = Student(nu, mean, sigma, R);
}

/* Comparison operator */
Bool Student::operator ==(const Student & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (nu_ == other.nu_) && EllipticalDistribution::equals(other);
}

Bool Student::equals(const DistributionImplementation & other) const
{
  const Student* p_other = dynamic_cast<const Student*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Student::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Student::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " nu=" << nu_
      << " mean=" << mean_
      << " sigma=" << sigma_
      << " correlationMatrix=" << R_;
  return oss;
}

String Student::__str__(const String & offset) const
{
  OSS oss(false);
  oss << getClassName();
  if (getDimension() == 1) oss << "(nu = " << nu_ << ", mu = " << getMu()[0] << ", sigma = " << getSigma()[0] << ")";
  else oss << "(nu = " << nu_ << ", mu = " << mean_.__str__() << ", sigma = " << getSigma().__str__() << ", R = " << getR().__str__(offset) << ")";
  return oss;
}

/* Compute the density generator of the elliptical generator, i.e.
 *  the function phi such that the density of the distribution can
 *  be written as p(x) = phi(t(x-mu)S^(-1)(x-mu))                      */
Scalar Student::computeDensityGenerator(const Scalar betaSquare) const
{
  return std::exp(studentNormalizationFactor_ - 0.5 * (nu_ + getDimension()) * log1p(betaSquare / nu_));
}

Scalar Student::computeLogDensityGenerator(const Scalar betaSquare) const
{
  return studentNormalizationFactor_ - 0.5 * (nu_ + getDimension()) * log1p(betaSquare / nu_);
}

/* Compute the derivative of the density generator */
Scalar Student::computeDensityGeneratorDerivative(const Scalar betaSquare) const
{
  const Scalar iNu = 1.0 / nu_;
  const UnsignedInteger dimension = getDimension();
  return -0.5 * std::exp(studentNormalizationFactor_ - (0.5 * (nu_ + dimension) + 1.0) * log1p(betaSquare * iNu)) * (1.0 + dimension * iNu);
}

/* Compute the second derivative of the density generator */
Scalar Student::computeDensityGeneratorSecondDerivative(const Scalar betaSquare) const
{
  const Scalar iNu = 1.0 / nu_;
  const UnsignedInteger dimension = getDimension();
  return 0.25 * std::exp(studentNormalizationFactor_ - (0.5 * (nu_ + dimension) + 2.0) * log1p(betaSquare * iNu)) * (1.0 + dimension * iNu) * (1.0 + (dimension + 2.0) * iNu);
}


/* Virtual constructor */
Student * Student::clone() const
{
  return new Student(*this);
}

/* Get one realization of the distribution */
Point Student::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  if (dimension == 1) return Point(1, mean_[0] + sigma_[0] * DistFunc::rStudent(nu_));
  Point value(dimension);
  // First, a realization of independent standard normal coordinates
  for (UnsignedInteger i = 0; i < dimension; ++i) value[i] = DistFunc::rNormal();
  return std::sqrt(0.5 * nu_ / DistFunc::rGamma(0.5 * nu_)) * (getCholesky() * value) + mean_;
}


Sample Student::getSample(const UnsignedInteger size) const
{
  const UnsignedInteger dimension = getDimension();
  Sample normalSample(size, dimension);
  Point gammaDeviates(size);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    for (UnsignedInteger j = 0; j < dimension; ++j)
      normalSample(i, j) = DistFunc::rNormal();
    gammaDeviates[i] = DistFunc::rGamma(0.5 * nu_);
  }
  Sample result;
  if (dimension == 1)
    result = normalSample * sigma_[0];
  else
  {
    const TriangularMatrix cholesky(getCholesky());
    result = (cholesky.getImplementation()->genSampleProd(normalSample, true, false, 'R'));
  }
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar alpha = std::sqrt(0.5 * nu_ / gammaDeviates[i]);
    for (UnsignedInteger j = 0; j < dimension; ++j)
      result(i, j) = result(i, j) * alpha + mean_[j];
  }
  result.setName(getName());
  result.setDescription(getDescription());
  return result;
}


/* Probability content of a one-dimensional interval of the standardized
   Student distribution. This exact reduction is implementation-specific and
   composes the Student CDF, whose real-line tail-safe evaluation is the
   regularized incomplete beta formula; it has no separate published
   algorithmic source. The generic one-dimensional routine clips the interval
   at the numerical range of the distribution, which is about 31.82 for one
   degree of freedom at a CDF epsilon of 0.01: a tail interval such as [40, 50],
   which still carries a mass of 1.6e-3, would answer zero. The CDF or
   the survival function is evaluated directly instead, the survival one for an
   upper-tail interval so that two values close to one are not subtracted. The
   two bounds of a tail interval are evaluated by the same closed form, so their
   difference is a probability up to rounding only: on the interval
   [16401, 16402] of the four-degree-of-freedom marginal, where both survival
   functions are zero, their difference is -1.1e-16. The result is therefore
   bounded to [0, 1], which keeps it a probability without discarding mass: the
   mass lost to the rounding of the two tails is many orders of magnitude below
   the smallest representable probability of the interval */
Scalar Student::computeStandardizedIntervalProbability(const Interval & interval) const
{
  const Bool finiteLower = interval.getFiniteLowerBound()[0];
  const Bool finiteUpper = interval.getFiniteUpperBound()[0];
  const Scalar lower = interval.getLowerBound()[0];
  const Scalar upper = interval.getUpperBound()[0];
  if (!(upper > lower)) return 0.0;
  if (finiteLower && (lower > 0.0))
  {
    const Scalar lowerSurvival = DistFunc::pStudent(nu_, lower, true);
    const Scalar upperSurvival = finiteUpper ? DistFunc::pStudent(nu_, upper, true) : 0.0;
    return SpecFunc::Clip01(lowerSurvival - upperSurvival);
  }
  const Scalar lowerCDF = finiteLower ? DistFunc::pStudent(nu_, lower) : 0.0;
  const Scalar upperCDF = finiteUpper ? DistFunc::pStudent(nu_, upper) : 1.0;
  return SpecFunc::Clip01(upperCDF - lowerCDF);
}

/* Get the CDF of the distribution.  The multivariate routes are:
     - deterministic bivariate and trivariate routines, translated from
       Genz's BVTL and TVTL routines and based on:
       C. W. Dunnett and M. Sobel, "A bivariate generalization of Student's
       t-distribution, with tables for certain special cases", Biometrika,
       41(1-2), 153-169, 1954, DOI: 10.1093/biomet/41.1-2.153;
       R. L. Plackett, "A reduction formula for normal multivariate
       integrals", Biometrika, 41(3-4), 351-360, 1954,
       DOI: 10.1093/biomet/41.3-4.351;
       Z. Drezner, "Computation of the trivariate normal integral",
       Mathematics of Computation, 62(205), 289-294, 1994,
       DOI: 10.1090/s0025-5718-1994-1185242-8;
       A. Genz, "Numerical computation of rectangular bivariate and trivariate
       normal and t probabilities", Statistics and Computing, 14(3), 251-260,
       2004, DOI: 10.1023/b:stco.0000035304.20635.31;
     - quasi-Monte Carlo estimator:
       A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
       Journal of Computational and Graphical Statistics, 1(2), 141-149,
       1992, DOI: 10.1080/10618600.1992.10477010;
     - sequential Monte Carlo orthant estimator:
       J. Ridgway, "Computation of Gaussian orthant probabilities in high
       dimension", Statistics and Computing, 26(4), 899-916, 2016,
       DOI: 10.1007/s11222-015-9578-1. */
Scalar Student::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point has a dimension incompatible with the distribution.";
  // A coordinate at negative infinity gives an empty event
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (std::isinf(point[i]) && point[i] < 0.0) return 0.0;
  // A zero-scale coordinate is a Dirac factor at its location: the event
  // contains it as soon as the point is at or above the location and is empty
  // otherwise. The satisfied ones are marginalized out before the reduction,
  // which needs a scale for every coordinate, and before the estimators, whose
  // Cholesky factor has a zero entry for such a coordinate
  Indices nonDegenerate(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if (point[i] < mean_[i]) return 0.0;
    }
    else nonDegenerate.add(i);
  }
  if (nonDegenerate.getSize() == 0) return 1.0;
  if (nonDegenerate.getSize() < dimension)
  {
    Point marginalPoint(nonDegenerate.getSize());
    for (UnsignedInteger j = 0; j < nonDegenerate.getSize(); ++j)
      marginalPoint[j] = point[nonDegenerate[j]];
    return getMarginal(nonDegenerate).computeCDF(marginalPoint);
  }

  // Merge the coordinates that are perfectly correlated: this is an identity
  // which reduces the dimension of an exactly singular correlation matrix, on
  // which the estimators are not reliable. The reduced interval is evaluated on
  // the standardized marginal: the map back to the raw scale would round its
  // bound away when the mean is large
  Interval reducedInterval;
  Indices keptIndices;
  if (reducePerfectlyCorrelatedCoordinates(Interval(Point(dimension, SpecFunc::LowestScalar), point, Interval::BoolCollection(dimension, false), Interval::BoolCollection(dimension, true)), keptIndices, reducedInterval))
  {
    const UnsignedInteger reducedDimension = keptIndices.getSize();
    if (reducedDimension == 1) return computeStandardizedIntervalProbability(reducedInterval);
    const Student standardizedMarginal(nu_, Point(reducedDimension, 0.0), Point(reducedDimension, 1.0), getMarginalCorrelation(keptIndices));
    return standardizedMarginal.computeProbability(reducedInterval);
  }

  // Special case for dimension 1
  if (dimension == 1) return DistFunc::pStudent(nu_, (point[0] - mean_[0]) / sigma_[0]);
  // Special case for dimension 2
  if (dimension == 2)
  {
    if (sigma_[0] == 0.0) return DistFunc::pStudent(nu_, (point[1] - mean_[1]) / sigma_[1]);
    if (sigma_[1] == 0.0) return DistFunc::pStudent(nu_, (point[0] - mean_[0]) / sigma_[0]);
    return DistFunc::pStudent2D(nu_, (point[0] - mean_[0]) / sigma_[0], (point[1] - mean_[1]) / sigma_[1], R_(1, 0));
  }
  // Special case for dimension 3
  if (dimension == 3)
  {
    if (sigma_[0] == 0.0) return DistFunc::pStudent2D(nu_, (point[1] - mean_[1]) / sigma_[1], (point[2] - mean_[2]) / sigma_[2], R_(2, 1));
    if (sigma_[1] == 0.0) return DistFunc::pStudent2D(nu_, (point[0] - mean_[0]) / sigma_[0], (point[2] - mean_[2]) / sigma_[2], R_(2, 0));
    if (sigma_[2] == 0.0) return DistFunc::pStudent2D(nu_, (point[0] - mean_[0]) / sigma_[0], (point[1] - mean_[1]) / sigma_[1], R_(1, 0));
    return DistFunc::pStudent3D(nu_, (point[0] - mean_[0]) / sigma_[0], (point[1] - mean_[1]) / sigma_[1], (point[2] - mean_[2]) / sigma_[2], R_(1, 0), R_(2, 0), R_(2, 1));
  }
  // For very large dimension, use a quasi-Monte Carlo algorithm (Genz) or a sequential Monte Carlo algorithm (Ridgway)
  LOGWARN(OSS() << "Warning, in Student::computeCDF(), the dimension is very high.");
  const Point lowerBounds(dimension, SpecFunc::LowestScalar);
  const String algorithm(ResourceMap::GetAsString("Student-RectangularProbabilityAlgorithm"));
  if (algorithm == "Genz")
  {
    LOGWARN(OSS() << "We will use a quasi-Monte Carlo method (Genz algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Genz-DefaultSampleSize") << " Sobol' realizations.");
    return DistFunc::pStudentND(lowerBounds, point, mean_, cholesky_, nu_);
  }
  if (algorithm == "Ridgway")
  {
    LOGWARN(OSS() << "We will use a sequential Monte Carlo method (Ridgway algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Ridgway-DefaultParticleNumber") << " particles.");
    return DistFunc::pStudentOrthantND(lowerBounds, point, mean_, cholesky_, nu_);
  }
  throw InvalidArgumentException(HERE) << "Error: unknown rectangular probability algorithm=" << algorithm << ", expected Genz or Ridgway";
} // computeCDF

Sample Student::computeCDF(const Sample & sample) const
{
  // The sequential routine leaves the dimension of the sample unchecked, while
  // the parallel one validates it: without this test an empty sample of the
  // wrong dimension is accepted as an empty answer whenever the sequential
  // routine is selected, i.e. on a large dimension or with the Ridgway
  // estimator, whereas the Genz route and the other distributions reject it
  if (sample.getDimension() != dimension_)
    throw InvalidArgumentException(HERE) << "Error: the given sample has an invalid dimension. Expect a dimension " << dimension_ << ", got " << sample.getDimension();
  // The Ridgway estimator draws from the global random generator, which is not
  // thread-safe: keep the evaluation sequential when it may be reached
  if (dimension_ <= ResourceMap::GetAsUnsignedInteger("Student-SmallDimension")
      && ResourceMap::GetAsString("Student-RectangularProbabilityAlgorithm") != "Ridgway")
    return DistributionImplementation::computeCDFParallel(sample);
  return DistributionImplementation::computeCDFSequential(sample);
}

/* Compute the probability content of an interval.  The multivariate routes
   use the deterministic bivariate and trivariate routines translated from
   Genz's BVTL and TVTL routines:
     C. W. Dunnett and M. Sobel, "A bivariate generalization of Student's
     t-distribution, with tables for certain special cases", Biometrika,
     41(1-2), 153-169, 1954, DOI: 10.1093/biomet/41.1-2.153;
     R. L. Plackett, "A reduction formula for normal multivariate integrals",
     Biometrika, 41(3-4), 351-360, 1954, DOI: 10.1093/biomet/41.3-4.351;
     Z. Drezner, "Computation of the trivariate normal integral", Mathematics
     of Computation, 62(205), 289-294, 1994,
     DOI: 10.1090/s0025-5718-1994-1185242-8;
     A. Genz, "Numerical computation of rectangular bivariate and trivariate
     normal and t probabilities", Statistics and Computing, 14(3), 251-260,
     2004, DOI: 10.1023/b:stco.0000035304.20635.31;
   the quasi-Monte Carlo estimator:
     A. Genz, "Numerical Computation of Multivariate Normal Probabilities",
     Journal of Computational and Graphical Statistics, 1(2), 141-149, 1992,
     DOI: 10.1080/10618600.1992.10477010;
   and the sequential Monte Carlo orthant estimator:
     J. Ridgway, "Computation of Gaussian orthant probabilities in high
     dimension", Statistics and Computing, 26(4), 899-916, 2016,
     DOI: 10.1007/s11222-015-9578-1. */
Scalar Student::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", here dimension=" << interval.getDimension();

  if (interval.isEmpty()) return 0.0;
  // The generic implementation provided by the DistributionImplementation upper class is more accurate than the generic implementation provided by the DistributionImplementation upper class for dimension = 1
  if (dimension == 1) return DistributionImplementation::computeProbability(interval);
  // A zero-scale coordinate is a Dirac factor at its location: the event
  // contains it as soon as the interval contains the location and is empty
  // otherwise. The satisfied ones are marginalized out before the reduction,
  // which needs a scale for every coordinate, and before the estimators, whose
  // Cholesky factor has a zero entry for such a coordinate
  const Interval::BoolCollection finiteEventLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteEventUpper(interval.getFiniteUpperBound());
  const Point eventLower(interval.getLowerBound());
  const Point eventUpper(interval.getUpperBound());
  Indices nonDegenerate(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (sigma_[i] == 0.0)
    {
      if ((finiteEventLower[i] && eventLower[i] > mean_[i])
          || (finiteEventUpper[i] && eventUpper[i] < mean_[i])) return 0.0;
    }
    else nonDegenerate.add(i);
  }
  if (nonDegenerate.getSize() == 0) return 1.0;
  if (nonDegenerate.getSize() < dimension)
  {
    // One continuous coordinate left: the probability routine of its marginal
    // clips the interval at the numerical range of the distribution, about 31.82
    // for one degree of freedom at a CDF epsilon of 0.01, and would answer zero
    // for a tail interval entirely beyond it. Standardize the bounds and use the
    // direct CDF or survival function difference instead. Two or more
    // coordinates left: the marginal of the distribution carries them and has
    // the algorithms of its own dimension
    if (nonDegenerate.getSize() == 1)
    {
      const UnsignedInteger index = nonDegenerate[0];
      const Bool hasFiniteLower = finiteEventLower[index];
      const Bool hasFiniteUpper = finiteEventUpper[index];
      const Scalar lower = hasFiniteLower ? (eventLower[index] - mean_[index]) / sigma_[index] : -SpecFunc::MaxScalar;
      const Scalar upper = hasFiniteUpper ? (eventUpper[index] - mean_[index]) / sigma_[index] : SpecFunc::MaxScalar;
      // A finite bound which overflowed to the wrong infinity while being
      // standardized empties the event
      if ((hasFiniteLower && std::isinf(lower) && (lower > 0.0))
          || (hasFiniteUpper && std::isinf(upper) && (upper < 0.0))) return 0.0;
      return computeStandardizedIntervalProbability(Interval(Point(1, lower),
                                                              Point(1, upper),
                                                              Interval::BoolCollection(1, hasFiniteLower),
                                                              Interval::BoolCollection(1, hasFiniteUpper)));
    }
    return getMarginal(nonDegenerate).computeProbability(interval.getMarginal(nonDegenerate));
  }
  // Merge the coordinates that are perfectly correlated: this is an identity
  // which reduces the dimension of an exactly singular correlation matrix, on
  // which the estimators are not reliable. The reduced interval is evaluated on
  // the standardized marginal, see computeCDF
  Interval reducedInterval;
  Indices keptIndices;
  if (reducePerfectlyCorrelatedCoordinates(interval, keptIndices, reducedInterval))
  {
    const UnsignedInteger reducedDimension = keptIndices.getSize();
    if (reducedDimension == 1) return computeStandardizedIntervalProbability(reducedInterval);
    const Student standardizedMarginal(nu_, Point(reducedDimension, 0.0), Point(reducedDimension, 1.0), getMarginalCorrelation(keptIndices));
    return standardizedMarginal.computeProbability(reducedInterval);
  }
  // Special case for dimension 2
  if (dimension == 2)
  {
    const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
    const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
    const Point lower(interval.getLowerBound());
    const Point upper(interval.getUpperBound());
    // An unbounded upper side enters the kernel as an infinity, not as the
    // largest finite scalar: the closed forms carry the limit exactly, whereas
    // the finite sentinel overflows the squares of the odd-degree arithmetic
    // and returned 0.375 instead of 0.5 for the event Z0 <= 0 of an exactly
    // correlated pair with one degree of freedom. The lower side already read
    // -Infinity through SpecFunc::LowestScalar, and is written the same way
    // here so that both sides state their limit outright
    Scalar lower0 = finiteLower[0] ? (lower[0] - mean_[0]) / sigma_[0] : -SpecFunc::Infinity;
    Scalar lower1 = finiteLower[1] ? (lower[1] - mean_[1]) / sigma_[1] : -SpecFunc::Infinity;
    Scalar upper0 = finiteUpper[0] ? (upper[0] - mean_[0]) / sigma_[0] : SpecFunc::Infinity;
    Scalar upper1 = finiteUpper[1] ? (upper[1] - mean_[1]) / sigma_[1] : SpecFunc::Infinity;
    if (sigma_[0] == 0.0)
    {
      if ((finiteLower[0] && lower[0] > mean_[0]) || (finiteUpper[0] && upper[0] < mean_[0])) return 0.0;
      return DistFunc::pStudent(nu_, upper1) - DistFunc::pStudent(nu_, lower1);
    }
    if (sigma_[1] == 0.0)
    {
      if ((finiteLower[1] && lower[1] > mean_[1]) || (finiteUpper[1] && upper[1] < mean_[1])) return 0.0;
      return DistFunc::pStudent(nu_, upper0) - DistFunc::pStudent(nu_, lower0);
    }
    return DistFunc::pStudent2D(nu_, lower0, lower1, upper0, upper1, R_(0, 1));
  }
  // Special case for dimension 3
  if (dimension == 3)
  {
    const Interval::BoolCollection finiteLower3(interval.getFiniteLowerBound());
    const Interval::BoolCollection finiteUpper3(interval.getFiniteUpperBound());
    const Point lower(interval.getLowerBound());
    const Point upper(interval.getUpperBound());
    Scalar lower0 = finiteLower3[0] ? (lower[0] - mean_[0]) / sigma_[0] : -SpecFunc::Infinity;
    Scalar lower1 = finiteLower3[1] ? (lower[1] - mean_[1]) / sigma_[1] : -SpecFunc::Infinity;
    Scalar lower2 = finiteLower3[2] ? (lower[2] - mean_[2]) / sigma_[2] : -SpecFunc::Infinity;
    Scalar upper0 = finiteUpper3[0] ? (upper[0] - mean_[0]) / sigma_[0] : SpecFunc::Infinity;
    Scalar upper1 = finiteUpper3[1] ? (upper[1] - mean_[1]) / sigma_[1] : SpecFunc::Infinity;
    Scalar upper2 = finiteUpper3[2] ? (upper[2] - mean_[2]) / sigma_[2] : SpecFunc::Infinity;
    if (sigma_[0] == 0.0)
    {
      if ((finiteLower3[0] && lower[0] > mean_[0]) || (finiteUpper3[0] && upper[0] < mean_[0])) return 0.0;
      return DistFunc::pStudent2D(nu_, lower1, lower2, upper1, upper2, R_(1, 2));
    }
    if (sigma_[1] == 0.0)
    {
      if ((finiteLower3[1] && lower[1] > mean_[1]) || (finiteUpper3[1] && upper[1] < mean_[1])) return 0.0;
      return DistFunc::pStudent2D(nu_, lower0, lower2, upper0, upper2, R_(0, 2));
    }
    if (sigma_[2] == 0.0)
    {
      if ((finiteLower3[2] && lower[2] > mean_[2]) || (finiteUpper3[2] && upper[2] < mean_[2])) return 0.0;
      return DistFunc::pStudent2D(nu_, lower0, lower1, upper0, upper1, R_(0, 1));
    }
    return DistFunc::pStudent3D(nu_, lower0, lower1, lower2, upper0, upper1, upper2, R_(0, 1), R_(0, 2), R_(1, 2));
  }
  // For large dimension, use a quasi-Monte Carlo algorithm (Genz) or a sequential Monte Carlo algorithm (Ridgway)
  LOGWARN(OSS() << "Warning, in Student::computeProbability(), the dimension is large.");
  Point lowerBounds(interval.getLowerBound());
  Point upperBounds(interval.getUpperBound());
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (!finiteLower[i]) lowerBounds[i] = SpecFunc::LowestScalar;
    if (!finiteUpper[i]) upperBounds[i] = SpecFunc::MaxScalar;
  }
  const String algorithm(ResourceMap::GetAsString("Student-RectangularProbabilityAlgorithm"));
  if (algorithm == "Genz")
  {
    LOGWARN(OSS() << "We will use a quasi-Monte Carlo method (Genz algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Genz-DefaultSampleSize") << " Sobol' realizations.");
    return DistFunc::pStudentND(lowerBounds, upperBounds, mean_, cholesky_, nu_);
  }
  if (algorithm == "Ridgway")
  {
    LOGWARN(OSS() << "We will use a sequential Monte Carlo method (Ridgway algorithm) for the computation with " << ResourceMap::GetAsUnsignedInteger("Ridgway-DefaultParticleNumber") << " particles.");
    return DistFunc::pStudentOrthantND(lowerBounds, upperBounds, mean_, cholesky_, nu_);
  }
  throw InvalidArgumentException(HERE) << "Error: unknown rectangular probability algorithm=" << algorithm << ", expected Genz or Ridgway";
}

/* Compute the entropy of the distribution */
Scalar Student::computeEntropy() const
{
  const UnsignedInteger dimension = getDimension();
  // Degenerate dimensions give infinite entropy
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (sigma_[i] == 0.0) return SpecFunc::LowestScalar;
  // normalizationFactor_ == 1/\sqrt{|Det(\Sigma)|}
  // studentNormalizationFactor_ = SpecFunc::LogGamma(0.5 * dimension) - SpecFunc::LogBeta(0.5 * nu, 0.5 * dimension) - 0.5 * dimension * std::log(nu * M_PI)
  return 0.5 * (nu_ + dimension) * (SpecFunc::Psi(0.5 * (nu_ + dimension)) - SpecFunc::Psi(0.5 * nu_)) - std::log(normalizationFactor_) - studentNormalizationFactor_;
}

/* Get the PDFGradient of the distribution */
Point Student::computePDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();

  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point pdfGradient(2 * dimension + 1, 0.0);
  if (dimension == 1)
  {
    const Point ellipticalPDFGradient(EllipticalDistribution::computePDFGradient(point));
    const Scalar epsNu = 1e-3;
    pdfGradient[0] = (Student(nu_ + epsNu, mean_, sigma_, R_).computePDF(point) - Student(nu_ - epsNu, mean_, sigma_, R_).computePDF(point)) / (2.0 * epsNu);
    for (UnsignedInteger i = 0; i < 2 * dimension; ++i) pdfGradient[i + 1] = ellipticalPDFGradient[i];
    return pdfGradient;
  }
  else
    return DistributionImplementation::computePDFGradient(point);
}

/* Get the CDFGradient of the distribution */
Point Student::computeCDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();

  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (dimension == 1)
  {
    Point cdfGradient(3, 0.0);
    const Scalar x = point[0] - mean_[0];
    const Scalar eps = std::cbrt(ResourceMap::GetAsScalar("DistFunc-Precision"));
    const Scalar i2Eps = 0.5 / eps;
    cdfGradient[0] = (DistFunc::pStudent(nu_ + eps, x / sigma_[0]) - DistFunc::pStudent(nu_ - eps, x / sigma_[0])) * i2Eps;
    // Opposite sign for eps because x - eps = point[0] - (mu + eps)
    cdfGradient[1] = (DistFunc::pStudent(nu_, (x - eps) / sigma_[0]) - DistFunc::pStudent(nu_, (x + eps) / sigma_[0])) * i2Eps;
    cdfGradient[2] = (DistFunc::pStudent(nu_, x / (sigma_[0] + eps)) - DistFunc::pStudent(nu_, x / (sigma_[0] - eps))) * i2Eps;
    return cdfGradient;
  }
  else
    return DistributionImplementation::computeCDFGradient(point);
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1)
   For Student distribution, the conditional distribution is also Student, with mean and covariance
   such as:
   mean_cond = mean(x) + cov(x, y).cov(y, y)^(-1)(y - mean(y))
   cov_cond = cov(x, x) - cov(x, y).cov(y, y)^(-1)cov(x, y)
   This expression simplifies if we use the inverse of the Cholesky factor of the covariance matrix.
   See [Lebrun, Dutfoy, "Rosenblatt and Nataf transformation"]
   The number of degrees of freedom is modified according to nu_cond = nu + dim(cond)
*/
Scalar Student::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return 0.0;
  // Identify non-degenerate conditioning dimensions
  Bool hasDegenerate = false;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    if (sigma_[i] == 0.0)
    {
      hasDegenerate = true;
      break;
    }
  if (hasDegenerate)
  {
    Indices activeIndices;
    for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        if (std::abs(xcond[i] - mean_[i]) > SpecFunc::Precision) return 0.0;
      }
      else activeIndices.add(i);
    }
    const UnsignedInteger activeDim = activeIndices.getSize();
    if (activeDim == 0)
    {
      const Scalar z = (xj - mean_[conditioningDimension]) / sigma_[conditioningDimension];
      return std::exp(-0.5 * (nu_ + 1.0) * log1p(z * z / nu_) - SpecFunc::LogBeta(0.5, 0.5 * nu_)) / sigma_[conditioningDimension] / std::sqrt(nu_);
    }
    MatrixImplementation R_active(activeDim, activeDim);
    Point yCentered(activeDim);
    for (UnsignedInteger j = 0; j < activeDim; ++j)
    {
      const UnsignedInteger idx = activeIndices[j];
      yCentered[j] = xcond[idx] - mean_[idx];
      for (UnsignedInteger k = 0; k <= j; ++k)
      {
        const UnsignedInteger kdx = activeIndices[k];
        Scalar r = 0.0;
        const UnsignedInteger maxS = std::min(idx, kdx);
        for (UnsignedInteger s = 0; s <= maxS; ++s)
          r += cholesky_(idx, s) * cholesky_(kdx, s);
        R_active(j, k) = r;
        R_active(k, j) = r;
      }
    }
    const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
    const Scalar nuCond = nu_ + activeDim;
    MatrixImplementation cholYFactor = R_active.computeCholesky();
    const Point zActive(cholYFactor.solveLinearSystemTri(yCentered));
    Scalar sigmaCond = std::sqrt((nu_ + zActive.normSquare()) / nuCond) * sigmaRos;
    Scalar meanRos = mean_[conditioningDimension];
    for (UnsignedInteger j = 0; j < activeDim; ++j)
      meanRos += cholesky_(conditioningDimension, activeIndices[j]) * zActive[j];
    const Scalar z = (xj - meanRos) / sigmaCond;
    return std::exp(-0.5 * (nuCond + 1.0) * log1p(z * z / nuCond) - SpecFunc::LogBeta(0.5, 0.5 * nuCond)) / sigmaCond / std::sqrt(nuCond);
  }
  // Special case for no conditioning or independent copula
  if (conditioningDimension == 0)
  {
    const Scalar z = (xj - mean_[conditioningDimension]) / sigma_[conditioningDimension];
    return std::exp(-0.5 * (nu_ + 1.0) * log1p(z * z / nu_) - SpecFunc::LogBeta(0.5, 0.5 * nu_)) / sigma_[conditioningDimension] / std::sqrt(nu_);
  }
  // General case
  // Extract the Cholesky factor of the covariance of Y
  MatrixImplementation cholY(conditioningDimension, conditioningDimension);
  UnsignedInteger start = 0;
  UnsignedInteger stop = conditioningDimension;
  UnsignedInteger shift = 0;
  Point yCentered(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    yCentered[i] = xcond[i] - mean_[i];
    std::copy(cholesky_.getImplementation()->begin() + start, cholesky_.getImplementation()->begin() + stop, cholY.begin() + shift);
    start += dimension_ + 1;
    stop += dimension_;
    shift += conditioningDimension + 1;
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  const Scalar nuCond = nu_ + conditioningDimension;
  const Point z(cholY.solveLinearSystemTri(yCentered));
  Scalar sigmaCond = std::sqrt((nu_ + z.normSquare()) / nuCond) * sigmaRos;
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  const Scalar scaledX = (xj - meanRos) / sigmaCond;
  Scalar value = std::exp(-0.5 * (nuCond + 1.0) * log1p(scaledX * scaledX / nuCond) - SpecFunc::LogBeta(0.5, 0.5 * nuCond)) / sigmaCond / std::sqrt(nuCond);
  return value;
}

Point Student::computeSequentialConditionalPDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional PDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  Point result(dimension_);
  // Waiting for a better implementation
  Point y(0);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    const Scalar xI = x[i];
    result[i] = computeConditionalPDF(xI, y);
    y.add(xI);
  }
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Student::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return (xj >= mean_[conditioningDimension] ? 1.0 : 0.0);
  // Identify non-degenerate conditioning dimensions
  Bool hasDegenerate = false;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    if (sigma_[i] == 0.0)
    {
      hasDegenerate = true;
      break;
    }
  if (hasDegenerate)
  {
    Indices activeIndices;
    for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        if (std::abs(xcond[i] - mean_[i]) > SpecFunc::Precision) return (xj >= mean_[conditioningDimension] ? 1.0 : 0.0);
      }
      else activeIndices.add(i);
    }
    const UnsignedInteger activeDim = activeIndices.getSize();
    if (activeDim == 0)
      return DistFunc::pStudent(nu_, (xj - mean_[conditioningDimension]) / sigma_[conditioningDimension]);
    MatrixImplementation R_active(activeDim, activeDim);
    Point yCentered(activeDim);
    for (UnsignedInteger j = 0; j < activeDim; ++j)
    {
      const UnsignedInteger idx = activeIndices[j];
      yCentered[j] = xcond[idx] - mean_[idx];
      for (UnsignedInteger k = 0; k <= j; ++k)
      {
        const UnsignedInteger kdx = activeIndices[k];
        Scalar r = 0.0;
        const UnsignedInteger maxS = std::min(idx, kdx);
        for (UnsignedInteger s = 0; s <= maxS; ++s)
          r += cholesky_(idx, s) * cholesky_(kdx, s);
        R_active(j, k) = r;
        R_active(k, j) = r;
      }
    }
    const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
    const Scalar nuCond = nu_ + activeDim;
    MatrixImplementation cholYFactor = R_active.computeCholesky();
    const Point zActive(cholYFactor.solveLinearSystemTri(yCentered));
    Scalar sigmaCond = std::sqrt((nu_ + zActive.normSquare()) / nuCond) * sigmaRos;
    Scalar meanRos = mean_[conditioningDimension];
    for (UnsignedInteger j = 0; j < activeDim; ++j)
      meanRos += cholesky_(conditioningDimension, activeIndices[j]) * zActive[j];
    return DistFunc::pStudent(nuCond, (xj - meanRos) / sigmaCond);
  }
  // Special case for no conditioning or independent copula
  if (conditioningDimension == 0)
    return DistFunc::pStudent(nu_, (xj - mean_[conditioningDimension]) / sigma_[conditioningDimension]);
  // General case
  // Extract the Cholesky factor of the covariance of Y
  MatrixImplementation cholY(conditioningDimension, conditioningDimension);
  UnsignedInteger start = 0;
  UnsignedInteger stop = conditioningDimension;
  UnsignedInteger shift = 0;
  Point yCentered(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    yCentered[i] = xcond[i] - mean_[i];
    std::copy(cholesky_.getImplementation()->begin() + start, cholesky_.getImplementation()->begin() + stop, cholY.begin() + shift);
    start += dimension_ + 1;
    stop += dimension_;
    shift += conditioningDimension + 1;
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  const Scalar nuCond = nu_ + conditioningDimension;
  const Point z(cholY.solveLinearSystemTri(yCentered));
  Scalar sigmaCond = std::sqrt((nu_ + z.normSquare()) / nuCond) * sigmaRos;
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  return DistFunc::pStudent(nuCond, (xj - meanRos) / sigmaCond);
}


Point Student::computeSequentialConditionalCDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional CDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  Point result(dimension_);
  // Waiting for a better implementation
  Point y(0);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    const Scalar xI = x[i];
    result[i] = computeConditionalCDF(xI, y);
    y.add(xI);
  }
  return result;
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
Scalar Student::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q=" << p << " outside of [0, 1]";
  // Degenerate conditional dimension: Dirac at mean_[conditioningDimension]
  if (sigma_[conditioningDimension] == 0.0) return mean_[conditioningDimension];
  // Identify non-degenerate conditioning dimensions
  Bool hasDegenerate = false;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    if (sigma_[i] == 0.0)
    {
      hasDegenerate = true;
      break;
    }
  if (hasDegenerate)
  {
    Indices activeIndices;
    for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    {
      if (sigma_[i] == 0.0)
      {
        if (std::abs(xcond[i] - mean_[i]) > SpecFunc::Precision) return mean_[conditioningDimension];
      }
      else activeIndices.add(i);
    }
    const UnsignedInteger activeDim = activeIndices.getSize();
    if (activeDim == 0) return mean_[conditioningDimension] + sigma_[conditioningDimension] * DistFunc::qStudent(nu_, p);
    MatrixImplementation R_active(activeDim, activeDim);
    Point yCentered(activeDim);
    for (UnsignedInteger j = 0; j < activeDim; ++j)
    {
      const UnsignedInteger idx = activeIndices[j];
      yCentered[j] = xcond[idx] - mean_[idx];
      for (UnsignedInteger k = 0; k <= j; ++k)
      {
        const UnsignedInteger kdx = activeIndices[k];
        Scalar r = 0.0;
        const UnsignedInteger maxS = std::min(idx, kdx);
        for (UnsignedInteger s = 0; s <= maxS; ++s)
          r += cholesky_(idx, s) * cholesky_(kdx, s);
        R_active(j, k) = r;
        R_active(k, j) = r;
      }
    }
    const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
    const Scalar nuCond = nu_ + activeDim;
    MatrixImplementation cholYFactor = R_active.computeCholesky();
    const Point zActive(cholYFactor.solveLinearSystemTri(yCentered));
    Scalar sigmaCond = std::sqrt((nu_ + zActive.normSquare()) / nuCond) * sigmaRos;
    Scalar meanRos = mean_[conditioningDimension];
    for (UnsignedInteger j = 0; j < activeDim; ++j)
      meanRos += cholesky_(conditioningDimension, activeIndices[j]) * zActive[j];
    return meanRos + sigmaCond * DistFunc::qStudent(nuCond, p);
  }
  // Special case when no contitioning or independent copula
  if (conditioningDimension == 0) return mean_[0] + sigma_[0] * DistFunc::qStudent(nu_, p);
  // General case
  // Extract the Cholesky factor of the covariance of Y
  MatrixImplementation cholY(conditioningDimension, conditioningDimension);
  UnsignedInteger start = 0;
  UnsignedInteger stop = conditioningDimension;
  UnsignedInteger shift = 0;
  Point yCentered(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    yCentered[i] = xcond[i] - mean_[i];
    std::copy(cholesky_.getImplementation()->begin() + start, cholesky_.getImplementation()->begin() + stop, cholY.begin() + shift);
    start += dimension_ + 1;
    stop += dimension_;
    shift += conditioningDimension + 1;
  }
  const Scalar sigmaRos = cholesky_(conditioningDimension, conditioningDimension);
  const Scalar nuCond = nu_ + conditioningDimension;
  const Point z(cholY.solveLinearSystemTri(yCentered));
  Scalar sigmaCond = std::sqrt((nu_ + z.normSquare()) / nuCond) * sigmaRos;
  Scalar meanRos = mean_[conditioningDimension];
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
    meanRos += cholesky_(conditioningDimension, i) * z[i];
  return meanRos + sigmaCond * DistFunc::qStudent(nuCond, p);
}

Point Student::computeSequentialConditionalQuantile(const Point & q) const
{
  // Waiting for a better implementation
  return EllipticalDistribution::computeSequentialConditionalQuantile(q);
}

/* Get the i-th marginal distribution */
Distribution Student::getMarginal(const UnsignedInteger i) const
{
  if (i >= getDimension()) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  // Special case for dimension 1
  if (getDimension() == 1) return clone();
  // General case
  const CorrelationMatrix R(1);
  const Point sigma(1, sigma_[i]);
  const Point mean(1, mean_[i]);
  Student::Implementation marginal(new Student(nu_, mean, sigma, R));
  marginal->setDescription(Description(1, getDescription()[i]));
  return marginal;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution Student::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  // Special case for dimension 1
  if (dimension == 1) return clone();
  // General case
  const UnsignedInteger outputDimension = indices.getSize();
  CorrelationMatrix R(outputDimension);
  // Extract the correlation matrix, the marginal standard deviations and means
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
  {
    const UnsignedInteger index_i = indices[i];
    for (UnsignedInteger j = 0; j <= i; ++ j)
      R(i, j) = R_(index_i, indices[j]);
  }
  Student::Implementation marginal(new Student(nu_, mean_.select(indices), sigma_.select(indices), R));
  marginal->setDescription(getDescription().select(indices));
  return marginal;
}

/* Compute the radial distribution CDF */
Scalar Student::computeRadialDistributionCDF(const Scalar radius,
    const Bool tail) const
{
  const Scalar r2 = radius * radius;
  return DistFunc::pBeta(0.5 * getDimension(), 0.5 * nu_, r2 / (nu_ + r2), tail);
}

/* Get the mean of the distribution */
Point Student::getMean() const
{
  if (!(nu_ > 1.0)) throw NotDefinedException(HERE) << "Student mean is defined only for nu > 1, here nu=" << nu_;
  return EllipticalDistribution::getMean();
}

/* Get the standard deviation of the distribution */
Point Student::getStandardDeviation() const
{
  if (!(nu_ > 2.0)) throw NotDefinedException(HERE) << "Student standard deviation is defined only for nu > 2, here nu=" << nu_;
  return EllipticalDistribution::getStandardDeviation();
}

/* Get the skewness of the distribution */
Point Student::getSkewness() const
{
  if (!(nu_ > 3.0)) throw NotDefinedException(HERE) << "Student skewness is defined only for nu > 3, here nu=" << nu_;
  return Point(getDimension(), 0.0);
}

/* Get the kurtosis of the distribution */
Point Student::getKurtosis() const
{
  if (!(nu_ > 4.0)) throw NotDefinedException(HERE) << "Student kurtosis is defined only for nu > 4, here nu=" << nu_;
  return Point(getDimension(), 3.0 + 6.0 / (nu_ - 4.0));
}

/* Get the covariance of the distribution */
CovarianceMatrix Student::getCovariance() const
{
  if (!(nu_ > 2.0)) throw NotDefinedException(HERE) << "Student covariance is defined only for nu > 2, here nu=" << nu_;
  return EllipticalDistribution::getCovariance();
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution Student::getStandardRepresentative() const
{
  Student standard(nu_, getDimension());
  standard.setDescription(getDescription());
  return standard;
}

/* Parameters value and description accessor */
Student::PointWithDescriptionCollection Student::getParametersCollection() const
{
  // First, get the parameters of the underlying elliptical distribution, it means mu, sigma and R
  PointWithDescriptionCollection parameters(EllipticalDistribution::getParametersCollection());
  // We get a collection of PointWithDescription, we append the value of nu at the beginning of each PointWithDescription
  const UnsignedInteger size = parameters.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const PointWithDescription ellipticalParameterI(parameters[i]);
    const Description ellipticalDescriptionI(ellipticalParameterI.getDescription());
    const UnsignedInteger ellipticalParameterIDimension = ellipticalParameterI.getDimension();
    PointWithDescription parameterI(ellipticalParameterIDimension + 1);
    Description descriptionI(ellipticalParameterIDimension + 1);
    parameterI[0] = nu_;
    descriptionI[0] = "nu";
    for (UnsignedInteger j = 0; j < ellipticalParameterIDimension; ++j)
    {
      parameterI[j + 1] = ellipticalParameterI[j];
      descriptionI[j + 1] = ellipticalDescriptionI[j];
    }
    parameterI.setDescription(descriptionI);
    parameters[i] = parameterI;
  }
  return parameters;
}

void Student::setParametersCollection(const PointCollection & parametersCollection)
{
  const UnsignedInteger size = parametersCollection.getSize();
  if (size == 0) throw InvalidArgumentException(HERE) << "Error: empty parameters collection";
  const UnsignedInteger dimension = size > 1 ? size - 1 : size;
  if (dimension == 0) throw InvalidArgumentException(HERE) << "Error: empty parameters collection";
  if (dimension == 1)
  {
    if (size != 1) throw InvalidArgumentException(HERE) << "Error: invalid parameters collection size " << size << ", expected 1 for dimension 1";
    if (parametersCollection[0].getDimension() != 3) throw InvalidArgumentException(HERE) << "Error: invalid marginal parameter dimension at index 0, expected 3, got " << parametersCollection[0].getDimension();
    *this = Student(parametersCollection[0][0], parametersCollection[0][1], parametersCollection[0][2]);
  }
  else
  {
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      if (parametersCollection[i].getDimension() != 3) throw InvalidArgumentException(HERE) << "Error: invalid marginal parameter dimension at index " << i << ", expected 3, got " << parametersCollection[i].getDimension();
    }
    const UnsignedInteger dependenceDimension = dimension * (dimension - 1) / 2;
    if (parametersCollection[size - 1].getDimension() != dependenceDimension + 1) throw InvalidArgumentException(HERE) << "Error: invalid dependence parameter dimension, expected " << dependenceDimension + 1 << ", got " << parametersCollection[size - 1].getDimension();
    const Scalar nu = parametersCollection[0][0];
    Point mean(dimension);
    Point sigma(dimension);
    CorrelationMatrix R(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      mean[i] = parametersCollection[i][1];
      sigma[i] = parametersCollection[i][2];
    }
    UnsignedInteger parameterIndex = 1;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      for (UnsignedInteger j = 0; j < i; ++j)
      {
        R(i, j) = parametersCollection[size - 1][parameterIndex];
        ++parameterIndex;
      }
    }
    *this = Student(nu, mean, sigma, R);
  }
}


/* Parameters value accessor */
Point Student::getParameter() const
{
  Point point(1, nu_);
  point.add(EllipticalDistribution::getParameter());
  return point;
}

void Student::setParameter(const Point & parameter)
{
  // N = 2*d+((d-1)*d)/2+1
  const UnsignedInteger size = parameter.getSize();
  Scalar dimReal = 0.5 * std::sqrt(1.0 + 8.0 * size) - 1.5;
  if (dimReal != round(dimReal)) throw InvalidArgumentException(HERE) << "Error: invalid parameter number for Student";
  const UnsignedInteger dimension = dimReal;
  const Scalar nu = parameter[0];

  if (dimension == 1)
  {
    *this = Student(nu, parameter[1], parameter[2]);
  }
  else
  {
    Point mean(dimension);
    Point sigma(dimension);
    CorrelationMatrix R(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++ i)
    {
      mean[i] = parameter[2 * i + 1];
      sigma[i] = parameter[2 * i + 2];
    }
    UnsignedInteger parameterIndex = 2 * dimension + 1;
    for (UnsignedInteger i = 0; i < dimension; ++ i)
    {
      for (UnsignedInteger j = 0; j < i; ++ j)
      {
        R(i, j) = parameter[parameterIndex];
        ++ parameterIndex;
      }
    }
    *this = Student(nu, mean, sigma, R);
  }
}

/* Parameters description accessor */
Description Student::getParameterDescription() const
{
  Description description(1, "nu");
  description.add(EllipticalDistribution::getParameterDescription());
  return description;
}

/* Nu accessor */
void Student::setNu(const Scalar nu)
{
  if (!(nu > 0.0)) throw InvalidArgumentException(HERE) << "Error: nu must be positive, here nu=" << nu;
  if (nu <= 2.0) LOGWARN(OSS() << "As nu <= 2, the covariance of the distribution will not be defined");
  const UnsignedInteger dimension = getDimension();
  nu_ = nu;
  // Only set the covarianceScalingFactor if nu > 0, else its value is -1.0
  if (nu > 2.0) covarianceScalingFactor_ = nu_ / (nu_ - 2.0);
  /* The prefactor Gamma((nu + dimension) / 2) / Gamma(nu / 2) is a difference
     of two log Gammas of magnitude nu log(nu) / 2, so evaluating it as such
     cancels: the relative error of the factor reaches 7.3e-8 at nu = 1e8 and
     8.6e-4 at nu = 1e12 in dimension two.  Writing it as Gamma(dimension / 2)
     / Beta(nu / 2, dimension / 2) removes the cancellation, and LogBeta
     evaluates that ratio without one.  In an even dimension the ratio is the
     exact product of the dimension / 2 terms nu / 2, nu / 2 + 1, ...,
     nu / 2 + dimension / 2 - 1, and the factor then carries no error at all. */
  studentNormalizationFactor_ = SpecFunc::LogGamma(0.5 * dimension) - SpecFunc::LogBeta(0.5 * nu, 0.5 * dimension) - 0.5 * dimension * std::log(nu * M_PI);
  computeRange();
}

/* Tell if the distribution has independent copula */
Bool Student::hasIndependentCopula() const
{
  // A multivariate Student distribution never has an independent copula
  return getDimension() == 1;
}

/* Nu accessor */
Scalar Student::getNu() const
{
  return nu_;
}

/* Quantile computation for dimension=1 */
Scalar Student::computeScalarQuantile(const Scalar prob,
                                      const Bool tail) const
{
  if (dimension_ != 1) throw InvalidDimensionException(HERE) << "Error: the method computeScalarQuantile is only defined for 1D distributions";
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  if (sigma_[0] == 0.0) return mean_[0];
  if (tail ? (prob >= 1.0 - SpecFunc::ScalarEpsilon) : (prob <= SpecFunc::ScalarEpsilon)) return - SpecFunc::Infinity;
  return mean_[0] + sigma_[0] * DistFunc::qStudent(nu_, prob, tail);
}

/* Method save() stores the object through the StorageManager */
void Student::save(Advocate & adv) const
{
  EllipticalDistribution::save(adv);
  adv.saveAttribute( "nu_", nu_ );
  adv.saveAttribute( "studentNormalizationFactor_", studentNormalizationFactor_ );
}

/* Method load() reloads the object from the StorageManager */
void Student::load(Advocate & adv)
{
  EllipticalDistribution::load(adv);
  adv.loadAttribute( "nu_", nu_ );
  adv.loadAttribute( "studentNormalizationFactor_", studentNormalizationFactor_ );
  computeRange();
}




END_NAMESPACE_OPENTURNS
