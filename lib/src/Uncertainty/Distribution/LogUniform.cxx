//                                               -*- C++ -*-
/**
 *  @brief The LogUniform distribution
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
#include "openturns/SpecFunc.hxx"
#include "openturns/LogUniform.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Exception.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(LogUniform)

static const Factory<LogUniform> Factory_LogUniform;

/* Default constructor */
LogUniform::LogUniform()
  : DistributionImplementation()
  , aLog_(-1.0)
  , bLog_(1.0)
  , a_(std::exp(-1.0))
  , b_(std::exp(1.0))
{
  setName( "LogUniform" );
  setDimension( 1 );
  computeRange();
}

/* Parameters constructor */
LogUniform::LogUniform(const Scalar aLog,
                       const Scalar bLog)
  : DistributionImplementation()
  , aLog_(aLog)
  , bLog_(bLog)
  , a_(std::exp(aLog_))
  , b_(std::exp(bLog_))
{
  if (!(bLog > aLog)) throw InvalidArgumentException(HERE) << "Error the lower bound aLog of a LogUniform distribution must be lesser than its upper bound bLog, here aLog=" << aLog << " bLog=" << bLog;
  setName( "LogUniform" );
  setDimension( 1 );
  computeRange();
}

/* Comparison operator */
Bool LogUniform::operator ==(const LogUniform & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (aLog_ == other.aLog_) && (bLog_ == other.bLog_);
}

Bool LogUniform::equals(const DistributionImplementation & other) const
{
  const LogUniform* p_other = dynamic_cast<const LogUniform*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String LogUniform::__repr__() const
{
  OSS oss(true);
  oss << "class=" << LogUniform::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " aLog=" << aLog_
      << " bLog=" << bLog_
      << " a=" << a_
      << " b=" << b_;
  return oss;
}

String LogUniform::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(aLog = " << aLog_ << ", bLog = " << bLog_ << ")";
  return oss;
}

/* Virtual constructor */
LogUniform * LogUniform::clone() const
{
  return new LogUniform(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void LogUniform::computeRange()
{
  setRange(Interval(a_, b_));
}


/* Get one realization of the distribution */
Point LogUniform::getRealization() const
{
  return Point(1, std::exp(aLog_ + (bLog_ - aLog_) * RandomGenerator::Generate()));
}


/* Get the DDF of the distribution */
Point LogUniform::computeDDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if ((x <= a_) || (x > b_)) return Point(1, 0.0);
  return Point(1, -1.0 / (x * x * (bLog_ - aLog_)));
}


/* Get the PDF of the distribution */
Scalar LogUniform::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if ((x < a_) || (x > b_)) return 0.0;
  return 1.0 / (x * (bLog_ - aLog_));
}


/* Get the CDF of the distribution */
Scalar LogUniform::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if (x <= a_) return 0.0;
  if (x >= b_)  return 1.0;
  return (std::log(x) - aLog_) / (bLog_ - aLog_);
}

Scalar LogUniform::computeComplementaryCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar x = point[0];
  if (x <= a_) return 1.0;
  if (x > b_)  return 0.0;
  return (bLog_ - std::log(x)) / (bLog_ - aLog_);
}

/* Compute the entropy of the distribution */
Scalar LogUniform::computeEntropy() const
{
  return std::log(bLog_ - aLog_) + 0.5 * (aLog_ + bLog_);
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex LogUniform::computeCharacteristicFunction(const Scalar x) const
{
  Complex result;
  if (std::abs(x) <= 1.0e-8 * (b_ - a_)) result = Complex(1.0, (b_ - a_) * x / (bLog_ - aLog_));
  else
  {
    result = (SpecFunc::Ei(Complex(0.0, x * b_)) - SpecFunc::Ei(Complex(0.0, x * a_))) / (bLog_ - aLog_);
  }
  return result;
}

/* Get the PDFGradient of the distribution */
Point LogUniform::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  Point pdfGradient(2, 0.0);
  const Scalar x = point[0];
  if ((x < a_) || (x > b_)) return pdfGradient;
  const Scalar value = computePDF(point) / (bLog_ - aLog_);
  pdfGradient[0] = value;
  pdfGradient[1] = -value;
  return pdfGradient;
}

/* Get the CDFGradient of the distribution */
Point LogUniform::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  Point cdfGradient(2, 0.0);
  const Scalar x = point[0];
  if ((x <= a_) || (x > b_)) return cdfGradient;
  const Scalar denominator = std::pow(bLog_ - aLog_, 2);
  const Scalar logX = std::log(x);
  cdfGradient[0] = (logX - bLog_) / denominator;
  cdfGradient[1] = (aLog_ - logX) / denominator;
  return cdfGradient;
}

/* Get the quantile of the distribution */
Scalar LogUniform::computeScalarQuantile(const Scalar prob,
    const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  if (tail) return std::exp(bLog_ - prob * (bLog_ - aLog_));
  return std::exp(aLog_ + prob * (bLog_ - aLog_));
}

/* Compute the mean of the distribution */
void LogUniform::computeMean() const
{
  // (b - a) / (bLog - aLog), without the cancellation in b - a for narrow ranges
  const Scalar width = bLog_ - aLog_;
  mean_ = Point(1, -b_ * std::expm1(-width) / width);
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point LogUniform::getStandardDeviation() const
{
  return Point(1, std::sqrt(getCovariance()(0, 0)));
}

/* Compute d = t coth(t) - 1 and r = t^2/d - 3 for t > 0, without cancellation.
   The mean, variance, skewness and kurtosis have short expressions in d and r,
   where t is half the width of the log-range. */
static void ComputeCothTerms(const Scalar halfWidth,
                             Scalar & cothMinusOne,
                             Scalar & tailRatio)
{
  if (!(halfWidth < 4.0))
  {
    // Here d >= 3, so that the definitions are accurate. Divide first in r to
    // avoid an overflow of t^2.
    cothMinusOne = halfWidth / std::tanh(halfWidth) - 1.0;
    tailRatio = (halfWidth / cothMinusOne) * halfWidth - 3.0;
    return;
  }
  // d and r satisfy cancellation-free doubling identities:
  //   d(2u) = d(u) + u^2/(1 + d(u)),
  //   r(2u) = (r(u) + 9 d(u) + 4 r(u) d(u))/(4 + r(u) + d(u)).
  // Reduce t by exact powers of two to u <= 0.2, evaluate d(u) and r(u) with
  // the six-level Lambert continued fraction
  //   d(u) = u^2/(3 + r(u)), r(u) = u^2/(5 + u^2/(7 + ... + u^2/13)),
  // then double back to t. All recurrences only involve nonnegative terms.
  Scalar reducedHalfWidth = halfWidth;
  UnsignedInteger doublingCount = 0;
  while (reducedHalfWidth > 0.2)
  {
    reducedHalfWidth *= 0.5;
    ++doublingCount;
  }
  const Scalar reducedSquared = reducedHalfWidth * reducedHalfWidth;
  tailRatio = reducedSquared / 13.0;
  tailRatio = reducedSquared / (11.0 + tailRatio);
  tailRatio = reducedSquared / (9.0 + tailRatio);
  tailRatio = reducedSquared / (7.0 + tailRatio);
  tailRatio = reducedSquared / (5.0 + tailRatio);
  cothMinusOne = reducedSquared / (3.0 + tailRatio);
  Scalar currentHalfWidth = reducedHalfWidth;
  for (UnsignedInteger step = 0; step < doublingCount; ++step)
  {
    const Scalar nextCothMinusOne = cothMinusOne + currentHalfWidth * currentHalfWidth / (1.0 + cothMinusOne);
    const Scalar nextTailRatio = (tailRatio + 9.0 * cothMinusOne + 4.0 * tailRatio * cothMinusOne) / (4.0 + tailRatio + cothMinusOne);
    cothMinusOne = nextCothMinusOne;
    tailRatio = nextTailRatio;
    currentHalfWidth *= 2.0;
  }
}

/* Get the skewness of the distribution */
Point LogUniform::getSkewness() const
{
  // With d and r as in ComputeCothTerms, the third central moment is
  // mean^3 d (d + r/3) and the variance is mean^2 d. Both terms of the sum are
  // positive, so that no digits are lost for narrow ranges.
  const Scalar width = bLog_ - aLog_;
  // Leading term of the Taylor series, exact to double precision here. It
  // avoids 0/0 when width^2 underflows.
  if (width < 1.0e-8) return Point(1, std::sqrt(3.0) / 5.0 * width);
  Scalar cothMinusOne = 0.0;
  Scalar tailRatio = 0.0;
  ComputeCothTerms(0.5 * width, cothMinusOne, tailRatio);
  return Point(1, (cothMinusOne + tailRatio / 3.0) / std::sqrt(cothMinusOne));
}

/* Get the kurtosis of the distribution */
Point LogUniform::getKurtosis() const
{
  // Kurtosis is invariant under translation and positive scaling: work on the
  // symmetric log-range [-width/2, width/2], where width = bLog - aLog > 0.
  // Split the computation into regimes following the numerical-stability rules
  // introduced in #3469 (see the "Numerical stability and double precision"
  // section of .agents/skills/openturns-conventions/SKILL.md): Taylor series
  // near zero, continued fraction in the intermediate range and raw moments in
  // the tail. The relative error is below 50 ulp in double precision.
  const Scalar width = bLog_ - aLog_;
  if (width <= 0.35)
  {
    // Six-term Taylor expansion of the kurtosis as a function of width,
    // evaluated by Horner's scheme. The omitted width^12 term contributes less
    // than 10 ulp at the largest argument width = 0.35.
    const Scalar widthSquared = width * width;
    const Scalar kurtosis = 9.0 / 5.0 + widthSquared * (23.0 / 175.0 + widthSquared * (-3.0 / 1750.0 + widthSquared * (443.0 / 12127500.0 + widthSquared * (-1093.0 / 1261260000.0 + widthSquared * (1047.0 / 49049000000.0)))));
    return Point(1, kurtosis);
  }
  if (width < 8.0)
  {
    const Scalar halfWidth = 0.5 * width;
    Scalar cothMinusOne = 0.0;
    Scalar tailRatio = 0.0;
    ComputeCothTerms(halfWidth, cothMinusOne, tailRatio);
    const Scalar halfWidthSquared = halfWidth * halfWidth;
    const Scalar numerator = 3.0 * cothMinusOne * cothMinusOne * cothMinusOne - 3.0 * cothMinusOne * cothMinusOne + 3.0 * halfWidthSquared * cothMinusOne - halfWidthSquared * tailRatio / (3.0 + tailRatio);
    return Point(1, numerator / (3.0 * cothMinusOne) / cothMinusOne);
  }
  // For wide ranges the raw moments are accurate and avoid the overflow of the
  // unscaled closed forms. Divide by the variance in two steps so that extreme
  // widths remain representable.
  const Scalar m1 = -std::expm1(-width) / width;
  const Scalar m2 = -std::expm1(-2.0 * width) / 2.0 / width;
  const Scalar m3 = -std::expm1(-3.0 * width) / 3.0 / width;
  const Scalar m4 = -std::expm1(-4.0 * width) / 4.0 / width;
  const Scalar variance = m2 - m1 * m1;
  const Scalar fourthMoment = m4 - 4.0 * m1 * m3 + 6.0 * m1 * m1 * m2 - 3.0 * m1 * m1 * m1 * m1;
  return Point(1, (fourthMoment / variance) / variance);
}

/* Compute the covariance of the distribution */
void LogUniform::computeCovariance() const
{
  covariance_ = CovarianceMatrix(1);
  // The variance is mean^2 d, with d as in ComputeCothTerms
  const Scalar mean = getMean()[0];
  Scalar cothMinusOne = 0.0;
  Scalar tailRatio = 0.0;
  ComputeCothTerms(0.5 * (bLog_ - aLog_), cothMinusOne, tailRatio);
  covariance_(0, 0) = mean * cothMinusOne * mean;
  isAlreadyComputedCovariance_ = true;
}

/* Parameters value accessor */
Point LogUniform::getParameter() const
{
  Point point(2);
  point[0] = aLog_;
  point[1] = bLog_;
  return point;
}

void LogUniform::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 2) throw InvalidArgumentException(HERE) << "Error: expected 2 values, got " << parameter.getSize();
  *this = LogUniform(parameter[0], parameter[1]);
}

/* Parameters description accessor */
Description LogUniform::getParameterDescription() const
{
  Description description(2);
  description[0] = "aLog";
  description[1] = "bLog";
  return description;
}

/* A accessor */
void LogUniform::setALog(const Scalar aLog)
{
  if (std::isnan(aLog)) throw InvalidArgumentException(HERE) << "ALog MUST not be NaN";
  if (aLog != aLog_)
  {
    aLog_ = aLog;
    a_ = std::exp(aLog_);
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    computeRange();
  }
}

Scalar LogUniform::getALog() const
{
  return aLog_;
}


/* B accessor */
void LogUniform::setBLog(const Scalar bLog)
{
  if (std::isnan(bLog)) throw InvalidArgumentException(HERE) << "BLog MUST not be NaN";
  if (bLog != bLog_)
  {
    bLog_ = bLog;
    b_ = std::exp(bLog);
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    computeRange();
  }
}

Scalar LogUniform::getBLog() const
{
  return bLog_;
}

/* Method save() stores the object through the StorageManager */
void LogUniform::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "aLog_", aLog_ );
  adv.saveAttribute( "bLog_", bLog_ );
  adv.saveAttribute( "a_", a_ );
  adv.saveAttribute( "b_", b_ );
}

/* Method load() reloads the object from the StorageManager */
void LogUniform::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "aLog_", aLog_ );
  adv.loadAttribute( "bLog_", bLog_ );
  adv.loadAttribute( "a_", a_ );
  adv.loadAttribute( "b_", b_ );
  computeRange();
}

END_NAMESPACE_OPENTURNS
