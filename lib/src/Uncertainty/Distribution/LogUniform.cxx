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
#include <algorithm>
#include <cmath>
#include <limits>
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
  return std::exp(computeLogCharacteristicFunction(x));
}

/* Get the logarithm of the characteristic function of the distribution */
Complex LogUniform::computeLogCharacteristicFunction(const Scalar x) const
{
  if (x == 0.0) return Complex(0.0);
  const Scalar logWidth = bLog_ - aLog_;
  if (logWidth <= 1.0e-2)
  {
    // Centered narrow-support expansion: set y = c exp(s), s in [-h, h], so
    // the characteristic function is the average of exp(i p exp(s)) with
    // p = x c.  Endpoint Ei differences lose O(1 / logWidth) precision here.
    const Scalar halfLogWidth = 0.5 * logWidth;
    const Scalar centerValue = std::sqrt(a_) * std::sqrt(b_);
    const Scalar centerPhase = x * centerValue;
    if (std::isfinite(centerPhase))
    {
      Complex value(0.0);
      const Scalar maximumDetuning = std::abs(centerPhase) * std::expm1(halfLogWidth);
      if (maximumDetuning <= 0.5)
      {
        // Below half a radian of detuning the integrand is non-oscillatory,
        // and the eight-point Gauss-Legendre rule reaches double precision.
        static const Scalar nodes[8] = {
          -0.96028985649753623168356086856947,
          -0.79666647741362673959155393647583,
          -0.52553240991632898581773904918925,
          -0.18343464249564980493947614236018,
           0.18343464249564980493947614236018,
           0.52553240991632898581773904918925,
           0.79666647741362673959155393647583,
           0.96028985649753623168356086856947};
        static const Scalar weights[8] = {
          0.10122853629037625915253135430996,
          0.22238103445337447054435599442624,
          0.31370664587788728733796220198660,
          0.36268378337836198296515044927720,
          0.36268378337836198296515044927720,
          0.31370664587788728733796220198660,
          0.22238103445337447054435599442624,
          0.10122853629037625915253135430996};
        Complex average(0.0);
        Complex centeredCorrection(0.0);
        for (UnsignedInteger i = 0; i < 8; ++i)
        {
          const Scalar detuning = centerPhase * std::expm1(halfLogWidth * nodes[i]);
          const Scalar sineHalfDetuning = std::sin(0.5 * detuning);
          average += weights[i] * Complex(std::cos(detuning), std::sin(detuning));
          // cos(detuning) - 1 = -2 sin^2(detuning / 2), which keeps the
          // small real correction when the full CF rounds to one.
          centeredCorrection += weights[i] * Complex(-2.0 * sineHalfDetuning * sineHalfDetuning,
                                                    std::sin(detuning));
        }
        average *= 0.5;
        centeredCorrection *= 0.5;
        value = Complex(std::cos(centerPhase), std::sin(centerPhase)) * average;
        if (std::abs(value - 1.0) < 0.5)
        {
          const Complex logValue = SpecFunc::Log1p(value - 1.0);
          const Scalar correctionReal = centeredCorrection.real();
          const Scalar correctionImag = centeredCorrection.imag();
          // |exp(i centerPhase) average| = |average| = |1 + centeredCorrection|.
          const Scalar logModulus = 0.5 * std::log1p(2.0 * correctionReal
                                                     + correctionReal * correctionReal
                                                     + correctionImag * correctionImag);
          return Complex(logModulus, logValue.imag());
        }
      }
      else
      {
        // Integration by parts gives an inverse-power expansion whose terms
        // decrease before the endpoint phases can cancel; its common phase is
        // kept separate from the boundary difference.
        const Scalar centerRealPhase = centerPhase * std::cosh(halfLogWidth);
        if (!std::isfinite(centerRealPhase))
          throw NotYetImplementedException(HERE) << "Error: cannot compute the LogUniform characteristic function because the center phase overflows, x=" << x << ", aLog=" << aLog_ << ", bLog=" << bLog_;
        const Scalar endpointHalfPhase = centerPhase * std::sinh(halfLogWidth);
        const Scalar cosHalfPhase = std::cos(endpointHalfPhase);
        const Scalar sinHalfPhase = std::sin(endpointHalfPhase);
        Complex seriesSum(0.0);
        Scalar previousTermMagnitude = std::numeric_limits<Scalar>::infinity();
        Scalar factorial = 1.0;
        Scalar inversePower = 1.0 / centerPhase;
        for (UnsignedInteger m = 1; m < 100; ++m)
        {
          const Scalar scaledHalfWidth = 1.0 * m * halfLogWidth;
          const Complex boundary(-2.0 * std::sinh(scaledHalfWidth) * cosHalfPhase,
                                  2.0 * std::cosh(scaledHalfWidth) * sinHalfPhase);
          const UnsignedInteger cycle = m % 4;
          Complex rotated;
          if (cycle == 0) rotated = boundary;
          else if (cycle == 1) rotated = Complex(boundary.imag(), -boundary.real());
          else if (cycle == 2) rotated = -boundary;
          else rotated = Complex(-boundary.imag(), boundary.real());
          const Complex term = rotated * (factorial * inversePower);
          const Scalar termMagnitude = std::abs(term);
          if ((m > 1) && (termMagnitude >= previousTermMagnitude)) break;
          seriesSum += term;
          if ((m > 1) && (termMagnitude <= 1.0e-17 * std::abs(seriesSum))) break;
          previousTermMagnitude = termMagnitude;
          factorial *= 1.0 * m;
          inversePower /= centerPhase;
        }
        value = Complex(std::cos(centerRealPhase), std::sin(centerRealPhase)) * seriesSum / logWidth;
      }
      if (std::abs(value - 1.0) < 0.5) return SpecFunc::Log1p(value - 1.0);
      return std::log(value);
    }
  }
  const Scalar maximumPhase = std::abs(x) * std::max(std::abs(a_), std::abs(b_));
  if (maximumPhase <= 1.0e-3)
  {
    // Expand (Ei(i x b) - Ei(i x a)) / log(b / a) around the origin.
    // The factored differences avoid cancellation when b is close to a.
    const Scalar yA = x * a_;
    const Scalar yB = x * b_;
    const Scalar deltaY = x * (b_ - a_);
    const Scalar sumY = yA + yB;
    const Scalar difference1 = deltaY;
    const Scalar difference2 = deltaY * sumY;
    const Scalar difference3 = deltaY * (yA * yA + yA * yB + yB * yB);
    const Scalar difference4 = deltaY * sumY * (yA * yA + yB * yB);
    const Scalar realOffset = -difference2 / (4.0 * logWidth) + difference4 / (96.0 * logWidth);
    const Scalar imagPart = difference1 / logWidth - difference3 / (18.0 * logWidth);
    return SpecFunc::Log1p(Complex(realOffset, imagPart));
  }
  const Scalar upperArgument = x * b_;
  const Scalar lowerArgument = x * a_;
  if (!std::isfinite(upperArgument) || !std::isfinite(lowerArgument))
    throw NotYetImplementedException(HERE) << "Error: cannot compute the LogUniform characteristic function because the endpoint phase product overflows, x=" << x << ", a=" << a_ << ", b=" << b_;
  const Complex upperEndpoint = SpecFunc::Ei(Complex(0.0, upperArgument));
  // A product rounded to zero or to a subnormal loses the exact logarithm
  // log(|x|) + aLog_; use the stored logarithm instead of log(|lowerArgument|).
  const Bool subnormalLowerArgument = std::abs(lowerArgument) < std::numeric_limits<Scalar>::min();
  const Complex lowerEndpoint = subnormalLowerArgument
    ? Complex(SpecFunc::EulerConstant + std::log(std::abs(x)) + aLog_,
              (x < 0.0 ? -M_PI_2 : M_PI_2))
    : SpecFunc::Ei(Complex(0.0, lowerArgument));
  const Complex value = (upperEndpoint - lowerEndpoint) / logWidth;
  if (std::abs(value - 1.0) < 0.5) return SpecFunc::Log1p(value - 1.0);
  return std::log(value);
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
  mean_ = Point(1, (b_ - a_) / (bLog_ - aLog_));
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point LogUniform::getStandardDeviation() const
{
  return Point(1, std::sqrt(getCovariance()(0, 0)));
}

/* Get the skewness of the distribution */
Point LogUniform::getSkewness() const
{
  Scalar t1 = std::sqrt(2.0);
  Scalar t2 = a_ * a_;
  Scalar t4 = b_ * b_;
  Scalar t6 = bLog_ * aLog_;
  Scalar t9 = bLog_ * bLog_;
  Scalar t14 = aLog_ * aLog_;
  Scalar t30 = a_ * b_;
  Scalar t39 = 12.0 * t2 + 12.0 * t4 - 4.0 * t4 * t6 + 2.0 * t4 * t9 - 9.0 * t4 * bLog_ + 2.0 * t4 * t14 + 9.0 * t4 *
               aLog_ - 9.0 * t2 * aLog_ + 2.0 * t2 * t9 + 2.0 * b_ * a_ * t9 + 9.0 * t2 * bLog_ - 4.0 * t2 * t6 - 4.0 * t30 * t6 + 2.0 * b_ * a_ *
               t14 - 24.0 * t30 + 2.0 * t2 * t14;
  Scalar t42 = std::sqrt(b_ - a_);
  Scalar t45 = -bLog_ + aLog_;
  Scalar t46 = t45 * t45;
  Scalar t54 = -2.0 * a_ + aLog_ * b_ + 2.0 * b_ + aLog_ * a_ - bLog_ * b_ - bLog_ * a_;
  Scalar t56 = std::sqrt(-t54 / t46);
  Scalar t63 = 1 / t45 / t54 / t56 / t42 * t39 * t1 / 3.0;
  return Point(1, t63);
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
    // Let t = width/2, d = t coth(t) - 1 and r = t^2/d - 3. They satisfy
    // cancellation-free doubling identities:
    //   d(2u) = d(u) + u^2/(1 + d(u)),
    //   r(2u) = (r(u) + 9 d(u) + 4 r(u) d(u))/(4 + r(u) + d(u)).
    // Reduce t by exact powers of two to u <= 0.2, evaluate d(u) and r(u) with
    // the six-level Lambert continued fraction
    //   d(u) = u^2/(3 + r(u)), r(u) = u^2/(5 + u^2/(7 + ... + u^2/13)),
    // then double back to t. All recurrences only involve nonnegative terms.
    const Scalar halfWidth = 0.5 * width;
    Scalar reducedHalfWidth = halfWidth;
    UnsignedInteger doublingCount = 0;
    while (reducedHalfWidth > 0.2)
    {
      reducedHalfWidth *= 0.5;
      ++doublingCount;
    }
    const Scalar reducedSquared = reducedHalfWidth * reducedHalfWidth;
    Scalar tailRatio = reducedSquared / 13.0;
    tailRatio = reducedSquared / (11.0 + tailRatio);
    tailRatio = reducedSquared / (9.0 + tailRatio);
    tailRatio = reducedSquared / (7.0 + tailRatio);
    tailRatio = reducedSquared / (5.0 + tailRatio);
    Scalar cothMinusOne = reducedSquared / (3.0 + tailRatio);
    Scalar currentHalfWidth = reducedHalfWidth;
    for (UnsignedInteger step = 0; step < doublingCount; ++step)
    {
      const Scalar nextCothMinusOne = cothMinusOne + currentHalfWidth * currentHalfWidth / (1.0 + cothMinusOne);
      const Scalar nextTailRatio = (tailRatio + 9.0 * cothMinusOne + 4.0 * tailRatio * cothMinusOne) / (4.0 + tailRatio + cothMinusOne);
      cothMinusOne = nextCothMinusOne;
      tailRatio = nextTailRatio;
      currentHalfWidth *= 2.0;
    }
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
  const Scalar aLogbLog = bLog_ - aLog_;
  covariance_(0, 0) = 0.5 * (b_ - a_) * (b_ * (aLogbLog - 2.0) + a_ * (aLogbLog + 2.0)) / std::pow(aLogbLog, 2);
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
