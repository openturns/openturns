//                                               -*- C++ -*-
/**
 *  @brief The Histogram distribution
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

#include "openturns/Histogram.hxx"
#include "openturns/Curve.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/Uniform.hxx"
#include "ProductPhase.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Histogram)

static const Factory<Histogram> Factory_Histogram;

namespace
{
// Error-free two-sum accumulation keeps the rounding residual of a running
// sum so it can be restored after a cancellation with a large reference.
struct CompensatedAccumulator
{
  Scalar sum;
  Scalar residual;
  CompensatedAccumulator() : sum(0.0), residual(0.0) {}
  void addTerm(const Scalar term)
  {
    const Scalar newSum = sum + term;
    const Scalar virtualTerm = newSum - sum;
    residual += (sum - (newSum - virtualTerm)) + (term - virtualTerm);
    sum = newSum;
  }
};
}

/* Default constructor */
Histogram::Histogram()
  : DistributionImplementation()
  , first_(0.0)
  , width_(1)
  , height_(1, 1.0)
  , cumulatedWidth_(0)
{
  setName( "Histogram" );
  // This call set also the range.
  setData(Point(1, 1.0), Point(1, 1.0));
  setDimension(1);
}

/* Parameters constructor */
Histogram::Histogram(const Scalar first,
                     const Point & width,
                     const Point & height)
  : DistributionImplementation()
  , first_(first)
  , width_(0)
  , height_(0)
  , cumulatedWidth_(0)
{
  setName("Histogram");
  if (std::isnan(first)) throw InvalidArgumentException(HERE) << "Error: the first bound must not be NaN";
  // This call set also the range.
  setData(width, height);
  setDimension(1);
}

/* Parameters constructor */
Histogram::Histogram(const Point & ticks,
                     const Point & frequencies)
  : DistributionImplementation()
  , first_(0.0)
  , width_(0)
  , height_(0)
  , cumulatedWidth_(0)
{
  setName("Histogram");
  const UnsignedInteger size = ticks.getDimension();
  // This call set also the range.
  if (size <= 1) throw InvalidArgumentException(HERE) << "Error: expected at least two ticks, got only " << size;
  if (frequencies.getSize() != size - 1) throw InvalidArgumentException(HERE) << "Error: expected frequencies of size=" << size - 1 << ", got size=" << frequencies.getSize();
  first_ = ticks[0];
  Point height(size - 1);
  Point width(size - 1);
  for (UnsignedInteger i = 0; i < size - 1; ++i)
  {
    const Scalar w = ticks[i + 1] - ticks[i];
    width[i] = w;
    height[i] = frequencies[i] / w;
  }
  setData(width, height);
  setDimension(1);
}

/* Comparison operator */
Bool Histogram::operator ==(const Histogram & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (first_ == other.first_) && (width_ == other.width_) && (height_ == other.height_);
}

Bool Histogram::equals(const DistributionImplementation & other) const
{
  const Histogram* p_other = dynamic_cast<const Histogram*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Histogram::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Histogram::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " first=" << first_
      << " width=" << width_
      << " height=" << height_;
  return oss;
}

String Histogram::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(origin = " << first_;
  for (UnsignedInteger i = 0; i < width_.getSize(); ++i) oss << ", {w" << i << " = " << width_[i] << ", h" << i << " = " << height_[i] << "}";
  oss << ")";
  return oss;
}

/* Virtual constructor */
Histogram * Histogram::clone() const
{
  return new Histogram(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void Histogram::computeRange()
{
  const UnsignedInteger size = cumulatedWidth_.getSize();
  if (size == 0) return;
  setRange(Interval(first_, first_ + cumulatedWidth_[size - 1]));
}

/* Get one realization of the distribution */
Point Histogram::getRealization() const
{
  return computeQuantile(RandomGenerator::Generate());
}


/* Get the DDF of the distribution */
Point Histogram::computeDDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  return Point(1, 0.0);
}


/* Get the PDF of the distribution */
Scalar Histogram::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  Scalar x = point[0] - first_;
  const UnsignedInteger size = width_.getSize();
  if ((x < 0.0) || (x > cumulatedWidth_[size - 1])) return 0.0;
  // Find the bin index by bisection
  UnsignedInteger iMin = 0;
  if (x < cumulatedWidth_[iMin]) return height_[iMin];
  UnsignedInteger iMax = size - 1;
  while (iMax > iMin + 1)
  {
    const UnsignedInteger i = (iMin + iMax) / 2;
    if (x < cumulatedWidth_[i]) iMax = i;
    else iMin = i;
  }
  return height_[iMax];
}


/* Get the CDF of the distribution */
Scalar Histogram::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  Scalar x = point[0] - first_;
  const UnsignedInteger size = width_.getSize();
  if (x <= 0.0) return 0.0;
  if (x >= cumulatedWidth_[size - 1]) return 1.0;
  // Find the bin index by bisection
  UnsignedInteger iMin = 0;
  if (x < cumulatedWidth_[iMin]) return x * height_[iMin];
  UnsignedInteger iMax = size - 1;
  while (iMax > iMin + 1)
  {
    const UnsignedInteger i = (iMin + iMax) / 2;
    if (x < cumulatedWidth_[i]) iMax = i;
    else iMin = i;
  }
  return cumulatedSurface_[iMax] + (x - cumulatedWidth_[iMax]) * height_[iMax];
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex Histogram::computeCharacteristicFunction(const Scalar x) const
{
  if (x == 0.0) return Complex(1.0);
  Complex localValue(0.0);
  const UnsignedInteger size = width_.getSize();
  Scalar left = 0.0;
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    const Scalar binWidth = width_[k];
    const Scalar right = left + binWidth;
    const Scalar halfWidth = 0.5 * binWidth;
    const Scalar reducedArgument = halfWidth * x;
    const Complex halfWidthPhase = ProductPhase::Evaluate(halfWidth, x);
    Scalar sinc;
    if (std::abs(reducedArgument) < 1.0e-4)
    {
      const Scalar square = reducedArgument * reducedArgument;
      sinc = 1.0 - square / 6.0 + square * square / 120.0;
    }
    else if (std::isfinite(reducedArgument))
      sinc = halfWidthPhase.imag() / reducedArgument;
    else
      sinc = (halfWidthPhase.imag() / x) / halfWidth;
    // Keep the bin-start and local half-width phases separate instead of
    // forming the rounded midpoint first, and keep each product residual.
    const Complex binPhase = ProductPhase::Evaluate(left, x) * halfWidthPhase;
    localValue += height_[k] * binWidth * sinc * binPhase;
    left = right;
  }
  // Restore the location phase separately so that a large first bin keeps
  // its phase instead of losing it in an unwrapped logarithm.
  return localValue * ProductPhase::Evaluate(first_, x);
}

/* Get the logarithm of the characteristic function of the distribution */
Complex Histogram::computeLogCharacteristicFunction(const Scalar x) const
{
  if (x == 0.0) return Complex(0.0);
  Complex localValue(0.0);
  const UnsignedInteger size = width_.getSize();
  Scalar left = 0.0;
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    const Scalar binWidth = width_[k];
    const Scalar right = left + binWidth;
    const Scalar halfWidth = 0.5 * binWidth;
    const Scalar reducedArgument = halfWidth * x;
    const Complex halfWidthPhase = ProductPhase::Evaluate(halfWidth, x);
    Scalar sinc;
    if (std::abs(reducedArgument) < 1.0e-4)
    {
      const Scalar square = reducedArgument * reducedArgument;
      sinc = 1.0 - square / 6.0 + square * square / 120.0;
    }
    else if (std::isfinite(reducedArgument))
      sinc = halfWidthPhase.imag() / reducedArgument;
    else
      sinc = (halfWidthPhase.imag() / x) / halfWidth;
    // Keep the bin-start and local half-width phases separate instead of
    // forming the rounded midpoint first, and keep each product residual.
    const Complex binPhase = ProductPhase::Evaluate(left, x) * halfWidthPhase;
    localValue += height_[k] * binWidth * sinc * binPhase;
    left = right;
  }
  // Center the phase on the mean so that no multiple of 2*pi is picked up
  // by the local expansion around first_.  Keep the first-bin and mean
  // phases separate so that their difference keeps the local offsets.
  const Scalar mean = getMean()[0];
  const Complex totalValue = localValue * ProductPhase::Evaluate(first_, x);
  const Scalar meanPhase = mean * x;
  if (!std::isfinite(meanPhase))
  {
    // The mean phase overflows while the total CF remains finite: use its
    // principal logarithm instead of forming NaN in the centered product.
    if ((totalValue.imag() == 0.0) && (totalValue.real() < 0.0))
      return Complex(std::log(-totalValue.real()), (x < 0.0 ? -M_PI : M_PI));
    return std::log(totalValue);
  }
  const Scalar meanPhaseError = std::fma(mean, x, -meanPhase);
  const Complex centeredValue = totalValue * std::conj(ProductPhase::Evaluate(mean, x));
  Complex logCentered;
  if ((centeredValue.imag() == 0.0) && (centeredValue.real() < 0.0))
    logCentered = Complex(std::log(-centeredValue.real()), (x < 0.0 ? -M_PI : M_PI));
  else logCentered = std::log(centeredValue);
  Scalar phase = meanPhase + (meanPhaseError + logCentered.imag());
  // When the unwrapped phase is too large to retain the fractional radian,
  // return the principal representative so that exp(logCF) keeps the phase.
  const Scalar modulus = std::abs(totalValue);
  if (modulus > 0.0)
  {
    const Complex targetDirection(totalValue.real() / modulus, totalValue.imag() / modulus);
    if (std::abs(std::exp(Complex(0.0, phase)) - targetDirection) > 1.0e-8)
      phase = std::atan2(targetDirection.imag(), targetDirection.real());
  }
  // Take the log-magnitude from the unrotated value: rotating a subnormal
  // total value to center its phase can round its components again.
  return Complex(std::log(totalValue).real(), phase);
}
/* Get the PDFGradient of the distribution */
Point Histogram::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  const UnsignedInteger size = width_.getSize();
  Point gradient(1 + 2 * size, 0.0);
  const Scalar x = point[0] - first_;
  // Outside the support the PDF is locally constant
  if ((x <= 0.0) || (x >= cumulatedWidth_[size - 1])) return gradient;
  // Find the bin index by bisection, as in computePDF
  UnsignedInteger k = 0;
  if (x >= cumulatedWidth_[0])
  {
    UnsignedInteger iMin = 0;
    UnsignedInteger iMax = size - 1;
    while (iMax > iMin + 1)
    {
      const UnsignedInteger i = (iMin + iMax) / 2;
      if (x < cumulatedWidth_[i]) iMax = i;
      else iMin = i;
    }
    k = iMax;
  }
  // The stored heights are normalized to unit surface and setParameter
  // renormalizes its input, so with A the input surface the PDF reads
  // height[k]/A at unit surface (A=1): dPDF/dfirst=0,
  // dPDF/dwidth[j]=-height[k]*height[j]/A^2,
  // dPDF/dheight[j]=(delta(k,j)*A-height[k]*width[j])/A^2
  const Scalar hK = height_[k];
  for (UnsignedInteger j = 0; j < size; ++j)
  {
    gradient[2 * j + 1] = -hK * height_[j];
    gradient[2 * j + 2] = (j == k ? 1.0 : 0.0) - hK * width_[j];
  }
  return gradient;
}

/* Get the CDFGradient of the distribution */
Point Histogram::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  const UnsignedInteger size = width_.getSize();
  Point gradient(1 + 2 * size, 0.0);
  const Scalar x = point[0] - first_;
  // Outside the support the CDF is locally constant
  if ((x <= 0.0) || (x >= cumulatedWidth_[size - 1])) return gradient;
  // Find the bin index by bisection, as in computeCDF
  UnsignedInteger k = 0;
  if (x >= cumulatedWidth_[0])
  {
    UnsignedInteger iMin = 0;
    UnsignedInteger iMax = size - 1;
    while (iMax > iMin + 1)
    {
      const UnsignedInteger i = (iMin + iMax) / 2;
      if (x < cumulatedWidth_[i]) iMax = i;
      else iMin = i;
    }
    k = iMax;
  }
  // Same unit-surface remark as in computePDFGradient with
  // CDF=(sum_{i<k} height[i]*width[i]+(x-cK)*height[k])/A, cK the lower
  // edge of bin k relative to first: dCDF/dfirst=-height[k],
  // dCDF/dwidth[j]=((height[j]-height[k])*A-CDF*height[j]*A)/A^2 for j<k
  // and -CDF*height[j]/A for j>=k, dCDF/dheight[j]=width[j]*(1-CDF)/A
  // for j<k, ((x-cK)-CDF*width[k])/A for j=k and -CDF*width[j]/A for j>k
  const Scalar hK = height_[k];
  const Scalar cdf = computeCDF(point);
  gradient[0] = -hK;
  const Scalar cK = (k == 0 ? 0.0 : cumulatedWidth_[k - 1]);
  for (UnsignedInteger j = 0; j < size; ++j)
  {
    if (j < k)
    {
      gradient[2 * j + 1] = (height_[j] - hK) - cdf * height_[j];
      gradient[2 * j + 2] = width_[j] * (1.0 - cdf);
    }
    else if (j == k)
    {
      gradient[2 * j + 1] = -cdf * hK;
      gradient[2 * j + 2] = (x - cK) - cdf * width_[k];
    }
    else
    {
      gradient[2 * j + 1] = -cdf * height_[j];
      gradient[2 * j + 2] = -cdf * width_[j];
    }
  }
  return gradient;
}

/* Get the quantile of the distribution */
Scalar Histogram::computeScalarQuantile(const Scalar prob,
                                        const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  const Scalar p = tail ? 1.0 - prob : prob;
  if (p <= 0.0) return first_;
  const UnsignedInteger size = width_.getSize();
  if (p >= 1.0) return first_ + cumulatedWidth_[size - 1];
  // Search of the bin
  UnsignedInteger index(p * size);
  Scalar currentProba = cumulatedSurface_[index];
  UnsignedInteger currentIndex = index;
  // Basic search: upper bound. The loop must end because cumulatedSurface_[size - 1] = 1.0 and prob < 1.0
  while (p >= currentProba)
  {
    ++currentIndex;
    currentProba = cumulatedSurface_[currentIndex];
  }
  // At the end of the loop, we are sure that currentProba > p
  // If index < currentIndex, it means that p is associated with bin number currentIndex. Do a linear interpolation.
  if (index < currentIndex)
  {
    // currentIndex is now the number of the bin associated with prob
    return first_ + cumulatedWidth_[currentIndex] + (p - currentProba) / height_[currentIndex];
  }
  // Here we know that we have to go downstairs. We must check that currentIndex remains >= 0 in the loop.
  while ((p < currentProba) && (currentIndex > 0))
  {
    --currentIndex;
    currentProba = cumulatedSurface_[currentIndex];
  }
  // At the end of the loop, either p < cumulatedSurface_[0], which means that prob is associated with the first bin...
  if (p < currentProba) return first_ + width_[0] * p / currentProba;
  // ... or p >= cumulatedSurface_[currentIndex], which means that p is associated with the bin number currentIndex + 1. Do a linear interpolation.
  return first_ + cumulatedWidth_[currentIndex] + (p - currentProba) / height_[currentIndex + 1];
}

Scalar Histogram::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "computeProbability expected an interval of dimension=" << dimension_ << ", got dimension=" << interval.getDimension();
  return computeProbabilityGeneral1D(interval);
}

/* Compute the mean of the distribution */
void Histogram::computeMean() const
{
  const UnsignedInteger size = width_.getSize();
  // Accumulate bin midpoints relative to first_ so a large location does not
  // absorb small cumulative widths.  The accumulated residuals are restored
  // when first_ cancels the relative mean.
  CompensatedAccumulator localMean;
  CompensatedAccumulator localOffset;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar binWidth = width_[i];
    const Scalar binMass = binWidth * height_[i];
    const Scalar halfWidth = 0.5 * binWidth;
    localMean.addTerm(binMass * localOffset.sum);
    localMean.addTerm(binMass * localOffset.residual);
    localMean.addTerm(binMass * halfWidth);
    localOffset.addTerm(binWidth);
  }
  const Scalar roundedMean = first_ + localMean.sum;
  const Scalar meanVirtual = roundedMean - first_;
  const Scalar combineResidual = (first_ - (roundedMean - meanVirtual)) + (localMean.sum - meanVirtual);
  mean_ = Point(1, roundedMean + (combineResidual + localMean.residual));
  isAlreadyComputedMean_ = true;
}

/* Compute the covariance of the distribution */
void Histogram::computeCovariance() const
{
  Scalar value = 0.0;
  const UnsignedInteger size = width_.getSize();
  covariance_ = CovarianceMatrix(1);
  // Since variance is invariant by translation, we center the data for numerical stability
  Scalar lower = first_ - getMean()[0];
  for (UnsignedInteger i = 0; i < size; i++)
  {
    const Scalar upper = lower + width_[i];
    value += width_[i] * height_[i] * (lower * lower + lower * upper + upper * upper);
    lower = upper;
  }
  covariance_(0, 0) = value / 3.0;
  isAlreadyComputedCovariance_ = true;
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution Histogram::getStandardRepresentative() const
{
  const UnsignedInteger size = width_.getSize();
  if (size == 1)
  {
    Uniform standard(-1.0, 1.0);
    standard.setDescription(getDescription());
    return standard;
  }
  // No need to transform an histogram if its range is already [-1.0, 1.0]
  if (first_ == -1.0 && std::abs(cumulatedWidth_[size - 1] - 2.0) <= ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon")) return clone();
  const Scalar first = -1.0;
  const Scalar factor = 2.0 / cumulatedWidth_[size - 1];
  Histogram standard(first, factor * width_, height_ / factor);
  standard.setDescription(getDescription());
  return standard;
}

/* Parameters value and description accessor */

/* Parameters value accessor */
Point Histogram::getParameter() const
{
  const UnsignedInteger size = width_.getSize();
  Point parameter(1 + 2 * size);
  parameter[0] = first_;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    parameter[2 * i + 1] = width_[i];
    parameter[2 * i + 2] = height_[i];
  }
  return parameter;
}

void Histogram::setParameter(const Point & parameter)
{
  if (parameter.getSize() % 2 == 0) throw InvalidArgumentException(HERE) << "Error: expected an odd number of values, got " << parameter.getSize();
  const UnsignedInteger size = (parameter.getSize() - 1) / 2;
  first_ = parameter[0];
  width_ = Point(size);
  height_ = Point(size);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    width_[i] = parameter[2 * i + 1];
    height_[i] = parameter[2 * i + 2];
  }

  *this = Histogram(first_, width_, height_);
}

/* Parameters description accessor */
Description Histogram::getParameterDescription() const
{
  const UnsignedInteger size = width_.getSize();
  Description description(1 + 2 * size);
  description[0] = "first";
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    {
      OSS oss;
      oss << "width_" << i;
      description[2 * i + 1] = oss;
    }
    {
      OSS oss;
      oss << "height_" << i;
      description[2 * i + 2] = oss;
    }
  }
  return description;
}


/* Interface specific to Histogram */

/* First point accessor */
void Histogram::setFirst(const Scalar first)
{
  if (std::isnan(first)) throw InvalidArgumentException(HERE) << "Error: the first bound must not be NaN";
  if (first != first_)
  {
    first_ = first;
    isAlreadyComputedMean_ = false;
    // The covariance does not depend on first
    computeRange();
  }
}

Scalar Histogram::getFirst() const
{
  return first_;
}


void Histogram::setData(const Point & l,
                        const Point & h)
{
  Scalar surface = 0.0;
  const UnsignedInteger size = l.getSize();
  if (size == 0) throw InvalidArgumentException(HERE) << "Error: the given width has a size of 0.";
  if (size != h.getSize()) throw InvalidArgumentException(HERE) << "Error: the width and the height must have the same size.";

  cumulatedWidth_ = Point(size);
  cumulatedSurface_ = Point(size);
  // first, check that all the heights and widths are >=0
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    Scalar height = h[i];
    if (!(height >= 0.0)) throw InvalidArgumentException(HERE) << "Error: all the heights must be >= 0, here values=" << h;
    Scalar width = l[i];
    if (!(width > 0.0)) throw InvalidArgumentException(HERE) << "Error: all the widths must be > 0, here value=" << l;
    surface += height * width;
    cumulatedWidth_[i] = width + (i == 0 ? 0.0 : cumulatedWidth_[i - 1]);
    cumulatedSurface_[i] = surface;
  }
  // Check if the surface is strictly positive
  if (surface < ResourceMap::GetAsScalar("Distribution-DefaultCDFEpsilon")) throw InvalidArgumentException(HERE) << "Error: the surface of the histogram is zero.";
  // Normalization
  Scalar normalizationFactor = 1.0 / surface;
  width_ = Point(size, 1.0);
  height_ = Point(size, 1.0);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    width_[i] = l[i];
    height_[i] = h[i] * normalizationFactor;
    cumulatedSurface_[i] *= normalizationFactor;
  }
  // Here the value could be slightly different from 1, fix it.
  cumulatedSurface_[size - 1] = 1.0;
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  computeRange();
}


Point Histogram::getWidth() const
{
  return width_;
}


Point Histogram::getHeight() const
{
  return height_;
}


/* Get the PDF singularities inside of the range - 1D only */
Point Histogram::getSingularities() const
{
  const UnsignedInteger size = width_.getSize();
  Point singularities;
  Scalar x = first_;
  for (UnsignedInteger i = 0; i + 1 < size; ++i)
  {
    x += width_[i];
    singularities.add(x);
  }
  return singularities;
}

/* Draw the PDF of the Histogram using a specific presentation */
Graph Histogram::drawPDF(const UnsignedInteger pointNumber,
                         const Bool logScale) const
{
  // draw full bars, but take into account the quantile levels
  const Scalar qMin = computeQuantile(ResourceMap::GetAsScalar("Distribution-QMin"))[0];
  const Scalar qMax = computeQuantile(ResourceMap::GetAsScalar("Distribution-QMax"))[0];
  const Scalar delta = 2.0 * (qMax - qMin) * (1.0 - 0.5 * (ResourceMap::GetAsScalar("Distribution-QMax" ) - ResourceMap::GetAsScalar("Distribution-QMin")));
  const Scalar xMinRef = qMin - delta;
  const Scalar xMaxRef = qMax + delta;

  // if first bar ends before xMinRef, find last bar before xMinRef
  const UnsignedInteger lastIndex = cumulatedWidth_.getSize() - 1;
  Scalar xMin = first_ - 0.5 * width_[0];
  if (first_ + 0.5 * width_[0] < xMinRef)
  {
    UnsignedInteger index = 0;
    while ((index < lastIndex) && (first_ + cumulatedWidth_[index + 1] - 0.5 * width_[index + 1] < xMinRef))
    {
      ++ index;
    }
    xMin = first_ + cumulatedWidth_[index] - 0.5 * width_[index];
  }

  // find first bar after xMaxRef
  UnsignedInteger index = lastIndex;
  while ((index > 0) && (first_ + cumulatedWidth_[index - 1] + 0.5 * width_[index - 1] > xMaxRef))
  {
    -- index;
  }
  const Scalar xMax = first_ + cumulatedWidth_[index] + 0.5 * width_[index];

  // Must prefix explicitly by the class name in order to avoid conflict with the methods in the upper class
  return Histogram::drawPDF(xMin, xMax, pointNumber, logScale);
}

/* Draw the PDF of the Histogram using a specific presentation */
Graph Histogram::drawPDF(const Scalar xMin,
                         const Scalar xMax,
                         const UnsignedInteger,
                         const Bool logScale) const
{
  if (logScale) throw NotYetImplementedException(HERE) << "in Histogram::drawPDF with logScale=true";
  if (!(xMin < xMax)) throw InvalidArgumentException(HERE) << "Error: cannot draw a PDF with xMax <= xMin, here xmin=" << xMin << " and xmax=" << xMax;
  const String title(OSS() << getDescription()[0] << " PDF");
  const String xName(getDescription()[0]);
  Graph graphPDF(title, xName, "PDF");
  graphPDF.setLegendPosition("topright");
  const UnsignedInteger size = width_.getSize();
  // Check for the border cases
  // If the histogram is completely at the right or at the left of the plot range,
  // just draw an horizontal line
  if ((xMax < first_) || (xMin > first_ + cumulatedWidth_[size - 1]))
  {
    Sample data(2, 2);
    data(0, 0) = xMin;
    data(0, 1) = 0.0;
    data(1, 0) = xMax;
    data(1, 1) = 0.0;
    Curve curve(data, title);
    curve.setLineWidth(2);
    graphPDF.add(curve);
    return graphPDF;
  }
  // Find the index of the left bar to draw
  UnsignedInteger indexLeft = 0;
  while (first_ + cumulatedWidth_[indexLeft] < xMin) ++indexLeft;
  // Another special case: the plot range covers only partially a unique bar
  if (first_ + cumulatedWidth_[indexLeft] >= xMax)
  {
    Sample data(2, 2);
    data(0, 0) = xMin;
    data(0, 1) = height_[indexLeft];
    data(1, 0) = xMax;
    data(1, 1) = height_[indexLeft];
    Curve curve(data, title);
    curve.setLineWidth(2);
    graphPDF.add(curve);
    return graphPDF;
  }
  // Find the index of the right bar to draw
  UnsignedInteger indexRight = indexLeft;
  UnsignedInteger shiftFull = 0;
  Sample dataFull(0, 2);
  while ((indexRight < size) && (first_ + cumulatedWidth_[indexRight] < xMax)) ++indexRight;
  // The graph is made of full bars for the class indices between indexLeft and indexRight
  // The graph can include completely the first class or not. It is checked using first_.
  // The graph can include completely the last class or not. It is checked using indexRight == size.
  // !!! Only the first part of the graph has a label !!!
  // The first class is completely included
  if (xMin <= first_)
  {
    Sample data(2, 2);
    data(0, 0) = xMin;
    data(0, 1) = 0.0;
    data(1, 0) = first_;
    data(1, 1) = 0.0;
    dataFull.add(data);
  }
  // The first class that appears in the graph is only partially included
  else
  {
    Sample data(3, 2);
    data(0, 0) = xMin;
    data(0, 1) = height_[indexLeft];
    data(1, 0) = first_ + cumulatedWidth_[indexLeft];
    data(1, 1) = data(0, 1);
    data(2, 0) = data(1, 0);
    data(2, 1) = 0.0;
    dataFull.add(data);
    shiftFull = 1;
  }
  // Central part of the graph
  Scalar startX = first_;
  if (shiftFull > 0) startX += cumulatedWidth_[indexLeft];
  for (UnsignedInteger i = indexLeft + shiftFull; i < indexRight; ++i)
  {
    Sample data(4, 2);
    data(0, 0) = startX;
    data(0, 1) = 0.0;
    data(1, 0) = startX;
    data(1, 1) = height_[i];
    startX += width_[i];
    data(2, 0) = startX;
    data(2, 1) = height_[i];
    data(3, 0) = startX;
    data(3, 1) = 0.0;
    dataFull.add(data);
  }
  // The last class is completely included
  if (indexRight == size)
  {
    Sample data(2, 2);
    data(0, 0) = first_ + cumulatedWidth_[size - 1];
    data(0, 1) = 0.0;
    data(1, 0) = xMax;
    data(1, 1) = 0.0;
    dataFull.add(data);
  }
  // The last class that appears in the graph is only partially included
  else
  {
    Sample data(3, 2);
    data(0, 0) = first_ + cumulatedWidth_[indexRight - 1];
    data(0, 1) = 0.0;
    data(1, 0) = data(0, 0);
    data(1, 1) = height_[indexRight];
    data(2, 0) = xMax;
    data(2, 1) = height_[indexRight];
    dataFull.add(data);
  }
  Curve curve(dataFull, title);
  curve.setLineWidth(2);
  graphPDF.add(curve);
  return graphPDF;
}

/* Method save() stores the object through the StorageManager */
void Histogram::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "first_", first_);
  adv.saveAttribute( "width_", width_);
  adv.saveAttribute( "height_", height_);
  adv.saveAttribute( "cumulatedWidth_", cumulatedWidth_);
  adv.saveAttribute( "cumulatedSurface_", cumulatedSurface_);
}

/* Method load() reloads the object from the StorageManager */
void Histogram::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "first_", first_);
  adv.loadAttribute( "width_", width_);
  adv.loadAttribute( "height_", height_);
  adv.loadAttribute( "cumulatedWidth_", cumulatedWidth_);
  adv.loadAttribute( "cumulatedSurface_", cumulatedSurface_);
  computeRange();
}

END_NAMESPACE_OPENTURNS

