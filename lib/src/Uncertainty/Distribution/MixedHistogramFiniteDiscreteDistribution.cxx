//                                               -*- C++ -*-
/**
 *  @brief The MixedHistogramFiniteDiscreteDistribution distribution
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
#include "openturns/OTconfig.hxx"
#include "openturns/Exception.hxx"
#include "openturns/MixedHistogramFiniteDiscreteDistribution.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/Dirac.hxx"
#include "openturns/Histogram.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/OSS.hxx"
#include "openturns/Tuples.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/RandomGenerator.hxx"
#ifdef OPENTURNS_HAVE_BOOST
#include <boost/math/constants/constants.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#endif


BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MixedHistogramFiniteDiscreteDistribution)

static const Factory<MixedHistogramFiniteDiscreteDistribution> Factory_MixedHistogramFiniteDiscreteDistribution;

namespace
{
// Evaluate exp(i * coordinate * frequency) with the exact product rounding
// residual as a separate small phase, so nearby products keep their relative
// phase even when the rounded product loses it.
Complex computeProductPhase(const Scalar coordinate, const Scalar frequency)
{
  const Scalar product = coordinate * frequency;
  if (std::isfinite(product))
  {
    const Scalar productError = std::fma(coordinate, frequency, -product);
    if (productError == 0.0) return std::exp(Complex(0.0, product));
    return std::exp(Complex(0.0, product)) * std::exp(Complex(0.0, productError));
  }
  // The product of two finite doubles can overflow double while its phase
  // still has to be reduced modulo 2*pi.  A 700-digit decimal type covers the
  // full double product range and keeps enough digits for the remainder.
#ifdef OPENTURNS_HAVE_BOOST
  using ProductPhaseFloat = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<700>>;
  const ProductPhaseFloat exactProduct = ProductPhaseFloat(coordinate) * ProductPhaseFloat(frequency);
  const ProductPhaseFloat twoPi = 2.0 * boost::math::constants::pi<ProductPhaseFloat>();
  const ProductPhaseFloat remainder = exactProduct
                                      - boost::multiprecision::floor(exactProduct / twoPi) * twoPi;
  const Scalar phase = remainder.convert_to<Scalar>();
  return Complex(std::cos(phase), std::sin(phase));
#else
  // Without Boost, reconstruct the product as the sum of its rounded
  // wide-precision product and the fma residual.  The split recovers about
  // twice the long double precision, and the two phases are added through
  // their trigonometric components without forming the sum.
  const long double wideCoordinate = coordinate;
  const long double wideFrequency = frequency;
  const long double wideProduct = wideCoordinate * wideFrequency;
  if (!std::isfinite(wideProduct))
    throw NotYetImplementedException(HERE)
        << "Error: cannot evaluate a product phase beyond the wide floating-point range without Boost multiprecision";
  const long double productResidual = std::fma(wideCoordinate, wideFrequency, -wideProduct);
  const long double wideReal = std::cos(wideProduct) * std::cos(productResidual)
                               - std::sin(wideProduct) * std::sin(productResidual);
  const long double wideImaginary = std::sin(wideProduct) * std::cos(productResidual)
                                    + std::cos(wideProduct) * std::sin(productResidual);
  return Complex(wideReal, wideImaginary);
#endif
}

// Half width (upper - lower) / 2 computed from separately halved endpoints so
// that their difference cannot overflow, together with the exact subtraction
// residual: exact halfWidth = halfWidth + halfWidthError.
void computeHalfWidth(const Scalar lower,
                      const Scalar upper,
                      Scalar & halfWidth,
                      Scalar & halfWidthError)
{
  const Scalar upperHalf = 0.5 * upper;
  const Scalar lowerHalf = 0.5 * lower;
  halfWidth = upperHalf - lowerHalf;
  // Knuth's error-free subtraction residual (upperHalf - lowerHalf) - halfWidth.
  const Scalar roundedError = halfWidth - upperHalf;
  halfWidthError = (upperHalf - (halfWidth - roundedError)) - (lowerHalf + roundedError);
}

// Evaluate sin((halfWidth + halfWidthError) * x) with the product residual
// kept as a separate phase, so that a rounded product does not shift the sine.
Scalar computeCompensatedSine(const Scalar halfWidth,
                              const Scalar halfWidthError,
                              const Scalar frequency)
{
  const Scalar product = halfWidth * frequency;
  const Scalar productError = std::fma(halfWidth, frequency, -product)
                              + halfWidthError * frequency;
  return std::sin(product) * std::cos(productError)
         + std::cos(product) * std::sin(productError);
}
} // anonymous namespace

/* Default constructor */
MixedHistogramFiniteDiscreteDistribution::MixedHistogramFiniteDiscreteDistribution()
  : DistributionImplementation()
  , ticksCollection_(1, Point(1))
  , kind_(1, DISCRETE)
  , probabilityTable_(1, 1.0)
  , discreteIndices_(1, 0)
  , allIndices_(1, 1, Indices(1, 0))
  , normalizedProbabilityTable_(1, 1.0)
{
  setName("MixedHistogramFiniteDiscreteDistribution");
  setDimension(1);
  DistFunc::rDiscreteSetup(normalizedProbabilityTable_, base_, alias_);
  computeRange();
}

/* Parameters constructor */
MixedHistogramFiniteDiscreteDistribution::MixedHistogramFiniteDiscreteDistribution(const PointCollection & ticksCollection,
    const Indices & kind,
    const Point & probabilityTable)
  : DistributionImplementation()
  , ticksCollection_(ticksCollection)
  , kind_(kind)
  , probabilityTable_(probabilityTable)
{
  setName("MixedHistogramFiniteDiscreteDistribution");
  const UnsignedInteger dimension = kind.getSize();
  // Check the ticks
  if (ticksCollection.getSize() != dimension) throw InvalidArgumentException(HERE) << "Error: expected a collection of ticks of size=" << dimension << ", got size=" << ticksCollection.getSize();
  // Check the probability table
  // kind[i] == 0 -> the ith marginal is discrete
  // kind[i] == 1 -> the ith marginal is continuous
  UnsignedInteger totalSize = 1;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (kind[i] > 1)
      throw InvalidArgumentException(HERE) << "Kind must be in [[0, 1]]";
    if (!(ticksCollection[i].getSize() >= 1))
      throw InvalidArgumentException(HERE) << "Empty ticks";
    if (ticksCollection[i].getSize() == kind[i])
      throw InvalidArgumentException(HERE) << "Need at least 2 ticks for continuous variable";
    totalSize *= ticksCollection[i].getSize() - kind[i];
  }
  if (probabilityTable.getSize() != totalSize) throw InvalidArgumentException(HERE) << "Error: expected a probability table of size=" << totalSize << ", got size=" << probabilityTable.getSize();

  // cache some data
  Indices discretization(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    // Here, kind[i] == 0 <-> kind[i] is false <-> i is discrete
    discretization[i] = ticksCollection_[i].getSize() - kind_[i];
  Tuples generator(discretization);
  const UnsignedInteger tuplesSize = generator.getSize();
  Collection<Indices> coll(tuplesSize);
  for (UnsignedInteger i = 0; i < tuplesSize; ++i)
    coll[i] = generator.generateNext();
  allIndices_ = IndicesCollection(coll);
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    if (kind_[j] == DISCRETE)
      discreteIndices_.add(j);
    else
      continuousIndices_.add(j);
  Scalar weightSum = 0.0;
  for (UnsignedInteger i = 0; i < probabilityTable_.getSize(); ++ i)
    weightSum += probabilityTable_[i];
  normalizedProbabilityTable_ = probabilityTable_ / weightSum;
  DistFunc::rDiscreteSetup(normalizedProbabilityTable_, base_, alias_);

  setDimension(dimension);
  computeRange();
}

/* Comparison operator */
Bool MixedHistogramFiniteDiscreteDistribution::operator ==(const MixedHistogramFiniteDiscreteDistribution & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (ticksCollection_ == other.ticksCollection_) && (kind_ == other.kind_) && (probabilityTable_ == other.probabilityTable_);
}

Bool MixedHistogramFiniteDiscreteDistribution::equals(const DistributionImplementation & other) const
{
  const MixedHistogramFiniteDiscreteDistribution* p_other = dynamic_cast<const MixedHistogramFiniteDiscreteDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String MixedHistogramFiniteDiscreteDistribution::__repr__() const
{
  OSS oss(true);
  oss << "class=" << MixedHistogramFiniteDiscreteDistribution::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " ticksCollection=" << ticksCollection_
      << " kind=" << kind_
      << " probabilityTable=" << probabilityTable_;
  return oss;
}

String MixedHistogramFiniteDiscreteDistribution::__str__(const String & offset) const
{
  OSS oss(false);
  oss << offset << getClassName() << "(ticksCollection = " << ticksCollection_ << ", kind = " << kind_ << ", probabilityTable = " << probabilityTable_ << ")";
  return oss;
}

/* Virtual constructor */
MixedHistogramFiniteDiscreteDistribution * MixedHistogramFiniteDiscreteDistribution::clone() const
{
  return new MixedHistogramFiniteDiscreteDistribution(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void MixedHistogramFiniteDiscreteDistribution::computeRange()
{
  const UnsignedInteger dimension = getDimension();
  Point lowerBound(dimension);
  Point upperBound(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    const Point ticks(ticksCollection_[j]);
    lowerBound[j] = ticks[0];
    upperBound[j] = ticks[0];
    for (UnsignedInteger k = 1; k < ticks.getSize(); ++ k)
    {
      if (ticks[k] < lowerBound[j])
        lowerBound[j] = ticks[k];
      if (ticks[k] > upperBound[j])
        upperBound[j] = ticks[k];
    }
  }
  setRange(Interval(lowerBound, upperBound));
}


/* Get one realization of the distribution */
Point MixedHistogramFiniteDiscreteDistribution::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger index = DistFunc::rDiscrete(base_, alias_);
  Point realization(dimension);
  for (UnsignedInteger j = 0; j < discreteIndices_.getSize(); ++j)
  {
    const UnsignedInteger jDiscrete = discreteIndices_[j];
    const UnsignedInteger k = allIndices_(index, jDiscrete);
    const Point ticks(ticksCollection_[jDiscrete]);
    realization[jDiscrete] = ticks[k];
  }
  for (UnsignedInteger j = 0; j < continuousIndices_.getSize(); ++j)
  {
    const UnsignedInteger jContinuous = continuousIndices_[j];
    const UnsignedInteger k = allIndices_(index, jContinuous);
    const Point ticks(ticksCollection_[jContinuous]);
    realization[jContinuous] = ticks[k] + (ticks[k + 1] - ticks[k]) * RandomGenerator::Generate();
  }
  return realization;
}

/* Get a sample of the distribution */
Sample MixedHistogramFiniteDiscreteDistribution::getSample(const UnsignedInteger size) const
{
  return DistributionImplementation::getSample(size);
}

/* Get the PDF of the distribution */
Scalar MixedHistogramFiniteDiscreteDistribution::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  // build the list of discrete ticks indices, with early exit if no tick matches
  Indices discreteTicksIndices(discreteIndices_.getSize());
  for (UnsignedInteger j = 0; j < discreteIndices_.getSize(); ++ j)
  {
    const Point ticks(ticksCollection_[discreteIndices_[j]]);
    const UnsignedInteger index = ticks.find(point[discreteIndices_[j]]);
    if (index >= ticks.getSize())
      return 0.0;
    discreteTicksIndices[j] = index;
  }

  // loop over the cpt
  Scalar pdfValue = 0.0;
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    Bool skip = false;
    // first, loop over the discrete components
    for (UnsignedInteger j = 0; j < discreteIndices_.getSize(); ++j)
    {
      const UnsignedInteger k = allIndices_(i, discreteIndices_[j]);
      if (discreteTicksIndices[j] != k)
      {
        skip = true;
        break;
      }
    }

    // exclude non-matching discrete terms
    if (skip)
      continue;

    skip = false;

    // now compute the pdf over continuous components
    Scalar pdfI = 1.0;
    for (UnsignedInteger j = 0; j < continuousIndices_.getSize(); ++j)
    {
      const UnsignedInteger k = allIndices_(i, continuousIndices_[j]);
      const Point ticks(ticksCollection_[continuousIndices_[j]]);
      const Scalar x = point[continuousIndices_[j]];
      if ((x <= ticks[k]) || (x > ticks[k + 1]))
      {
        skip = true;
        break;
      }
      pdfI *= 1.0 / (ticks[k + 1] - ticks[k]);
    }

    // exclude non-matching continuous terms
    if (skip)
      continue;

    pdfValue += normalizedProbabilityTable_[i] * pdfI;
  }
  return pdfValue;
}


/* Get the CDF of the distribution */
Scalar MixedHistogramFiniteDiscreteDistribution::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  // build the list of discrete ticks, with early exit if no tick matches
  Indices discreteTicksIndices(discreteIndices_.getSize());
  for (UnsignedInteger j = 0; j < discreteIndices_.getSize(); ++ j)
  {
    const Point ticks(ticksCollection_[discreteIndices_[j]]);
    const Scalar x = point[discreteIndices_[j]];
    UnsignedInteger index = ticks.getSize();
    for (UnsignedInteger i = 0; i < ticks.getSize(); ++i)
      if (ticks[i] <= x)
        index = i;
    if (index >= ticks.getSize())
      return 0.0;
    discreteTicksIndices[j] = index;
  }

  // loop over the cpt
  Scalar cdfValue = 0.0;
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    Bool skip = false;
    // first, loop over the discrete components
    for (UnsignedInteger j = 0; j < discreteIndices_.getSize(); ++j)
    {
      const UnsignedInteger k = allIndices_(i, discreteIndices_[j]);
      if (k > discreteTicksIndices[j])
      {
        skip = true;
        break;
      }
    }

    // exclude non-matching discrete terms
    if (skip)
      continue;

    skip = false;

    // now compute the cdf over continuous components
    Scalar cdfI = 1.0;
    for (UnsignedInteger j = 0; j < continuousIndices_.getSize(); ++j)
    {
      const UnsignedInteger k = allIndices_(i, continuousIndices_[j]);
      const Point ticks(ticksCollection_[continuousIndices_[j]]);
      const Scalar x = point[continuousIndices_[j]];
      if (x <= ticks[k])
      {
        skip = true;
        break;
      }
      else if (x < ticks[k + 1])
        cdfI *= (x - ticks[k]) / (ticks[k + 1] - ticks[k]);
      //else (x>ticks[k + 1]: nothing to do
    }

    // exclude non-matching continuous terms
    if (skip)
      continue;

    cdfValue += normalizedProbabilityTable_[i] * cdfI;
  }
  return cdfValue;
}

Scalar MixedHistogramFiniteDiscreteDistribution::computeComplementaryCDF(const Point & point) const
{
  return DistributionImplementation::computeComplementaryCDF(point);
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex MixedHistogramFiniteDiscreteDistribution::computeCharacteristicFunction(const Scalar x) const
{
  if (getDimension() != 1)
    throw InvalidDimensionException(HERE) << "Error: cannot use the computeCharacteristicFunction method with distributions of dimension > 1";
  if (x == 0.0) return Complex(1.0);
  const UnsignedInteger size = normalizedProbabilityTable_.getSize();
  const Point ticks(ticksCollection_[0]);
  Complex localValue(0.0);
  if (kind_[0] == DISCRETE)
  {
    // Account for the product rounding error so close large ticks keep their
    // relative phase without subtracting a reference.
    for (UnsignedInteger i = 0; i < size; ++i)
      localValue += normalizedProbabilityTable_[i] * computeProductPhase(ticks[i], x);
  }
  else
  {
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      const Scalar lower = ticks[i];
      Scalar halfWidth = 0.0;
      Scalar halfWidthError = 0.0;
      computeHalfWidth(ticks[i], ticks[i + 1], halfWidth, halfWidthError);
      const Scalar reducedArgument = halfWidth * x;
      Scalar sinc;
      if (std::abs(reducedArgument) < 1.0e-4)
      {
        const Scalar square = reducedArgument * reducedArgument;
        sinc = 1.0 - square / 6.0 + square * square / 120.0;
      }
      else sinc = computeCompensatedSine(halfWidth, halfWidthError, x) / reducedArgument;
      // Keep the interval start and local half-width phases separate instead
      // of forming an overflowing midpoint first.
      const Complex binPhase = computeProductPhase(lower, x)
                               * computeProductPhase(halfWidth, x)
                               * computeProductPhase(halfWidthError, x);
      localValue += normalizedProbabilityTable_[i] * sinc * binPhase;
    }
  }
  return localValue;
}

/* Get the logarithm of the characteristic function of the distribution */
Complex MixedHistogramFiniteDiscreteDistribution::computeLogCharacteristicFunction(const Scalar x) const
{
  if (getDimension() != 1)
    throw InvalidDimensionException(HERE) << "Error: cannot use the computeLogCharacteristicFunction method with distributions of dimension > 1";
  if (x == 0.0) return Complex(0.0);
  const UnsignedInteger size = normalizedProbabilityTable_.getSize();
  const Point ticks(ticksCollection_[0]);
  Complex localValue(0.0);
  if (kind_[0] == DISCRETE)
  {
    for (UnsignedInteger i = 0; i < size; ++i)
      localValue += normalizedProbabilityTable_[i] * computeProductPhase(ticks[i], x);
  }
  else
  {
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      const Scalar lower = ticks[i];
      Scalar halfWidth = 0.0;
      Scalar halfWidthError = 0.0;
      computeHalfWidth(ticks[i], ticks[i + 1], halfWidth, halfWidthError);
      const Scalar reducedArgument = halfWidth * x;
      Scalar sinc;
      if (std::abs(reducedArgument) < 1.0e-4)
      {
        const Scalar square = reducedArgument * reducedArgument;
        sinc = 1.0 - square / 6.0 + square * square / 120.0;
      }
      else sinc = computeCompensatedSine(halfWidth, halfWidthError, x) / reducedArgument;
      const Complex binPhase = computeProductPhase(lower, x)
                               * computeProductPhase(halfWidth, x)
                               * computeProductPhase(halfWidthError, x);
      localValue += normalizedProbabilityTable_[i] * sinc * binPhase;
    }
  }
  // Center the phase on the mean so that no multiple of 2*pi is picked up
  // by the local expansion around the first tick.
  const Scalar mean = getMean()[0];
  const Scalar meanPhase = mean * x;
  if (!std::isfinite(meanPhase))
  {
    // The mean phase overflows while the local value remains finite: use its
    // principal logarithm instead of forming NaN in the centered product.
    if ((localValue.imag() == 0.0) && (localValue.real() < 0.0))
      return Complex(std::log(-localValue.real()), (x < 0.0 ? -M_PI : M_PI));
    return std::log(localValue);
  }
  const Scalar meanPhaseError = std::fma(mean, x, -meanPhase);
  const Complex centeredValue = localValue * std::conj(computeProductPhase(mean, x));
  Complex logCentered;
  if ((centeredValue.imag() == 0.0) && (centeredValue.real() < 0.0))
    logCentered = Complex(std::log(-centeredValue.real()), (x < 0.0 ? -M_PI : M_PI));
  else logCentered = std::log(centeredValue);
  Scalar phase = meanPhase + (meanPhaseError + logCentered.imag());
  const Scalar modulus = std::abs(localValue);
  if (modulus > 0.0)
  {
    const Complex targetDirection(localValue.real() / modulus, localValue.imag() / modulus);
    if (std::abs(std::exp(Complex(0.0, phase)) - targetDirection) > 1.0e-8)
      phase = std::atan2(targetDirection.imag(), targetDirection.real());
  }
  return Complex(logCentered.real(), phase);
}
/* Get the quantile of the distribution */
Point MixedHistogramFiniteDiscreteDistribution::computeQuantile(const Scalar prob,
    const Bool tail) const
{
  return DistributionImplementation::computeQuantile(prob, tail);
}

/* Get the i-th marginal distribution */
Distribution MixedHistogramFiniteDiscreteDistribution::getMarginal(const UnsignedInteger index) const
{
  const UnsignedInteger dimension = getDimension();
  if (index >= dimension) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  if (dimension == 1) return clone();

  // contract probability table
  const Point ticks(ticksCollection_[index]);
  const UnsignedInteger size = ticks.getSize();
  Point marginalProbabilityTable((kind_[index] == DISCRETE) ? size : size - 1);
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    const UnsignedInteger k = allIndices_(i, index);
    marginalProbabilityTable[k] += probabilityTable_[i];
  }

  Distribution marginal;
  if (kind_[index] == DISCRETE)
  {
    SampleImplementation support(size, 1);
    support.setData(ticks);
    marginal = FiniteDiscreteDistribution(support, marginalProbabilityTable);
  }
  else
  {
    marginal = Histogram(ticks, marginalProbabilityTable);
  }
  marginal.setDescription(Description(1, getDescription()[index]));
  return marginal;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution MixedHistogramFiniteDiscreteDistribution::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";

  Indices full(dimension);
  full.fill();
  if (indices == full) return clone();

  // contract probability table
  Indices marginalKind;
  PointCollection marginalTicksCollection;
  UnsignedInteger marginalTotalSize = 1;
  Indices discretization;
  for (UnsignedInteger j = 0; j < indices.getSize(); ++j)
  {
    const UnsignedInteger index = indices[j];
    marginalKind.add(kind_[index]);
    marginalTicksCollection.add(ticksCollection_[index]);
    const UnsignedInteger size = ticksCollection_[index].getSize();
    discretization.add((kind_[index] == DISCRETE) ? size : size - 1);
    marginalTotalSize *= discretization[j];
  }
  Point marginalProbabilityTable(marginalTotalSize);
  const UnsignedInteger totalSize = probabilityTable_.getSize();

  // compute the base of discretization to quickly retrieve the global marginal index
  Indices productDiscretization(indices.getSize(), 1);
  for (UnsignedInteger j = 1; j < indices.getSize(); ++j)
  {
    productDiscretization[j] = productDiscretization[j - 1] * discretization[j - 1];
  }

  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    // find the global marginal index
    UnsignedInteger marginalProbabilityTableIndex = 0;
    for (UnsignedInteger k = 0; k < indices.getSize(); ++k)
    {
      marginalProbabilityTableIndex += allIndices_(i, indices[k]) * productDiscretization[k];
    }
    marginalProbabilityTable[marginalProbabilityTableIndex] += probabilityTable_[i];
  }

  MixedHistogramFiniteDiscreteDistribution marginal(marginalTicksCollection, marginalKind, marginalProbabilityTable);
  marginal.setDescription(getDescription().select(indices));
  return marginal;
} // getMarginal(Indices)

/* Check if the distribution is continuous */
Bool MixedHistogramFiniteDiscreteDistribution::isContinuous() const
{
  const UnsignedInteger size = kind_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
    if (kind_[i] == DISCRETE) return false;
  return true;
}

/* Check if the distribution is discrete */
Bool MixedHistogramFiniteDiscreteDistribution::isDiscrete() const
{
  const UnsignedInteger size = kind_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
    if (kind_[i] == CONTINUOUS) return false;
  return true;
}

/* Check if the distribution is integral */
Bool MixedHistogramFiniteDiscreteDistribution::isIntegral() const
{
  const Scalar epsilon = ResourceMap::GetAsScalar("Distribution-SupportEpsilon");
  const UnsignedInteger size = kind_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    if (kind_[i] == CONTINUOUS) return false;
    const UnsignedInteger supportSize = ticksCollection_[i].getSize();
    for (UnsignedInteger j = 0; j < supportSize; ++j)
    {
      const Scalar x = ticksCollection_[i][j];
      if (std::abs(x - floor(x + 0.5)) > epsilon) return false;
    }
  } // i
  return true;
}


/* Compute the mean of the distribution */
void MixedHistogramFiniteDiscreteDistribution::computeMean() const
{
  const UnsignedInteger dimension = getDimension();
  mean_ = Point(dimension);
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    Point meani(dimension);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const UnsignedInteger k = allIndices_(i, j);
      const Point ticks(ticksCollection_[j]);
      if (kind_[j] == DISCRETE)
        meani[j] = ticks[k];
      else
      {
        // Halve the sum when finite to avoid premature underflow, and halve
        // each endpoint separately only when their sum would overflow.
        const Scalar endpointSum = ticks[k] + ticks[k + 1];
        meani[j] = std::isfinite(endpointSum)
                   ? 0.5 * endpointSum
                   : 0.5 * ticks[k] + 0.5 * ticks[k + 1];
      }
    }
    mean_ += meani * normalizedProbabilityTable_[i];
  }
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point MixedHistogramFiniteDiscreteDistribution::getStandardDeviation() const
{
  const UnsignedInteger dimension = getDimension();
  Point standardDeviation(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    standardDeviation[i] = getMarginal(i).getStandardDeviation()[0];
  return standardDeviation;
}

/* Get the skewness of the distribution */
Point MixedHistogramFiniteDiscreteDistribution::getSkewness() const
{
  const UnsignedInteger dimension = getDimension();
  Point skewness(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    skewness[i] = getMarginal(i).getSkewness()[0];
  return skewness;
}

/* Get the kurtosis of the distribution */
Point MixedHistogramFiniteDiscreteDistribution::getKurtosis() const
{
  const UnsignedInteger dimension = getDimension();
  Point kurtosis(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    kurtosis[i] = getMarginal(i).getKurtosis()[0];
  return kurtosis;
}

/* Compute the covariance of the distribution */
void MixedHistogramFiniteDiscreteDistribution::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  covariance_ = CovarianceMatrix(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
    covariance_(j, j) = 0.0;
  // First, compute E(X.X^t)
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i)
  {
    Point meanI(dimension);
    Point varianceI(dimension);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const UnsignedInteger k = allIndices_(i, j);
      const Point ticks(ticksCollection_[j]);
      if (kind_[j] == DISCRETE)
        meanI[j] = ticks[k];
      else
      {
        meanI[j] = 0.5 * (ticks[k] + ticks[k + 1]);
        const Scalar eta = ticks[k + 1] - ticks[k];
        varianceI[j] = eta * eta / 12.0;
      }
    }
    for(UnsignedInteger row = 0; row < dimension; ++row)
      for(UnsignedInteger column = 0; column <= row; ++column)
        covariance_(row, column) += normalizedProbabilityTable_[i] * (((row == column) ? varianceI[row] : 0.0) + meanI[row] * meanI[column]);
  }
  // Then, subtract E(X).E(X)^t
  const Point mean(getMean());
  for(UnsignedInteger row = 0; row < dimension; ++row)
    for(UnsignedInteger column = 0; column <= row; ++column)
      covariance_(row, column) -= mean[row] * mean[column];
  isAlreadyComputedCovariance_ = true;
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution MixedHistogramFiniteDiscreteDistribution::getStandardRepresentative() const
{
  return clone();
}

/* Ticks collection accessor */
void MixedHistogramFiniteDiscreteDistribution::setTicksCollection(const Collection<Point> & ticksCollection)
{
  *this = MixedHistogramFiniteDiscreteDistribution(ticksCollection, kind_, probabilityTable_);
  computeRange();
}

Collection<Point> MixedHistogramFiniteDiscreteDistribution::getTicksCollection() const
{
  return ticksCollection_;
}

/* Kind accessor */
void MixedHistogramFiniteDiscreteDistribution::setKind(const Indices & kind)
{
  *this = MixedHistogramFiniteDiscreteDistribution(ticksCollection_, kind, probabilityTable_);
  computeRange();
}

Indices MixedHistogramFiniteDiscreteDistribution::getKind() const
{
  return kind_;
}

/* Probability table accessor */
void MixedHistogramFiniteDiscreteDistribution::setProbabilityTable(const Point & probabilityTable)
{
  *this = MixedHistogramFiniteDiscreteDistribution(ticksCollection_, kind_, probabilityTable);
  computeRange();
}

Point MixedHistogramFiniteDiscreteDistribution::getProbabilityTable() const
{
  return probabilityTable_;
}

Point MixedHistogramFiniteDiscreteDistribution::getParameter() const
{
  return getProbabilityTable();
}

void MixedHistogramFiniteDiscreteDistribution::setParameter(const Point & parameter)
{
  setProbabilityTable(parameter);
}

Description MixedHistogramFiniteDiscreteDistribution::getParameterDescription() const
{
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  Description description(totalSize);
  for (UnsignedInteger i = 0; i < totalSize; ++i)
    description[i] = OSS() << "p_" << i;
  return description;
}

/* Conversion as a Mixture */
Mixture MixedHistogramFiniteDiscreteDistribution::asMixture() const
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger totalSize = probabilityTable_.getSize();
  Mixture mixture;
  // Special case: dimension 1
  if (dimension == 1)
  {
    const Point ticks(ticksCollection_[0]);
    if (kind_[0] == DISCRETE)
    {
      const UnsignedInteger size = ticks.getSize();
      SampleImplementation support(size, 1);
      support.setData(ticks);
      mixture = Mixture(Mixture::DistributionCollection(1, FiniteDiscreteDistribution(support, probabilityTable_)));
    }
    // Continuous
    else
      mixture = Mixture(Mixture::DistributionCollection(1, Histogram(ticks, probabilityTable_)));
  } // dimension == 1
  else
  {
    Bool allDiscrete = (discreteIndices_.getSize() == dimension);
    // Multivariate discrete
    if (allDiscrete)
    {
      Sample support(totalSize, dimension);
      for (UnsignedInteger i = 0; i < totalSize; ++i)
      {
        for (UnsignedInteger j = 0; j < dimension; ++j)
          support(i, j) = ticksCollection_[j][allIndices_(i, j)];
      }
      mixture = Mixture(Mixture::DistributionCollection(1, FiniteDiscreteDistribution(support, probabilityTable_)));
    } // allDiscrete
    else
    {
      Mixture::DistributionCollection atoms(totalSize);
      for (UnsignedInteger i = 0; i < totalSize; ++i)
      {
        Mixture::DistributionCollection subAtoms(dimension);
        for (UnsignedInteger j = 0; j < dimension; ++j)
        {
          const UnsignedInteger k = allIndices_(i, j);
          const Point ticks = ticksCollection_[j];
          if (kind_[j] == DISCRETE)
            subAtoms[j] = Dirac(Point(1, ticks[k]));
          // Continuous
          else
            subAtoms[j] = Uniform(ticks[k], ticks[k + 1]);
        } // j
        atoms[i] = JointDistribution(subAtoms);
      } // i
      mixture = Mixture(atoms, probabilityTable_);
    } // At least one continuous
  } // dimension > 1
  mixture.setDescription(getDescription());
  return mixture;
}

void MixedHistogramFiniteDiscreteDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "ticksCollection_", ticksCollection_ );
  adv.saveAttribute( "kind_", kind_ );
  adv.saveAttribute( "probabilityTable_", probabilityTable_ );
}

/* Method load() reloads the object from the StorageManager */
void MixedHistogramFiniteDiscreteDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "ticksCollection_", ticksCollection_ );
  adv.loadAttribute( "kind_", kind_ );
  adv.loadAttribute( "probabilityTable_", probabilityTable_ );
  // Rebuild the derived data cached by the constructors
  const UnsignedInteger dimension = kind_.getSize();
  Indices discretization(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    discretization[i] = ticksCollection_[i].getSize() - kind_[i];
  Tuples generator(discretization);
  const UnsignedInteger tuplesSize = generator.getSize();
  Collection<Indices> coll(tuplesSize);
  for (UnsignedInteger i = 0; i < tuplesSize; ++i)
    coll[i] = generator.generateNext();
  allIndices_ = IndicesCollection(coll);
  discreteIndices_.clear();
  continuousIndices_.clear();
  for (UnsignedInteger j = 0; j < dimension; ++ j)
    if (kind_[j] == DISCRETE)
      discreteIndices_.add(j);
    else
      continuousIndices_.add(j);
  Scalar weightSum = 0.0;
  for (UnsignedInteger i = 0; i < probabilityTable_.getSize(); ++ i)
    weightSum += probabilityTable_[i];
  normalizedProbabilityTable_ = probabilityTable_ / weightSum;
  DistFunc::rDiscreteSetup(normalizedProbabilityTable_, base_, alias_);
  computeRange();
}

/* Description accessor */
void MixedHistogramFiniteDiscreteDistribution::setDescription(const Description & description)
{
  DistributionImplementation::setDescription(description);
}

END_NAMESPACE_OPENTURNS
