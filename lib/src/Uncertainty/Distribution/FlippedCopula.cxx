//                                               -*- C++ -*-
/**
 *  @brief The FlippedCopula distribution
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

#include "openturns/FlippedCopula.hxx"
#include "openturns/BlockIndependentCopula.hxx"
#include "openturns/ComposedFunction.hxx"
#include "openturns/IndependentCopula.hxx"
#include "openturns/Interval.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/NormalCopula.hxx"
#include "openturns/OSS.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/StudentCopula.hxx"

#ifdef OPENTURNS_HAVE_MPFR
#include <boost/multiprecision/mpfr.hpp>
#endif

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(FlippedCopula)

static const Factory<FlippedCopula> Factory_FlippedCopula;

namespace
{

Scalar FlipSign(const Indices & flippedIndices,
                const UnsignedInteger index)
{
  return flippedIndices.contains(index) ? -1.0 : 1.0;
}

CorrelationMatrix ReflectedCorrelationMatrix(const CorrelationMatrix & shape,
                                             const Indices & flippedIndices)
{
  const UnsignedInteger dimension = shape.getDimension();
  CorrelationMatrix reflectedShape(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < i; ++j)
      reflectedShape(i, j) = FlipSign(flippedIndices, i) * FlipSign(flippedIndices, j) * shape(i, j);
  return reflectedShape;
}

/* Build the affine map reflecting the selected coordinates: u_i -> 1 - u_i
   for flipped indices and u_i -> u_i otherwise. */
LinearFunction BuildReflectionFunction(const UnsignedInteger dimension,
                                       const Indices & flippedIndices)
{
  const Point center(dimension, 0.0);
  Point constant(dimension, 0.0);
  Matrix linear(dimension, dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (flippedIndices.contains(i))
    {
      constant[i] = 1.0;
      linear(i, i) = -1.0;
    }
    else
      linear(i, i) = 1.0;
  }
  return LinearFunction(center, constant, linear);
}

/* Build an equivalent parametric copula for the elliptical families that are
   closed under coordinate reflections. The returned distribution is valid
   only when found is true. */
Distribution BuildEquivalentEllipticalCopula(const Distribution & copula,
                                             const Indices & flippedIndices,
                                             Bool & found)
{
  found = false;
  const DistributionImplementation * implementation = copula.getImplementation().get();
  if (const NormalCopula * normal = dynamic_cast<const NormalCopula *>(implementation))
  {
    found = true;
    return NormalCopula(ReflectedCorrelationMatrix(normal->getShapeMatrix(), flippedIndices));
  }
  if (const StudentCopula * student = dynamic_cast<const StudentCopula *>(implementation))
  {
    // Use the shape parameter directly: the base Student shape lookup goes
    // through the covariance and rejects low degrees of freedom. Keep the
    // general reflection formulas for non-integral nu, where the base bivariate
    // Student CDF is not reliable for negative correlations.
    const Scalar nu = student->getNu();
    if (nu != std::floor(nu))
      return Distribution();
    found = true;
    return StudentCopula(nu, ReflectedCorrelationMatrix(student->getR(), flippedIndices));
  }
  if (const BlockIndependentCopula * block = dynamic_cast<const BlockIndependentCopula *>(implementation))
  {
    if (block->hasEllipticalCopula())
    {
      const BlockIndependentCopula::DistributionCollection collection(block->getCopulaCollection());
      if (collection.getSize() == 1)
        return BuildEquivalentEllipticalCopula(collection[0], flippedIndices, found);
      // By contract, a multi-block BlockIndependentCopula has an elliptical
      // copula only when all its blocks are NormalCopula instances.
      found = true;
      return NormalCopula(ReflectedCorrelationMatrix(block->getShapeMatrix(), flippedIndices));
    }
  }
  return Distribution();
}

}

/* Default constructor */
FlippedCopula::FlippedCopula()
  : DistributionImplementation()
  , copula_(IndependentCopula(1))
  , flippedIndices_()
{
  isCopula_ = true;
  setName("FlippedCopula");
  setDimension(1);
  setDescription(copula_.getDescription());
  setParallel(copula_.getImplementation()->isParallel());
  computeRange();
  updateEquivalentEllipticalCopula();
}

/* Parameters constructor */
FlippedCopula::FlippedCopula(const Distribution & copula,
                             const Indices & flippedIndices)
  : DistributionImplementation()
  , copula_()
  , flippedIndices_()
{
  if (!copula.isCopula())
    throw InvalidArgumentException(HERE) << "Error: the given distribution is not a copula";
  const UnsignedInteger dimension = copula.getDimension();
  if (dimension == 0)
    throw InvalidArgumentException(HERE) << "Error: the base copula must have a positive dimension";
  if (!flippedIndices.check(dimension))
    throw InvalidArgumentException(HERE) << "Error: the flipped indices must be distinct indices in [0, "
                                         << dimension - 1 << "], here flippedIndices=" << flippedIndices
                                         << " and dimension=" << dimension;
  copula_ = copula;
  flippedIndices_ = flippedIndices;
  std::sort(flippedIndices_.begin(), flippedIndices_.end());
  isCopula_ = true;
  setName("FlippedCopula");
  setDimension(dimension);
  setDescription(copula_.getDescription());
  setParallel(copula_.getImplementation()->isParallel());
  computeRange();
  updateEquivalentEllipticalCopula();
}

/* Comparison operator */
Bool FlippedCopula::operator ==(const FlippedCopula & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other)
         && (copula_ == other.copula_)
         && (flippedIndices_ == other.flippedIndices_);
}

Bool FlippedCopula::equals(const DistributionImplementation & other) const
{
  const FlippedCopula* p_other = dynamic_cast<const FlippedCopula*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String FlippedCopula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << FlippedCopula::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " baseCopula=" << copula_
      << " flippedIndices=" << flippedIndices_;
  return oss;
}

String FlippedCopula::__str__(const String & offset) const
{
  OSS oss(false);
  oss << offset << getClassName() << "(" << copula_ << ", " << flippedIndices_ << ")";
  return oss;
}

/* Virtual constructor */
FlippedCopula * FlippedCopula::clone() const
{
  return new FlippedCopula(*this);
}

/* Get one realization of the FlippedCopula distribution */
Point FlippedCopula::getRealization() const
{
  Point realization(copula_.getRealization());
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    realization[index] = 1.0 - realization[index];
  }
  return realization;
}

/* Get a sample of the FlippedCopula distribution */
Sample FlippedCopula::getSample(const UnsignedInteger size) const
{
  Sample sample(copula_.getSample(size));
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    for (UnsignedInteger k = 0; k < size; ++k)
      sample(k, index) = 1.0 - sample(k, index);
  }
  sample.setDescription(getDescription());
  return sample;
}

/* Get the PDF of the FlippedCopula distribution */
Scalar FlippedCopula::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();
  Point reflectedPoint(point);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    reflectedPoint[index] = 1.0 - reflectedPoint[index];
  }
  return copula_.computePDF(reflectedPoint);
}

/* Get the log-PDF of the FlippedCopula distribution */
Scalar FlippedCopula::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();
  Point reflectedPoint(point);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    reflectedPoint[index] = 1.0 - reflectedPoint[index];
  }
  return copula_.computeLogPDF(reflectedPoint);
}

/* Get the DDF of the FlippedCopula distribution */
Point FlippedCopula::computeDDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();
  Point reflectedPoint(point);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    reflectedPoint[index] = 1.0 - reflectedPoint[index];
  }
  Point ddf(copula_.computeDDF(reflectedPoint));
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
    ddf[flippedIndices_[i]] = -ddf[flippedIndices_[i]];
  return ddf;
}

/* Get the CDF of the FlippedCopula distribution */
Scalar FlippedCopula::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();

  // Identity flip set: delegate directly to the base copula
  if (flippedIndices_.getSize() == 0)
    return copula_.computeCDF(point);

  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (point[i] <= 0.0) return 0.0;

  // Reflection of independent uniform coordinates is still independent uniform
  if (copula_.hasIndependentCopula())
  {
    Scalar product = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
      product *= std::min(point[i], 1.0);
    return product;
  }

  // Elliptical copulas are closed under coordinate reflections: evaluate the
  // equivalent parametric copula directly instead of summing 2^k terms
  if (hasEquivalentEllipticalCopula_)
    return equivalentEllipticalCopula_.computeCDF(point);

  // All-flipped copula is the survival copula: use the base survival function
  // directly, avoiding the alternating sum of 2^dimension terms
  if (flippedIndices_.getSize() == dimension)
  {
    Point complementPoint(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
      complementPoint[i] = point[i] <= 0.0 ? 1.0 : std::max(0.0, 1.0 - point[i]);
    return copula_.computeSurvivalFunction(complementPoint);
  }

  // Bivariate single-flip closed forms require a single base CDF evaluation
  if ((dimension == 2) && (flippedIndices_.getSize() == 1))
  {
    const UnsignedInteger flippedIndex = flippedIndices_[0];
    const UnsignedInteger otherIndex = 1 - flippedIndex;
    const Scalar otherValue = std::min(point[otherIndex], 1.0);
    Point basePoint(2);
    basePoint[flippedIndex] = std::max(0.0, 1.0 - point[flippedIndex]);
    basePoint[otherIndex] = otherValue;
    return otherValue - copula_.computeCDF(basePoint);
  }

  Point basePoint(dimension, 1.0);
  Indices activeFlips;
  Indices isFlipped(dimension, 0);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
  {
    const UnsignedInteger index = flippedIndices_[i];
    isFlipped[index] = 1;
    if (point[index] < 1.0)
    {
      activeFlips.add(index);
      basePoint[index] = 1.0;
    }
    else
      basePoint[index] = 1.0;
  }
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (!isFlipped[i])
      basePoint[i] = std::min(point[i], 1.0);

  const UnsignedInteger activeDimension = activeFlips.getSize();
  if (activeDimension >= static_cast<UnsignedInteger>(std::numeric_limits<UnsignedInteger>::digits))
    throw NotYetImplementedException(HERE) << "Error: the CDF computation with " << activeDimension
                                            << " active flipped coordinates is too large";
  const UnsignedInteger numberOfTerms = UnsignedInteger(1) << activeDimension;
#ifdef OPENTURNS_HAVE_MPFR
  boost::multiprecision::mpfr_float_500 sum(0.0);
#else
  Scalar sum = 0.0;
  Scalar error = 0.0;
#endif
  for (UnsignedInteger mask = 0; mask < numberOfTerms; ++mask)
  {
    Bool odd = false;
    for (UnsignedInteger k = 0; k < activeDimension; ++k)
    {
      const UnsignedInteger index = activeFlips[k];
      if (mask & (UnsignedInteger(1) << k))
      {
        basePoint[index] = 1.0 - point[index];
        odd = !odd;
      }
      else
        basePoint[index] = 1.0;
    }
    const Scalar term = copula_.computeCDF(basePoint);
    const Scalar signedTerm = odd ? -term : term;
#ifdef OPENTURNS_HAVE_MPFR
    sum += signedTerm;
#else
    const Scalar y = signedTerm - error;
    const Scalar t = sum + y;
    error = (t - sum) - y;
    sum = t;
#endif
  }
#ifdef OPENTURNS_HAVE_MPFR
  return sum.convert_to<Scalar>();
#else
  return sum;
#endif
}

/* Get the survival function of the FlippedCopula distribution */
Scalar FlippedCopula::computeSurvivalFunction(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();

  // Identity flip set: delegate directly to the base copula
  if (flippedIndices_.getSize() == 0)
    return copula_.computeSurvivalFunction(point);

  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (point[i] >= 1.0) return 0.0;

  // Reflection of independent uniform coordinates is still independent uniform
  if (copula_.hasIndependentCopula())
  {
    Scalar product = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
      product *= point[i] <= 0.0 ? 1.0 : 1.0 - point[i];
    return product;
  }

  // Elliptical copulas are closed under coordinate reflections
  if (hasEquivalentEllipticalCopula_)
    return equivalentEllipticalCopula_.computeSurvivalFunction(point);

  // All-flipped copula is the survival copula: its survival function is the
  // base CDF evaluated at the reflected point
  if (flippedIndices_.getSize() == dimension)
  {
    Point complementPoint(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
      complementPoint[i] = point[i] <= 0.0 ? 1.0 : std::min(1.0, 1.0 - point[i]);
    return copula_.computeCDF(complementPoint);
  }

  Point lowerBound(dimension);
  Point upperBound(dimension);
  Indices isFlipped(dimension, 0);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
    isFlipped[flippedIndices_[i]] = 1;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (point[i] <= 0.0)
    {
      lowerBound[i] = 0.0;
      upperBound[i] = 1.0;
    }
    else if (isFlipped[i])
    {
      lowerBound[i] = 0.0;
      upperBound[i] = 1.0 - point[i];
    }
    else
    {
      lowerBound[i] = point[i];
      upperBound[i] = 1.0;
    }
  }
  return copula_.computeProbability(Interval(lowerBound, upperBound));
}

/* Get the probability content of an interval */
Scalar FlippedCopula::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension
                                         << ", here dimension=" << interval.getDimension();

  // Identity flip set: delegate directly to the base copula
  if (flippedIndices_.getSize() == 0)
    return copula_.computeProbability(interval);

  const Interval intersect(interval.intersect(Interval(dimension)));
  if (intersect.isEmpty()) return 0.0;
  const Point lowerBound(intersect.getLowerBound());
  const Point upperBound(intersect.getUpperBound());
  Point mappedLowerBound(dimension);
  Point mappedUpperBound(dimension);
  Indices isFlipped(dimension, 0);
  for (UnsignedInteger i = 0; i < flippedIndices_.getSize(); ++i)
    isFlipped[flippedIndices_[i]] = 1;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (isFlipped[i])
    {
      mappedLowerBound[i] = 1.0 - upperBound[i];
      mappedUpperBound[i] = 1.0 - lowerBound[i];
    }
    else
    {
      mappedLowerBound[i] = lowerBound[i];
      mappedUpperBound[i] = upperBound[i];
    }
  }
  return copula_.computeProbability(Interval(mappedLowerBound, mappedUpperBound));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution FlippedCopula::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension))
    throw InvalidArgumentException(HERE) << "Error: the indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  if (indices.getSize() == 1) return IndependentCopula(1);
  const Distribution baseMarginal(copula_.getMarginal(indices));
  Indices localFlips;
  for (UnsignedInteger k = 0; k < indices.getSize(); ++k)
    if (flippedIndices_.contains(indices[k])) localFlips.add(k);
  return new FlippedCopula(baseMarginal, localFlips);
}

/* Parameters value and description accessor */
FlippedCopula::PointWithDescriptionCollection FlippedCopula::getParametersCollection() const
{
  return copula_.getParametersCollection();
}

/* Parameters value accessor */
Point FlippedCopula::getParameter() const
{
  return copula_.getParameter();
}

/* Parameters value accessor */
void FlippedCopula::setParameter(const Point & parameters)
{
  const Description description(getDescription());
  Distribution newCopula(copula_);
  newCopula.setParameter(parameters);
  setBaseCopula(newCopula);
  setDescription(description);
}

/* Parameters description accessor */
Description FlippedCopula::getParameterDescription() const
{
  return copula_.getParameterDescription();
}

/* Compute the covariance of the distribution */
void FlippedCopula::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  covariance_ = CovarianceMatrix(dimension);
  const CovarianceMatrix baseCovariance(copula_.getCovariance());
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    covariance_(i, i) = baseCovariance(i, i);
    for (UnsignedInteger j = 0; j < i; ++j)
      covariance_(i, j) = FlipSign(flippedIndices_, i) * FlipSign(flippedIndices_, j) * baseCovariance(i, j);
  }
  isAlreadyComputedCovariance_ = true;
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix FlippedCopula::getKendallTau() const
{
  const UnsignedInteger dimension = getDimension();
  const CorrelationMatrix baseTau(copula_.getKendallTau());
  CorrelationMatrix tau(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < i; ++j)
      tau(i, j) = FlipSign(flippedIndices_, i) * FlipSign(flippedIndices_, j) * baseTau(i, j);
  return tau;
}

/* Get the Spearman correlation of the distribution */
CorrelationMatrix FlippedCopula::getSpearmanCorrelation() const
{
  const UnsignedInteger dimension = getDimension();
  const CorrelationMatrix baseSpearman(copula_.getSpearmanCorrelation());
  CorrelationMatrix spearman(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    for (UnsignedInteger j = 0; j < i; ++j)
      spearman(i, j) = FlipSign(flippedIndices_, i) * FlipSign(flippedIndices_, j) * baseSpearman(i, j);
  return spearman;
}

/* Get the shape matrix of the distribution, ie the correlation matrix
   of its copula if it is elliptical */
CorrelationMatrix FlippedCopula::getShapeMatrix() const
{
  return ReflectedCorrelationMatrix(copula_.getShapeMatrix(), flippedIndices_);
}

/* Compute the entropy of the distribution */
Scalar FlippedCopula::computeEntropy() const
{
  return copula_.computeEntropy();
}

/* Check if the distribution is elliptical */
Bool FlippedCopula::isElliptical() const
{
  return copula_.isElliptical();
}

/* Check if the distribution is continuous */
Bool FlippedCopula::isContinuous() const
{
  return copula_.isContinuous();
}

/* Check if the distribution is discrete */
Bool FlippedCopula::isDiscrete() const
{
  return copula_.isDiscrete();
}

/* Tell if the distribution is integer valued */
Bool FlippedCopula::isIntegral() const
{
  return copula_.isIntegral();
}

/* Check if the distribution has an independent copula */
Bool FlippedCopula::hasIndependentCopula() const
{
  return copula_.hasIndependentCopula();
}

/* Check if the distribution has an elliptical copula */
Bool FlippedCopula::hasEllipticalCopula() const
{
  return copula_.hasEllipticalCopula();
}

/* Get the standard distribution */
Distribution FlippedCopula::getStandardDistribution() const
{
  return copula_.getStandardDistribution();
}

/* Get the isoprobabilist transformation */
FlippedCopula::IsoProbabilisticTransformation FlippedCopula::getIsoProbabilisticTransformation() const
{
  const IsoProbabilisticTransformation baseTransformation(copula_.getIsoProbabilisticTransformation());
  if (flippedIndices_.getSize() == 0)
    return baseTransformation;
  const LinearFunction reflection(BuildReflectionFunction(getDimension(), flippedIndices_));
  const ComposedFunction transformation(baseTransformation, reflection);
  return transformation;
}

/* Get the inverse isoprobabilist transformation */
FlippedCopula::InverseIsoProbabilisticTransformation FlippedCopula::getInverseIsoProbabilisticTransformation() const
{
  const InverseIsoProbabilisticTransformation baseInverse(copula_.getInverseIsoProbabilisticTransformation());
  if (flippedIndices_.getSize() == 0)
    return baseInverse;
  const LinearFunction reflection(BuildReflectionFunction(getDimension(), flippedIndices_));
  const ComposedFunction transformation(reflection, baseInverse);
  return transformation;
}

/* Update the equivalent elliptical copula cache */
void FlippedCopula::updateEquivalentEllipticalCopula()
{
  hasEquivalentEllipticalCopula_ = false;
  if ((flippedIndices_.getSize() == 0) || !copula_.hasEllipticalCopula() || copula_.hasIndependentCopula())
    return;
  Bool found = false;
  const Distribution candidate(BuildEquivalentEllipticalCopula(copula_, flippedIndices_, found));
  if (found)
  {
    equivalentEllipticalCopula_ = candidate;
    hasEquivalentEllipticalCopula_ = true;
  }
}

/* Base copula accessor */
void FlippedCopula::setBaseCopula(const Distribution & copula)
{
  if (!copula.isCopula())
    throw InvalidArgumentException(HERE) << "Error: the given distribution is not a copula";
  if (copula.getDimension() != getDimension())
    throw InvalidArgumentException(HERE) << "Error: the new base copula must have dimension=" << getDimension()
                                         << ", here dimension=" << copula.getDimension();
  copula_ = copula;
  setDescription(copula_.getDescription());
  setParallel(copula_.getImplementation()->isParallel());
  computeRange();
  isAlreadyComputedCovariance_ = false;
  updateEquivalentEllipticalCopula();
}

Distribution FlippedCopula::getBaseCopula() const
{
  return copula_;
}

/* Flipped indices accessor */
void FlippedCopula::setFlippedIndices(const Indices & flippedIndices)
{
  const UnsignedInteger dimension = getDimension();
  if (!flippedIndices.check(dimension))
    throw InvalidArgumentException(HERE) << "Error: the flipped indices must be distinct indices in [0, "
                                         << dimension - 1 << "], here flippedIndices=" << flippedIndices
                                         << " and dimension=" << dimension;
  flippedIndices_ = flippedIndices;
  std::sort(flippedIndices_.begin(), flippedIndices_.end());
  isAlreadyComputedCovariance_ = false;
  updateEquivalentEllipticalCopula();
}

Indices FlippedCopula::getFlippedIndices() const
{
  return flippedIndices_;
}

/* Method save() stores the object through the StorageManager */
void FlippedCopula::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("copula_", copula_);
  adv.saveAttribute("flippedIndices_", flippedIndices_);
}

/* Method load() reloads the object from the StorageManager */
void FlippedCopula::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("copula_", copula_);
  adv.loadAttribute("flippedIndices_", flippedIndices_);
  if (!copula_.isCopula())
    throw InvalidArgumentException(HERE) << "Error: the loaded base distribution is not a copula";
  if (copula_.getDimension() != getDimension())
    throw InvalidArgumentException(HERE) << "Error: the loaded base copula has dimension=" << copula_.getDimension()
                                         << " incompatible with the loaded dimension=" << getDimension();
  if (!flippedIndices_.check(getDimension()))
    throw InvalidArgumentException(HERE) << "Error: the loaded flipped indices=" << flippedIndices_
                                         << " are invalid for dimension=" << getDimension();
  std::sort(flippedIndices_.begin(), flippedIndices_.end());
  setParallel(copula_.getImplementation()->isParallel());
  computeRange();
  updateEquivalentEllipticalCopula();
}

END_NAMESPACE_OPENTURNS
