//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for all Mixtures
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
#include <limits>
#include <set>
#include <utility>
#include "openturns/Mixture.hxx"
#include "openturns/Log.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/GraphImplementation.hxx"
#include "openturns/Curve.hxx"
#include "openturns/Polygon.hxx"
#include "openturns/Text.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Mixture)

static const Factory<Mixture> Factory_Mixture;

/* Default constructor */
Mixture::Mixture()
  : DistributionImplementation()
{
  setName("Mixture");
  // Set an empty range
  setDistributionCollection(DistributionCollection(1));
}

/* Parameters constructor */
Mixture::Mixture(const DistributionCollection & coll)
  : DistributionImplementation()
{
  setName("Mixture");
  // We could NOT set distributionCollection_ in the member area of the constructor
  // because we must check before if the collection is valid (ie, if all the
  // distributions of the collection have the same dimension). We do this by calling
  // the setDistributionCollection() method that do it for us.
  // This call set also the range.
  setDistributionCollection(coll);
}

/* Parameters constructor */
Mixture::Mixture(const DistributionCollection & coll,
                 const Point & weights)
  : DistributionImplementation()
  , distributionCollection_()
  , base_()
  , alias_()
  , uniformWeights_(true)
  , p_()
  , pdfApproximationCDF_()
  , cdfApproximation_()
  , pdfApproximationCCDF_()
  , ccdfApproximation_()
  , useApproximatePDFCDF_(false)
{
  setName("Mixture");
  if (coll.getSize() != weights.getSize()) throw InvalidArgumentException(HERE) << "Error: the weight size " << weights.getSize() << " must be equal to the distribution collection size " << coll.getSize();
  // We could NOT set distributionCollection_ in the member area of the constructor
  // because we must check before if the collection is valid (ie, if all the
  // distributions of the collection have the same dimension). We do this by calling
  // the setDistributionCollection() method that do it for us.
  // This call set also the range.
  setDistributionCollectionWithWeights( coll, weights );
}

/* Comparison operator */
Bool Mixture::operator ==(const Mixture & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && distributionCollection_ == other.distributionCollection_ && p_ == other.p_;
}

Bool Mixture::equals(const DistributionImplementation & other) const
{
  const Mixture* p_other = dynamic_cast<const Mixture*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Mixture::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Mixture::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " distributionCollection=" << distributionCollection_
      << " base=" << base_
      << " alias=" << alias_;
  return oss;
}

String Mixture::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(";
  String separator("");
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    oss << separator << "(w = " << p_[i] << ", d = " << distributionCollection_[i] << ")";
    separator = ", ";
  }
  oss << ")";
  return oss;
}

/* Weights accessor */
Point Mixture::getWeights() const
{
  return p_;
}

void Mixture::setWeights(const Point & weights)
{
  const DistributionCollection coll(distributionCollection_);
  setDistributionCollectionWithWeights( coll, weights);
}

/* Compute the numerical range of the distribution given the parameters values */
void Mixture::computeRange()
{
  const UnsignedInteger size = distributionCollection_.getSize();
  if (size == 0) return;
  Interval range(distributionCollection_[0].getRange());
  for (UnsignedInteger i = 1; i < size; ++i) range = range.join(distributionCollection_[i].getRange());
  setRange(range);
}

/* Distribution collection accessor */
void Mixture::setDistributionCollection(const DistributionCollection & coll)
{
  const UnsignedInteger size = coll.getSize();
  // Weights are handled internally: default to uniform weights,
  // use the (coll, weights) constructor or setWeights for non-uniform weights
  Point weights(size, 1.0);
  setDistributionCollectionWithWeights(coll, weights);
}

void Mixture::setDistributionCollectionWithWeights(const DistributionCollection & coll,
    const Point & weights)
{
  // Not const because the collection will be simplified and its size reduced
  UnsignedInteger size = coll.getSize();
  if (size == 0) throw InvalidArgumentException(HERE) << "Cannot build a Mixture based on an empty distribution collection.";
  if (weights.getSize() != size) throw InvalidArgumentException(HERE) << "The number of weights=" << weights.getSize() << " is different from the number of distributions=" << size << ".";
  Scalar maximumWeight = weights[0];
  Scalar weightSum = 0.0;
  UnsignedInteger dimension = coll[0].getDimension();
  // First loop, check the atoms dimensions and the weights values
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    if (dimension != coll[i].getDimension())
      // We throw an exception because the collection has distributions of different sizes
      throw InvalidArgumentException(HERE) << "Collection of distributions has distributions of different dimensions";
    Scalar w = weights[i];
    if (!(w >= 0.0)) throw InvalidArgumentException(HERE) << "Distribution " << i << " has a negative weight, w=" << w;
    if (w > maximumWeight) maximumWeight = w;
    weightSum += w;
  } /* end for */
  const Scalar smallWeight = ResourceMap::GetAsScalar("Mixture-SmallWeight") * maximumWeight;
  if (weightSum < smallWeight)
    // We throw an exception because the collection of distributions has only distributions with small weight: they cannot be renormalized
    throw InvalidArgumentException(HERE) << "Collection of distributions has atoms with too small total weight=" << weightSum << " for a threshold equal to Mixture-SmallWeight=" << smallWeight;
  // Second loop, keep only the atoms with a significant weight and update the sum
  weightSum = 0.0;
  distributionCollection_.clear();
  p_.clear();
  isCopula_ = true;
  Indices removed;
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar w = weights[i];
    if (w < smallWeight)
    {
      if (removed.getSize() < 20)
        removed.add(i);
    }
    else
    {
      // Set the original weight into the collection as it will be reused from here in the normalization step
      distributionCollection_.add(coll[i]);
      p_.add(w);
      weightSum += w;
      isCopula_ = isCopula_ && coll[i].isCopula();
    }
  } // i

  if (removed.getSize())
  {
    LOGINFO(OSS() << "Pruned the mixture at indices " << removed.__str__().substr(0, 50) << "... wrt the maximum weight=" << maximumWeight);
  }

  // Update the size of the collection as null-weighted distributions could have been dismissed
  size = distributionCollection_.getSize();

  // We set the member with the collection passed as argument and we renormalize it in place
  p_ /= weightSum;
  Bool parallel = true;
  uniformWeights_ = true;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    parallel = parallel && distributionCollection_[i].getImplementation()->isParallel();
    uniformWeights_ = uniformWeights_ && ((std::abs(p_[i] - p_[0]) < SpecFunc::Precision));
  } /* end for */
  setParallel(parallel);
  // To force initialization at the first call to getRealization()
  base_ = Point(0);
  alias_ = Indices(0);
  if (!uniformWeights_)
    DistFunc::rDiscreteSetup(p_, base_, alias_);
  setDimension(dimension);
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  isAlreadyCreatedGeneratingFunction_ = false;
  computeRange();
  // Disable the approximation first: interpolatePDFCDF evaluates the exact
  // PDF/CDF/DDF, which would otherwise reuse the stale tables
  useApproximatePDFCDF_ = false;
  if ((getDimension() == 1) && (coll.getSize() >= ResourceMap::GetAsUnsignedInteger("Mixture-SmallSize")) && (coll.getSize() < ResourceMap::GetAsUnsignedInteger("Mixture-LargeSize")))
  {
    // Here we use the implementation provided by the DistributionImplementation class instead of the DistributionImplementation class in order to use both the PDF and the CDF
    Collection<PiecewiseHermiteEvaluation> interpolation(DistributionImplementation::interpolatePDFCDF(ResourceMap::GetAsUnsignedInteger("Mixture-PDFCDFDiscretization")));
    pdfApproximationCDF_ = interpolation[0];
    cdfApproximation_ = interpolation[1];
    pdfApproximationCCDF_ = interpolation[2];
    ccdfApproximation_ = interpolation[3];
    useApproximatePDFCDF_ = true;
  }
  isDiscreteOrContinuous_ = isContinuous() || isDiscrete();
}


/* Distribution collection accessor */
Mixture::DistributionCollection Mixture::getDistributionCollection() const
{
  return distributionCollection_;
}

/* Virtual constructor */
Mixture * Mixture::clone() const
{
  return new Mixture(*this);
}


/* Get one realization of the Mixture */
Point Mixture::getRealization() const
{
  // Select the atom following the weightsDistribution
  const UnsignedInteger index = (uniformWeights_ ? RandomGenerator::IntegerGenerate(distributionCollection_.getSize()) : DistFunc::rDiscrete(base_, alias_));
  return distributionCollection_[index].getRealization();
}


/* Get the DDF of the Mixture */
Point Mixture::computeDDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point ddfValue(dimension, 0.0);
  if (!getRange().numericallyContains(point)) return ddfValue;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) ddfValue += p_[i] * distributionCollection_[i].computeDDF(point);
  return ddfValue;
}

/* Get the PDF of the Mixture */
Scalar Mixture::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  if (!isDiscreteOrContinuous_)
    throw InvalidArgumentException(HERE) << "Cannot compute the PDF of a neither continuous nor discrete Mixture.";
  if (useApproximatePDFCDF_)
  {
    if (point[0] < getMean()[0]) return pdfApproximationCDF_.derivate(point)[0];
    else return pdfApproximationCCDF_.derivate(point)[0];
  }
  Scalar pdfValue = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  if (!getRange().contains(point)) return pdfValue;
  for(UnsignedInteger i = 0; i < size; ++i) pdfValue += p_[i] * distributionCollection_[i].computePDF(point);
  // Recover from a global underflow: some atoms may have a finite log-PDF
  // even though their PDF has underflowed to zero.
  if (pdfValue == 0.0)
  {
    const Scalar logPDFValue = computeLogPDF(point);
    if (logPDFValue != SpecFunc::LowestScalar) return std::exp(logPDFValue);
  }
  return pdfValue;
}

/* Get the log-PDF of the Mixture */
Scalar Mixture::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  if (!isDiscreteOrContinuous_)
    throw InvalidArgumentException(HERE) << "Cannot compute the PDF of a neither continuous nor discrete Mixture.";
  if (useApproximatePDFCDF_)
  {
    const Scalar pdf = computePDF(point);
    return (pdf > 0.0) ? std::log(pdf) : SpecFunc::LowestScalar;
  }
  // Use the support (which honours the infinite-bound flags) rather than the
  // numerical range: the latter uses a finite placeholder and would reject
  // valid tail points.
  if (!getRange().contains(point)) return SpecFunc::LowestScalar;
  const UnsignedInteger size = distributionCollection_.getSize();
  Point logPDFValues(size, SpecFunc::LowestScalar);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    // Zero-weight atoms do not contribute and must not produce a NaN
    if (p_[i] > 0.0)
      logPDFValues[i] = std::log(p_[i]) + distributionCollection_[i].computeLogPDF(point);
  }
  return SpecFunc::LogSumExp(logPDFValues);
}

/* Get the CDF of the Mixture */
Scalar Mixture::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (useApproximatePDFCDF_)
  {
    if (point[0] < getMean()[0]) return cdfApproximation_(point)[0];
    else return 1.0 - ccdfApproximation_(point)[0];
  }
  Scalar cdfValue = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) cdfValue += p_[i] * distributionCollection_[i].computeCDF(point);
  return SpecFunc::Clip01(cdfValue);
}

/* Get the complementary CDF of the Mixture */
Scalar Mixture::computeComplementaryCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Scalar complementaryCDFValue = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) complementaryCDFValue += p_[i] * distributionCollection_[i].computeComplementaryCDF(point);
  return SpecFunc::Clip01(complementaryCDFValue);
}

/* Get the survival function of the Mixture */
Scalar Mixture::computeSurvivalFunction(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Scalar survivalValue = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) survivalValue += p_[i] * distributionCollection_[i].computeSurvivalFunction(point);
  return SpecFunc::Clip01(survivalValue);
}

/* Compute the probability content of an interval */
Scalar Mixture::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", here dimension=" << interval.getDimension();

  const Interval reducedInterval(interval.intersect(getRange()));
  // If the interval is empty
  if (reducedInterval.isEmpty()) return 0.0;

  // If the interval is the range
  if (reducedInterval == getRange()) return 1.0;

  Scalar probability = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) probability += p_[i] * distributionCollection_[i].computeProbability(reducedInterval);
  return probability;
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex Mixture::computeCharacteristicFunction(const Scalar x) const
{
  Complex cfValue(0.0);
  UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) cfValue += p_[i] * distributionCollection_[i].computeCharacteristicFunction(x);
  return cfValue;
}

/* Get the logarithm of the characteristic function of the distribution */
Complex Mixture::computeLogCharacteristicFunction(const Scalar x) const
{
  if (x == 0.0) return Complex(0.0);
  const UnsignedInteger size = distributionCollection_.getSize();
  Collection<Complex> logTerms(size);
  Scalar maxLogMagnitude = -SpecFunc::Infinity;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar weight = p_[i];
    if (!(weight > 0.0))
    {
      logTerms[i] = Complex(-SpecFunc::Infinity, 0.0);
      continue;
    }
    const Complex logComponent = distributionCollection_[i].computeLogCharacteristicFunction(x);
    const Complex logTerm = Complex(std::log(weight), 0.0) + logComponent;
    if (std::isnan(logTerm.real()) || std::isnan(logTerm.imag()))
      return Complex(std::numeric_limits<Scalar>::quiet_NaN(), std::numeric_limits<Scalar>::quiet_NaN());
    logTerms[i] = logTerm;
    if (std::isfinite(logTerm.real()))
      maxLogMagnitude = std::max(maxLogMagnitude, logTerm.real());
  }
  if (!std::isfinite(maxLogMagnitude)) return Complex(-SpecFunc::Infinity, 0.0);
  Complex scaledSum(0.0);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    if (!std::isfinite(logTerms[i].real())) continue;
    scaledSum += std::exp(Complex(logTerms[i].real() - maxLogMagnitude, logTerms[i].imag()));
  }
  if (scaledSum == Complex(0.0)) return Complex(-SpecFunc::Infinity, 0.0);
  return Complex(maxLogMagnitude, 0.0) + std::log(scaledSum);
}

/* Get the PDF gradient of the distribution */
Point Mixture::computePDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point pdfGradientValue;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i)
    pdfGradientValue.add(p_[i] * distributionCollection_[i].computePDFGradient(point));
  return pdfGradientValue;
}

/* Get the CDF gradient of the distribution */
Point Mixture::computeCDFGradient(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point cdfGradientValue;
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i)
    cdfGradientValue.add(p_[i] * distributionCollection_[i].computeCDFGradient(point));
  return cdfGradientValue;
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1)
*/
Scalar Mixture::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || (hasIndependentCopula())) return getMarginal(conditioningDimension).computePDF(xj);
  // Build the conditional mixture weights
  const UnsignedInteger size = distributionCollection_.getSize();
  Scalar conditionedPDF = 0.0;
  Scalar conditioningPDF = 0.0;
  Indices conditioningIndices(conditioningDimension);
  conditioningIndices.fill();
  Indices conditionedIndices(conditioningIndices);
  conditionedIndices.add(conditioningDimension);
  Point z(xcond);
  z.add(xj);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar weightedMarginalAtomPDF = p_[i] * distributionCollection_[i].getMarginal(conditioningIndices).computePDF(xcond);
    conditioningPDF += weightedMarginalAtomPDF;
    if (weightedMarginalAtomPDF > 0.0)
      conditionedPDF += p_[i] * distributionCollection_[i].getMarginal(conditionedIndices).computePDF(z);
  }
  if (conditioningPDF == 0.0) return 0.0;
  return conditionedPDF / conditioningPDF;
}

Point Mixture::computeSequentialConditionalPDF(const Point & x) const
{
  Point result(dimension_);
  Indices conditioning(1, 0);
  const UnsignedInteger size = distributionCollection_.getSize();
  Point currentX(1, x[0]);
  Scalar pdfConditioning = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
    pdfConditioning += p_[i] * distributionCollection_[i].getMarginal(conditioning).computePDF(currentX);
  result[0] = pdfConditioning;
  for (UnsignedInteger conditioningDimension = 1; conditioningDimension < dimension_; ++conditioningDimension)
  {
    // Return the result as soon as a conditional pdf is zero
    if (pdfConditioning == 0) return result;
    conditioning.add(conditioningDimension);
    currentX.add(x[conditioningDimension]);
    Scalar pdfConditioned = 0.0;
    for (UnsignedInteger i = 0; i < size; ++i)
      pdfConditioned += p_[i] * distributionCollection_[i].getMarginal(conditioning).computePDF(currentX);
    result[conditioningDimension] = pdfConditioned / pdfConditioning;
    pdfConditioning = pdfConditioned;
  } // conditioningDimension
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Mixture::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || (hasIndependentCopula())) return getMarginal(conditioningDimension).computeCDF(xj);
  // Build the conditional mixture weights
  const UnsignedInteger size = distributionCollection_.getSize();
  Scalar conditionedCDF = 0.0;
  Scalar conditioningPDF = 0.0;
  Indices conditioningIndices(conditioningDimension);
  conditioningIndices.fill();
  Indices conditionedIndices(conditioningIndices);
  conditionedIndices.add(conditioningDimension);
  Point z(xcond);
  z.add(xj);
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar weightedMarginalAtomPDF = p_[i] * distributionCollection_[i].getMarginal(conditioningIndices).computePDF(xcond);
    conditioningPDF += weightedMarginalAtomPDF;
    if (weightedMarginalAtomPDF > 0.0)
      conditionedCDF += distributionCollection_[i].computeConditionalCDF(xj, xcond) * weightedMarginalAtomPDF;
  }
  if (!(conditioningPDF > 0.0)) return 0.0;
  // No need to normalize by 1/h as it simplifies
  return SpecFunc::Clip01(conditionedCDF / conditioningPDF);
}

Point Mixture::computeSequentialConditionalCDF(const Point & x) const
{
  Point result(dimension_);
  Indices conditioning(1, 0);
  const UnsignedInteger size = distributionCollection_.getSize();
  Point weights(size);
  Point weightedAtomsPDF(size);
  Scalar xConditioned = x[0];
  Point currentX(1, xConditioned);
  Scalar pdfConditioning = 0.0;
  Scalar cdfConditioned = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar wI = p_[i];
    weights[i] = wI;
    const Distribution marginalAtom(distributionCollection_[i].getMarginal(0));
    const Scalar weightedMarginalAtomPDF = wI * marginalAtom.computePDF(xConditioned);
    weightedAtomsPDF[i] = weightedMarginalAtomPDF;
    pdfConditioning += weightedMarginalAtomPDF;
    cdfConditioned += wI * marginalAtom.computeCDF(xConditioned);
  } // i
  result[0] = cdfConditioned;
  Point y(0);
  for (UnsignedInteger conditioningDimension = 1; conditioningDimension < dimension_; ++conditioningDimension)
  {
    // Return the result as soon as a conditional pdf is zero
    if (pdfConditioning == 0) return result;
    y.add(xConditioned);
    xConditioned = x[conditioningDimension];
    conditioning.add(conditioningDimension);
    currentX.add(xConditioned);
    Scalar pdfConditioned = 0.0;
    cdfConditioned = 0.0;
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      const Scalar wI = weights[i];
      const Distribution marginalAtom(distributionCollection_[i].getMarginal(conditioning));
      const Scalar weightedMarginalAtomPDF = wI * marginalAtom.computePDF(currentX);
      if (!(weightedMarginalAtomPDF <= 0.0))
      {
        pdfConditioned += weightedMarginalAtomPDF;
        cdfConditioned += marginalAtom.computeConditionalCDF(xConditioned, y) * weightedAtomsPDF[i];
        weightedAtomsPDF[i] = weightedMarginalAtomPDF;
      } // atomMarginalPDF > 0.0
    } // i
    result[conditioningDimension] = SpecFunc::Clip01(cdfConditioned / pdfConditioning);
    pdfConditioning = pdfConditioned;
  } // conditioningDimension
  return result;
}

/* Get the i-th marginal distribution */
Distribution Mixture::getMarginal(const UnsignedInteger i) const
{
  const UnsignedInteger dimension = getDimension();
  if (i >= dimension) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  // Special case for dimension 1
  if (dimension == 1) return clone();
  // General case
  DistributionCollection collection;
  const UnsignedInteger size = distributionCollection_.getSize();
  for (UnsignedInteger index = 0; index < size; ++index)
  {
    collection.add(distributionCollection_[index].getMarginal(i));
  }
  Mixture* marginal(new Mixture(collection, p_));
  marginal->isCopula_ = isCopula_;
  marginal->setDescription(Description(1, getDescription()[i]));
  return marginal;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution Mixture::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  // Special case for dimension 1
  if (dimension == 1) return clone();
  DistributionCollection collection;
  const UnsignedInteger size = distributionCollection_.getSize();
  for (UnsignedInteger index = 0; index < size; ++index)
  {
    collection.add(distributionCollection_[index].getMarginal(indices));
  }
  Mixture* marginal(new Mixture(collection, p_));
  marginal->isCopula_ = isCopula_;
  marginal->setDescription(getDescription().select(indices));
  return marginal;
}

/* Compute the mean of the Mixture */
void Mixture::computeMean() const
{
  mean_ = Point(getDimension(), 0.0);
  const UnsignedInteger size = distributionCollection_.getSize();
  for(UnsignedInteger i = 0; i < size; ++i) mean_ += p_[i] * distributionCollection_[i].getMean();
  isAlreadyComputedMean_ = true;
}

/* Compute the covariance of the Mixture */
void Mixture::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  // To insure a zero initialization
  covariance_ = CovarianceMatrix(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i) covariance_(i, i) = 0.0;
  const UnsignedInteger size = distributionCollection_.getSize();
  // First, compute E(X.X^t)
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar weightI = p_[i];
    const CovarianceMatrix covarianceI(distributionCollection_[i].getCovariance());
    const Point meanI(distributionCollection_[i].getMean());
    for(UnsignedInteger row = 0; row < dimension; ++row)
      for(UnsignedInteger column = 0; column <= row; ++column)
        covariance_(row, column) += weightI * (covarianceI(row, column) + meanI[row] * meanI[column]);
  } /* end for */
  // Then, subtract E(X).E(X)^t
  const Point mean(getMean());
  for(UnsignedInteger row = 0; row < dimension; ++row)
    for(UnsignedInteger column = 0; column <= row; ++column)
      covariance_(row, column) -= mean[row] * mean[column];
  isAlreadyComputedCovariance_ = true;
}

/** Parameters value and description accessor */
Mixture::PointWithDescriptionCollection Mixture::getParametersCollection() const
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger size = distributionCollection_.getSize();
  // Special case for dimension=1
  if (dimension == 1)
  {
    PointWithDescriptionCollection parameters(1);
    Description description;
    // Form a big Point from the parameters of each atom and its weight
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      const PointWithDescription atomParameters(distributionCollection_[i].getParametersCollection()[0]);
      const Description atomDescription(atomParameters.getDescription());
      const UnsignedInteger atomParameterDimension = atomParameters.getDimension();
      // Add the current atom parameters
      for (UnsignedInteger j = 0; j < atomParameterDimension; ++j)
      {
        parameters[0].add(atomParameters[j]);
        description.add(atomDescription[j]);
      }
    }
    parameters[0].setDescription(description);
    parameters[0].setName(getName());
    return parameters;
  }
  // General case
  PointWithDescriptionCollection parameters(size + 1);
  Description description;
  // First put the marginal parameters
  for (UnsignedInteger marginalIndex = 0; marginalIndex < size; ++marginalIndex)
  {
    // Each marginal distribution must output a collection of parameters of size 1, even if it contains an empty Point
    const PointWithDescriptionCollection marginalParameters(distributionCollection_[marginalIndex].getParametersCollection());
    if (marginalParameters.getSize() > 0)
    {
      PointWithDescription point(marginalParameters[0]);
      point.setName(distributionCollection_[marginalIndex].getName());
      parameters[marginalIndex] = point;
    }
  } // marginalIndex

  // Form a big Point from the dependence parameters of each atom
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    if (distributionCollection_[i].getParametersCollection().getSize() > dimension)
    {
      const PointWithDescription atomDependenceParameters(distributionCollection_[i].getParametersCollection()[dimension]);
      const Description atomDescription(atomDependenceParameters.getDescription());
      const UnsignedInteger atomParameterDimension = atomDependenceParameters.getDimension();
      const String prefix(OSS() << "atom_" << i << "_");
      // Add the current atom dependence parameters
      for (UnsignedInteger j = 0; j < atomParameterDimension; j++)
      {
        parameters[size].add(atomDependenceParameters[j]);
        description.add(prefix + atomDescription[j]);
      }
    } // if
  } // for i
  parameters[size].setDescription(description);
  parameters[size].setName("dependence");
  return parameters;
} // getParametersCollection

Point Mixture::getParameter() const
{
  const UnsignedInteger size = distributionCollection_.getSize();
  Point parameter(0);
  for (UnsignedInteger i = 0; i < size; ++ i)
    parameter.add(distributionCollection_[i].getParameter());
  return parameter;
}

Description Mixture::getParameterDescription() const
{
  const UnsignedInteger size = distributionCollection_.getSize();
  Description description(0);
  for (UnsignedInteger i = 0; i < size; ++ i)
    description.add(distributionCollection_[i].getParameterDescription());
  return description;
}

void Mixture::setParameter(const Point & parameter)
{
  if (SpecFunc::HasNaN(parameter)) throw InvalidArgumentException(HERE) << "Error: Mixture parameter must not contain NaN";
  // Check the size before updating any distribution: no partial update on error,
  // and no silently ignored extra values
  if (parameter.getSize() != getParameterDimension()) throw InvalidArgumentException(HERE) << "Error: expected " << getParameterDimension() << " values, got " << parameter.getSize();
  // Get the atom parameters
  const UnsignedInteger size = distributionCollection_.getSize();
  Collection<Distribution> newAtoms(size);
  UnsignedInteger shift = 0;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    // Work on a copy: thanks to copy-on-write the stored distribution is left unchanged if a later distribution rejects its slice
    Distribution atom(distributionCollection_[i]);
    const UnsignedInteger atomParameterSize = atom.getParameterDimension();
    Point atomParameter(atomParameterSize);
    std::copy(parameter.begin() + shift, parameter.begin() + shift + atomParameterSize, atomParameter.begin());
    atom.setParameter(atomParameter);
    newAtoms[i] = atom;
    shift += atomParameterSize;
  }
  // All slices accepted: commit the staged updates
  setDistributionCollectionWithWeights(newAtoms, Point(p_));
}

/* Check if the distribution is elliptical */
Bool Mixture::isElliptical() const
{
  // If there is only one atom
  if (distributionCollection_.getSize() == 1) return distributionCollection_[0].isElliptical();
  return false;
}

/* Check if the distribution is continuous */
Bool Mixture::isContinuous() const
{
  const UnsignedInteger size = distributionCollection_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i) if (!distributionCollection_[i].isContinuous()) return false;
  return true;
}

/* Check if the distribution is discrete */
Bool Mixture::isDiscrete() const
{
  const UnsignedInteger size = distributionCollection_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i) if (!distributionCollection_[i].isDiscrete()) return false;
  return true;
}

/* Draw the PDF of the mixture, handling components of both natures */
Graph Mixture::drawPDF(const UnsignedInteger pointNumber,
                       const Bool logScale) const
{
  // Purely continuous or discrete mixtures use the generic implementation
  if (isContinuous() || isDiscrete()) return DistributionImplementation::drawPDF(pointNumber, logScale);
  // Mixed mixtures: compute the bounds then use the dedicated drawing
  Scalar xMin = computeQuantile(ResourceMap::GetAsScalar("Distribution-QMin"))[0];
  Scalar xMax = computeQuantile(ResourceMap::GetAsScalar("Distribution-QMax"))[0];
  const Scalar delta = 2.0 * (xMax - xMin) * (1.0 - 0.5 * (ResourceMap::GetAsScalar("Distribution-QMax") - ResourceMap::GetAsScalar("Distribution-QMin")));
  return drawPDF(xMin - delta, xMax + delta, pointNumber, logScale);
}

Graph Mixture::drawPDF(const Scalar xMin,
                       const Scalar xMax,
                       const UnsignedInteger pointNumber,
                       const Bool logScale) const
{
  if (getDimension() != 1) throw InvalidDimensionException(HERE) << "Error: can draw a PDF only if dimension equals 1, here dimension=" << getDimension();
  if (!(xMin < xMax)) throw InvalidArgumentException(HERE) << "Error: cannot draw a PDF with xMax <= xMin, here xmin=" << xMin << " and xmax=" << xMax;
  if (pointNumber < 2) throw InvalidArgumentException(HERE) << "Error: cannot draw a PDF with a point number < 2";
  // Purely continuous or discrete mixtures use the generic implementation
  if (isContinuous() || isDiscrete()) return DistributionImplementation::drawPDF(xMin, xMax, pointNumber, logScale);
  // Mixtures with components of both natures are drawn as the PDF of their
  // continuous part plus vertical bars for the atoms of the Dirac
  // components, see #1489
  const UnsignedInteger size = distributionCollection_.getSize();
  Sample data(pointNumber, 2);
  const Scalar step = (xMax - xMin) / (pointNumber - 1.0);
  // Maximal weighted density of the continuous components, used to scale
  // the atoms so that the tallest arrow matches the peak of the continuous
  // part, see #1489 and #1596
  Scalar maxPdf = 0.0;
  for (UnsignedInteger i = 0; i < pointNumber; ++i)
  {
    const Scalar x = xMin + i * step;
    data(i, 0) = x;
    Scalar pdfValue = 0.0;
    for (UnsignedInteger j = 0; j < size; ++j)
      if (!distributionCollection_[j].isDiscrete())
      {
        const Scalar value = distributionCollection_[j].computePDF(Point(1, x));
        pdfValue += p_[j] * value;
        maxPdf = std::max(maxPdf, p_[j] * value);
      }
    data(i, 1) = pdfValue;
  }
  Graph graphPDF("");
  Curve curve(data);
  const String title(OSS() << getDescription()[0] << " PDF");
  curve.setLegend(title);
  curve.setLineWidth(2);
  graphPDF.add(curve);
  // Vertical arrows for the discrete components: each support point of a
  // discrete component gets an arrow with height proportional to its
  // weighted probability mass, the scale being normalized so that over all
  // the discrete components the tallest arrow equals the peak of the
  // weighted continuous density, see #1489 and #1596
  const UnsignedInteger smallSupport = ResourceMap::GetAsUnsignedInteger("Distribution-SmallSupport");
  const Interval drawingInterval(Point(1, xMin), Point(1, xMax));
  Scalar maxMass = 0.0;
  typedef Collection< std::pair< UnsignedInteger, Point > > AtomCollection; // (component index, point)
  AtomCollection atoms;
  for (UnsignedInteger j = 0; j < size; ++j)
  {
    if (!distributionCollection_[j].isDiscrete()) continue;
    Sample support(distributionCollection_[j].getSupport(drawingInterval));
    if (support.getSize() == 0 || support.getSize() > smallSupport) continue;
    for (UnsignedInteger i = 0; i < support.getSize(); ++i)
    {
      const Scalar mass = distributionCollection_[j].computePDF(support[i]);
      if (!(mass > 0.0)) continue;
      atoms.add(std::make_pair(j, support[i]));
      maxMass = std::max(maxMass, p_[j] * mass);
    }
  }
  if (maxMass > 0.0 && maxPdf > 0.0)
  {
    const Scalar scale = maxPdf / maxMass;
    const Scalar headHalfWidth = (xMax - xMin) / 100.0;
    for (AtomCollection::const_iterator it = atoms.begin(); it != atoms.end(); ++it)
    {
      const Scalar atom = (*it).second[0];
      const Scalar height = p_[(*it).first] * distributionCollection_[(*it).first].computePDF((*it).second) * scale;
      // Shaft
      Sample shaftData(2, 2);
      shaftData(0, 0) = atom;
      shaftData(0, 1) = 0.0;
      shaftData(1, 0) = atom;
      shaftData(1, 1) = height;
      Curve shaft(shaftData);
      shaft.setLineWidth(2);
      shaft.setColor(curve.getColor());
      graphPDF.add(shaft);
      // Head, drawn as a filled triangle pointing up
      const Scalar headHeight = std::min(0.3 * height, 0.05 * maxPdf);
      Sample headData(3, 2);
      headData(0, 0) = atom;
      headData(0, 1) = height + headHeight;
      headData(1, 0) = atom - headHalfWidth;
      headData(1, 1) = height;
      headData(2, 0) = atom + headHalfWidth;
      headData(2, 1) = height;
      Polygon head(headData);
      head.setColor(curve.getColor());
      graphPDF.add(head);
    }
    // Text labels showing the probability of each atom above its arrow,
    // see #1489
    Sample atomsData(atoms.getSize(), 2);
    Description texts(atoms.getSize());
    for (UnsignedInteger i = 0; i < atoms.getSize(); ++i)
    {
      const Scalar atom = atoms[i].second[0];
      const Scalar height = p_[atoms[i].first] * distributionCollection_[atoms[i].first].computePDF(atoms[i].second) * scale;
      const Scalar headHeight = std::min(0.3 * height, 0.05 * maxPdf);
      atomsData(i, 0) = atom;
      atomsData(i, 1) = height + headHeight;
      texts[i] = OSS() << p_[atoms[i].first] * distributionCollection_[atoms[i].first].computePDF(atoms[i].second);
    }
    Text labels(atomsData, texts);
    labels.setColor(curve.getColor());
    graphPDF.add(labels);
  }
  graphPDF.setXTitle(getDescription()[0]);
  graphPDF.setYTitle("PDF");
  graphPDF.setLegendPosition("topright");
  graphPDF.setLogScale(logScale ? GraphImplementation::LOGX : GraphImplementation::NONE);
  return graphPDF;
}

/* Check if the distribution is integral */
Bool Mixture::isIntegral() const
{
  const UnsignedInteger size = distributionCollection_.getSize();
  for (UnsignedInteger i = 0; i < size; ++i) if (!distributionCollection_[i].isIntegral()) return false;
  return true;
}

/* Tell if the distribution has elliptical copula */
Bool Mixture::hasEllipticalCopula() const
{
  // In 1D, all the distributions have an elliptical copula
  if (getDimension() == 1) return true;
  // If there is only one atom, the mixture has the same properties as this atom
  if (distributionCollection_.getSize() == 1) return distributionCollection_[0].getImplementation()->hasEllipticalCopula();
  // General case
  return false;
}

/* Tell if the distribution has independent copula */
Bool Mixture::hasIndependentCopula() const
{
  // In 1D, all the distributions have an independent copula
  if (getDimension() == 1) return true;
  // If there is only one atom, the mixture has the same properties as this atom
  if (distributionCollection_.getSize() == 1) return distributionCollection_[0].getImplementation()->hasIndependentCopula();
  // General case
  return false;
}

/* Get the support of a discrete distribution that intersect a given interval */
Sample Mixture::getSupport(const Interval & interval) const
{
  if (interval.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given interval has a dimension that does not match the distribution dimension.";
  // Fill a std::set with the points in the support of each atom in order to automatically remove duplicates
  std::set<Point> setSupport;
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    const Sample atomSupport(distributionCollection_[i].getSupport(interval));
    for (UnsignedInteger j = 0; j < atomSupport.getSize(); ++j) setSupport.insert(atomSupport[j]);
  }
  Sample support(0, getDimension());
  for (std::set<Point>::iterator i = setSupport.begin(); i != setSupport.end(); ++i)
    support.add(*i);
  return support;
}

/* Get the PDF singularities inside of the range - 1D only */
Point Mixture::getSingularities() const
{
  if (getDimension() > 1) throw InternalException(HERE) << "Error: getSingularities() is defined for 1D distributions only";
  Point singularities(0);
  // Aggregate all the singularities of the atoms including the bounds of the range
  // as it can be singularities within the mixture range
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    singularities.add(distributionCollection_[i].getRange().getLowerBound()[0]);
    singularities.add(distributionCollection_[i].getSingularities());
    singularities.add(distributionCollection_[i].getRange().getUpperBound()[0]);
  }
  // The singularities of a distribution have to be strictly included into the
  // range of the distribution. As the range of a mixture is the bounding box
  // of the ranges of the atoms, the bounds of the mixture range are within
  // the bounds of the atoms ranges and after the sorting and removing of
  // duplicates they are the current first and last elements of singularities.
  // We use a 3-steps approach:
  // 1) Sort the values to put the lower bound at the first position and the upper
  //    bound at the last position
  std::sort(singularities.begin(), singularities.end());
  if (singularities.getSize() <= 1) return Point(0);
  // 2) Remove the duplicates and the upper bound in a unique pass
  singularities.erase(std::unique(singularities.begin(), singularities.end()) - 1, singularities.end());
  // 3) Remove the lower bound
  if (singularities.getSize() == 0) return Point(0);
  singularities.erase(singularities.begin(), singularities.begin() + 1);
  return singularities;
}

/* Method save() stores the object through the StorageManager */
void Mixture::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "distributionCollection_", distributionCollection_ );
  adv.saveAttribute( "uniformWeights_", uniformWeights_ );
  adv.saveAttribute( "p_", p_ );
  adv.saveAttribute( "pdfApproximationCDF_", pdfApproximationCDF_ );
  adv.saveAttribute( "cdfApproximation_", cdfApproximation_ );
  adv.saveAttribute( "pdfApproximationCCDF_", pdfApproximationCCDF_ );
  adv.saveAttribute( "ccdfApproximation_", ccdfApproximation_ );
  adv.saveAttribute( "useApproximatePDFCDF_", useApproximatePDFCDF_ );
}

/* Method load() reloads the object from the StorageManager */
void Mixture::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "distributionCollection_", distributionCollection_ );
  adv.loadAttribute( "uniformWeights_", uniformWeights_ );
  adv.loadAttribute( "p_", p_ );
  adv.loadAttribute( "pdfApproximationCDF_", pdfApproximationCDF_ );
  adv.loadAttribute( "cdfApproximation_", cdfApproximation_ );
  adv.loadAttribute( "pdfApproximationCCDF_", pdfApproximationCCDF_ );
  adv.loadAttribute( "ccdfApproximation_", ccdfApproximation_ );
  adv.loadAttribute( "useApproximatePDFCDF_", useApproximatePDFCDF_ );
  // To compute the range. Care! p_ is reset in setDistributionCollectionWithWeights
  setDistributionCollectionWithWeights(DistributionCollection(distributionCollection_), Point(p_));
}

END_NAMESPACE_OPENTURNS
