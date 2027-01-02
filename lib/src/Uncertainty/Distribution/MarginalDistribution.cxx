//                                               -*- C++ -*-
/**
 *  @brief The class that implements a generic mechanism to extract marginal distributions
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

#include "openturns/MarginalDistribution.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/ParametricFunction.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MarginalDistribution)

static const Factory<MarginalDistribution> Factory_MarginalDistribution;

/* Default constructor */
MarginalDistribution::MarginalDistribution()
  : DistributionImplementation()
  , distribution_()
  , indices_(1, 0)
{
  setName("MarginalDistribution");
  setDimension(1);
  setDistribution(Uniform());
}

/* Parameters constructor */
MarginalDistribution::MarginalDistribution(const Distribution & distribution,
    const Indices & indices)
  : DistributionImplementation()
  , distribution_()
  , indices_()
{
  setName("MarginalDistribution");
  setParallel(distribution.getImplementation()->isParallel());
  setDistributionAndIndices(distribution, indices);
}

/* Comparison operator */
Bool MarginalDistribution::operator ==(const MarginalDistribution & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (distribution_ == other.distribution_) && (indices_ == other.indices_);
}

Bool MarginalDistribution::equals(const DistributionImplementation & other) const
{
  const MarginalDistribution* p_other = dynamic_cast<const MarginalDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String MarginalDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << MarginalDistribution::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " distribution=" << distribution_
      << " indices=" << indices_;
  return oss;
}

String MarginalDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "(distribution="
      << distribution_.__str__()
      << ", indices=" << indices_;
  oss << ")";
  return oss;
}


/* Distribution accessor */
void MarginalDistribution::setDistribution(const Distribution & distribution)
{
  setDistributionAndIndices(distribution, indices_);
}


/* Distribution collection accessor */
Distribution MarginalDistribution::getDistribution() const
{
  return distribution_;
}


/* Indices accessor */
void MarginalDistribution::setIndices(const Indices & indices)
{
  setDistributionAndIndices(distribution_, indices);
}


/* Indices accessor */
Indices MarginalDistribution::getIndices() const
{
  return indices_;
}


void MarginalDistribution::setDistributionAndIndices(const Distribution & distribution,
    const Indices & indices)
{
  if (!indices.check(distribution.getDimension())) throw InvalidArgumentException(HERE) << "Error: the given indices=" << indices << " are not compatible with the given distribution dimension=" << distribution.getDimension();
  distribution_ = distribution;
  indices_ = indices;
  // Set the dimension
  const UnsignedInteger dimension = indices.getSize();
  setDimension(dimension);
  updateMarginalState();
  // Extract the description
  const Description distributionDescription(distribution_.getDescription());
  Description description(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    description[i] = distributionDescription[indices_[i]];
  setDescription(description);
}

void MarginalDistribution::updateMarginalState()
{
  const UnsignedInteger dimension = getDimension();
  isCopula_ = distribution_.isCopula();
  // Compute the range
  // From the underlying distribution
  const Interval distributionRange(distribution_.getRange());
  const Point distributionLowerBound(distributionRange.getLowerBound());
  lowerBound_ = distributionLowerBound;
  const Interval::BoolCollection distributionFiniteLowerBound(distributionRange.getFiniteLowerBound());
  const Point distributionUpperBound(distributionRange.getUpperBound());
  upperBound_ = distributionUpperBound;
  const Interval::BoolCollection distributionFiniteUpperBound(distributionRange.getFiniteUpperBound());
  // For the marginal distribution
  Point lowerBound(dimension);
  Interval::BoolCollection finiteLowerBound(dimension);
  Point upperBound(dimension);
  Interval::BoolCollection finiteUpperBound(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const UnsignedInteger j = indices_[i];
    lowerBound[i] = distributionLowerBound[j];
    finiteLowerBound[i] = distributionFiniteLowerBound[j];
    upperBound[i] = distributionUpperBound[j];
    finiteUpperBound[i] = distributionFiniteUpperBound[j];
  }
  setRange(Interval(lowerBound, upperBound, finiteLowerBound, finiteUpperBound));
}


/* Virtual constructor */
MarginalDistribution * MarginalDistribution::clone() const
{
  return new MarginalDistribution(*this);
}

/* Get one realization of the MarginalDistribution */
Point MarginalDistribution::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  const Point distributionRealization(distribution_.getRealization());
  Point realization(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    realization[i] = distributionRealization[indices_[i]];
  return realization;
}

Sample MarginalDistribution::getSample(const UnsignedInteger size) const
{
  return distribution_.getSample(size).getMarginal(indices_);
}

/* Get the PDF of the MarginalDistribution */
Scalar MarginalDistribution::computePDF(const Point & point) const
{
  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << getDimension() << ", got dimension=" << point.getDimension();
  // First, check if the marginal distribution is just a reordering of the underlying distribution
  if (distribution_.getDimension() == getDimension())
    return distribution_.computePDF(expandPoint(point));
  if (usePDF_)
  {
    if (isContinuous())
    {
      // Build the relevant parametric function to be integrated over the remaining parameters
      const ParametricFunction kernel(distribution_.getPDF(), indices_, point);
      const Interval marginalInterval(distribution_.getRange().getMarginal(indices_.complement(distribution_.getDimension())));
      return integrationAlgorithm_.integrate(kernel, marginalInterval)[0];
    }
    if (isDiscrete())
    {
      const Point probabilities(distribution_.getProbabilities());
      const Sample support(distribution_.getSupport());
      const UnsignedInteger supportSize = support.getSize();
      const UnsignedInteger outputDimension = indices_.getSize();
      Scalar result = 0.0;
      for (UnsignedInteger i = 0; i < supportSize; ++i)
      {
        Bool match = true;
        for (UnsignedInteger j = 0; j < outputDimension; ++j)
        {
          const UnsignedInteger indexJ = indices_[j];
          if (std::abs(support(i, indexJ) - point[j]) > supportEpsilon_)
          {
            match = false;
            break;
          }
        }
        if (match)
          result += probabilities[i];
      }
      return result;
    }
  } // use PDF
  return DistributionImplementation::computePDF(point);
}

/* Get the CDF of the MarginalDistribution */
Scalar MarginalDistribution::computeCDF(const Point & point) const
{
  const Scalar cdf = distribution_.computeCDF(expandPoint(point));
  return cdf;
}

Scalar MarginalDistribution::computeSurvivalFunction(const Point & point) const
{
  const Scalar survival = distribution_.computeSurvivalFunction(expandPoint(point, false));
  return survival;
}

/* Compute the probability content of an interval */
Scalar MarginalDistribution::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given interval has a dimension that does not match the distribution dimension.";
  Interval::BoolCollection finiteLower(distribution_.getRange().getFiniteLowerBound());
  Interval::BoolCollection finiteUpper(distribution_.getRange().getFiniteUpperBound());
  const Interval::BoolCollection intervalFiniteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection intervalFiniteUpper(interval.getFiniteUpperBound());
  for (UnsignedInteger i = 0; i < getDimension(); ++i)
  {
    finiteLower[indices_[i]] = intervalFiniteLower[i];
    finiteUpper[indices_[i]] = intervalFiniteUpper[i];
  }
  return distribution_.computeProbability(Interval(expandPoint(interval.getLowerBound(), false), expandPoint(interval.getUpperBound()), finiteLower, finiteUpper));
}

/* Compute the mean of the distribution. It is cheap if the marginal means are cheap */
void MarginalDistribution::computeMean() const
{
  mean_ = reducePoint(distribution_.getMean());
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point MarginalDistribution::getStandardDeviation() const
{
  return reducePoint(distribution_.getStandardDeviation());
}

/* Compute the covariance of the distribution */
void MarginalDistribution::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  const CovarianceMatrix distributionCovariance(distribution_.getCovariance());
  covariance_ = CovarianceMatrix(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    const UnsignedInteger jDistribution = indices_[j];
    for (UnsignedInteger i = j; i < dimension; ++i)
    {
      const UnsignedInteger iDistribution = indices_[i];
      covariance_(i, j) = distributionCovariance(iDistribution, jDistribution);
    }
  }
  isAlreadyComputedCovariance_ = true;
} // computeCovariance

/* Get the skewness of the distribution */
Point MarginalDistribution::getSkewness() const
{
  return reducePoint(distribution_.getSkewness());
}

/* Get the kurtosis of the distribution */
Point MarginalDistribution::getKurtosis() const
{
  return reducePoint(distribution_.getKurtosis());
}

/* Get the Spearman correlation of the distribution */
CorrelationMatrix MarginalDistribution::getSpearmanCorrelation() const
{
  const UnsignedInteger dimension = getDimension();
  const CorrelationMatrix distributionSpearmanCorrelation(distribution_.getSpearmanCorrelation());
  CorrelationMatrix spearmanCorrelation(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    const UnsignedInteger jDistribution = indices_[j];
    for (UnsignedInteger i = j; i < dimension; ++i)
    {
      const UnsignedInteger iDistribution = indices_[i];
      spearmanCorrelation(i, j) = distributionSpearmanCorrelation(iDistribution, jDistribution);
    }
  }
  return spearmanCorrelation;
}

/* Get the Kendall tau of the distribution */
CorrelationMatrix MarginalDistribution::getKendallTau() const
{
  const UnsignedInteger dimension = getDimension();
  const CorrelationMatrix distributionKendallTau(distribution_.getKendallTau());
  CorrelationMatrix kendallTau(dimension);
  for (UnsignedInteger j = 0; j < dimension; ++j)
  {
    const UnsignedInteger jDistribution = indices_[j];
    for (UnsignedInteger i = j; i < dimension; ++i)
    {
      const UnsignedInteger iDistribution = indices_[i];
      kendallTau(i, j) = distributionKendallTau(iDistribution, jDistribution);
    }
  }
  return kendallTau;
}

/* Get the i-th marginal distribution */
Distribution MarginalDistribution::getMarginal(const UnsignedInteger i) const
{
  if (i >= getDimension()) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  return getMarginal(Indices(1, i));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution MarginalDistribution::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  if (dimension == 1) return clone();
  // Build the indices associated to the marginal of the marginal
  const UnsignedInteger outputDimension = indices.getSize();
  Indices marginalIndices(outputDimension);
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
    marginalIndices[i] = indices_[indices[i]];
  MarginalDistribution marginal(distribution_, marginalIndices);
  marginal.setIntegrationAlgorithm(getIntegrationAlgorithm());
  return marginal.clone();
}

/* Get the standard distribution */
Distribution MarginalDistribution::getStandardDistribution() const
{
  return distribution_.getStandardDistribution().getMarginal(indices_).getImplementation();
}

/* Parameters value and description accessor */
MarginalDistribution::PointWithDescriptionCollection MarginalDistribution::getParametersCollection() const
{
  const PointWithDescriptionCollection allParameters(distribution_.getParametersCollection());
  PointWithDescriptionCollection parametersCollection;
  const UnsignedInteger size = indices_.getSize();
  // marginal parameters, can be omitted (BlockIndependentCopula)
  if (allParameters.getSize() == distribution_.getDimension() + 1)
    for (UnsignedInteger i = 0; i < size; ++ i)
      parametersCollection.add(allParameters[indices_[i]]);
  // dependency parameters, mandatory
  if (distribution_.getDimension() > 1)
  {
    parametersCollection.add(allParameters[allParameters.getSize() - 1]);
  }
  return parametersCollection;
} // getParametersCollection

/* Tell if the distribution has independent copula */
Bool MarginalDistribution::hasIndependentCopula() const
{
  return (getDimension() == 1) || distribution_.hasIndependentCopula();
}

/* Tell if the distribution has elliptical copula */
Bool MarginalDistribution::hasEllipticalCopula() const
{
  return (getDimension() == 1) || distribution_.hasEllipticalCopula();
}

/* Check if the distribution is elliptical */
Bool MarginalDistribution::isElliptical() const
{
  return distribution_.isElliptical();
}

/* Check if the distribution is continuous */
Bool MarginalDistribution::isContinuous() const
{
  return distribution_.isContinuous();
}

/* Check if the distribution is discrete */
Bool MarginalDistribution::isDiscrete() const
{
  return distribution_.isDiscrete();
}

/* Tell if the distribution is integer valued */
Bool MarginalDistribution::isIntegral() const
{
  return distribution_.isIntegral();
}

Point MarginalDistribution::getParameter() const
{
  return distribution_.getParameter();
}

void MarginalDistribution::setParameter(const Point & parameter)
{
  distribution_.setParameter(parameter);
  // The parent may have moved its support or changed its copula status: refresh
  // the derived bounds, range and cached moments while preserving the current
  // description and integration settings.
  updateMarginalState();
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  isAlreadyComputedGaussNodesAndWeights_ = false;
  isAlreadyComputedStandardDistribution_ = false;
  isAlreadyCreatedGeneratingFunction_ = false;
}

Description MarginalDistribution::getParameterDescription() const
{
  return distribution_.getParameterDescription();
}

/* UsePDF accessor */
void MarginalDistribution::setUsePDF(const Bool usePDF)
{
  usePDF_ = usePDF;
}

Bool MarginalDistribution::getUsePDF() const
{
  return usePDF_;
}

/* AlgoIntegration accessor */
void MarginalDistribution::setIntegrationAlgorithm(const IntegrationAlgorithm & algo)
{
  integrationAlgorithm_ = algo;
}

IntegrationAlgorithm MarginalDistribution::getIntegrationAlgorithm() const
{
  return integrationAlgorithm_;
}

/* Get the support of a discrete distribution that intersect a given interval */
Sample MarginalDistribution::getSupport(const Interval & interval) const
{
  if (interval.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given interval has a dimension that does not match the distribution dimension.";
  const Interval extendedInterval(expandPoint(interval.getLowerBound(), false), expandPoint(interval.getUpperBound()));
  return distribution_.getSupport(extendedInterval).getMarginal(indices_);
}

/* Get the support on the whole range */
Sample MarginalDistribution::getSupport() const
{
  return distribution_.getSupport().getMarginal(indices_);
}

/* Get the discrete probability levels */
Point MarginalDistribution::getProbabilities() const
{
  return distribution_.getProbabilities();
}

/* Method to expand a given point in the marginal space to a point in the underlying distribution space */
Point MarginalDistribution::expandPoint(const Point & point,
                                        const Bool upper) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dimension << ", got dimension=" << point.getDimension();
  Point distributionPoint(upper ? upperBound_ : lowerBound_);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    distributionPoint[indices_[i]] = point[i];
  return distributionPoint;
}

/* Method to reduce a given point in the distribution space to a point in the marginal distribution space */
Point MarginalDistribution::reducePoint(const Point & point) const
{
  if (point.getDimension() != distribution_.getDimension()) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << distribution_.getDimension() << ", got dimension=" << point.getDimension();
  const UnsignedInteger dimension = getDimension();
  Point marginalPoint(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    marginalPoint[i] = point[indices_[i]];
  return marginalPoint;
}

/* Compute the scalar quantile of Xi | X1, ..., Xi-1 */
Point MarginalDistribution::computeSequentialConditionalQuantile(const Point & q) const
{
  const UnsignedInteger dimension = getDimension();
  if (q.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Cannot compute sequential conditional quantile from an argument of dimension=" << q.getDimension() << ", expected " << dimension;
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (!((q[i] >= 0.0) && (q[i] <= 1.0)))
      throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q[" << i << "]=" << q[i] << " outside of [0, 1]";
  // Dispatch to the underlying distribution's 2-arg SCQ with our indices as ordering
  return distribution_.computeSequentialConditionalQuantile(q, indices_);
}

/* Compute the quantile of Xi | X1, ..., Xi-1, with custom variable ordering */
Point MarginalDistribution::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (q.getDimension() != ordering.getSize()) throw InvalidArgumentException(HERE) << "Cannot compute sequential conditional quantile from an argument of dimension=" << q.getDimension() << ", expected " << ordering.getSize();
  // Compose the ordering with our indices to get an ordering for the underlying distribution
  Indices mappedOrdering(ordering.getSize());
  for (UnsignedInteger i = 0; i < ordering.getSize(); ++i)
    mappedOrdering[i] = indices_[ordering[i]];
  // If we are back to the natural ordering of the underlying distribution, use the fast 1-arg version
  if ((mappedOrdering.getSize() == distribution_.getDimension()) && mappedOrdering.isIncreasing() && (mappedOrdering[0] == 0))
    return distribution_.computeSequentialConditionalQuantile(q);
  return distribution_.computeSequentialConditionalQuantile(q, mappedOrdering);
}

/* Compute the PDF of Xi | X1, ..., Xi-1 */
Point MarginalDistribution::computeSequentialConditionalPDF(const Point & x) const
{
  const UnsignedInteger dimension = getDimension();
  if (x.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dimension << ", got dimension=" << x.getDimension();
  // Dispatch to the underlying distribution's 2-arg SCPDF with our indices as ordering
  return distribution_.computeSequentialConditionalPDF(x, indices_);
}

/* Compute the PDF of Xi | X1, ..., Xi-1, with custom variable ordering */
Point MarginalDistribution::computeSequentialConditionalPDF(const Point & x, const Indices & ordering) const
{
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (x.getDimension() != ordering.getSize()) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << ordering.getSize() << ", got dimension=" << x.getDimension();
  // Compose the ordering with our indices to get an ordering for the underlying distribution
  Indices mappedOrdering(ordering.getSize());
  for (UnsignedInteger i = 0; i < ordering.getSize(); ++i)
    mappedOrdering[i] = indices_[ordering[i]];
  // If we are back to the natural ordering of the underlying distribution, use the fast 1-arg version
  if ((mappedOrdering.getSize() == distribution_.getDimension()) && mappedOrdering.isIncreasing() && (mappedOrdering[0] == 0))
    return distribution_.computeSequentialConditionalPDF(x);
  return distribution_.computeSequentialConditionalPDF(x, mappedOrdering);
}

/* Compute the CDF of Xi | X1, ..., Xi-1 */
Point MarginalDistribution::computeSequentialConditionalCDF(const Point & x) const
{
  const UnsignedInteger dimension = getDimension();
  if (x.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dimension << ", got dimension=" << x.getDimension();
  // Dispatch to the underlying distribution's 2-arg SCCDF with our indices as ordering
  return distribution_.computeSequentialConditionalCDF(x, indices_);
}

/* Compute the CDF of Xi | X1, ..., Xi-1, with custom variable ordering */
Point MarginalDistribution::computeSequentialConditionalCDF(const Point & x, const Indices & ordering) const
{
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (x.getDimension() != ordering.getSize()) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << ordering.getSize() << ", got dimension=" << x.getDimension();
  // Compose the ordering with our indices to get an ordering for the underlying distribution
  Indices mappedOrdering(ordering.getSize());
  for (UnsignedInteger i = 0; i < ordering.getSize(); ++i)
    mappedOrdering[i] = indices_[ordering[i]];
  // If we are back to the natural ordering of the underlying distribution, use the fast 1-arg version
  if ((mappedOrdering.getSize() == distribution_.getDimension()) && mappedOrdering.isIncreasing() && (mappedOrdering[0] == 0))
    return distribution_.computeSequentialConditionalCDF(x);
  return distribution_.computeSequentialConditionalCDF(x, mappedOrdering);
}


/* Compute the CDF of Xi | X1, ..., Xi-1, x = Xi, y = (X1,...,Xi-1) */
Scalar MarginalDistribution::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (conditioningDimension == 0)
    return distribution_.getMarginal(indices_[conditioningDimension]).computeCDF(xj);
  if (hasIndependentCopula())
    return distribution_.getMarginal(indices_[conditioningDimension]).computeCDF(xj);
  // Build the marginal over indices[0..k]
  Indices targetIndices(conditioningDimension + 1);
  for (UnsignedInteger i = 0; i <= conditioningDimension; ++i) targetIndices[i] = indices_[i];
  Distribution marg(distribution_.getMarginal(targetIndices));
  // If getMarginal returned a MarginalDistribution avoid infinite recursion
  if (dynamic_cast<const MarginalDistribution*>(marg.getImplementation().get()))
    return DistributionImplementation::computeConditionalCDF(xj, xcond);
  return marg.computeConditionalCDF(xj, xcond);
}


/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
Scalar MarginalDistribution::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q=" << p << " outside of [0, 1]";
  if (conditioningDimension == 0)
    return distribution_.getMarginal(indices_[conditioningDimension]).computeScalarQuantile(p);
  if (hasIndependentCopula())
    return distribution_.getMarginal(indices_[conditioningDimension]).computeScalarQuantile(p);
  // Build the marginal over indices[0..k]
  Indices targetIndices(conditioningDimension + 1);
  for (UnsignedInteger i = 0; i <= conditioningDimension; ++i) targetIndices[i] = indices_[i];
  Distribution marg(distribution_.getMarginal(targetIndices));
  // If getMarginal returned a MarginalDistribution avoid infinite recursion
  if (dynamic_cast<const MarginalDistribution*>(marg.getImplementation().get()))
    return DistributionImplementation::computeConditionalQuantile(p, xcond);
  return marg.computeConditionalQuantile(p, xcond);
}


/* Method save() stores the object through the StorageManager */
void MarginalDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "distribution_", distribution_ );
  adv.saveAttribute( "indices_", indices_ );
  adv.saveAttribute( "usePDF_", usePDF_ );
  adv.saveAttribute( "integrationAlgorithm_", integrationAlgorithm_ );
}

/* Method load() reloads the object from the StorageManager */
void MarginalDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  Distribution distribution;
  Indices indices;
  adv.loadAttribute( "distribution_", distribution );
  adv.loadAttribute( "indices_", indices );
  setDistributionAndIndices(distribution, indices);
  if (adv.hasAttribute("usePDF_"))
    adv.loadAttribute("usePDF_", usePDF_);
  if (adv.hasAttribute("integrationAlgorithm_"))
    adv.loadAttribute("integrationAlgorithm_", integrationAlgorithm_);
}

END_NAMESPACE_OPENTURNS
