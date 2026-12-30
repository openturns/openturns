//                                               -*- C++ -*-
/**
 *  @brief The TruncatedDistribution distribution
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

#include "openturns/TruncatedDistribution.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/Exponential.hxx"
#include "openturns/Normal.hxx"
#include "openturns/TruncatedNormal.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/MultivariateUniform.hxx"
#include "openturns/FiniteDiscreteDistribution.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/BlockIndependentDistribution.hxx"
#include "openturns/BlockIndependentCopula.hxx"
#include "openturns/KernelMixture.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/PiecewiseLinearDistribution.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/Log.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

typedef Collection<UnsignedInteger> BoolCollection;

CLASSNAMEINIT(TruncatedDistribution)

static const Factory<TruncatedDistribution> Factory_TruncatedDistribution;

/* Default constructor */
TruncatedDistribution::TruncatedDistribution()
  : DistributionImplementation()
  , distribution_(Uniform(0.0, 1.0))
  , bounds_(1)
  , thresholdRealization_(ResourceMap::GetAsScalar("TruncatedDistribution-DefaultThresholdRealization"))
  , pdfLowerBound_(1.0)
  , pdfUpperBound_(1.0)
  , cdfLowerBound_(0.0)
  , cdfUpperBound_(1.0)
  , normalizationFactor_(1.0)
{
  setName("TruncatedDistribution");
  setDimension(1);
  // Adjust the truncation interval and the distribution range
  computeRange();
}

/* Parameters constructor to use when one of the bounds is not finite */
TruncatedDistribution::TruncatedDistribution(const Distribution & distribution,
    const Scalar bound,
    const BoundSide side,
    const Scalar thresholdRealization)
  : DistributionImplementation()
  , bounds_(distribution.getDimension())
{
  if (std::isnan(bound)) throw InvalidArgumentException(HERE) << "The bound parameter is NaN";
  setName("TruncatedDistribution");
  setThresholdRealization(thresholdRealization);
  switch (side)
  {
    case LOWER:
      bounds_.setLowerBound(Point(distribution.getDimension(), bound));
      bounds_.setUpperBound(distribution.getRange().getUpperBound());
      bounds_.setFiniteUpperBound(distribution.getRange().getFiniteUpperBound());
      break;
    case UPPER:
      bounds_.setLowerBound(distribution.getRange().getLowerBound());
      bounds_.setUpperBound(Point(distribution.getDimension(), bound));
      bounds_.setFiniteLowerBound(distribution.getRange().getFiniteLowerBound());
      break;
    default:
      throw InvalidArgumentException(HERE) << "Error: invalid side argument for bounds, must be LOWER or UPPER, here side=" << side;
  } /* end switch */
  setDistribution(distribution);
}


/* Parameters constructor to use when one of the bounds is not finite */
TruncatedDistribution::TruncatedDistribution(const Distribution & distribution,
    const Interval & truncationInterval,
    const Scalar thresholdRealization)
  : DistributionImplementation()
  , bounds_(truncationInterval)
{
  if (SpecFunc::HasNaN(truncationInterval.getLowerBound()) || SpecFunc::HasNaN(truncationInterval.getUpperBound())) throw InvalidArgumentException(HERE) << "The bound parameter is NaN";
  setName("TruncatedDistribution");
  // This call also set the range and compute the normalization factor
  // Don't use the bounds accessor to avoid computing the range and
  // the normalization factor twice
  setDistribution(distribution);
  setThresholdRealization(thresholdRealization);
}

/* Comparison operator */
Bool TruncatedDistribution::operator ==(const TruncatedDistribution & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (bounds_ == other.bounds_) && (distribution_ == other.getDistribution());
}

Bool TruncatedDistribution::equals(const DistributionImplementation & other) const
{
  const TruncatedDistribution* p_other = dynamic_cast<const TruncatedDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String TruncatedDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << TruncatedDistribution::GetClassName()
      << " name=" << getName()
      << " distribution=" << distribution_
      << " bounds=" << bounds_
      << " thresholdRealization=" << thresholdRealization_;
  return oss;
}

String TruncatedDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "(" << distribution_.__str__() << ", bounds = " << bounds_.__str__() << ")";
  return oss;
}

/* Virtual constructor */
TruncatedDistribution * TruncatedDistribution::clone() const
{
  return new TruncatedDistribution(*this);
}

Distribution TruncatedDistribution::dispatchTruncation(const Collection<Distribution> & distributions) const
{
  const UnsignedInteger size = distributions.getSize();
  Collection<Distribution> newBlocks(size);
  UnsignedInteger startIndex = 0;
  for (UnsignedInteger i = 0; i < size; ++ i)
  {
    Indices blockIndices(distributions[i].getDimension());
    blockIndices.fill(startIndex);
    newBlocks[i] = TruncatedDistribution(distributions[i], bounds_.getMarginal(blockIndices));
    startIndex += distributions[i].getDimension();
  }
  if (size == 1)
    return newBlocks[0];
  else
    return BlockIndependentDistribution(newBlocks);
}

/* Get the simplified version (or clone the distribution) */
Bool TruncatedDistribution::hasSimplifiedVersion(Distribution & simplified) const
{
  // Delve into the antecedents until we get something which is not a truncated distribution
  Distribution localDistribution(distribution_);
  String kind(localDistribution.getImplementation()->getClassName());
  UnsignedInteger level = 1;
  while (kind == "TruncatedDistribution")
  {
    const TruncatedDistribution * truncatedDistribution = dynamic_cast<const TruncatedDistribution *>(localDistribution.getImplementation().get());
    localDistribution = truncatedDistribution->getDistribution();
    kind = localDistribution.getImplementation()->getClassName();
    ++ level;
    // nested truncation intervals have already been intersected during the nested range computations
  }
  // n-D case
  // If no truncation
  const Interval range(getRange());
  if ((localDistribution.getRange().getLowerBound() == range.getLowerBound()) &&
      (localDistribution.getRange().getUpperBound() == range.getUpperBound()))
  {
    simplified = localDistribution;
    return true;
  }
  JointDistribution *p_joint = dynamic_cast<JointDistribution *>(distribution_.getImplementation().get());
  if (p_joint && p_joint->hasIndependentCopula())
  {
    Collection<Distribution> coll(getDimension());
    for (UnsignedInteger i = 0; i < getDimension(); ++ i)
      coll[i] = TruncatedDistribution(p_joint->getMarginal(i), bounds_.getMarginal(i));
    if (getDimension() == 1)
      simplified = coll[0];
    else
      simplified = JointDistribution(coll);
    return true;
  }

  BlockIndependentDistribution *p_blockDistribution = dynamic_cast<BlockIndependentDistribution *>(distribution_.getImplementation().get());
  if (p_blockDistribution)
  {
    simplified = dispatchTruncation(p_blockDistribution->getDistributionCollection());
    return true;
  }

  BlockIndependentCopula *p_blockCopula = dynamic_cast<BlockIndependentCopula *>(distribution_.getImplementation().get());
  if (p_blockCopula)
  {
    simplified = dispatchTruncation(p_blockCopula->getCopulaCollection());
    return true;
  }

  // If KernelMixture
  KernelMixture *p_kernelMixture = dynamic_cast<KernelMixture *>(distribution_.getImplementation().get());
  if (p_kernelMixture)
  {
    const Sample sample(p_kernelMixture->getInternalSample());
    // No need to simplify in dimension < 3
    if (sample.getDimension() < 3)
      return false;
    const Distribution kernel(p_kernelMixture->getKernel());
    const Point bandwidth(p_kernelMixture->getBandwidth());
    const UnsignedInteger size = sample.getSize();
    Collection<Distribution> atoms(0);
    Point weights(0);
    Collection<Distribution> components(dimension_);
    for (UnsignedInteger i = 0; i < size; ++i)
    {
      // Try to build the truncated atom associated with the current point
      // It fails if the intersection between the bounds and the atom range is empty
      try
      {
        // Many ways to define the atoms
        // A JointDistribution with truncated RandomMixture marginals
        // with simplification of the RandomMixture:
        // dim=3, size=10000, creation=0.57s mean=1.36s cov=1.5s
        // without simplification of the RandomMixture:
        // dim=3, size=10000, creation=0.44s mean=1.35s cov=1.47s
        // A JointDistribution with truncated KernelMixture marginals
        // dim=3, size=10000, creation=0.37s mean=1.24s cov=1.37s
        // A BlockIndependentDistribution with truncated RandomMixture blocks
        // dim=3, size=10000, creation=0.44s mean=1.39s cov=3.16s
        // A BlockIndependentDistribution with truncated KernelMixture blocks
        // dim=3, size=10000, creation=0.38s mean=1.31s cov=2.68s
        Scalar wI = normalizationFactor_;
        for (UnsignedInteger j = 0; j < dimension_; ++j)
        {
          const TruncatedDistribution componentJ(KernelMixture(kernel, Point(1, bandwidth[j]), Sample(1, Point(1, sample(i, j)))), bounds_.getMarginal(j));
          wI /= componentJ.normalizationFactor_;
          components[j] = componentJ.getSimplifiedVersion();
        }
        atoms.add(JointDistribution(components));
        weights.add(wI);
      }
      catch (InvalidArgumentException & )
      {
        // Nothing to do
      }
    } // for i
    const UnsignedInteger atomsNumber = atoms.getSize();
    if (atomsNumber == 0) throw InternalException(HERE) << "Error: all the truncated atoms have been rejected";
    simplified = Mixture(atoms, weights);
    return true;
  }

  // If FiniteDiscreteDistribution
  if (kind == "FiniteDiscreteDistribution")
  {
    const Sample support(localDistribution.getSupport());
    const Point probabilities(localDistribution.getProbabilities());
    Sample reducedSupport(0, localDistribution.getDimension());
    Point reducedProbabilities(0);
    for (UnsignedInteger i = 0; i < support.getSize(); ++i)
    {
      const Point x(support[i]);
      if (range.contains(x))
      {
        reducedSupport.add(x);
        reducedProbabilities.add(probabilities[i]);
      }
    }
    simplified = FiniteDiscreteDistribution(reducedSupport, reducedProbabilities);
    return true;
  }
  if (kind == "MultivariateUniform")
  {
    // Truncating a MultivariateUniform yields a MultivariateUniform with the truncated bounds
    const Interval truncatedRange(getRange());
    simplified = MultivariateUniform(truncatedRange.getLowerBound(), truncatedRange.getUpperBound());
    return true;
  }
  // At this point, no more simplification in the multivariate case
  // Simplification of the 1D case
  if (getDimension() == 1)
  {
    // Now, the 1D simplifications
    const Scalar b = localDistribution.getRange().getUpperBound()[0];
    const Scalar alpha = getRange().getLowerBound()[0];
    const Scalar beta = getRange().getUpperBound()[0];
    // Actual simplifications
    if (kind == "Uniform")
    {
      simplified = Uniform(alpha, beta);
      return true;
    }
    if (kind == "Normal")
    {
      const Normal * normal(dynamic_cast< const Normal * >(localDistribution.getImplementation().get()));
      const Scalar mu = normal->getMean()[0];
      const Scalar sigma = normal->getSigma()[0];
      simplified = TruncatedNormal(mu, sigma, alpha, beta);
      return true;
    }
    if (kind == "TruncatedNormal")
    {
      const TruncatedNormal * truncatedNormal(dynamic_cast< const TruncatedNormal * >(localDistribution.getImplementation().get()));
      const Scalar mu = truncatedNormal->getMu();
      const Scalar sigma = truncatedNormal->getSigma();
      simplified = TruncatedNormal(mu, sigma, alpha, beta);
      return true;
    }
    if ((kind == "Exponential") && (beta >= b))
    {
      const Exponential * exponential(dynamic_cast< const Exponential * >(localDistribution.getImplementation().get()));
      const Scalar lambda = exponential->getLambda();
      simplified = Exponential(lambda, alpha);
      return true;
    }
    if (kind == "PiecewiseLinearDistribution")
    {
      const PiecewiseLinearDistribution * pwd(dynamic_cast< const PiecewiseLinearDistribution * >(localDistribution.getImplementation().get()));
      const Point xOld(pwd->getX());
      const Point yOld(pwd->getY());
      const Scalar xLow = xOld[0];
      const Scalar xUp = xOld[xOld.getSize() - 1];
      // Collect x and y values within [alpha, beta], interpolating at boundaries
      Point xNew;
      Point yNew;
      // Interpolate at alpha if it falls inside the original support
      if (alpha >= xLow)
      {
        // Find the segment containing alpha
        for (UnsignedInteger i = 0; i < xOld.getSize() - 1; ++i)
        {
          if (alpha >= xOld[i] && alpha <= xOld[i + 1])
          {
            const Scalar dx = xOld[i + 1] - xOld[i];
            const Scalar localT = (dx > 0.0) ? (alpha - xOld[i]) / dx : 0.0;
            const Scalar yAlpha = yOld[i] + (yOld[i + 1] - yOld[i]) * localT;
            xNew.add(alpha);
            yNew.add(yAlpha);
            break;
          }
        }
      }
      // Add interior points
      for (UnsignedInteger i = 0; i < xOld.getSize(); ++i)
      {
        if (xOld[i] > alpha && xOld[i] < beta)
        {
          xNew.add(xOld[i]);
          yNew.add(yOld[i]);
        }
      }
      // Interpolate at beta if it falls inside the original support
      if (beta <= xUp)
      {
        for (UnsignedInteger i = 0; i < xOld.getSize() - 1; ++i)
        {
          if (beta >= xOld[i] && beta <= xOld[i + 1])
          {
            const Scalar dx = xOld[i + 1] - xOld[i];
            const Scalar localT = (dx > 0.0) ? (beta - xOld[i]) / dx : 0.0;
            const Scalar yBeta = yOld[i] + (yOld[i + 1] - yOld[i]) * localT;
            xNew.add(beta);
            yNew.add(yBeta);
            break;
          }
        }
      }
      // Need at least 2 points
      if (xNew.getSize() < 2)
      {
        xNew = Point({alpha, beta});
        yNew = Point({0.5, 0.5});
      }
      simplified = PiecewiseLinearDistribution(xNew, yNew);
      return true;
    }
  }
  if (level > 1)
  {
    // no innermost simplification
    simplified = TruncatedDistribution(localDistribution, getRange());
    return true;
  }
  return false;
}


Distribution TruncatedDistribution::getSimplifiedVersion() const
{
  return useSimplifiedVersion_ ? simplifiedVersion_ : *this;
}

void TruncatedDistribution::computeMean() const
{
  if (useSimplifiedVersion_)
  {
    mean_ = simplifiedVersion_.getMean();
    isAlreadyComputedMean_ = true;
    return;
  }
  if (computeNormalMoments()) return;
  DistributionImplementation::computeMean();
}

void TruncatedDistribution::computeCovariance() const
{
  if (useSimplifiedVersion_)
  {
    covariance_ = simplifiedVersion_.getCovariance();
    isAlreadyComputedCovariance_ = true;
    return;
  }
  if (computeNormalMoments()) return;
  DistributionImplementation::computeCovariance();
}

/* Compute the mean and the covariance of the truncation of a normal
   distribution in a single pass, and return false for the other
   antecedents */
Bool TruncatedDistribution::computeNormalMoments() const
{
  const Normal * p_normal = dynamic_cast<const Normal *>(distribution_.getImplementation().get());
  if (p_normal == nullptr) return false;

  const UnsignedInteger dimension = getDimension();
  const Interval range(getRange());
  const Point lowerBound(range.getLowerBound());
  const Point upperBound(range.getUpperBound());
  const Interval::BoolCollection finiteLowerBound(range.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpperBound(range.getFiniteUpperBound());
  const Point mean(p_normal->getMean());
  const Point sigma(p_normal->getSigma());

  // A zero standard deviation gives a Dirac at the mean: the coordinate is
  // deterministic and is removed before the computation, as done by
  // Normal::computeProbability. computeRange() has already checked that the
  // truncation interval contains its mean.
  Indices active(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (sigma[i] > 0.0) active.add(i);

  // The results are computed in local variables and published only after the
  // calculation succeeded, so that a failure does not corrupt a previously
  // cached mean
  Point computedMean(mean);
  // A zero-variance coordinate is deterministic: its variance and its
  // covariances with the other coordinates are zero, whereas the default
  // covariance matrix has a unit diagonal
  CovarianceMatrix computedCovariance(dimension);
  computedCovariance.setDiagonal(0.0);

  const UnsignedInteger activeDimension = active.getSize();
  if (activeDimension > 0)
  {
    Point lowerActive(activeDimension);
    Point upperActive(activeDimension);
    Point meanActive(activeDimension);
    Point sigmaActive(activeDimension);
    for (UnsignedInteger k = 0; k < activeDimension; ++k)
    {
      const UnsignedInteger i = active[k];
      // An infinite bound is stored with a finite placeholder in the interval:
      // the finiteness flag is authoritative
      lowerActive[k] = finiteLowerBound[i] ? lowerBound[i] : -SpecFunc::Infinity;
      upperActive[k] = finiteUpperBound[i] ? upperBound[i] : SpecFunc::Infinity;
      meanActive[k] = mean[i];
      sigmaActive[k] = sigma[i];
    }

    // Independent components, or a single active coordinate: the truncated
    // distribution is then a product of univariate truncated normal
    // distributions, whose moments are analytic. Routing a single active
    // coordinate here also avoids the cancellation of the Genz second-moment
    // formula on a narrow interval
    if (p_normal->hasIndependentCopula() || (activeDimension == 1))
    {
      for (UnsignedInteger k = 0; k < activeDimension; ++k)
      {
        const TruncatedNormal component(meanActive[k], sigmaActive[k], lowerActive[k], upperActive[k]);
        const UnsignedInteger i = active[k];
        computedMean[i] = component.getMean()[0];
        computedCovariance(i, i) = component.getCovariance()(0, 0);
      }
    }
    else
    {
      // Correlated components: the moments of the truncated multivariate
      // normal distribution have no closed form, let a single weighted Genz
      // quasi-Monte Carlo pass estimate them
      const CovarianceMatrix fullCovariance(p_normal->getCovariance());
      CovarianceMatrix activeCovariance(activeDimension);
      for (UnsignedInteger k = 0; k < activeDimension; ++k)
        for (UnsignedInteger l = 0; l <= k; ++l)
          activeCovariance(k, l) = fullCovariance(active[k], active[l]);
      const TriangularMatrix cholesky(activeCovariance.computeCholesky());
      const GenzMoments moments(DistFunc::NormalMomentsND(lowerActive, upperActive, meanActive, cholesky));
      // The weights degenerate when the box probability is small: low effective
      // sample size is a warning of weight degeneracy, not an error estimate of
      // the mean or of the covariance
      const UnsignedInteger minimumEffectiveSampleSize = ResourceMap::GetAsUnsignedInteger("TruncatedDistribution-MinimumEffectiveSampleSize");
      if (moments.effectiveSampleSize < 1.0 * minimumEffectiveSampleSize)
        LOGWARN(OSS() << "The moments of the truncated normal distribution may be inaccurate: the effective sample size of the Genz weights is " << moments.effectiveSampleSize << " < " << minimumEffectiveSampleSize << " for Genz-DefaultSampleSize=" << ResourceMap::GetAsUnsignedInteger("Genz-DefaultSampleSize") << " points, increase Genz-DefaultSampleSize");
      for (UnsignedInteger k = 0; k < activeDimension; ++k)
      {
        const UnsignedInteger i = active[k];
        computedMean[i] = moments.mean[k];
        for (UnsignedInteger l = 0; l <= k; ++l)
          computedCovariance(i, active[l]) = moments.covariance(k, l);
      }
    }
  }
  mean_ = computedMean;
  covariance_ = computedCovariance;
  isAlreadyComputedMean_ = true;
  isAlreadyComputedCovariance_ = true;
  return true;
}

/* Compute the numerical range of the distribution given the parameters values */
void TruncatedDistribution::computeRange()
{
  const Interval distributionRange(distribution_.getRange());
  if (distributionRange == bounds_)
  {
    setRange(distributionRange);
    normalizationFactor_ = 1.0;
  }
  else
  {
    const Interval range(distributionRange.intersect(bounds_));
    if (range.isEmpty()) throw InvalidArgumentException(HERE) << "Error: the truncation interval does not contain a non-empty part of the support of the distribution";
    setRange(range);
    const Scalar probability = distribution_.computeProbability(range);
    if (!(probability > 0.0)) throw InvalidArgumentException(HERE) << "Error: the truncation interval does not contain a non-empty part of the support of the distribution";
    normalizationFactor_ = 1.0 / probability;

    // scale quantile epsilon of the inner distribution
    distribution_.copyOnWrite();
    distribution_.getImplementation()->setQuantileEpsilon(quantileEpsilon_ * probability);
  }
  if (getDimension() == 1)
  {
    // Centralized precomputations, used by computeCDF/computeSurvivalFunction/computeScalarQuantile/gradients
    pdfLowerBound_ = distribution_.computePDF(bounds_.getLowerBound());
    pdfUpperBound_ = distribution_.computePDF(bounds_.getUpperBound());
    // The lower atom must be kept for discrete distributions: use F(a-) instead of F(a).
    // F(a-) = F(b) - P([a, b]) with P([a, b]) = 1 / normalizationFactor_.
    // For continuous distributions use F(a) directly: it is more accurate than
    // F(b) - P([a, b]) as computeProbability(range) carries its own numerical error.
    cdfUpperBound_ = distribution_.computeCDF(bounds_.getUpperBound());
    if (distribution_.isContinuous())
      cdfLowerBound_ = distribution_.computeCDF(bounds_.getLowerBound());
    else
      cdfLowerBound_ = cdfUpperBound_ - 1.0 / normalizationFactor_;
  }
  epsilonRange_ = getRange() + Interval(Point(dimension_, -quantileEpsilon_), Point(dimension_, quantileEpsilon_));

  // enable simplified path
  useSimplifiedVersion_ = hasSimplifiedVersion(simplifiedVersion_);
}

/* Get one realization of the distribution */
Point TruncatedDistribution::getRealization() const
{
  // simplified path (JointDistribution, FiniteDiscreteDistribution, ...)
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getRealization();

  // Use CDF inversion only if P([a, b]) < tau
  if ((getDimension() == 1) && (thresholdRealization_ * normalizationFactor_ > 1.0))
    return computeQuantile(RandomGenerator::Generate());

  // Here we use simple rejection of the underlying distribution against the bounds
  for (;;)
  {
    const Point realization(distribution_.getRealization());
    if (bounds_.contains(realization)) return realization;
  }
}

/* Get the DDF of the distribution: DDF_trunc = 1[a, b] * DDF / P([a, b]) */
Point TruncatedDistribution::computeDDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeDDF(point);

  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << getDimension() << ", here dimension=" << point.getDimension();

  if (!getRange().contains(point)) return Point(getDimension(), 0.0);
  return normalizationFactor_ * distribution_.computeDDF(point);
}


/* Get the PDF of the distribution: PDF_trunc = 1[a, b] * PDF / P([a, b]) */
Scalar TruncatedDistribution::computePDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computePDF(point);

  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << getDimension() << ", here dimension=" << point.getDimension();

  if (getDimension() == 1)
  {
    const Scalar x = point[0];
    if ((x < getRange().getLowerBound()[0] - quantileEpsilon_) || (x > getRange().getUpperBound()[0] + quantileEpsilon_)) return 0.0;
  }
  else if (!epsilonRange_.contains(point)) return 0.0;

  return normalizationFactor_ * distribution_.computePDF(point);
}


/* Get the CDF of the distribution: CDF_trunc = 1[a, b] * (CDF - CDF(a)) / P([a, b]) + 1]b, inf] */
Scalar TruncatedDistribution::computeCDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeCDF(point);

  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (dimension == 1)
  {
    const Scalar x = point[0];
    if (x < getRange().getLowerBound()[0]) return 0.0;
    if (x >= getRange().getUpperBound()[0]) return 1.0;

    // If tail=true, don't call distribution_.computeCDF with tail=true in the next line!
    return normalizationFactor_ * (distribution_.computeCDF(point) - cdfLowerBound_);
  }

  // distribution_ should optimize computeProbability
  return normalizationFactor_ * distribution_.computeProbability(Interval(range_.getLowerBound(), point, range_.getFiniteLowerBound(), BoolCollection(dimension, true)));
}

Scalar TruncatedDistribution::computeSurvivalFunction(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSurvivalFunction(point);

  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (dimension == 1)
  {
    const Scalar xI = point[0];
    if (xI < getRange().getLowerBound()[0]) return 1.0;
    if (xI >= getRange().getUpperBound()[0]) return 0.0;

    // If tail=true, don't call distribution_.computeCDF with tail=true in the next line!
    return normalizationFactor_ * (cdfUpperBound_ - distribution_.computeCDF(point));
  }

  // distribution_ should optimize computeProbability
  return normalizationFactor_ * distribution_.computeProbability(Interval(point, range_.getUpperBound(), BoolCollection(dimension, true), range_.getFiniteUpperBound()));
}

/* Get the probability content of an interval */
Scalar TruncatedDistribution::computeProbability(const Interval & interval) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeProbability(interval);
  else
    return DistributionImplementation::computeProbability(interval);
}

/* Compute the entropy of the distribution */
Scalar TruncatedDistribution::computeEntropy() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeEntropy();
  else
    return DistributionImplementation::computeEntropy();
}

/* Get the PDFGradient of the distribution */
Point TruncatedDistribution::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  if (!getRange().contains(point)) return Point(getParameterDimension(), 0.0);
  if (getDimension() > 1) return DistributionImplementation::computePDFGradient(point);
  const Point pdfGradientX(distribution_.computePDFGradient(point));
  Point cdfGradientLowerBound(bounds_.getFiniteLowerBound()[0] ? distribution_.computeCDFGradient(bounds_.getLowerBound()) : Point(distribution_.getParametersCollection()[0].getDimension()));
  const Point cdfGradientUpperBound(bounds_.getFiniteUpperBound()[0] ? distribution_.computeCDFGradient(bounds_.getUpperBound()) : Point(distribution_.getParametersCollection()[0].getDimension()));
  // For discrete distributions the lower CDF value is F(a-) = F(a) - f(a),
  // hence its gradient is dF(a)/dtheta - df(a)/dtheta
  if (!distribution_.isContinuous() && bounds_.getFiniteLowerBound()[0])
    cdfGradientLowerBound -= distribution_.computePDFGradient(bounds_.getLowerBound());
  const Scalar pdfPoint = distribution_.computePDF(point);
  Point pdfGradient(normalizationFactor_ * pdfGradientX - pdfPoint * normalizationFactor_ * normalizationFactor_ * (cdfGradientUpperBound - cdfGradientLowerBound));
  // If the lower bound is finite, add a component to the gradient
  // For discrete distributions the CDF is stepwise constant in the bound
  // location, so the bound derivative is null (continuous-bound terms skipped)
  if (bounds_.getFiniteLowerBound()[0])
  {
    pdfGradient.add(distribution_.isContinuous() ? pdfLowerBound_ * pdfPoint * normalizationFactor_ * normalizationFactor_ : 0.0);
  }
  // If the upper bound is finite, add a component to the gradient
  if (bounds_.getFiniteUpperBound()[0])
  {
    pdfGradient.add(distribution_.isContinuous() ? -pdfUpperBound_ * pdfPoint * normalizationFactor_ * normalizationFactor_ : 0.0);
  }
  return pdfGradient;
}

/* Get the CDFGradient of the distribution */
Point TruncatedDistribution::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();
  if (!getRange().contains(point)) return Point(getParameterDimension(), 0.0);
  if (getDimension() > 1) return DistributionImplementation::computeCDFGradient(point);
  const Point cdfGradientX(distribution_.computeCDFGradient(point));
  Point cdfGradientLowerBound(bounds_.getFiniteLowerBound()[0] ? distribution_.computeCDFGradient(bounds_.getLowerBound()) : Point(distribution_.getParametersCollection()[0].getDimension()));
  const Point cdfGradientUpperBound(bounds_.getFiniteUpperBound()[0] ? distribution_.computeCDFGradient(bounds_.getUpperBound()) : Point(distribution_.getParametersCollection()[0].getDimension()));
  // For discrete distributions the lower CDF value is F(a-) = F(a) - f(a),
  // hence its gradient is dF(a)/dtheta - df(a)/dtheta
  if (!distribution_.isContinuous() && bounds_.getFiniteLowerBound()[0])
    cdfGradientLowerBound -= distribution_.computePDFGradient(bounds_.getLowerBound());
  const Scalar cdfPoint = distribution_.computeCDF(point);
  Point cdfGradient(normalizationFactor_ * (cdfGradientX - cdfGradientLowerBound) - (cdfPoint - cdfLowerBound_) * normalizationFactor_ * normalizationFactor_ * (cdfGradientUpperBound - cdfGradientLowerBound));
  // If the lower bound is finite, add a component to the gradient
  if (bounds_.getFiniteLowerBound()[0])
  {
    cdfGradient.add(pdfLowerBound_ * normalizationFactor_ * ((cdfPoint - cdfLowerBound_) * normalizationFactor_ - 1.0));
  }
  // If the upper bound is finite, add a component to the gradient
  if (bounds_.getFiniteUpperBound()[0])
  {
    cdfGradient.add(-pdfUpperBound_ * normalizationFactor_ * (cdfPoint - cdfLowerBound_) * normalizationFactor_);
  }
  return cdfGradient;
}

/* Get the quantile of the distribution */
Scalar TruncatedDistribution::computeScalarQuantile(const Scalar prob,
    const Bool tail) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeScalarQuantile(prob, tail);

  if (dimension_ != 1) throw InvalidDimensionException(HERE) << "Error: the method computeScalarQuantile is only defined for 1D distributions";

  // For discrete distributions cdfLowerBound_ is the CDF before the retained lower atom,
  // so endpoint probabilities would map to the excluded predecessor: return the lower bound instead
  if (!distribution_.isContinuous() && ((prob == 0.0 && !tail) || (prob == 1.0 && tail)))
    return getRange().getLowerBound()[0];
  if (tail) return distribution_.computeScalarQuantile(cdfUpperBound_ - prob * (cdfUpperBound_ - cdfLowerBound_));
  return distribution_.computeScalarQuantile(cdfLowerBound_ + prob * (cdfUpperBound_ - cdfLowerBound_));
}

/* Get the product minimum volume interval containing a given probability of the distribution */
Interval TruncatedDistribution::computeMinimumVolumeIntervalWithMarginalProbability(const Scalar prob, Scalar & marginalProb) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeMinimumVolumeIntervalWithMarginalProbability(prob, marginalProb);
  else
    return DistributionImplementation::computeMinimumVolumeIntervalWithMarginalProbability(prob, marginalProb);
}

/* Get the product bilateral confidence interval containing a given probability of the distribution */
Interval TruncatedDistribution::computeBilateralConfidenceIntervalWithMarginalProbability(const Scalar prob, Scalar & marginalProb) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeBilateralConfidenceIntervalWithMarginalProbability(prob, marginalProb);
  else
    return DistributionImplementation::computeBilateralConfidenceIntervalWithMarginalProbability(prob, marginalProb);
}

/* Get the product unilateral confidence interval containing a given probability of the distribution */
Interval TruncatedDistribution::computeUnilateralConfidenceIntervalWithMarginalProbability(const Scalar prob, const Bool tail, Scalar & marginalProb) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeUnilateralConfidenceIntervalWithMarginalProbability(prob, tail, marginalProb);
  else
    return DistributionImplementation::computeUnilateralConfidenceIntervalWithMarginalProbability(prob, tail, marginalProb);
}

/* Get the minimum volume level set containing a given probability of the distribution */
LevelSet TruncatedDistribution::computeMinimumVolumeLevelSetWithThreshold(const Scalar prob, Scalar & threshold) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeMinimumVolumeLevelSetWithThreshold(prob, threshold);
  else
    return DistributionImplementation::computeMinimumVolumeLevelSetWithThreshold(prob, threshold);
}

/* Parameters value accessor */
Point TruncatedDistribution::getParameter() const
{
  Point point(distribution_.getParameter());
  // First the lower bound
  for (UnsignedInteger k = 0; k < getDimension(); ++ k)
    if (bounds_.getFiniteLowerBound()[k])
      point.add(bounds_.getLowerBound()[k]);
  // Second the upper bound
  for (UnsignedInteger k = 0; k < getDimension(); ++ k)
    if (bounds_.getFiniteUpperBound()[k])
      point.add(bounds_.getUpperBound()[k]);
  return point;
}

void TruncatedDistribution::setParameter(const Point & parameter)
{
  const UnsignedInteger parametersSize = distribution_.getParameterDimension();
  const UnsignedInteger dimension = getDimension();
  UnsignedInteger finiteBoundCount = 0;
  for (UnsignedInteger k = 0; k < dimension; ++ k)
  {
    if (bounds_.getFiniteLowerBound()[k])
      ++ finiteBoundCount;
    if (bounds_.getFiniteUpperBound()[k])
      ++ finiteBoundCount;
  }

  if (parameter.getSize() != parametersSize + finiteBoundCount) throw InvalidArgumentException(HERE) << "Error: expected " << parametersSize + finiteBoundCount << " values, got " << parameter.getSize();
  Point newParameters(parametersSize);
  std::copy(parameter.begin(), parameter.begin() + parametersSize, newParameters.begin());
  Distribution newDistribution(distribution_);
  newDistribution.setParameter(newParameters);

  UnsignedInteger index = 0;

  Point lowerBound(bounds_.getLowerBound());
  Point upperBound(bounds_.getUpperBound());
  const Interval newRange(newDistribution.getRange());
  const Point newLowerBound(newRange.getLowerBound());
  const Point newUpperBound(newRange.getUpperBound());
  // First the lower bound
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    if (bounds_.getFiniteLowerBound()[k])
    {
      lowerBound[k] = parameter[parametersSize + index];
      ++ index;
    }
    else
      lowerBound[k] = newLowerBound[k];
  // Second the upper bound
  for (UnsignedInteger k = 0; k < dimension; ++ k)
    if (bounds_.getFiniteUpperBound()[k])
    {
      upperBound[k] = parameter[parametersSize + index];
      ++ index;
    }
    else
      upperBound[k] = newUpperBound[k];
  Interval bounds(lowerBound, upperBound, bounds_.getFiniteLowerBound(), bounds_.getFiniteUpperBound());
  *this = TruncatedDistribution(newDistribution, bounds);
}

/* Parameters description accessor */
Description TruncatedDistribution::getParameterDescription() const
{
  Description description(distribution_.getParameterDescription());
  for (UnsignedInteger k = 0; k < getDimension(); ++ k)
  {
    if (bounds_.getFiniteLowerBound()[k])
      description.add((getDimension() > 1) ? String(OSS() << "lowerBound_" << k) : "lowerBound");
  }
  for (UnsignedInteger k = 0; k < getDimension(); ++ k)
  {
    if (bounds_.getFiniteUpperBound()[k])
      description.add((getDimension() > 1) ? String(OSS() << "upperBound_" << k) : "upperBound");
  }
  return description;
}

/* Check if the distribution is elliptical */
Bool TruncatedDistribution::isElliptical() const
{
  if (getDimension() == 1)
  {
    return distribution_.isElliptical() && bounds_.getFiniteLowerBound()[0] && bounds_.getFiniteUpperBound()[0]
           && (std::abs(distribution_.getRange().getLowerBound()[0] - getRange().getLowerBound()[0] + distribution_.getRange().getUpperBound()[0] - getRange().getUpperBound()[0]) < ResourceMap::GetAsScalar("Distribution-DefaultQuantileEpsilon"));
  }
  return (normalizationFactor_ == 1.0) && distribution_.isElliptical();
}

/* distribution accessor */
void TruncatedDistribution::setDistribution(const Distribution & distribution)
{
  if (distribution.getDimension() != bounds_.getDimension())
    throw InvalidArgumentException(HERE) << "The distribution dimension (" << distribution.getDimension()
                                         << ") must match the bounds dimension (" << bounds_.getDimension() << ")";
  distribution_ = distribution;
  setDimension(distribution.getDimension());
  setDescription(distribution.getDescription());
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  isAlreadyCreatedGeneratingFunction_ = false;
  isParallel_ = distribution.getImplementation()->isParallel();
  computeRange();
}


Distribution TruncatedDistribution::getDistribution() const
{
  return distribution_;
}


Distribution TruncatedDistribution::getMarginal(const UnsignedInteger i) const
{
  return getMarginal(Indices({i}));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution TruncatedDistribution::getMarginal(const Indices & indices) const
{
  Distribution marginal;
  if (useSimplifiedVersion_)
    marginal = simplifiedVersion_.getMarginal(indices);
  else if (distribution_.hasIndependentCopula())
    marginal = new TruncatedDistribution(distribution_.getMarginal(indices), bounds_.getMarginal(indices));
  else
    return DistributionImplementation::getMarginal(indices);

  marginal.setDescription(getDescription().select(indices));
  return marginal;
}

/* Realization threshold accessor */
void TruncatedDistribution::setThresholdRealization(const Scalar thresholdRealization)
{
  if ((thresholdRealization < 0.0) || (thresholdRealization > 1.0)) throw InvalidArgumentException(HERE) << "Realization threshold must be in [0, 1], here thresholdRealization=" << thresholdRealization;
  thresholdRealization_ = thresholdRealization;
}

Scalar TruncatedDistribution::getThresholdRealization() const
{
  return thresholdRealization_;
}

void TruncatedDistribution::setBounds(const Interval & bounds)
{
  if (distribution_.getDimension() != bounds.getDimension()) throw InvalidArgumentException(HERE) << "The truncation interval dimension must match the distribution dimension.";
  if (SpecFunc::HasNaN(bounds.getLowerBound()) || SpecFunc::HasNaN(bounds.getUpperBound())) throw InvalidArgumentException(HERE) << "The bound parameter is NaN";
  if (bounds_ != bounds)
  {
    bounds_ = bounds;
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    isAlreadyCreatedGeneratingFunction_ = false;
    computeRange();
  }
}

Interval TruncatedDistribution::getBounds() const
{
  return bounds_;
}

/* Tell if the distribution is continuous */
Bool TruncatedDistribution::isContinuous() const
{
  return distribution_.isContinuous();
}

/* Tell if the distribution is integer valued */
Bool TruncatedDistribution::isDiscrete() const
{
  return distribution_.isDiscrete();
}

/* Tell if the distribution is integer valued */
Bool TruncatedDistribution::isIntegral() const
{
  return distribution_.isIntegral();
}

/* Get the support of a distribution that intersect a given interval */
Sample TruncatedDistribution::getSupport(const Interval & interval) const
{
  return distribution_.getSupport(getRange().intersect(interval));
}

/* Get the PDF singularities inside of the range - 1D only */
Point TruncatedDistribution::getSingularities() const
{
  if (getDimension() > 1) throw NotYetImplementedException(HERE) << "TruncatedDistribution::getSingularities only defined for univariate distributions.";
  Point singularities(0);
  Point nontruncatedSingularities(distribution_.getSingularities());
  const UnsignedInteger size = nontruncatedSingularities.getSize();
  const Scalar a = bounds_.getLowerBound()[0];
  const Scalar b = bounds_.getUpperBound()[0];
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar x = nontruncatedSingularities[i];
    if (x >= b) return singularities;
    if (x > a) singularities.add(x);
  }
  return singularities;
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar TruncatedDistribution::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalPDF(xj, xcond);

  return DistributionImplementation::computeConditionalPDF(xj, xcond);
}

Point TruncatedDistribution::computeSequentialConditionalPDF(const Point & x) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalPDF(x);

  return DistributionImplementation::computeSequentialConditionalPDF(x);
}

Point TruncatedDistribution::computeSequentialConditionalPDF(const Point & x, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalPDF(x, ordering);

  return DistributionImplementation::computeSequentialConditionalPDF(x, ordering);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar TruncatedDistribution::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalCDF(xj, xcond);

  return DistributionImplementation::computeConditionalCDF(xj, xcond);
}

Point TruncatedDistribution::computeSequentialConditionalCDF(const Point & x) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalCDF(x);

  return DistributionImplementation::computeSequentialConditionalCDF(x);
}

Point TruncatedDistribution::computeSequentialConditionalCDF(const Point & x, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalCDF(x, ordering);

  return DistributionImplementation::computeSequentialConditionalCDF(x, ordering);
}

Scalar TruncatedDistribution::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalQuantile(p, xcond);

  return DistributionImplementation::computeConditionalQuantile(p, xcond);
}

Point TruncatedDistribution::computeSequentialConditionalQuantile(const Point & q) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalQuantile(q);

  return DistributionImplementation::computeSequentialConditionalQuantile(q);
}

Point TruncatedDistribution::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalQuantile(q, ordering);

  return DistributionImplementation::computeSequentialConditionalQuantile(q, ordering);
}

/* Get the isoprobabilist transformation */
TruncatedDistribution::IsoProbabilisticTransformation TruncatedDistribution::getIsoProbabilisticTransformation() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getIsoProbabilisticTransformation();

  return DistributionImplementation::getIsoProbabilisticTransformation();
}

/* Get the inverse isoprobabilist transformation */
TruncatedDistribution::InverseIsoProbabilisticTransformation TruncatedDistribution::getInverseIsoProbabilisticTransformation() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getInverseIsoProbabilisticTransformation();

  return DistributionImplementation::getInverseIsoProbabilisticTransformation();
}

/* Method save() stores the object through the StorageManager */
void TruncatedDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "distribution_", distribution_ );
  adv.saveAttribute( "bounds_", bounds_ );
  adv.saveAttribute( "thresholdRealization_", thresholdRealization_ );
  adv.saveAttribute( "pdfLowerBound_", pdfLowerBound_ );
  adv.saveAttribute( "cdfLowerBound_", cdfLowerBound_ );
  adv.saveAttribute( "pdfUpperBound_", pdfUpperBound_ );
  adv.saveAttribute( "cdfUpperBound_", cdfUpperBound_ );
}

/* Method load() reloads the object from the StorageManager */
void TruncatedDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "distribution_", distribution_ );
  adv.loadAttribute( "bounds_", bounds_ );
  adv.loadAttribute( "thresholdRealization_", thresholdRealization_ );
  adv.loadAttribute( "pdfLowerBound_", pdfLowerBound_ );
  adv.loadAttribute( "cdfLowerBound_", cdfLowerBound_ );
  adv.loadAttribute( "pdfUpperBound_", pdfUpperBound_ );
  adv.loadAttribute( "cdfUpperBound_", cdfUpperBound_ );
  computeRange();
}

END_NAMESPACE_OPENTURNS

