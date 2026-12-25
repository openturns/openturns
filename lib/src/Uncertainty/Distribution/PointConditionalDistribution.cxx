//                                               -*- C++ -*-
/**
 *  @brief The PointConditionalDistribution distribution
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
#include "openturns/Exception.hxx"
#include "openturns/PointConditionalDistribution.hxx"
#include "openturns/NestedQuadrature.hxx"
#include "openturns/ParametricFunction.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/CuhreIntegration.hxx"
#include "openturns/SimplicialCubature.hxx"
#include "openturns/Tuples.hxx"
#include "openturns/ArchimedeanCopula.hxx"
#include "openturns/Beta.hxx"
#include "openturns/BlockIndependentCopula.hxx"
#include "openturns/BlockIndependentDistribution.hxx"
#include "openturns/EmpiricalBernsteinCopula.hxx"
#include "openturns/JointDistribution.hxx"
#include "openturns/KernelMixture.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/Normal.hxx"
#include "openturns/NormalCopula.hxx"
#include "openturns/Student.hxx"
#include "openturns/DomainEvent.hxx"
#include "openturns/GaussKronrod.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/SobolSequence.hxx"
#include "openturns/MarginalTransformationEvaluation.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(PointConditionalDistribution)

static const Factory<PointConditionalDistribution> Factory_PointConditionalDistribution;

/* Default constructor */
PointConditionalDistribution::PointConditionalDistribution()
  : DistributionImplementation()
{
  setName("PointConditionalDistribution");
  setDimension(1);
  update();
}

/* Parameters constructor */
PointConditionalDistribution::PointConditionalDistribution(const Distribution & distribution,
    const Indices & conditioningIndices,
    const Point & conditioningValues)
  : DistributionImplementation()
  , distribution_(distribution)
{
  setName("PointConditionalDistribution");
  setParallel(distribution.getImplementation()->isParallel());
  const UnsignedInteger fullDimension = distribution.getDimension();

  if (conditioningIndices.getSize() != conditioningValues.getSize())
    throw InvalidArgumentException(HERE) << "Conditioning indices/values sizes do not match, got " << conditioningIndices.getSize() << "/" << conditioningValues.getSize();
  if (!conditioningIndices.check(fullDimension))
    throw InvalidArgumentException(HERE) << "Conditioning vector indices (" << conditioningIndices << ") must be less than conditioned distribution dimension (" << fullDimension << " )";

  // reorder indices/values
  Indices permutation(conditioningIndices.getSize());
  permutation.fill();
  std::sort(permutation.begin(), permutation.end(),
            [&](const UnsignedInteger & a, const UnsignedInteger & b)
  {
    return (conditioningIndices[a] < conditioningIndices[b]);
  });
  conditioningIndices_.resize(conditioningIndices.getSize());
  conditioningValues_.resize(conditioningIndices.getSize());
  for (UnsignedInteger i = 0; i < conditioningIndices.getSize(); ++ i)
  {
    conditioningIndices_[i] = conditioningIndices[permutation[i]];
    conditioningValues_[i] = conditioningValues[permutation[i]];
  }

  // check if we want & can use generic conditional methods
  // first, check ResourceMap
  useGenericConditionalMethods_ = ResourceMap::GetAsBool("PointConditionalDistribution-UseGenericConditionalMethods");
  if (useGenericConditionalMethods_)
  {
    // then, check if we are in a case where it *could be* possible to use these methods
    const UnsignedInteger conditioningSize = conditioningIndices.getSize();
    // is the point conditional distribution univariate?
    if (conditioningSize == fullDimension - 1)
    {
      // If we are in the case of a symmetric bivariate copula (elliptical or archimedean), then X0|X1=x is the same as X1|X0=x
      // but only the last one allows for the use of generic methods. Change the conditioning order in this case
      if ((conditioningSize > 0) && (distribution.getDimension() == 2) && distribution.isCopula() && (conditioningIndices[0] == 1))
      {
        // elliptical case: swap the conditioning
        if (distribution.hasIndependentCopula())
          conditioningIndices_[0] = 0;
        else
        {
          const ArchimedeanCopula * p_archimedean = dynamic_cast< ArchimedeanCopula * >(distribution.getCopula().getImplementation().get());
          // archimedean case: swap the conditioning
          if (p_archimedean)
            conditioningIndices_[0] = 0;
        } // No elliptical copula
      } // bivariate copula to swap
      // Now, check if the last component is the one conditioned by the others
      useGenericConditionalMethods_ = (conditioningSize > 0) && (conditioningIndices_[conditioningSize - 1] == (fullDimension - 2));
    } // conditioningSize == fullDimension - 1
    else
      useGenericConditionalMethods_ = false;
  } // useGenericConditionalMethods_ from ResourceMap
  // it is ok to condition continuous marginals by a discrete one and vice-versa
  const Distribution marginalConditioned(distribution.getMarginal(conditioningIndices.complement(fullDimension)));
  if (!marginalConditioned.isDiscrete() && !marginalConditioned.isContinuous())
    throw NotYetImplementedException(HERE) << "PointConditionalDistribution for mixed continuous/discrete case";

  if (conditioningIndices.getSize())
  {
    const Interval conditioningRange(distribution.getMarginal(conditioningIndices).getRange());
    if (!conditioningRange.contains(conditioningValues))
      throw InvalidArgumentException(HERE) << "Conditioning vector (" << conditioningValues << ") not in conditioning range (" << conditioningRange << ")";
  }

  if (fullDimension == conditioningIndices.getSize() + 1)
  {
    // avoid cubature in dimension 1
    integrationAlgorithm_ = GaussKronrod();
  }
  else
  {
    const UnsignedInteger unconditionedDimension = fullDimension - conditioningIndices.getSize();
    if (unconditionedDimension <= 19)
    {
      // The native Cuhre cubature is always available and replaces the
      // Cuba cuhre routine. Dimension 19 is the largest dimension whose
      // degree-9 rule (1 + 8d + 6d(d-1) + 4d(d-1)(d-2)/3 + 2^d points, i.e.
      // 534245 points) fits a single subregion within the default budget
      // of 1000000 calls: at dimension 20 the rule already needs
      // 1060137 points.
      integrationAlgorithm_ = CuhreIntegration();
    }
    else
    {
      // High-dimensional fallback, as before when Cuba was unavailable:
      // the degree-9 Cuhre rule would systematically exceed the default
      // evaluation budget in a single subregion
      integrationAlgorithm_ = SimplicialCubature();
    }
  }
  update();
}

/* Comparison operator */
Bool PointConditionalDistribution::operator ==(const PointConditionalDistribution & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (distribution_ == other.distribution_) && (conditioningIndices_ == other.conditioningIndices_) && (conditioningValues_ == other.conditioningValues_);
}

Bool PointConditionalDistribution::equals(const DistributionImplementation & other) const
{
  const PointConditionalDistribution* p_other = dynamic_cast<const PointConditionalDistribution*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String PointConditionalDistribution::__repr__() const
{
  OSS oss(true);
  oss << "class=" << PointConditionalDistribution::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " distribution=" << distribution_
      << " indices=" << conditioningIndices_
      << " values=" << conditioningValues_;
  return oss;
}

String PointConditionalDistribution::__str__(const String & offset) const
{
  OSS oss(false);
  oss << offset << getClassName() << "(distribution = " << distribution_ << ", indices = " << conditioningIndices_ << ", values = " << conditioningValues_ << ")";
  return oss;
}

/* Virtual constructor */
PointConditionalDistribution * PointConditionalDistribution::clone() const
{
  return new PointConditionalDistribution(*this);
}


void PointConditionalDistribution::dispatchConditioning(const Collection<Distribution> & distributions, Distribution & simplified) const
{
  Collection<Indices> conditioningIndicesBlocks(distributions.getSize());
  Collection<Point> conditioningValuesBlocks(distributions.getSize());
  // Sort both the conditioning indices and values in increasing order
  const UnsignedInteger conditioningSize = conditioningIndices_.getSize();
  Collection< std::pair<UnsignedInteger, Scalar> > sortedConditioningPairs(conditioningSize);
  for (UnsignedInteger i = 0; i < conditioningSize; ++i)
    sortedConditioningPairs[i] = std::pair<UnsignedInteger, Scalar>(conditioningIndices_[i], conditioningValues_[i]);
  std::sort(sortedConditioningPairs.begin(), sortedConditioningPairs.end());
  UnsignedInteger beginBlock = 0;
  UnsignedInteger endBlock = distributions[0].getDimension();
  UnsignedInteger blockCounter = 0;
  for (UnsignedInteger conditioningCounter = 0; conditioningCounter < conditioningSize; ++conditioningCounter)
  {
    const UnsignedInteger conditioningIndex = sortedConditioningPairs[conditioningCounter].first;
    // Find the block the conditioning index belongs to
    while (conditioningIndex >= endBlock)
    {
      ++ blockCounter;
      // Should never go there as conditioning indices are checked at construction time
      if (blockCounter == distributions.getSize())
        throw InternalException(HERE) << "Error: conditioning index " << conditioningIndex << " matches no block of the distribution";
      beginBlock = endBlock;
      endBlock += distributions[blockCounter].getDimension();
    }
    conditioningIndicesBlocks[blockCounter].add(conditioningIndex - beginBlock);
    conditioningValuesBlocks[blockCounter].add(sortedConditioningPairs[conditioningCounter].second);
  } // for conditioningCounter
  // Now, decide what to do for each block
  Collection<Distribution> newBlocks;
  for (UnsignedInteger i = 0; i < distributions.getSize(); ++i)
  {
    // If the block is fully conditioned, skip it
    if (conditioningIndicesBlocks[i].getSize() == distributions[i].getDimension())
      continue;

    if (conditioningIndicesBlocks[i].getSize() == 0)
    {
      // If the block is not conditioned
      newBlocks.add(distributions[i]);
    }
    else
    {
      const PointConditionalDistribution conditionalBlock(distributions[i], conditioningIndicesBlocks[i], conditioningValuesBlocks[i]);
      newBlocks.add(conditionalBlock.getSimplifiedVersion());
    }
  } // for i
  // Here we return a BlockIndependentDistribution even if the initial collection of distributions was
  // made of copulas only, as the conditioning breaks the copula property
  simplified = (newBlocks.getSize() == 1 ? newBlocks[0] : BlockIndependentDistribution(newBlocks));
}

void PointConditionalDistribution::update()
{
  const UnsignedInteger fullDimension = distribution_.getDimension();
  nonConditioningIndices_ = conditioningIndices_.complement(fullDimension);
  setDimension(nonConditioningIndices_.getSize());
  if (getDimension() == 0)
    throw InvalidArgumentException(HERE) << "Cannot define a conditional distribution by fixing the value of all the components";
  setDescription(distribution_.getDescription().select(nonConditioningIndices_));

  // enable simplified path
  if (ResourceMap::GetAsBool("PointConditionalDistribution-UseSimplifiedVersion"))
    useSimplifiedVersion_ = hasSimplifiedVersion(simplifiedVersion_);
  else useSimplifiedVersion_ = false;
  LOGDEBUG(OSS() << "useSimplifiedVersion_=" << useSimplifiedVersion_);
  if (useSimplifiedVersion_)
    setParallel(simplifiedVersion_.getImplementation()->isParallel());

  // We can postpone the computation of the normalization factor here as we will not need it if there is a simplified version (and it can be costly due to the marginal extraction)
  if (!useSimplifiedVersion_)
  {
    if (conditioningIndices_.getSize())
      logNormalizationFactor_ = distribution_.getMarginal(conditioningIndices_).computeLogPDF(conditioningValues_);
    else
      logNormalizationFactor_ = 0.0;
    if (!std::isfinite(logNormalizationFactor_))
      throw InvalidArgumentException(HERE) << "Conditioning vector log PDF value is too low (" << logNormalizationFactor_ << ")";
  }

  // cache marginal for reuse
  if (!useSimplifiedVersion_)
    marginalConditionedDistribution_ = distribution_.getMarginal(nonConditioningIndices_);

  computeRange();
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;

  // initialize alias method
  if (!useSimplifiedVersion_ && !useGenericConditionalMethods_ && isDiscrete())
  {
    support_ = getSupport();
    probabilities_ = computePDF(support_).getImplementation()->getData();
    DistFunc::rDiscreteSetup(probabilities_, base_, alias_);
  }

  // initialize ratio of uniforms method, see https://en.wikipedia.org/wiki/Ratio_of_uniforms
  // r_ is a free parameter, could be optimized to maximize the acceptance ratio
  const UnsignedInteger dimension = getDimension();
  useSampler_ = false;
  if (!useSimplifiedVersion_ && !useGenericConditionalMethods_ && isContinuous() && (dimension <= ResourceMap::GetAsUnsignedInteger("PointConditionalDistribution-SmallDimension"))
      && ResourceMap::GetAsBool("PointConditionalDistribution-InitializeSampling"))
  {
    // initialize ratio of uniforms method, see https://en.wikipedia.org/wiki/Ratio_of_uniforms
    // r_ is a free parameter, could be optimized to maximize the acceptance ratio
    sampler_ = RatioOfUniforms();
    sampler_.setOptimizationAlgorithm(OptimizationAlgorithm::GetByName(ResourceMap::GetAsString("PointConditionalDistribution-OptimizationAlgorithm")));
    sampler_.setCandidateNumber(ResourceMap::GetAsUnsignedInteger("PointConditionalDistribution-RatioUniformCandidateNumber"));
    sampler_.setLogUnscaledPDFAndRange(getLogPDF(), getRange(), true);
    useSampler_ = true;
  } // isContinuous()

  if (!useSimplifiedVersion_ && ResourceMap::GetAsBool("PointConditionalDistribution-InitializeTransformation"))
  {
    // cache reordered marginals
    Indices indices(conditioningIndices_);
    indices.add(nonConditioningIndices_); // initialized in update()
    reorderedDistribution_ = distribution_.getMarginal(indices);

    // cache qI
    Point x(conditioningValues_);
    x.add(getRange().getLowerBound());
    conditioningCDF_ = reorderedDistribution_.computeSequentialConditionalCDF(x);
    conditioningCDF_.resize(conditioningIndices_.getSize());
    LOGDEBUG(OSS() << "conditioningCDF_=" << conditioningCDF_);
  }
}


Point PointConditionalDistribution::decompose(const Distribution & distribution,
    const Indices & conditioningIndices,
    const Indices & nonConditioningIndices,
    const Point & conditioningValues,
    CovarianceMatrix & C) const
{
  const Point mu(distribution.getMean());
  const CovarianceMatrix cov(distribution.getCovariance());
  const CovarianceMatrix cxx(distribution.getMarginal(nonConditioningIndices).getCovariance());
  const CovarianceMatrix cyy(distribution.getMarginal(conditioningIndices).getCovariance());
  const Point mux = mu.select(nonConditioningIndices);
  const Point muy = mu.select(conditioningIndices);
  Matrix cxy(conditioningIndices.getSize(), nonConditioningIndices.getSize());
  for (UnsignedInteger i = 0; i < conditioningIndices.getSize(); ++ i)
    for (UnsignedInteger j = 0; j < nonConditioningIndices.getSize(); ++ j)
      cxy(i, j) = cov(conditioningIndices[i], nonConditioningIndices[j]);
  // here we could get the inverse cholesky from Elliptical but we cannot access the covariance scaling factor
  const Point muConditional(mux + cxy.transpose() * cyy.solveLinearSystem(conditioningValues - muy));
  C = CovarianceMatrix((cxx - (cxy.transpose() * cyy.solveLinearSystem(cxy))).getImplementation());
  return muConditional;
}

/* Get the simplified version */
Bool PointConditionalDistribution::hasSimplifiedVersion(Distribution & simplified) const
{
  // no conditioning (empty point)
  if (getDimension() == distribution_.getDimension())
  {
    simplified = distribution_;
    return true;
  }

  // conditioning components have no influence on the other components
  if (distribution_.hasIndependentCopula())
  {
    simplified = distribution_.getMarginal(nonConditioningIndices_);
    return true;
  }

  // The elliptical distributions
  if (distribution_.isElliptical())
  {
    const String standardSpace(distribution_.getStandardRepresentative().getImplementation()->getClassName());
    // Normal case
    if (standardSpace == "Normal")
    {
      CovarianceMatrix C;
      const Point mu(decompose(distribution_, conditioningIndices_, nonConditioningIndices_, conditioningValues_, C));
      simplified = Normal(mu, C);
      return true;
    } // Normal case

    // Student case
    if (standardSpace == "Student")
    {
      CovarianceMatrix C;
      const Point mu(decompose(distribution_, conditioningIndices_, nonConditioningIndices_, conditioningValues_, C));
      const Point mY(conditioningValues_ - distribution_.getMean().select(conditioningIndices_));
      const Scalar dy = mY.dot(distribution_.getMarginal(conditioningIndices_).getCovariance().solveLinearSystem(mY));
      const Student *p_student = dynamic_cast<Student *>(distribution_.getImplementation().get());
      const Scalar nu = p_student->getNu();
      const UnsignedInteger py = conditioningIndices_.getSize();
      // The conditional covariance is (nu + beta) / (nu + py - 2) times the
      // Schur complement of the scale matrix, with beta the Mahalanobis
      // distance for the scale matrix. Here C holds s times the scale Schur
      // complement and dy holds beta / s with s = nu / (nu - 2), hence the
      // factor below. The square root form is wrong: the scaling is linear.
      const Scalar s = nu / (nu - 2.0);
      C = CovarianceMatrix((C * ((nu + s * dy) / (s * (nu + py - 2.0)))).getImplementation());
      simplified = Student(nu + py, mu, C);
      return true;
    } // Student case
  } // Elliptical

  // Mixture
  const Mixture *p_mixture = dynamic_cast<Mixture *>(distribution_.getImplementation().get());
  if (p_mixture)
  {
    Collection<Distribution> atoms(p_mixture->getDistributionCollection());
    const UnsignedInteger atomsNumber = atoms.getSize();
    const Point weights(p_mixture->getWeights());
    Point newWeights;
    Collection<Distribution> newAtoms;
    for (UnsignedInteger i = 0; i < atomsNumber; ++i)
    {
      const Scalar w = atoms[i].getMarginal(conditioningIndices_).computePDF(conditioningValues_);
      // Add only atoms with nonzero distribution
      if (w > 0.0)
      {
        newWeights.add(weights[i] * w);
        const PointConditionalDistribution atom(atoms[i], conditioningIndices_, conditioningValues_);
        newAtoms.add(atom.getSimplifiedVersion());
      }
    } // for i
    if (newAtoms.isEmpty()) return false;
    simplified = Mixture(newAtoms, newWeights);
    return true;
  }

  // Kernel mixture
  const KernelMixture *p_kernel_mixture = dynamic_cast<KernelMixture *>(distribution_.getImplementation().get());
  if (p_kernel_mixture)
  {
    const Distribution kernel(p_kernel_mixture->getKernel());
    const Point bandwidth(p_kernel_mixture->getBandwidth());
    const Sample sample(p_kernel_mixture->getInternalSample());
    const UnsignedInteger sampleSize = sample.getSize();
    Collection<Distribution> atoms(sampleSize);
    Point weights(sampleSize, 1.0);
    const UnsignedInteger dimension = getDimension();
    const UnsignedInteger conditioningDimension = conditioningIndices_.getSize();
    for (UnsignedInteger i = 0; i < sampleSize; ++i)
    {
      Collection<Distribution> atomComponents(dimension);
      for (UnsignedInteger j = 0; j < dimension; ++j)
      {
        const UnsignedInteger newJ = nonConditioningIndices_[j];
        const Scalar hJ = bandwidth[newJ];
        atomComponents[j] = kernel * hJ + sample(i, newJ);
      } // j
      atoms[i] = JointDistribution(atomComponents);
      for (UnsignedInteger j = 0; j < conditioningDimension; ++j)
      {
        const UnsignedInteger newJ = conditioningIndices_[j];
        const Scalar hJ = bandwidth[newJ];
        const Scalar xJ = conditioningValues_[j];
        weights[i] *= kernel.computePDF((xJ - sample(i, newJ)) / hJ) / hJ;
      } // j
    } // i
    simplified = Mixture(atoms, weights);
    return true;
  }

  // EmpiricalBernsteinCopula
  const EmpiricalBernsteinCopula *p_empirical_bernstein_copula = dynamic_cast<EmpiricalBernsteinCopula *>(distribution_.getImplementation().get());
  if (p_empirical_bernstein_copula)
  {
    const Sample copulaSample(p_empirical_bernstein_copula->getCopulaSample());
    const UnsignedInteger sampleSize = copulaSample.getSize();
    const UnsignedInteger binNumber = p_empirical_bernstein_copula->getBinNumber();
    Collection<Distribution> atoms;
    Point weights;
    const UnsignedInteger dimension = getDimension();
    const UnsignedInteger conditioningDimension = conditioningIndices_.getSize();
    for (UnsignedInteger i = 0; i < sampleSize; ++i)
    {
      Scalar logWi = 0.0;
      for (UnsignedInteger j = 0; j < conditioningDimension; ++j)
      {
        const UnsignedInteger newJ = conditioningIndices_[j];
        /* Match EmpiricalBernsteinCopula::update(): clip the copula sample
           and keep both Beta shape parameters positive. */
        const Scalar r = std::clamp(std::ceil(binNumber * SpecFunc::Clip01(copulaSample(i, newJ))), 1.0, (1.0 * binNumber));
        const Scalar xJ = conditioningValues_[j];
        logWi += DistFunc::logdBeta(r, binNumber - r + 1.0, xJ);
      } // j
      if (std::isfinite(logWi))
      {
        weights.add(std::exp(logWi));
        Collection<Distribution> atomComponents(dimension);
        for (UnsignedInteger j = 0; j < dimension; ++j)
        {
          const UnsignedInteger newJ = nonConditioningIndices_[j];
          const Scalar r = std::clamp(std::ceil(binNumber * SpecFunc::Clip01(copulaSample(i, newJ))), 1.0, (1.0 * binNumber));
          atomComponents[j] = Beta(r, binNumber - r + 1.0, 0.0, 1.0);
        } // j
        atoms.add(JointDistribution(atomComponents));
      } // isNormal
    } // i
    if (atoms.isEmpty()) return false;
    simplified = Mixture(atoms, weights);
    return true;
  }

  // BlockIndependentDistribution
  const BlockIndependentDistribution *p_block_independent_distribution = dynamic_cast<BlockIndependentDistribution *>(distribution_.getImplementation().get());
  if (p_block_independent_distribution)
  {
    dispatchConditioning(p_block_independent_distribution->getDistributionCollection(), simplified);
    return true;
  }

  // BlockIndependentCopula
  const BlockIndependentCopula *p_block_independent_copula = dynamic_cast<BlockIndependentCopula *>(distribution_.getImplementation().get());
  if (p_block_independent_copula)
  {
    dispatchConditioning(p_block_independent_copula->getCopulaCollection(), simplified);
    return true;
  }

  // Joint. Has we don't have an efficient PointConditionalCopula we restrict ourselves to the Bernstein copula
  JointDistribution *p_joint = dynamic_cast<JointDistribution *>(distribution_.getImplementation().get());
  if (p_joint)
  {
    const EmpiricalBernsteinCopula *p_bernstein = dynamic_cast<EmpiricalBernsteinCopula *>(distribution_.getCopula().getImplementation().get());
    if (p_bernstein)
    {
      const Collection<Distribution> marginals(p_joint->getDistributionCollection());
      Point coreConditioniningValues(conditioningIndices_.getSize());
      for (UnsignedInteger i = 0; i < conditioningIndices_.getSize(); ++ i)
      {
        const Scalar conditioningValueI = marginals[conditioningIndices_[i]].computeCDF(conditioningValues_[i]);
        // If the conditioning value is too close to 1 or too close to 0
        // the conditioning of the core will fail
        if ((conditioningValueI <= cdfEpsilon_) || (conditioningValueI >= 1.0 - cdfEpsilon_))
          return false;
        coreConditioniningValues[i] = conditioningValueI;
      }
      const PointConditionalDistribution conditionalCore(p_joint->getCore(), conditioningIndices_, coreConditioniningValues);
      simplified = JointDistribution(marginals.select(nonConditioningIndices_), conditionalCore);
      return true;
    } // p_bernstein
  } // p_joint

  return false;
}

Distribution PointConditionalDistribution::getSimplifiedVersion() const
{
  return useSimplifiedVersion_ ? simplifiedVersion_ : *this;
}

/* Compute the numerical range of the distribution given the parameters values */
void PointConditionalDistribution::computeRange()
{
  if (useSimplifiedVersion_)
    setRange(simplifiedVersion_.getRange());
  else
  {
    // We have three strategies:
    // Strategy one [None], fast but risky: the conditioning has no
    // influence on the marginal range.
    // Strategy two [Normal], more robust: the conditioning acts on the
    // marginal range the same way it does on a Normal with the same mean
    // and covariance, conditioned the same way. The adapted range is the
    // range of this conditioned distribution. It only uses the mean and
    // the covariance of the distribution to be conditioned so it is not
    // too costly for many distributions.
    // Strategy three [NormalCopula], robust but slow: the conditioning acts
    // on the marginal range the same way it acts on a distribution with the
    // same marginals and a normal copula having the same Spearman
    // correlation. In addition to the Spearman correlation one has to
    // extract all the 1D marginal distributions.
    const String adaptationMethod(ResourceMap::GetAsString("PointConditionalDistribution-RangeAdaptationMethod"));
    // The marginal range
    const Interval marginalRange(distribution_.getRange().getMarginal(nonConditioningIndices_));
    // First strategy
    if (adaptationMethod == "None")
      setRange(marginalRange);
    // Second and third strategies
    else
    {
      // Copy to get the correct flags
      Interval conditionedRange(marginalRange);
      if ((adaptationMethod == "Normal") || (adaptationMethod == "NormalLinear"))
      {
        const Point mean(distribution_.getMean());
        const CovarianceMatrix covariance(distribution_.getCovariance());
        const Normal normal(mean, covariance);
        CovarianceMatrix C;
        const Point mu = decompose(normal, conditioningIndices_, nonConditioningIndices_, conditioningValues_, C);
        const Normal conditionedNormal(mu, C);
        const Interval normalConditionedRange(conditionedNormal.getRange());
        conditionedRange.setLowerBound(normalConditionedRange.getLowerBound());
        conditionedRange.setUpperBound(normalConditionedRange.getUpperBound());
        setRange(conditionedRange);
      } // Strategy = Normal
      // Third strategy
      else
      {
        const UnsignedInteger dimension = distribution_.getDimension();
        const Point mean(dimension, 0.0);
        const CorrelationMatrix Rspearman(distribution_.getSpearmanCorrelation());
        const CovarianceMatrix covariance(NormalCopula::GetCorrelationFromSpearmanCorrelation(Rspearman));
        const Normal normal(mean, covariance);
        // Extract the marginal distributions
        Collection<Distribution> marginals(dimension);
        for (UnsignedInteger i = 0; i < dimension; ++i)
          marginals[i] = distribution_.getMarginal(i);
        // Compute the equivalent normal conditioning values
        const UnsignedInteger conditioningDimension = conditioningIndices_.getSize();
        Collection<Distribution> conditioningMarginals(conditioningDimension);
        for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
          conditioningMarginals[i] = marginals[conditioningIndices_[i]];
        const Point normalConditioningValues(MarginalTransformationEvaluation(conditioningMarginals, Collection<Distribution>(conditioningDimension, Normal()))(conditioningValues_));
        CovarianceMatrix C;
        const Point mu = decompose(normal, conditioningIndices_, nonConditioningIndices_, normalConditioningValues, C);
        const Normal conditionedNormal(mu, C);
        const Interval normalConditionedRange(conditionedNormal.getRange());
        // Adapt the range using marginal quantiles
        const Point x(normalConditionedRange.getLowerBound());
        const Point y(normalConditionedRange.getUpperBound());
        const UnsignedInteger conditionedDimension = nonConditioningIndices_.getSize();
        Collection<Distribution> conditionedMarginals(conditionedDimension);
        for (UnsignedInteger i = 0; i < conditionedDimension; ++i)
          conditionedMarginals[i] = marginals[nonConditioningIndices_[i]];
        const MarginalTransformationEvaluation T(Collection<Distribution>(conditionedDimension, Normal()), conditionedMarginals);
        conditionedRange.setLowerBound(T(x));
        conditionedRange.setUpperBound(T(y));
        setRange(conditionedRange);
      } // Strategy == NormalCopula
    } // Strategy != None
  } // !useSimplifiedVersion_
}

/* Get the support of a distribution that intersects a given interval */
Sample PointConditionalDistribution::getSupport(const Interval & interval) const
{
  if (interval.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given interval has a dimension that does not match the distribution dimension.";
  if (!isDiscrete()) throw NotDefinedException(HERE) << "Error: the support is defined only for discrete distributions.";
  Collection<Sample> marginalSupport(getDimension());
  Indices marginalSize(getDimension());
  for (UnsignedInteger j = 0; j < getDimension(); ++ j)
  {
    marginalSupport[j] = distribution_.getMarginal(nonConditioningIndices_[j]).getSupport(interval.getMarginal(j));
    marginalSize[j] = marginalSupport[j].getSize();
  }
  Tuples generator(marginalSize);
  const UnsignedInteger tuplesSize = generator.getSize();
  Sample support(0, getDimension());
  for (UnsignedInteger i = 0; i < tuplesSize; ++ i)
  {
    const Indices tuple(generator.generateNext());
    Point x(getDimension());
    for (UnsignedInteger j = 0; j < getDimension(); ++ j)
      x[j] = marginalSupport[j](tuple[j], 0);
    if (computePDF(x) > 0.0)
      support.add(x);
  }
  return support;
}

Point PointConditionalDistribution::getRealization() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getRealization();
  if (useGenericConditionalMethods_)
    return Point(1, distribution_.computeConditionalQuantile(RandomGenerator::Generate(), conditioningValues_));

  if (isDiscrete())
  {
    const UnsignedInteger index = DistFunc::rDiscrete(base_, alias_);
    return support_[index];
  }

  const UnsignedInteger dimension = getDimension();
  if (isContinuous() && dimension <= ResourceMap::GetAsUnsignedInteger("PointConditionalDistribution-SmallDimension") && useSampler_)
    return sampler_.getRealization();

  return DistributionImplementation::getRealization();
}


Sample PointConditionalDistribution::getSample(const UnsignedInteger size) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getSample(size);

  if (isDiscrete() && !useGenericConditionalMethods_)
  {
    const Indices indices(DistFunc::rDiscrete(base_, alias_, size));
    return support_.select(indices);
  }

  const UnsignedInteger dimension = getDimension();
  // The ratio of uniforms sampler is built from the density of this
  // distribution only when the sampler is usable, i.e. outside of the generic
  // conditional methods and with the sampling enabled. A default-constructed
  // RatioOfUniforms samples the uniform distribution on [0, 1], so
  // sampler_.isInitialized() cannot tell whether the sampler describes this
  // distribution: useSampler_ records it in update().
  if (isContinuous() && dimension <= ResourceMap::GetAsUnsignedInteger("PointConditionalDistribution-SmallDimension") && useSampler_)
    return sampler_.getSample(size);

  return DistributionImplementation::getSample(size);
}

Point PointConditionalDistribution::expandPoint(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dimension << ", got dimension=" << point.getDimension();
  Point fullPoint(distribution_.getDimension());
  for (UnsignedInteger i = 0; i < conditioningIndices_.getSize(); ++ i)
    fullPoint[conditioningIndices_[i]] = conditioningValues_[i];
  for (UnsignedInteger i = 0; i < dimension; ++ i)
    fullPoint[nonConditioningIndices_[i]] = point[i];
  return fullPoint;
}

/* Get the DDF of the distribution */
Point PointConditionalDistribution::computeDDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeDDF(point);
  else
    return DistributionImplementation::computeDDF(point);
}

/* Get the PDF of the distribution */
Scalar PointConditionalDistribution::computeLogPDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeLogPDF(point);
  if (useGenericConditionalMethods_)
    return std::log(distribution_.computeConditionalPDF(point[0], conditioningValues_));
  return distribution_.computeLogPDF(expandPoint(point)) - logNormalizationFactor_;
}

/* Get the PDF of the distribution */
Scalar PointConditionalDistribution::computePDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computePDF(point);
  if (useGenericConditionalMethods_)
    return distribution_.computeConditionalPDF(point[0], conditioningValues_);
  return std::exp(computeLogPDF(point));
}

/* Get the CDF of the distribution */
Scalar PointConditionalDistribution::computeCDF(const Point & point) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeCDF(point);
  if (useGenericConditionalMethods_)
    return distribution_.computeConditionalCDF(point[0], conditioningValues_);
  return computeProbability(Interval(getRange().getLowerBound(), point));
}

/* Get the probability of an interval */
Scalar PointConditionalDistribution::computeProbability(const Interval & interval) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeProbability(interval);
  if (useGenericConditionalMethods_)
  {
    if (interval.getDimension() != getDimension())
      throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << getDimension() << ", here dimension=" << interval.getDimension();
    const Interval intersection(interval.intersect(getRange()));
    if (intersection.isEmpty()) return 0.0;
    if (intersection == getRange()) return 1.0;
    // The CDF subtraction below excludes an atom at the lower endpoint,
    // so discrete conditionals sum the conditional PMF over the intersection instead
    if (!marginalConditionedDistribution_.isContinuous())
    {
      const Sample support(marginalConditionedDistribution_.getSupport(intersection));
      Scalar probability = 0.0;
      for (UnsignedInteger i = 0; i < support.getSize(); ++i) probability += distribution_.computeConditionalPDF(support[i][0], conditioningValues_);
      return SpecFunc::Clip01(probability);
    }
    const Scalar probability = distribution_.computeConditionalCDF(intersection.getUpperBound()[0], conditioningValues_) - distribution_.computeConditionalCDF(intersection.getLowerBound()[0], conditioningValues_);
    return SpecFunc::Clip01(probability);
  }

  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", got " << interval.getDimension();

  Scalar probability = 0.0;
  const Interval intersection(interval.intersect(getRange()));
  if (intersection.isEmpty())
    probability = 0.0;
  else if (intersection == getRange())
    probability = 1.0;
  else
  {
    if (isContinuous())
    {
      // Build the relevant parametric function to be integrated over the remaining parameters
      const ParametricFunction kernel(distribution_.getPDF(), conditioningIndices_, conditioningValues_);
      probability = integrationAlgorithm_.integrate(kernel, intersection)[0] / std::exp(logNormalizationFactor_);
    }
    else
      // computeProbabilityDiscrete sums the already-normalized computePDF
      // values, so no division by exp(logNormalizationFactor_) here
      // (unlike the continuous kernel above, which integrates the
      // unnormalized joint PDF)
      probability = computeProbabilityDiscrete(intersection);
  }
  return SpecFunc::Clip01(probability);
}

/* Compute the quantile of the distribution */
Scalar PointConditionalDistribution::computeScalarQuantile(const Scalar prob, const Bool tail) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeScalarQuantile(prob, tail);
  if (useGenericConditionalMethods_)
    return distribution_.computeConditionalQuantile(tail ? 1.0 - prob : prob, conditioningValues_);

  return DistributionImplementation::computeScalarQuantile(prob, tail);
}

Point PointConditionalDistribution::computeQuantile(const Scalar prob, const Bool tail) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeQuantile(prob, tail);
  if (useGenericConditionalMethods_)
    return Point(1, distribution_.computeConditionalQuantile(tail ? 1.0 - prob : prob, conditioningValues_));

  return DistributionImplementation::computeQuantile(prob, tail);
}

/* Check if the distribution is continuous */
Bool PointConditionalDistribution::isContinuous() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.isContinuous();

  return marginalConditionedDistribution_.isContinuous();
}

/* Check if the distribution is discrete */
Bool PointConditionalDistribution::isDiscrete() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.isDiscrete();

  return marginalConditionedDistribution_.isDiscrete();
}

/* Check if the distribution is integral */
Bool PointConditionalDistribution::isIntegral() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.isIntegral();

  return marginalConditionedDistribution_.isIntegral();
}

/* Tell if the distribution is elliptical */
Bool PointConditionalDistribution::isElliptical() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.isElliptical();

  return marginalConditionedDistribution_.isElliptical();
}

/* Tell if the distribution has elliptical copula */
Bool PointConditionalDistribution::hasEllipticalCopula() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.hasEllipticalCopula();

  return marginalConditionedDistribution_.hasEllipticalCopula();
}

/* Tell if the distribution has independent copula */
Bool PointConditionalDistribution::hasIndependentCopula() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.hasIndependentCopula();

  return marginalConditionedDistribution_.hasIndependentCopula();
}

/* Compute the mean of the distribution */
void PointConditionalDistribution::computeMean() const
{
  if (useSimplifiedVersion_)
  {
    mean_ = simplifiedVersion_.getMean();
    isAlreadyComputedMean_ = true;
  }
  else
    DistributionImplementation::computeMean();
}

/* Get the standard deviation of the distribution */
Point PointConditionalDistribution::getStandardDeviation() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getStandardDeviation();
  else
    return DistributionImplementation::getStandardDeviation();
}

/* Get the skewness of the distribution */
Point PointConditionalDistribution::getSkewness() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getSkewness();
  else
    return DistributionImplementation::getSkewness();
}

/* Get the kurtosis of the distribution */
Point PointConditionalDistribution::getKurtosis() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getKurtosis();
  else
    return DistributionImplementation::getKurtosis();
}

/* Compute the covariance of the distribution */
void PointConditionalDistribution::computeCovariance() const
{
  if (useSimplifiedVersion_)
  {
    covariance_ = simplifiedVersion_.getCovariance();
    isAlreadyComputedCovariance_ = true;
  }
  else
    DistributionImplementation::computeCovariance();
}


/* Get the i-th marginal distribution */
Distribution PointConditionalDistribution::getMarginal(const UnsignedInteger index) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getMarginal(index);

  const UnsignedInteger dimension = getDimension();
  if (index >= dimension) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  if (dimension == 1) return clone();

  return getMarginal(Indices({index}));
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution PointConditionalDistribution::getMarginal(const Indices & indices) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getMarginal(indices);

  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";

  Indices full(dimension);
  full.fill();
  if (indices == full) return clone();

  // general case: conditioning then filtered non-conditioning marginals
  Indices newMarginalIndices(conditioningIndices_);
  for (UnsignedInteger i = 0; i < indices.getSize(); ++ i)
    newMarginalIndices.add(nonConditioningIndices_[indices[i]]);
  Indices newConditioningIndices(conditioningIndices_.getSize());
  newConditioningIndices.fill();
  return PointConditionalDistribution(distribution_.getMarginal(newMarginalIndices), newConditioningIndices, conditioningValues_);
}

Point PointConditionalDistribution::getParameter() const
{
  // parameters of the conditioned then conditioning values
  Point parameter;
  if (ResourceMap::GetAsBool("PointConditionalDistribution-UseFullParameters"))
    parameter = distribution_.getParameter();
  parameter.add(conditioningValues_);
  return parameter;
}

void PointConditionalDistribution::setParameter(const Point & parameter)
{
  Point currentParameter(getParameter());
  if (currentParameter.getSize() != parameter.getSize())
    throw InvalidArgumentException(HERE) << "Parameter size should be " << currentParameter.getSize() << " got " << parameter.getSize();

  // set parameters of the conditioned
  Point conditionedParameter;
  if (parameter != currentParameter)
  {
    // Stage on a copy: failed validation must leave *this unchanged,
    // while the check below throws after partial mutation otherwise
    Distribution stagedDistribution(*distribution_.getImplementation());
    if (ResourceMap::GetAsBool("PointConditionalDistribution-UseFullParameters"))
    {
      conditionedParameter = Point(stagedDistribution.getParameter().getSize());
      std::copy(parameter.begin(), parameter.begin() + conditionedParameter.getSize(), conditionedParameter.begin());
      stagedDistribution.setParameter(conditionedParameter);
    }
    // then conditioning values
    Point stagedConditioningValues(conditioningValues_);
    std::copy(parameter.begin() + conditionedParameter.getSize(), parameter.end(), stagedConditioningValues.begin());
    // Re-validate as the constructor does: the conditioning values must stay
    // within the range of the (possibly new) conditioning marginals
    if (conditioningIndices_.getSize())
    {
      const Interval conditioningRange(stagedDistribution.getMarginal(conditioningIndices_).getRange());
      if (!conditioningRange.contains(stagedConditioningValues))
        throw InvalidArgumentException(HERE) << "Conditioning vector (" << stagedConditioningValues << ") not in conditioning range (" << conditioningRange << ")";
    }
    distribution_ = stagedDistribution;
    conditioningValues_ = stagedConditioningValues;
  }
  update();
}

Description PointConditionalDistribution::getParameterDescription() const
{
  Description description;
  if (ResourceMap::GetAsBool("PointConditionalDistribution-UseFullParameters"))
    description.add(distribution_.getParameterDescription());
  description.add(Description::BuildDefault(conditioningIndices_.getSize(), "p_cond_"));
  return description;
}

/* Get the PDF gradient of the distribution */
Point PointConditionalDistribution::computePDFGradient(const Point & point) const
{
  return DistributionImplementation::computePDFGradient(point);
}

/* Get the CDF gradient of the distribution */
Point PointConditionalDistribution::computeCDFGradient(const Point & point) const
{
  return DistributionImplementation::computeCDFGradient(point);
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar PointConditionalDistribution::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalPDF(xj, xcond);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point xCond(conditioningValues_);
  xCond.add(xcond);
  return reorderedDistribution_.computeConditionalPDF(xj, xCond);
}

Point PointConditionalDistribution::computeSequentialConditionalPDF(const Point & x) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalPDF(x);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point xCond(conditioningValues_);
  xCond.add(x);
  Point result(reorderedDistribution_.computeSequentialConditionalPDF(xCond));
  result.erase(result.begin(), result.begin() + conditioningIndices_.getSize());
  return result;
}

Point PointConditionalDistribution::computeSequentialConditionalPDF(const Point & x, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalPDF(x, ordering);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  const UnsignedInteger conditioningSize = conditioningIndices_.getSize();
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (x.getDimension() != dim) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dim << ", got dimension=" << x.getDimension();
  Point xCond(conditioningValues_);
  xCond.add(x);
  Indices fullOrdering(conditioningSize + dim);
  for (UnsignedInteger i = 0; i < conditioningSize; ++i)
    fullOrdering[i] = i;
  for (UnsignedInteger i = 0; i < dim; ++i)
    fullOrdering[conditioningSize + i] = conditioningSize + ordering[i];
  Point result(reorderedDistribution_.computeSequentialConditionalPDF(xCond, fullOrdering));
  result.erase(result.begin(), result.begin() + conditioningSize);
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar PointConditionalDistribution::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalCDF(xj, xcond);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point xCond(conditioningValues_);
  xCond.add(xcond);
  return reorderedDistribution_.computeConditionalCDF(xj, xCond);
}

Point PointConditionalDistribution::computeSequentialConditionalCDF(const Point & y) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalCDF(y);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point xCond(conditioningValues_);
  xCond.add(y);
  Point result(reorderedDistribution_.computeSequentialConditionalCDF(xCond));
  result.erase(result.begin(), result.begin() + conditioningIndices_.getSize());
  return result;
}

Point PointConditionalDistribution::computeSequentialConditionalCDF(const Point & y, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalCDF(y, ordering);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  const UnsignedInteger conditioningSize = conditioningIndices_.getSize();
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (y.getDimension() != dim) throw InvalidArgumentException(HERE) << "Error: expected a point of dimension=" << dim << ", got dimension=" << y.getDimension();
  Point xCond(conditioningValues_);
  xCond.add(y);
  Indices fullOrdering(conditioningSize + dim);
  for (UnsignedInteger i = 0; i < conditioningSize; ++i)
    fullOrdering[i] = i;
  for (UnsignedInteger i = 0; i < dim; ++i)
    fullOrdering[conditioningSize + i] = conditioningSize + ordering[i];
  Point result(reorderedDistribution_.computeSequentialConditionalCDF(xCond, fullOrdering));
  result.erase(result.begin(), result.begin() + conditioningSize);
  return result;
}

Scalar PointConditionalDistribution::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeConditionalQuantile(p, xcond);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point xCond(conditioningValues_);
  xCond.add(xcond);
  return reorderedDistribution_.computeConditionalQuantile(p, xCond);
}

Point PointConditionalDistribution::computeSequentialConditionalQuantile(const Point & q) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalQuantile(q);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  Point qCond(conditioningCDF_);
  qCond.add(q);
  Point result(reorderedDistribution_.computeSequentialConditionalQuantile(qCond));
  result.erase(result.begin(), result.begin() + conditioningIndices_.getSize());
  return result;
}

Point PointConditionalDistribution::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.computeSequentialConditionalQuantile(q, ordering);

  if (!conditioningCDF_.getSize())
    throw InvalidArgumentException(HERE) << "Transformation was not initialized";
  const UnsignedInteger conditioningSize = conditioningIndices_.getSize();
  const UnsignedInteger dim = ordering.getSize();
  if (!ordering.check(getDimension())) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  if (q.getDimension() != dim) throw InvalidArgumentException(HERE) << "Cannot compute sequential conditional quantile from an argument of dimension=" << q.getDimension() << ", expected " << dim;
  Point qCond(conditioningCDF_);
  qCond.add(q);
  Indices fullOrdering(conditioningSize + dim);
  for (UnsignedInteger i = 0; i < conditioningSize; ++i)
    fullOrdering[i] = i;
  for (UnsignedInteger i = 0; i < dim; ++i)
    fullOrdering[conditioningSize + i] = conditioningSize + ordering[i];
  Point result(reorderedDistribution_.computeSequentialConditionalQuantile(qCond, fullOrdering));
  result.erase(result.begin(), result.begin() + conditioningSize);
  return result;
}

/* Get the isoprobabilist transformation */
PointConditionalDistribution::IsoProbabilisticTransformation PointConditionalDistribution::getIsoProbabilisticTransformation() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getIsoProbabilisticTransformation();

  return DistributionImplementation::getIsoProbabilisticTransformation();
}

/* Get the inverse isoprobabilist transformation */
PointConditionalDistribution::InverseIsoProbabilisticTransformation PointConditionalDistribution::getInverseIsoProbabilisticTransformation() const
{
  if (useSimplifiedVersion_)
    return simplifiedVersion_.getInverseIsoProbabilisticTransformation();

  return DistributionImplementation::getInverseIsoProbabilisticTransformation();
}

Point PointConditionalDistribution::getConditioningValues() const
{
  return conditioningValues_;
}

Indices PointConditionalDistribution::getConditioningIndices() const
{
  return conditioningIndices_;
}

Distribution PointConditionalDistribution::getDistribution() const
{
  return distribution_;
}

/* Integration algorithm accessor */
void PointConditionalDistribution::setIntegrationAlgorithm(const IntegrationAlgorithm & integrationAlgorithm)
{
  integrationAlgorithm_ = integrationAlgorithm;
}

IntegrationAlgorithm PointConditionalDistribution::getIntegrationAlgorithm() const
{
  return integrationAlgorithm_;
}

void PointConditionalDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute("distribution_", distribution_);
  adv.saveAttribute("conditioningIndices_", conditioningIndices_);
  adv.saveAttribute("conditioningValues_", conditioningValues_);
  adv.saveAttribute("integrationAlgorithm_", integrationAlgorithm_);
}

/* Method load() reloads the object from the StorageManager */
void PointConditionalDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute("distribution_", distribution_);
  adv.loadAttribute("conditioningIndices_", conditioningIndices_);
  adv.loadAttribute("conditioningValues_", conditioningValues_);
  if (adv.hasAttribute("integrationAlgorithm_"))
    adv.loadAttribute("integrationAlgorithm_", integrationAlgorithm_);
  update();
}


END_NAMESPACE_OPENTURNS
