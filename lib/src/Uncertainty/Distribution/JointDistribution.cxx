//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for all ComposedDistributions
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

#include "openturns/JointDistribution.hxx"
#include "openturns/BlockIndependentDistribution.hxx"
#include "openturns/EllipticalDistribution.hxx"
#include "openturns/Mixture.hxx"
#include "openturns/MarginalTransformationEvaluation.hxx"
#include "openturns/MarginalTransformationGradient.hxx"
#include "openturns/MarginalTransformationHessian.hxx"
#include "openturns/NatafEllipticalDistributionEvaluation.hxx"
#include "openturns/NatafEllipticalDistributionGradient.hxx"
#include "openturns/NatafEllipticalDistributionHessian.hxx"
#include "openturns/InverseNatafEllipticalDistributionEvaluation.hxx"
#include "openturns/InverseNatafEllipticalDistributionGradient.hxx"
#include "openturns/InverseNatafEllipticalDistributionHessian.hxx"
#include "openturns/LinearFunction.hxx"
#include "openturns/Indices.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Uniform.hxx"
#include "openturns/Normal.hxx"
#include "openturns/IndependentCopula.hxx"
#include "openturns/NormalCopula.hxx"
#include "openturns/Student.hxx"
#include "openturns/StudentCopula.hxx"
#include "openturns/Log.hxx"
#include "openturns/TBBImplementation.hxx"
#include "openturns/ComposedFunction.hxx"
#include "openturns/Exception.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/OSS.hxx"
#include "openturns/Tuples.hxx"
#include "DistributionHelpers.hxx"

BEGIN_NAMESPACE_OPENTURNS

/* Build a parameter description consistent with the parameter vector: fall
 * back to default names when the marginal provides none (custom distributions
 * may throw NotYetImplementedException and the Python wrapper returns an empty
 * description), and fail fast on a short non-empty description instead of
 * reading out of bounds (as PointWithDescription::setDescription used to). */
static Description BuildConsistentMarginalParameterDescription(const Distribution & marginal)
{
  const UnsignedInteger dimension = marginal.getParameter().getDimension();
  Description description;
  try
  {
    description = marginal.getParameterDescription();
  }
  catch (const NotYetImplementedException &) { /* fall through to the default below */ }
  if (description.getSize() != dimension)
  {
    if (description.getSize() != 0) throw InvalidArgumentException(HERE) << "Error: the parameter description of dimension " << description.getSize() << " does not match the parameter dimension " << dimension;
    description = Description::BuildDefault(dimension, "p");
  }
  return description;
}

CLASSNAMEINIT(JointDistribution)

static const Factory<JointDistribution> Factory_JointDistribution;
static const Factory<JointDistribution> Factory_ComposedDistribution("ComposedDistribution");

/* Default constructor */
JointDistribution::JointDistribution()
  : DistributionImplementation()
  , distributionCollection_()
  , core_(IndependentCopula(1))
{
  setName("JointDistribution");
  setDimension(1);
  DistributionCollection coll(1);
  coll[0] = Uniform();
  // This call set also the range.
  setDistributionCollection( coll );
}

/* Default constructor */
JointDistribution::JointDistribution(const DistributionCollection & coll)
  : DistributionImplementation()
  , distributionCollection_()
  , core_(IndependentCopula(coll.getSize()))
{
  setName("JointDistribution");
  setDimension(coll.getSize());
  // We can NOT set distributionCollection_ in the member area of the constructor
  // because we must check before if the collection is valid (ie, if all the
  // distributions of the collection have the dimension 1). We do this by calling
  // the setDistributionCollection() method that do it for us.
  // This call set also the range.
  setDistributionCollection( coll );
}

/* Default constructor */
JointDistribution::JointDistribution(const DistributionCollection & coll,
                                     const Distribution & core)
  : DistributionImplementation()
  , distributionCollection_()
  , core_(core)
{
  setName("JointDistribution");
  setDimension(core.getDimension());
  // We can NOT set distributionCollection_ in the member area of the constructor
  // because we must check before if the collection is valid (ie, if all the
  // distributions of the collection have the dimension 1). We do this by calling
  // the setDistributionCollection() method that do it for us.
  // This call set also the range.
  setDistributionCollection(coll);
  setCore(core);
}

/* Comparison operator */
Bool JointDistribution::operator ==(const JointDistribution & other) const
{
  if (this == &other) return true;
  // The core...
  // Store the result of hasIndependentCopula() as it may be costly.
  const Bool hasIndependent = hasIndependentCopula();
  // One of the copulas is the independent one, not the other
  if (hasIndependent != other.hasIndependentCopula()) return false;
  // None of the copulas is the independent one, and the two copulas are different
  if (!hasIndependent && !(core_ == other.getCore())) return false;
  // Then the marginals
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    const Distribution left(distributionCollection_[i]);
    const Distribution right(other.distributionCollection_[i]);
    if (!(left == right)) return false;
  }
  return hasEqualBase(other) && true;
}

Bool JointDistribution::equals(const DistributionImplementation & other) const
{
  // First, test the dimension
  if (!(dimension_ == other.getDimension())) return false;
  // Second, check with cast
  const JointDistribution* p_other = dynamic_cast<const JointDistribution*>(&other);
  if (p_other != 0) return (*this == *p_other);
  // Third, check by properties
  // We could go there eg. when comparing a JointDistribution([Normal()]*2) with a Normal(2)
  // The copula...
  // Store the result of hasIndependentCopula() as it may be costly.
  const Bool hasIndependent = hasIndependentCopula();
  // One of the copulas is the independent one, not the other
  if (hasIndependent != other.hasIndependentCopula()) return false;
  // None of the copulas is the independent one, and the two copulas are different
  if (!hasIndependent && !(getCopula() == other.getCopula())) return false;
  // Then the marginals
  for (UnsignedInteger i = 0; i < dimension_; ++i)
  {
    const Distribution left(distributionCollection_[i]);
    const Distribution right(other.getMarginal(i));
    if (!(left == right)) return false;
  }
  return true;
}

/* String converter */
String JointDistribution::__repr__() const
{
  OSS oss;
  oss << "class=" << JointDistribution::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension();
  if (core_.isCopula())
    oss << " copula=" << core_;
  else
    oss << " core=" << core_;
  for (UnsignedInteger i = 0; i < getDimension(); ++i) oss << " marginal[" << i << "]=" << distributionCollection_[i];
  return oss;
}

String JointDistribution::__str__(const String & ) const
{
  OSS oss;
  oss << getClassName() << "(";
  String separator("");
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    oss << separator << distributionCollection_[i].__str__();
    separator = ", ";
  }
  if (getDimension() > 1) oss << ", " << core_.__str__();
  oss << ")";
  return oss;
}

String JointDistribution::_repr_html_() const
{
  OSS oss(false);
  oss << getClassName() << "\n";
  oss << "<ul>\n";
  oss << "  <li>name=" << getName() << "</li>\n";
  oss << "  <li>dimension: " << getDimension() << "</li>\n";
  oss << "  <li>description=" << description_ << "\n";
  if (getDimension() > 1)
  {
    if (core_.isCopula())
      oss << "  <li>copula: " << core_.__str__() << "</li>\n";
    else
      oss << "  <li>core: " << core_.__str__() << "</li>\n";
  }
  oss << "</ul>\n";
  oss << "\n";
  // Table of marginals
  oss << "<table>\n";
  // Header
  oss << "  <tr>\n";
  oss << "    <th>Index</th>\n";
  oss << "    <th>Variable</th>\n";
  oss << "    <th>Distribution</th>\n";
  oss << "  </tr>\n";
  // Content
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    oss << "  <tr>\n";
    oss << "    <td>" << i << "</td>\n";
    oss << "    <td>" << description_[i] << "</td>\n";
    oss << "    <td>" << distributionCollection_[i].__str__() << "</td>\n";
    oss << "  </tr>\n";
  }
  oss << "</table>\n";
  return oss;
}

String JointDistribution::__repr_markdown__() const
{
  OSS oss(false);
  oss << getClassName() << "\n";
  oss << "- name=" << getName() << "\n";
  oss << "- dimension=" << getDimension() << "\n";
  oss << "- description=" << description_ << "\n";
  if (getDimension() > 1)
  {
    if (core_.isCopula())
      oss << "- copula=" << core_.__str__() << "\n";
    else
      oss << "- core=" << core_.__str__() << "\n";
  }
  // Compute maximum distribution's column width
  String intermediateString;
  UnsignedInteger maximumColumnWidth = 0;
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    intermediateString = OSS() << " " << distributionCollection_[i].__str__() << " ";
    if (intermediateString.size() > maximumColumnWidth)
      maximumColumnWidth = intermediateString.size();
  }
  intermediateString = OSS() << " Distribution ";
  if (intermediateString.size() > maximumColumnWidth)
    maximumColumnWidth = intermediateString.size();
  // Format the table
  oss << "\n";
  oss << "| Index | Variable |"
      << OSS::PadString(" Distribution ", maximumColumnWidth) << "|" << "\n";
  oss << "|-------|----------|" << String(maximumColumnWidth, '-') << "|" << "\n";
  for (UnsignedInteger i = 0; i < distributionCollection_.getSize(); ++i)
  {
    oss << "| " << std::setw(5) << i << " |"
        << " " << std::setw(8) << description_[i] << " |";
    intermediateString = OSS() << " " << distributionCollection_[i].__str__() << " ";
    oss << OSS::PadString(intermediateString, maximumColumnWidth) << "|" << "\n";
  }
  return oss;
}


/* Distribution collection accessor */
void JointDistribution::setDistributionCollection(const DistributionCollection & coll)
{
  // Check if the collection is not empty
  const UnsignedInteger size = coll.getSize();
  if ((getDimension() != 0) && (size != getDimension())) throw InvalidArgumentException(HERE) << "The distribution collection must have a size equal to the core dimension";
  Description description(size);
  Point lowerBound(size);
  Point upperBound(size);
  Interval::BoolCollection finiteLowerBound(size);
  Interval::BoolCollection finiteUpperBound(size);
  if (size == 0) throw InvalidArgumentException(HERE) << "Collection of distributions is empty";
  // First, check that all the marginal distributions are of dimension 1
  Bool parallel = core_.getImplementation()->isParallel();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    if (coll[i].getDimension() != 1) throw InvalidArgumentException(HERE) << "The marginal distribution " << i << " is of dimension " << coll[i].getDimension() << ", which is different from 1.";
    parallel = parallel && coll[i].getImplementation()->isParallel();
    const Interval marginalRange(coll[i].getRange());
    lowerBound[i] = marginalRange.getLowerBound()[0];
    upperBound[i] = marginalRange.getUpperBound()[0];
    finiteLowerBound[i] = marginalRange.getFiniteLowerBound()[0];
    finiteUpperBound[i] = marginalRange.getFiniteUpperBound()[0];
    // The description of the JointDistribution is built first by using the marginal description
    // then by using the marginal name if the description is empty, which should never occur
    const String marginalDescription(coll[i].getDescription()[0]);
    if (marginalDescription.size() > 0) description[i] = marginalDescription;
    else
    {
      LOGWARN(OSS() << "Warning: using the name of the marginal " << i << " instead of its description for building the description of the JointDistribution, because the marginal description is empty.");
      const String marginalName(coll[i].getName());
      description[i] = marginalName;
    }
  }
  setParallel(parallel);
  // Everything is ok, store the collection
  distributionCollection_ = coll;
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  setDescription(DeduplicateDescription(description));
  setRange(Interval(lowerBound, upperBound, finiteLowerBound, finiteUpperBound));
}


/* Distribution collection accessor */
JointDistribution::DistributionCollection JointDistribution::getDistributionCollection() const
{
  return distributionCollection_;
}


/* Core accessor */
void JointDistribution::setCore(const Distribution & core)
{
  // We check if the core has a dimension compatible with the one of the object,
  // especially if the object has already been created and has a collection of distribution
  if (getDimension() != core.getDimension())
    throw InvalidArgumentException(HERE) << "Core has a dimension different from the JointDistribution's";

  const Interval unitCube(core.getDimension());
  const Interval coreRange(core.getRange());
  if ((!unitCube.contains(coreRange.getLowerBound())) || (!unitCube.contains(coreRange.getUpperBound()))) throw InvalidArgumentException(HERE) << "Error: the given core=" << core << " has a range=" << core.getRange() << " not included in the unit hypercube.";
  core_ = core;
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  // We ensure that the core has the same description than the JointDistribution
  core_.setDescription(getDescription());
}


/* Core accessor */
Distribution JointDistribution::getCore() const
{
  return core_;
}

/* Copula accessor */
void JointDistribution::setCopula(const Distribution & copula)
{
  // We check if the copula has a dimension compatible with the one of the object,
  // especially if the object has already been created and has a collection of distribution
  if (getDimension() != 0)
  {
    if (getDimension() != copula.getDimension())
      throw InvalidArgumentException(HERE) << "Copula has a dimension different from the JointDistribution's";
  }
  else
    setDimension(copula.getDimension());

  core_ = copula;
  isAlreadyComputedCovariance_ = false;
  // We ensure that the copula has the same description than the JointDistribution
  core_.setDescription(getDescription());
}


/* Copula accessor */
Distribution JointDistribution::getCopula() const
{
  if (core_.isCopula())
    return core_;
  return core_.getCopula();
}

/* Virtual constructor */
JointDistribution * JointDistribution::clone() const
{
  return new JointDistribution(*this);
}

/* Get one realization of the JointDistribution */
Point JointDistribution::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  // Complex case: use 1D CDF inversion
  if (!core_.isCopula() || !hasIndependentCopula())
  {
    Point realization(core_.getRealization());
    for (UnsignedInteger i = 0; i < dimension; ++i) realization[i] = distributionCollection_[i].computeScalarQuantile(realization[i]);
    return realization;
  } // General case
  if (dimension == 1) return distributionCollection_[0].getRealization();
  // Special case for independent copula
  Point result(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i) result[i] = distributionCollection_[i].getRealization()[0];
  return result;
}

/* Get a sample of the distribution */
Sample JointDistribution::getSample(const UnsignedInteger size) const
{
  const UnsignedInteger dimension = getDimension();
  if (!core_.isCopula() || !hasIndependentCopula())
  {
    // For dependent components, we can use some parallelism on top
    // of possible parallelism of the getSample() method of the core
    const Sample coreSample(core_.getSample(size));
    Sample result(size, dimension);
    const UnsignedInteger collectionSize = distributionCollection_.getSize();
    TBBImplementation::ParallelForIf(isParallel_, 0, size, [&](const TBBImplementation::BlockedRange<UnsignedInteger> & r)
    {
      for (UnsignedInteger i = r.begin(); i != r.end(); ++i)
        for (UnsignedInteger j = 0; j < collectionSize; ++j)
          result(i, j) = distributionCollection_[j].computeScalarQuantile(coreSample(i, j));
    }, 1024);
    result.setName(getName());
    result.setDescription(getDescription());
    return result;
  } // General case
  // For 1D or independent components, we can only rely on possible parallel
  // implementation of getSample() methods of the marginal distributions
  if (dimension == 1) return distributionCollection_[0].getSample(size);
  // Special case for independent copula
  Point data(size * dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Point marginalSample(distributionCollection_[i].getSample(size).getImplementation()->getData());
    UnsignedInteger shift = i;
    for (UnsignedInteger j = 0; j < size; ++j)
    {
      data[shift] = marginalSample[j];
      shift += dimension;
    }
  }
  Sample result(size, dimension);
  result.getImplementation()->setData(data);
  result.setName(getName());
  result.setDescription(getDescription());
  return result;
}

/* Get the DDF of the JointDistribution */
Point JointDistribution::computeDDF(const Point & point) const
{
  /* PDF = PDF_core(CDF_dist1(p1), ..., CDF_distn(pn))xPDF_dist1(p1)x...xPDF_distn(pn) */
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point uPoint(dimension);
  Point pdfMarginal(dimension);
  Point ddfMarginal(dimension);
  Point component(1);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    component[0] = point[i];
    uPoint[i] = distributionCollection_[i].computeCDF(component);
    pdfMarginal[i] = distributionCollection_[i].computePDF(component);
    ddfMarginal[i] = distributionCollection_[i].computeDDF(component)[0];
  }
  // Initialization with the values of an independent copula
  Scalar pdfCore = 1.0;
  Point ddfCore(dimension, 0.0);
  // If the distribution does not have an independent copula
  if (!core_.isCopula() || !hasIndependentCopula())
  {
    pdfCore = core_.computePDF(uPoint);
    ddfCore = core_.computeDDF(uPoint);
  } // General case
  // Compute the ddf
  // Use prefix/suffix products to avoid division by zero when pdfMarginal[i] == 0
  Point prefix(dimension + 1);
  Point suffix(dimension + 1);
  prefix[0] = 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++i)
    prefix[i + 1] = prefix[i] * pdfMarginal[i];
  suffix[dimension] = 1.0;
  for (UnsignedInteger i = dimension; i > 0; --i)
    suffix[i - 1] = suffix[i] * pdfMarginal[i - 1];
  Point ddf(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar productWithout_i = prefix[i] * suffix[i + 1];
    ddf[i] = productWithout_i * (ddfCore[i] * pdfMarginal[i] * pdfMarginal[i] + pdfCore * ddfMarginal[i]);
  }
  return ddf;
}

/* Whether a continuous marginal excludes the lower core endpoint F(x) of
   a closed interval [x, ...].  The generalized inverse maps x to the left
   end of its level set {y: F(y) >= F(x)}, so the endpoint is excluded when
   F(x) is attained strictly below x, i.e. when the CDF is flat immediately
   left of x because of a support gap. */
static Bool IsContinuousLowerImageExcluded(const Distribution & marginal,
                                           const Scalar x,
                                           const Scalar cdfValue)
{
  const Interval range(marginal.getRange());
  if (!(cdfValue > 0.0))
    return (!range.getFiniteLowerBound()[0]) || (range.getLowerBound()[0] < x);
  if (!(cdfValue < 1.0))
    return range.getFiniteUpperBound()[0] && (range.getUpperBound()[0] < x);
  // Probe the immediate predecessor of x: a support gap left of x keeps the
  // CDF constant at its level, whereas a positive density distinguishes a
  // flat CDF from the rounding plateau of a strictly increasing CDF.
  const Scalar probe = std::nextafter(x, -std::numeric_limits<Scalar>::infinity());
  if (!(probe < x)) return false;
  return (marginal.computeCDF(probe) == cdfValue) && !(marginal.computePDF(probe) > 0.0);
}

/* Whether a continuous marginal excludes the upper core endpoint F(x) of a
   closed interval [..., x].  The endpoint is excluded only when F(x) has
   fallen to an empty level set below the support, or has reached one above
   the support because of rounding. */
static Bool IsContinuousUpperImageExcluded(const Distribution & marginal,
                                           const Scalar x,
                                           const Scalar cdfValue)
{
  const Interval range(marginal.getRange());
  if (!(cdfValue > 0.0))
    return range.getFiniteLowerBound()[0] && (range.getLowerBound()[0] > x);
  if (!(cdfValue < 1.0))
    return range.getFiniteUpperBound()[0] && (range.getUpperBound()[0] > x);
  return false;
}

/* Numerical tolerance for comparing a quantile with the bound it should
   reproduce.  Discrete distributions identify a support value with any point
   closer than their support epsilon, whereas a mixed distribution must keep
   its scale: a tiny atom is not identified with a point 1e-14 away. */
static Scalar EndpointComparisonTolerance(const Distribution & marginal,
                                          const Scalar bound,
                                          const Scalar quantile)
{
  const Scalar relative = 8.0 * std::numeric_limits<Scalar>::epsilon()
                          * std::max(std::abs(bound), std::abs(quantile));
  if (!marginal.isDiscrete()) return relative;
  return std::max(relative, DistributionHelpers::GetSupportEpsilon(marginal));
}

/* Whether the lower core endpoint maps to a value at or above the lower
   bound.  A discrete marginal maps its first support value to the core value
   zero, so that face is closed, while an interior atom keeps its lower image
   open: the core value F(x-) maps to the previous support point. */
static Bool IsLowerCoreEndpointIncluded(const Distribution & marginal,
                                        const Scalar bound,
                                        const Scalar coreValue)
{
  const Scalar quantile = marginal.computeScalarQuantile(coreValue);
  return quantile + EndpointComparisonTolerance(marginal, bound, quantile) >= bound;
}

/* Whether the upper core endpoint maps to a value at or below the upper
   bound. */
static Bool IsUpperCoreEndpointIncluded(const Distribution & marginal,
                                        const Scalar bound,
                                        const Scalar coreValue)
{
  const Scalar quantile = marginal.computeScalarQuantile(coreValue);
  return quantile <= bound + EndpointComparisonTolerance(marginal, bound, quantile);
}

/* Whether a scalar core box (lower, upper) is empty, honouring its open
   faces. */
static Bool IsScalarBoxEmpty(const Scalar lower,
                             const Scalar upper,
                             const Bool lowerOpen,
                             const Bool upperOpen)
{
  if (lower > upper) return true;
  return (lower == upper) && (lowerOpen || upperOpen);
}

/* Probability content of a scalar core box, honouring its open faces.  A
   discrete marginal sums the masses of the included atoms, which avoids the
   cancellation of two rounded CDF values for a tiny atom. */
static Scalar ComputeScalarBoxProbability(const Distribution & marginal,
                                          const Scalar lower,
                                          const Scalar upper,
                                          const Bool lowerOpen,
                                          const Bool upperOpen)
{
  if (IsScalarBoxEmpty(lower, upper, lowerOpen, upperOpen)) return 0.0;
  if (marginal.isDiscrete())
  {
    const Interval box(Point(1, lower), Point(1, upper));
    const Sample support(marginal.getSupport(box));
    Scalar probability = 0.0;
    for (UnsignedInteger k = 0; k < support.getSize(); ++k)
    {
      const Scalar value = support(k, 0);
      if (lowerOpen && !(value > lower)) continue;
      if (upperOpen && !(value < upper)) continue;
      probability += marginal.computePDF(support[k]);
    }
    return SpecFunc::Clip01(probability);
  }
  if (marginal.isContinuous())
    return SpecFunc::Clip01(marginal.computeProbability(Interval(Point(1, lower), Point(1, upper))));
  const Scalar cdfUpper = upperOpen
                          ? DistributionHelpers::ComputeCDFLeftLimit(marginal, upper)
                          : marginal.computeCDF(upper);
  const Scalar cdfLower = lowerOpen
                          ? marginal.computeCDF(lower)
                          : DistributionHelpers::ComputeCDFLeftLimit(marginal, lower);
  return SpecFunc::Clip01(cdfUpper - cdfLower);
}

/* Logarithm of the probability content of a scalar core box.  For a discrete
   marginal the atom masses are summed in the log domain, so a tiny mass such
   as Bernoulli(1e-20) keeps a finite logarithm. */
static Scalar ComputeScalarBoxLogProbability(const Distribution & marginal,
                                             const Scalar lower,
                                             const Scalar upper,
                                             const Bool lowerOpen,
                                             const Bool upperOpen)
{
  if (IsScalarBoxEmpty(lower, upper, lowerOpen, upperOpen)) return SpecFunc::LowestScalar;
  if (marginal.isDiscrete())
  {
    const Interval box(Point(1, lower), Point(1, upper));
    const Sample support(marginal.getSupport(box));
    Point logMasses(0);
    for (UnsignedInteger k = 0; k < support.getSize(); ++k)
    {
      const Scalar value = support(k, 0);
      if (lowerOpen && !(value > lower)) continue;
      if (upperOpen && !(value < upper)) continue;
      const Scalar logMass = marginal.computeLogPDF(support[k]);
      if (logMass != SpecFunc::LowestScalar) logMasses.add(logMass);
    }
    return SpecFunc::LogSumExp(logMasses);
  }
  const Scalar probability = ComputeScalarBoxProbability(marginal, lower, upper, lowerOpen, upperOpen);
  return (probability > 0.0) ? std::log(probability) : SpecFunc::LowestScalar;
}

/* Map a discrete point to the core box of the atoms it represents.  The
   lower image is F(x-) and the upper image F(x); each face is closed exactly
   when the marginal quantile at the core value maps back to x, which keeps
   the core value zero for the first support point and the interior face open
   for the atom at one. */
static void ComputeDiscretePointCoreBox(const JointDistribution::DistributionCollection & marginals,
                                        const Point & point,
                                        Point & lowerCore,
                                        Point & upperCore,
                                        Interval::BoolCollection & lowerOpen,
                                        Interval::BoolCollection & upperOpen)
{
  const UnsignedInteger dimension = point.getDimension();
  lowerCore = Point(dimension);
  upperCore = Point(dimension);
  lowerOpen = Interval::BoolCollection(dimension, false);
  upperOpen = Interval::BoolCollection(dimension, false);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    lowerCore[i] = DistributionHelpers::ComputeCDFLeftLimit(marginals[i], point[i]);
    upperCore[i] = marginals[i].computeCDF(point[i]);
    lowerOpen[i] = !IsLowerCoreEndpointIncluded(marginals[i], point[i], lowerCore[i]);
    upperOpen[i] = !IsUpperCoreEndpointIncluded(marginals[i], point[i], upperCore[i]);
  }
}

/* Probability that the core falls in the product of intervals with lower
   bound i open at lowerCore[i] when lowerOpen[i] is set and upper bound i
   open at upperCore[i] when upperOpen[i] is set.  A continuous core carries
   no mass on the box boundary, so the inclusion of the faces only matters
   for a discrete or mixed core.  The inclusion-exclusion identity over the
   corners of the box is the standard expression for a rectangular probability
   in terms of a joint CDF; the copula representation it is applied to follows:
     R. B. Nelsen, "An Introduction to Copulas", 2nd edition, Springer Series
     in Statistics, Springer, New York, 2006, DOI: 10.1007/0-387-28678-0. */
static Scalar ComputeCoreBoxProbability(const Distribution & core,
                                        const Point & lowerCore,
                                        const Point & upperCore,
                                        const Interval::BoolCollection & finiteLower,
                                        const Interval::BoolCollection & lowerOpen,
                                        const Interval::BoolCollection & upperOpen)
{
  const UnsignedInteger dimension = core.getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (IsScalarBoxEmpty(lowerCore[i], upperCore[i], lowerOpen[i], upperOpen[i]))
      return 0.0;
  // A mixture is evaluated component by component: a mixed component cannot
  // be represented by a single shifted corner without dropping the continuous
  // mass close to the bound.
  const Mixture * coreMixture = dynamic_cast<const Mixture *>(core.getImplementation().get());
  if (coreMixture)
  {
    const Mixture::DistributionCollection components(coreMixture->getDistributionCollection());
    const Point weights(coreMixture->getWeights());
    Scalar probability = 0.0;
    for (UnsignedInteger k = 0; k < components.getSize(); ++k)
    {
      if (!(weights[k] > 0.0)) continue;
      probability += weights[k] * ComputeCoreBoxProbability(components[k], lowerCore, upperCore, finiteLower, lowerOpen, upperOpen);
    }
    return SpecFunc::Clip01(probability);
  }
  // Independent blocks are factored before any expansion: an assembly of
  // thousands of independent blocks would otherwise reach the dimension cap
  // or enumerate an exponential support.
  const BlockIndependentDistribution * blockDistribution = dynamic_cast<const BlockIndependentDistribution *>(core.getImplementation().get());
  if (blockDistribution)
  {
    const BlockIndependentDistribution::DistributionCollection blocks(blockDistribution->getDistributionCollection());
    Scalar probability = 1.0;
    UnsignedInteger shift = 0;
    for (UnsignedInteger blockIndex = 0; blockIndex < blocks.getSize(); ++blockIndex)
    {
      const UnsignedInteger blockDimension = blocks[blockIndex].getDimension();
      Point blockLower(blockDimension);
      Point blockUpper(blockDimension);
      Interval::BoolCollection blockFiniteLower(blockDimension, false);
      Interval::BoolCollection blockLowerOpen(blockDimension, false);
      Interval::BoolCollection blockUpperOpen(blockDimension, false);
      for (UnsignedInteger j = 0; j < blockDimension; ++j)
      {
        blockLower[j] = lowerCore[shift + j];
        blockUpper[j] = upperCore[shift + j];
        blockFiniteLower[j] = finiteLower[shift + j];
        blockLowerOpen[j] = lowerOpen[shift + j];
        blockUpperOpen[j] = upperOpen[shift + j];
      }
      const Scalar blockProbability = ComputeCoreBoxProbability(blocks[blockIndex], blockLower, blockUpper, blockFiniteLower, blockLowerOpen, blockUpperOpen);
      if (!(blockProbability > 0.0)) return 0.0;
      probability *= blockProbability;
      shift += blockDimension;
    }
    return SpecFunc::Clip01(probability);
  }
  // An independent core factors into one-dimensional masses, each with its
  // own open or closed face rule.
  if (core.hasIndependentCopula())
  {
    Scalar probability = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      const Distribution marginal(core.getMarginal(i));
      const Scalar marginalProbability = ComputeScalarBoxProbability(marginal, lowerCore[i], upperCore[i], lowerOpen[i], upperOpen[i]);
      if (!(marginalProbability > 0.0)) return 0.0;
      probability *= marginalProbability;
    }
    return SpecFunc::Clip01(probability);
  }
  if (core.isContinuous())
    return core.computeProbability(Interval(lowerCore, upperCore));
  if (core.isDiscrete())
  {
    const Interval coreBox(lowerCore, upperCore);
    const Sample support(core.getSupport(coreBox));
    Scalar probability = 0.0;
    for (UnsignedInteger k = 0; k < support.getSize(); ++k)
    {
      const Point candidate(support[k]);
      Bool inside = true;
      for (UnsignedInteger j = 0; j < dimension; ++j)
      {
        if (lowerOpen[j] && !(candidate[j] > lowerCore[j]))
        {
          inside = false;
          break;
        }
        if (upperOpen[j] && !(candidate[j] < upperCore[j]))
        {
          inside = false;
          break;
        }
      }
      if (inside) probability += core.computePDF(candidate);
    }
    return SpecFunc::Clip01(probability);
  }
  // A closed box is a plain interval of the core: delegate it before any
  // corner expansion, keeping the open-face calculation for boundary atoms.
  Bool allFacesClosed = true;
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (lowerOpen[i] || upperOpen[i])
    {
      allFacesClosed = false;
      break;
    }
  if (allFacesClosed)
    return core.computeProbability(Interval(lowerCore, upperCore));
  if (dimension >= static_cast<UnsignedInteger>(std::numeric_limits<UnsignedInteger>::digits))
    throw InternalException(HERE) << "Error: dimension too large for inclusion-exclusion probability computation";
  Point lowerCorner(dimension);
  Point upperCorner(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Distribution coreMarginal(core.getMarginal(i));
    lowerCorner[i] = (finiteLower[i] && lowerOpen[i])
                     ? lowerCore[i]
                     : DistributionHelpers::GetLeftLimitPoint(coreMarginal, lowerCore[i]);
    upperCorner[i] = upperOpen[i]
                     ? DistributionHelpers::GetLeftLimitPoint(coreMarginal, upperCore[i])
                     : upperCore[i];
  }
  const UnsignedInteger numberOfCorners = static_cast<UnsignedInteger>(1) << dimension;
  Point probabilities(numberOfCorners);
  for (UnsignedInteger index = 0; index < numberOfCorners; ++index)
  {
    Bool evenLower = true;
    Point corner(upperCorner);
    for (UnsignedInteger j = 0; j < dimension; ++j)
    {
      const UnsignedInteger mask = static_cast<UnsignedInteger>(1) << j;
      if (index & mask)
      {
        corner[j] = lowerCorner[j];
        evenLower = !evenLower;
      }
    }
    const Scalar cdf = core.computeCDF(corner);
    probabilities[index] = (evenLower ? cdf : -cdf);
  }
  return SpecFunc::Clip01(SpecFunc::AccurateSum(probabilities));
}

/* Logarithm of the probability that the core falls in the same box.  The
   independent blocks are summed in the log domain before any product, so a
   high-dimensional assembly keeps a finite log-PMF. */
static Scalar ComputeCoreBoxLogProbability(const Distribution & core,
                                           const Point & lowerCore,
                                           const Point & upperCore,
                                           const Interval::BoolCollection & finiteLower,
                                           const Interval::BoolCollection & lowerOpen,
                                           const Interval::BoolCollection & upperOpen)
{
  const UnsignedInteger dimension = core.getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i)
    if (IsScalarBoxEmpty(lowerCore[i], upperCore[i], lowerOpen[i], upperOpen[i]))
      return SpecFunc::LowestScalar;
  const Mixture * coreMixture = dynamic_cast<const Mixture *>(core.getImplementation().get());
  if (coreMixture)
  {
    const Mixture::DistributionCollection components(coreMixture->getDistributionCollection());
    const Point weights(coreMixture->getWeights());
    Point logProbabilities(0);
    for (UnsignedInteger k = 0; k < components.getSize(); ++k)
    {
      if (!(weights[k] > 0.0)) continue;
      const Scalar componentLogProbability = ComputeCoreBoxLogProbability(components[k], lowerCore, upperCore, finiteLower, lowerOpen, upperOpen);
      if (componentLogProbability != SpecFunc::LowestScalar)
        logProbabilities.add(std::log(weights[k]) + componentLogProbability);
    }
    return SpecFunc::LogSumExp(logProbabilities);
  }
  const BlockIndependentDistribution * blockDistribution = dynamic_cast<const BlockIndependentDistribution *>(core.getImplementation().get());
  if (blockDistribution)
  {
    const BlockIndependentDistribution::DistributionCollection blocks(blockDistribution->getDistributionCollection());
    Scalar sumLogProbability = 0.0;
    UnsignedInteger shift = 0;
    for (UnsignedInteger blockIndex = 0; blockIndex < blocks.getSize(); ++blockIndex)
    {
      const UnsignedInteger blockDimension = blocks[blockIndex].getDimension();
      Point blockLower(blockDimension);
      Point blockUpper(blockDimension);
      Interval::BoolCollection blockFiniteLower(blockDimension, false);
      Interval::BoolCollection blockLowerOpen(blockDimension, false);
      Interval::BoolCollection blockUpperOpen(blockDimension, false);
      for (UnsignedInteger j = 0; j < blockDimension; ++j)
      {
        blockLower[j] = lowerCore[shift + j];
        blockUpper[j] = upperCore[shift + j];
        blockFiniteLower[j] = finiteLower[shift + j];
        blockLowerOpen[j] = lowerOpen[shift + j];
        blockUpperOpen[j] = upperOpen[shift + j];
      }
      const Scalar blockLogProbability = ComputeCoreBoxLogProbability(blocks[blockIndex], blockLower, blockUpper, blockFiniteLower, blockLowerOpen, blockUpperOpen);
      if (blockLogProbability == SpecFunc::LowestScalar) return SpecFunc::LowestScalar;
      sumLogProbability += blockLogProbability;
      shift += blockDimension;
    }
    return sumLogProbability;
  }
  if (core.hasIndependentCopula())
  {
    Scalar sumLogProbability = 0.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      const Distribution marginal(core.getMarginal(i));
      const Scalar marginalLogProbability = ComputeScalarBoxLogProbability(marginal, lowerCore[i], upperCore[i], lowerOpen[i], upperOpen[i]);
      if (marginalLogProbability == SpecFunc::LowestScalar) return SpecFunc::LowestScalar;
      sumLogProbability += marginalLogProbability;
    }
    return sumLogProbability;
  }
  if (core.isContinuous())
  {
    const Scalar probability = core.computeProbability(Interval(lowerCore, upperCore));
    return (probability > 0.0) ? std::log(probability) : SpecFunc::LowestScalar;
  }
  if (core.isDiscrete())
  {
    const Interval coreBox(lowerCore, upperCore);
    const Sample support(core.getSupport(coreBox));
    Point logMasses(0);
    for (UnsignedInteger k = 0; k < support.getSize(); ++k)
    {
      const Point candidate(support[k]);
      Bool inside = true;
      for (UnsignedInteger j = 0; j < dimension; ++j)
      {
        if (lowerOpen[j] && !(candidate[j] > lowerCore[j]))
        {
          inside = false;
          break;
        }
        if (upperOpen[j] && !(candidate[j] < upperCore[j]))
        {
          inside = false;
          break;
        }
      }
      if (!inside) continue;
      const Scalar logMass = core.computeLogPDF(candidate);
      if (logMass != SpecFunc::LowestScalar) logMasses.add(logMass);
    }
    return SpecFunc::LogSumExp(logMasses);
  }
  const Scalar probability = ComputeCoreBoxProbability(core, lowerCore, upperCore, finiteLower, lowerOpen, upperOpen);
  return (probability > 0.0) ? std::log(probability) : SpecFunc::LowestScalar;
}

/* Get the PDF of the JointDistribution */
Scalar JointDistribution::computePDF(const Point & point) const
{
  /* PDF = PDF_core(CDF_dist1(p1), ..., CDF_distn(pn))xPDF_dist1(p1)x...xPDF_distn(pn) */
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  if (!core_.isCopula() || !hasIndependentCopula())
  {
    // A discrete distribution has an atom at each support point: its PMF is the
    // measure by the core of the box delimited by the marginal left limits, not
    // the core density at the CDF values (a continuous core density vanishes on
    // the boundary of the unit cube, where atoms at the upper support lie).
    if (isDiscrete())
    {
      Point uLower;
      Point uUpper;
      Interval::BoolCollection lowerOpen;
      Interval::BoolCollection upperOpen;
      ComputeDiscretePointCoreBox(distributionCollection_, point, uLower, uUpper, lowerOpen, upperOpen);
      const Interval::BoolCollection finiteLowerBound(dimension, true);
      return ComputeCoreBoxProbability(core_, uLower, uUpper, finiteLowerBound, lowerOpen, upperOpen);
    }
    // General case
    Point uPoint(dimension);
    Point component(1);
    Scalar productPDF = 1.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      component[0] = point[i];
      uPoint[i] = distributionCollection_[i].computeCDF(component);
      productPDF *= distributionCollection_[i].computePDF(component);
    }
    return core_.computePDF(uPoint) * productPDF;
  } // General case
  // Special case for dimension 1, to boost performances
  if (dimension == 1) return distributionCollection_[0].computePDF(point);
  Scalar productPDF = 1.0;
  // Special case for the independent case, to boost performances
  for (UnsignedInteger i = 0; i < dimension; ++i) productPDF *= distributionCollection_[i].computePDF(point[i]);
  return productPDF;
}

Sample JointDistribution::computeCDFMarginalGrid2D(const Sample & x, const Sample & y) const
{
  const UnsignedInteger nX = x.getSize();
  const UnsignedInteger nY = y.getSize();
  Sample uSample(nX * nY, 2);
  const Point cdfX(distributionCollection_[0].computeCDF(x).asPoint());
  const Point cdfY(distributionCollection_[1].computeCDF(y).asPoint());
  UnsignedInteger index = 0;
  for (UnsignedInteger j = 0; j < nY; ++ j)
  {
    const Scalar uY = cdfY[j];
    for (UnsignedInteger i = 0; i < nX; ++ i)
    {
      const Scalar uX = cdfX[i];
      uSample(index, 0) = uX;
      uSample(index, 1) = uY;
      ++ index;
    } // i
  } // j
  return uSample;
}

Sample JointDistribution::computePDFGrid2D(const Sample & x, const Sample & y) const
{
  const UnsignedInteger nX = x.getSize();
  const UnsignedInteger nY = y.getSize();
  const Point pdfX(distributionCollection_[0].computePDF(x).asPoint());
  const Point pdfY(distributionCollection_[1].computePDF(y).asPoint());
  const Sample uSample(computeCDFMarginalGrid2D(x, y));
  const Point corePDF(core_.computePDF(uSample).asPoint());
  UnsignedInteger index = 0;
  Sample jointPDF(nX * nY, 1);
  for (UnsignedInteger j = 0; j < nY; ++ j)
  {
    const Scalar pY = pdfY[j];
    for (UnsignedInteger i = 0; i < nX; ++ i)
    {
      const Scalar pX = pdfX[i];
      jointPDF(index, 0) = corePDF[index] * pX * pY;
      ++ index;
    } // i
  } // j
  return jointPDF;
}

Sample JointDistribution::computeLogPDFGrid2D(const Sample & x, const Sample & y) const
{
  const UnsignedInteger nX = x.getSize();
  const UnsignedInteger nY = y.getSize();
  const Point logPdfX(distributionCollection_[0].computeLogPDF(x).asPoint());
  const Point logPdfY(distributionCollection_[1].computeLogPDF(y).asPoint());
  const Sample uSample(computeCDFMarginalGrid2D(x, y));
  const Point coreLogPDF(core_.computeLogPDF(uSample).asPoint());
  UnsignedInteger index = 0;
  Sample jointLogPDF(nX * nY, 1);
  for (UnsignedInteger j = 0; j < nY; ++ j)
  {
    const Scalar logPY = logPdfY[j];
    for (UnsignedInteger i = 0; i < nX; ++ i)
    {
      const Scalar logPX = logPdfX[i];
      jointLogPDF(index, 0) = coreLogPDF[index] + logPX + logPY;
      ++ index;
    } // i
  } // j
  return jointLogPDF;
}

Sample JointDistribution::computeCDFGrid2D(const Sample & x, const Sample & y) const
{
  if (!hasIndependentCopula())
  {
    // general case
    const Sample uSample(computeCDFMarginalGrid2D(x, y));
    const Sample jointCDF(core_.computeCDF(uSample));
    return jointCDF;
  }

  // independent case
  const UnsignedInteger nX = x.getSize();
  const UnsignedInteger nY = y.getSize();
  const Point cdfX(distributionCollection_[0].computeCDF(x).asPoint());
  const Point cdfY(distributionCollection_[1].computeCDF(y).asPoint());
  Sample jointCDF(nX * nY, 1);
  UnsignedInteger index = 0;
  for (UnsignedInteger j = 0; j < nY; ++ j)
  {
    const Scalar pY = cdfY[j];
    for (UnsignedInteger i = 0; i < nX; ++ i)
    {
      const Scalar pX = cdfX[i];
      jointCDF(index, 0) = pX * pY;
      ++ index;
    } // i
  } // j
  return jointCDF;
}

/* Get the logarithm of the PDF of the JointDistribution */
Scalar JointDistribution::computeLogPDF(const Point & point) const
{
  /* PDF = PDF_core(CDF_dist1(p1), ..., CDF_distn(pn))xPDF_dist1(p1)x...xPDF_distn(pn) */
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (!core_.isCopula() || !hasIndependentCopula())
  {
    // See computePDF: a discrete distribution uses the core measure of the box
    // delimited by the marginal left limits.
    if (isDiscrete())
    {
      Point uLower;
      Point uUpper;
      Interval::BoolCollection lowerOpen;
      Interval::BoolCollection upperOpen;
      ComputeDiscretePointCoreBox(distributionCollection_, point, uLower, uUpper, lowerOpen, upperOpen);
      const Interval::BoolCollection finiteLowerBound(dimension, true);
      return ComputeCoreBoxLogProbability(core_, uLower, uUpper, finiteLowerBound, lowerOpen, upperOpen);
    }
    // General case
    Point uPoint(dimension);
    Point component(1);
    Scalar sumLogPDF = 0.0;
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      component[0] = point[i];
      uPoint[i] = distributionCollection_[i].computeCDF(component);
      sumLogPDF += distributionCollection_[i].computeLogPDF(component);
    }
    return core_.computeLogPDF(uPoint) + sumLogPDF;
  } // General case
  // Special case for dimension 1, to boost performances
  if ((dimension == 1) && (core_.isCopula())) return distributionCollection_[0].computeLogPDF(point);
  Scalar sumLogPDF = 0.0;
  // Special case for the independent case, to boost performances
  for (UnsignedInteger i = 0; i < dimension; ++i) sumLogPDF += distributionCollection_[i].computeLogPDF(point[i]);
  return sumLogPDF;
}

/* Get the CDF of the JointDistribution */
Scalar JointDistribution::computeCDF(const Point & point) const
{
  /* CDF = CDF_core(CDF_dist1(p1), ..., CDF_distn(pn)) */
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (!core_.isCopula() || !hasIndependentCopula())
  {
    // General case
    Point uPoint(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i) uPoint[i] = distributionCollection_[i].computeCDF(point[i]);
    return core_.computeCDF(uPoint);
  } // General case
  if (dimension == 1) return distributionCollection_[0].computeCDF(point);
  // Special case for the independent case, to boost performances
  Scalar productCDF = 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++i) productCDF *= distributionCollection_[i].computeCDF(point[i]);
  return productCDF;
}

Scalar JointDistribution::computeSurvivalFunction(const Point & point) const
{
  /* Survival = \hat{F}(x_1, \dots, x_d)
   *          = \hat{C}(\hat{F}_1(x_1), \dots, \hat{F}_d(x_d))
   *          = \bar{C}(1-\hat{F}_1(x_1), \dots, 1-\hat{F}_d(x_d))
   *          = \bar{C}(F_1(x_1), \dots, F_d(x_d))
   *
   * With \bar{C} the survival function of the core, not to be mistaken with the survival core \hat{C}
   */
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  if (!core_.isCopula() || !hasIndependentCopula())
  {
    // General case
    Point uPoint(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i) uPoint[i] = distributionCollection_[i].computeCDF(point[i]);
    return core_.computeSurvivalFunction(uPoint);
  }
  if  ((dimension == 1) && (core_.isCopula())) return distributionCollection_[0].computeSurvivalFunction(point);
  // Special case for the independent case, to boost performances
  Scalar productSurvival = 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++i) productSurvival *= distributionCollection_[i].computeSurvivalFunction(point[i]);
  return productSurvival;
}

/* Compute the probability content of an interval.  The closed box is mapped
   to the core through the marginal CDFs (probability integral transform) and
   its probability is evaluated by inclusion-exclusion in ComputeCoreBoxProbability,
   following the copula representation:
     R. B. Nelsen, "An Introduction to Copulas", 2nd edition, Springer Series
     in Statistics, Springer, New York, 2006, DOI: 10.1007/0-387-28678-0. */
Scalar JointDistribution::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", here dimension=" << interval.getDimension();

  // If the interval is empty
  if (interval.isEmpty()) return 0.0;
  const Point lower(interval.getLowerBound());
  const Point upper(interval.getUpperBound());
  const Interval::BoolCollection finiteLower(interval.getFiniteLowerBound());
  const Interval::BoolCollection finiteUpper(interval.getFiniteUpperBound());
  /* Map the closed box to the core through the marginal CDFs.  A
     discontinuous marginal maps it to the interval (F(a-), F(b)].  A
     continuous marginal maps it to [F(a), F(b)] unless its CDF is flat just
     left of a (support gap), in which case the lower image is open at F(a). */
  Point lowerCore(dimension);
  Point upperCore(dimension);
  Interval::BoolCollection lowerOpen(dimension, false);
  Interval::BoolCollection upperOpen(dimension, false);
  const Bool coreIsContinuous = core_.isContinuous();
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    if (finiteLower[i])
    {
      if (distributionCollection_[i].isContinuous())
      {
        lowerCore[i] = distributionCollection_[i].computeCDF(lower[i]);
        lowerOpen[i] = (!coreIsContinuous) && IsContinuousLowerImageExcluded(distributionCollection_[i], lower[i], lowerCore[i]);
      }
      else
      {
        lowerCore[i] = DistributionHelpers::ComputeCDFLeftLimit(distributionCollection_[i], lower[i]);
        lowerOpen[i] = (!coreIsContinuous) && !IsLowerCoreEndpointIncluded(distributionCollection_[i], lower[i], lowerCore[i]);
      }
    }
    else
    {
      lowerCore[i] = 0.0;
      lowerOpen[i] = false;
    }
    if (finiteUpper[i])
    {
      upperCore[i] = distributionCollection_[i].computeCDF(upper[i]);
      if (!coreIsContinuous)
        upperOpen[i] = distributionCollection_[i].isContinuous()
                       ? IsContinuousUpperImageExcluded(distributionCollection_[i], upper[i], upperCore[i])
                       : !IsUpperCoreEndpointIncluded(distributionCollection_[i], upper[i], upperCore[i]);
    }
    else upperCore[i] = 1.0;
  }
  return ComputeCoreBoxProbability(core_, lowerCore, upperCore, finiteLower, lowerOpen, upperOpen);
}

/* Get the PDF gradient of the distribution */
Point JointDistribution::computePDFGradient(const Point & point) const
{
  if (!core_.isCopula() || !hasIndependentCopula())
    return DistributionImplementation::computePDFGradient(point);

  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point gradient;
  // The marginal parameters are supposed to be independent from one marginal distribution
  // to the others
  Point marginalPDF(dimension);
  Scalar pdf = 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    marginalPDF[i] = distributionCollection_[i].computePDF(point[i]);
    if (marginalPDF[i] == 0.0)
      return Point(getParameter().getDimension());
    pdf *= marginalPDF[i];
  }
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    const Point marginalGradient(distributionCollection_[i].computePDFGradient(Point(1, point[i])));
    gradient.add(marginalGradient / marginalPDF[i]);
  }
  return gradient * pdf;
}

/* Get the CDF gradient of the distribution */
Point JointDistribution::computeCDFGradient(const Point & point) const
{
  if (!core_.isCopula() || !hasIndependentCopula())
    return DistributionImplementation::computeCDFGradient(point);

  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Point gradient;
  // The marginal parameters are supposed to be independent from one marginal distribution
  // to the others
  Point marginalCDF(dimension);
  Scalar cdf = 1.0;
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    marginalCDF[i] = distributionCollection_[i].computeCDF(point[i]);
    cdf *= marginalCDF[i];
  }
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    Point marginalGradient(distributionCollection_[i].getParameter().getDimension());
    if (marginalCDF[i] > 0.0)
    {
      marginalGradient = distributionCollection_[i].computeCDFGradient(Point(1, point[i]));
      marginalGradient *= cdf / marginalCDF[i];
    }
    gradient.add(marginalGradient);
  }
  return gradient;
}

/* Get the quantile of the JointDistribution */
Point JointDistribution::computeQuantile(const Scalar prob,
    const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a quantile for a probability level outside of [0, 1]";
  const UnsignedInteger dimension = getDimension();
  if  ((dimension == 1) && (core_.isCopula())) return distributionCollection_[0].computeQuantile(prob, tail);
  // General case
  Point quantile(core_.computeQuantile(prob, tail));
  for (UnsignedInteger i = 0; i < dimension; ++i) quantile[i] = distributionCollection_[i].computeQuantile(quantile[i])[0];
  return quantile;
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar JointDistribution::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if (core_.isCopula() && ((conditioningDimension == 0) || hasIndependentCopula())) return distributionCollection_[conditioningDimension].computePDF(xj);
  // General case
  Point u(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i) u[i] = distributionCollection_[i].computeCDF(xcond[i]);
  const Scalar pdfX = distributionCollection_[conditioningDimension].computePDF(xj);
  if (pdfX == 0.0)
    return 0.0;
  const Scalar corePDF = core_.computeConditionalPDF(distributionCollection_[conditioningDimension].computeCDF(xj), u);
  return pdfX * corePDF;
}

Point JointDistribution::computeSequentialConditionalPDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional PDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  Point result(dimension_);
  if (core_.isCopula() && hasIndependentCopula())
  {
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      result[i] = distributionCollection_[i].computePDF(x[i]);
  }
  else
  {
    Point u(dimension_);
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      u[i] = distributionCollection_[i].computeCDF(x[i]);
    const Point corePDF(core_.computeSequentialConditionalPDF(u));
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      result[i] = distributionCollection_[i].computePDF(x[i]) * corePDF[i];
  }
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar JointDistribution::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if (core_.isCopula() && ((conditioningDimension == 0) || hasIndependentCopula())) return distributionCollection_[conditioningDimension].computeCDF(xj);
  // General case$
  Point u(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i) u[i] = distributionCollection_[i].computeCDF(xcond[i]);
  return core_.computeConditionalCDF(distributionCollection_[conditioningDimension].computeCDF(xj), u);
}

Point JointDistribution::computeSequentialConditionalCDF(const Point & x) const
{
  if (x.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional CDF with an argument of dimension=" << x.getDimension() << " different from distribution dimension=" << dimension_;
  Point u(dimension_);
  for (UnsignedInteger i = 0; i < dimension_; ++i)
    u[i] = distributionCollection_[i].computeCDF(x[i]);
  if (core_.isCopula() && hasIndependentCopula()) return u;
  const Point result(core_.computeSequentialConditionalCDF(u));
  return result;
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
/* Fk|1,...,k-1(x_k|x_1,...,x_{k-1})=Ck|1,...,k-1(F_k(x_k)|u_1=F_1(x_1),...,u_{k-1}=F_{k-1}(x_{k-1}))
   Fk|1,...,k-1(Qk|1,...,k-1(q)|x_1,...,x_{k-1})=Ck|1,...,k-1(u_k=F_k(x_k)|u_1=F_1(x_1),...,u_{k-1}=F_{k-1}(x_{k-1}))
*/
Scalar JointDistribution::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if (core_.isCopula() && ((conditioningDimension == 0) || hasIndependentCopula())) return distributionCollection_[conditioningDimension].computeScalarQuantile(p);
  // General case
  Point u(conditioningDimension);
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (!((xcond[i] >= range_.getLowerBound()[i]) && (xcond[i] <= range_.getUpperBound()[i]))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning point outside of the conditioning distribution range";
    u[i] = distributionCollection_[i].computeCDF(xcond[i]);
  }
  return distributionCollection_[conditioningDimension].computeScalarQuantile(core_.computeConditionalQuantile(p, u));
}

Point JointDistribution::computeSequentialConditionalQuantile(const Point & q) const
{
  if (q.getDimension() != dimension_) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional quantile with an argument of dimension=" << q.getDimension() << " different from distribution dimension=" << dimension_;
  Point result(dimension_);
  if (core_.isCopula() && hasIndependentCopula())
  {
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      result[i] = distributionCollection_[i].computeScalarQuantile(q[i]);
  }
  else
  {
    const Point coreQuantile(core_.computeSequentialConditionalQuantile(q));
    for (UnsignedInteger i = 0; i < dimension_; ++i)
      result[i] = distributionCollection_[i].computeScalarQuantile(coreQuantile[i]);
  }
  return result;
}

Point JointDistribution::computeSequentialConditionalQuantile(const Point & q, const Indices & ordering) const
{
  if (!ordering.check(dimension_)) throw InvalidArgumentException(HERE) << "The ordering must contain distinct values in [0, dim-1]";
  const UnsignedInteger dim = ordering.getSize();
  if (q.getDimension() != dim) throw InvalidArgumentException(HERE) << "Error: cannot compute sequential conditional quantile with an argument of dimension=" << q.getDimension() << " different from ordering size=" << dim;
  Point result(dim);
  if (hasIndependentCopula())
  {
    for (UnsignedInteger i = 0; i < dim; ++i)
      result[i] = distributionCollection_[ordering[i]].computeScalarQuantile(q[i]);
  }
  else
  {
    const Point coreQuantile(core_.computeSequentialConditionalQuantile(q, ordering));
    for (UnsignedInteger i = 0; i < dim; ++i)
      result[i] = distributionCollection_[ordering[i]].computeScalarQuantile(coreQuantile[i]);
  }
  return result;
}

/* Compute the numerical range of the distribution given the parameters values */
void JointDistribution::computeRange()
{
  const UnsignedInteger dimension = getDimension();
  Point lowerBound(dimension);
  Point upperBound(dimension);
  Interval::BoolCollection finiteLowerBound(dimension);
  Interval::BoolCollection finiteUpperBound(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Interval atomRange(distributionCollection_[i].getRange());
    lowerBound[i] = atomRange.getLowerBound()[0];
    upperBound[i] = atomRange.getUpperBound()[0];
    finiteLowerBound[i] = atomRange.getFiniteLowerBound()[0];
    finiteUpperBound[i] = atomRange.getFiniteUpperBound()[0];
  }
  setRange(Interval(lowerBound, upperBound, finiteLowerBound, finiteUpperBound));
}


/* Get the support of a distribution that intersect a given interval */
Sample JointDistribution::getSupport(const Interval & interval) const
{
  if (interval.getDimension() != getDimension()) throw InvalidArgumentException(HERE) << "Error: the given interval has a dimension that does not match the distribution dimension.";
  if (!isDiscrete()) throw NotDefinedException(HERE) << "Error: the support is defined only for discrete distributions.";
  Collection<Sample> marginalSupport(getDimension());
  Indices marginalSize(getDimension());
  for (UnsignedInteger j = 0; j < getDimension(); ++ j)
  {
    marginalSupport[j] = distributionCollection_[j].getSupport(interval.getMarginal(j));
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


/* Compute the mean of the distribution. It is cheap if the marginal means are cheap */
void JointDistribution::computeMean() const
{
  const UnsignedInteger dimension = getDimension();
  mean_ = Point(dimension);
  // Shortcut in the copula case
  if (core_.isCopula())
  {
    for (UnsignedInteger i = 0; i < dimension; ++i) mean_[i] = distributionCollection_[i].getMean()[0];
    isAlreadyComputedMean_ = true;
  }
  // Otherwise we have to take the margins of the core into account
  else
    DistributionImplementation::computeMean();
}

/* Compute the entropy of the distribution */
Scalar JointDistribution::computeEntropy() const
{
  Scalar entropy = core_.computeEntropy();
  for (UnsignedInteger i = 0; i < getDimension(); ++i)
    entropy += distributionCollection_[i].computeEntropy();
  return entropy;
}

/* Get the standard deviation of the distribution */
Point JointDistribution::getStandardDeviation() const
{
  // Shortcut in the copula case
  if (core_.isCopula())
  {
    const UnsignedInteger dimension = getDimension();
    Point standardDeviation(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i) standardDeviation[i] = distributionCollection_[i].getStandardDeviation()[0];
    return standardDeviation;
  }
  // Otherwise we have to take the margins of the core into account
  else
    return DistributionImplementation::getStandardDeviation();
}

/* Compute the covariance of the distribution */
void JointDistribution::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  // We need this to initialize the covariance matrix in two cases:
  // + this is the first call to this routine (which could be checked by testing the dimension of the distribution and the dimension of the matrix
  // + the core has changed from a non-independent one to the independent copula
  covariance_ = CovarianceMatrix(dimension);
  // If the dimension is 1, either the core is a copula and the covariance is simply the covariance of distributionCollection_[0]
  if (dimension_ == 1)
  {
    // Copula case
    if (core_.isCopula())
    {
      covariance_(0, 0) = distributionCollection_[0].getCovariance()(0, 0);
      isAlreadyComputedCovariance_ = true;
    }
    else
      // Here we must use the generic implementation to avoid recursive calls
      // and to take into account core margins
      DistributionImplementation::computeCovariance();
    return;
  }
  // First the diagonal terms, which are the marginal covariances
  for (UnsignedInteger component = 0; component < dimension; ++component) covariance_(component, component) = getMarginal(component).getCovariance()(0, 0);
  // Off-diagonal terms if the core is not the independent copula
  if (!hasIndependentCopula())
  {
    // Special case: elliptical distribution. The covariance is the shape matrix of the associated core, scaled by the marginal standard deviations
    if (isElliptical())
    {
      const CovarianceMatrix shape(core_.getShapeMatrix());
      for (UnsignedInteger rowIndex = 0; rowIndex < dimension; ++rowIndex)
        for (UnsignedInteger columnIndex = rowIndex + 1; columnIndex < dimension; ++columnIndex)
          covariance_(rowIndex, columnIndex) = shape(rowIndex, columnIndex) * std::sqrt(covariance_(rowIndex, rowIndex) * covariance_(columnIndex, columnIndex));
      return;
    }
    // The covariance is computed by numerical integration over the range
    // of the distribution, see DistributionImplementation::computeCovariance()
    DistributionImplementation::computeCovariance();
    return;
  } // if !hasIndependentCopula
  isAlreadyComputedCovariance_ = true;
} // computeCovariance

/* Get the skewness of the distribution */
Point JointDistribution::getSkewness() const
{
  // Shortcut in the copula case
  if (core_.isCopula())
  {
    const UnsignedInteger dimension = getDimension();
    Point skewness(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i) skewness[i] = distributionCollection_[i].getSkewness()[0];
    return skewness;
  }
  // Otherwise we have to take the margins of the core into account
  else
    return DistributionImplementation::getSkewness();
}

/* Get the kurtosis of the distribution */
Point JointDistribution::getKurtosis() const
{
  // Shortcut in the copula case
  if (core_.isCopula())
  {
    const UnsignedInteger dimension = getDimension();
    Point kurtosis(dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i) kurtosis[i] = distributionCollection_[i].getKurtosis()[0];
    return kurtosis;
  }
  // Otherwise we have to take the margins of the core into account
  else
    return DistributionImplementation::getKurtosis();
}

/* Get the i-th marginal distribution */
Distribution JointDistribution::getMarginal(const UnsignedInteger i) const
{
  if (i >= getDimension()) throw InvalidArgumentException(HERE) << "The index of a marginal distribution must be in the range [0, dim-1]";
  if (core_.isCopula())
  {
    Distribution marginal(distributionCollection_[i]);
    marginal.setDescription({getDescription()[i]});
    return marginal;
  }
  JointDistribution marginal({distributionCollection_[i]}, core_.getMarginal(i));
  marginal.setDescription({getDescription()[i]});
  return marginal;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution JointDistribution::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "Error: the indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  const UnsignedInteger size = indices.getSize();
  if (size == 1)
    return getMarginal(indices[0]);
  JointDistribution marginal(distributionCollection_.select(indices), core_.getMarginal(indices));
  marginal.setDescription(getDescription().select(indices));
  return marginal;
}

/* Get the isoprobabilistic transformation */
JointDistribution::IsoProbabilisticTransformation JointDistribution::getIsoProbabilisticTransformation() const
{
  const UnsignedInteger dimension = getDimension();
  // The marginal transformations only involve the parameters of the
  // marginals. They are built directly from the marginal accessors as
  // getParametersCollection()[0] does not always match getParameter(),
  // e.g. for 1-d FiniteDiscrete the probabilities are stored outside [0].
  const Description jointDescription(getDescription());
  Point marginalParameters(0);
  Description marginalDescription(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Point marginalParameter(distributionCollection_[i].getParameter());
    const Description marginalParameterDescription(BuildConsistentMarginalParameterDescription(distributionCollection_[i]));
    for (UnsignedInteger j = 0; j < marginalParameter.getDimension(); ++j)
    {
      marginalParameters.add(marginalParameter[j]);
      // Suffix as in getParametersCollection so AnalyticalResult sensitivities
      // match the marginalName_marginalParameter convention
      marginalDescription.add(OSS() << jointDescription[i] << "_" << marginalParameterDescription[j] << "_marginal_" << i);
    }
  }
  // Special case for the independent copula case: marginal transformations only to go to the spherical distribution
  if (core_.isCopula() && hasIndependentCopula())
  {
    // Get the evaluation implementations
    MarginalTransformationEvaluation evaluation(distributionCollection_, MarginalTransformationEvaluation::FROM, Normal());
    IsoProbabilisticTransformation marginalTransformation(evaluation.clone(), new MarginalTransformationGradient(evaluation), new MarginalTransformationHessian(evaluation));
    marginalTransformation.setParameter(marginalParameters);
    marginalTransformation.setParameterDescription(marginalDescription);
    return marginalTransformation;
  }
  // Special case for the elliptical distribution case: linear transformation
  if (isElliptical())
  {
    const TriangularMatrix inverseCholesky(getInverseCholesky());
    const Point mean(getMean());
    // The Nataf transformation only involves (mu, sigma), stored as the
    // mean vector followed by the marginal scales. In the elliptical case
    // the marginals are Normal or Student distributions, accessed through
    // the EllipticalDistribution interface.
    Point natafParameters(2 * dimension);
    Description natafDescription(2 * dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      natafParameters[i] = mean[i];
      const EllipticalDistribution* p_marginal = dynamic_cast<const EllipticalDistribution*>(distributionCollection_[i].getImplementation().get());
      natafParameters[dimension + i] = (p_marginal ? p_marginal->getSigma()[0] : (inverseCholesky(i, i) != 0.0 ? 1.0 / inverseCholesky(i, i) : 0.0));
      // The marginals are 1-d Normal or Student distributions: locate the
      // raw location/scale descriptions and suffix them as in
      // getParametersCollection so AnalyticalResult sensitivities match the
      // marginalName_marginalParameter convention
      const Description marginalParameterDescription(distributionCollection_[i].getParameterDescription());
      String muDescription("mu_0");
      String sigmaDescription("sigma_0");
      for (UnsignedInteger j = 0; j < marginalParameterDescription.getSize(); ++j)
      {
        if (marginalParameterDescription[j] == "mu_0") muDescription = marginalParameterDescription[j];
        if (marginalParameterDescription[j] == "sigma_0") sigmaDescription = marginalParameterDescription[j];
      }
      natafDescription[i] = (OSS() << jointDescription[i] << "_" << muDescription << "_marginal_" << i);
      natafDescription[dimension + i] = (OSS() << jointDescription[i] << "_" << sigmaDescription << "_marginal_" << i);
    }
    // Record the scales at construction, see EllipticalDistribution.
    IsoProbabilisticTransformation transform;
    transform.setEvaluation(new NatafEllipticalDistributionEvaluation(mean, inverseCholesky, natafParameters));
    transform.setGradient(new NatafEllipticalDistributionGradient(inverseCholesky, natafParameters));
    transform.setHessian(new NatafEllipticalDistributionHessian(dimension));
    transform.setParameter(natafParameters);
    transform.setParameterDescription(natafDescription);
    return transform;
  }
  // Special case for the elliptical copula case: generalized Nataf transformation (marginal transformations plus linear transformation)
  if (core_.isCopula() && hasEllipticalCopula())
  {
    // Standard distribution
    const Distribution standardDistribution(getStandardDistribution());
    // Get the evaluation implementations
    const Distribution standardMarginal(standardDistribution.getMarginal(0));
    MarginalTransformationEvaluation evaluation(distributionCollection_, MarginalTransformationEvaluation::FROM, standardMarginal);
    IsoProbabilisticTransformation marginalTransformation(evaluation.clone(), MarginalTransformationGradient(evaluation).clone(), MarginalTransformationHessian(evaluation).clone());
    marginalTransformation.setParameter(marginalParameters);
    marginalTransformation.setParameterDescription(marginalDescription);
    // Suppress the correlation between the components.
    const TriangularMatrix inverseCholesky(core_.getShapeMatrix().computeCholesky().inverse().getImplementation());
    LinearFunction linear(Point(dimension, 0.0), Point(dimension, 0.0), inverseCholesky);
    return ComposedFunction(linear, marginalTransformation);
  }
  // General case: go to uniform marginal distributions using marginal transformations, then use the isoprobabilistic transformation of the core
  // Get the IsoProbabilisticTransformation from the core
  const IsoProbabilisticTransformation coreIsoprobabilisticTransformation(core_.getIsoProbabilisticTransformation());
  // Get the right function implementations
  const MarginalTransformationEvaluation evaluation(distributionCollection_);
  IsoProbabilisticTransformation marginalTransformation(evaluation.clone(), new MarginalTransformationGradient(evaluation), new MarginalTransformationHessian(evaluation));
  marginalTransformation.setParameter(marginalParameters);
  marginalTransformation.setParameterDescription(marginalDescription);
  return ComposedFunction(coreIsoprobabilisticTransformation, marginalTransformation);
}

/* Get the inverse isoprobabilist transformation */
JointDistribution::InverseIsoProbabilisticTransformation JointDistribution::getInverseIsoProbabilisticTransformation() const
{
  const UnsignedInteger dimension = getDimension();
  // The marginal transformations only involve the parameters of the
  // marginals. They are built directly from the marginal accessors as
  // getParametersCollection()[0] does not always match getParameter(),
  // e.g. for 1-d FiniteDiscrete the probabilities are stored outside [0].
  const Description jointDescription(getDescription());
  Point inverseMarginalParameters(0);
  Description inverseMarginalDescription(0);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Point marginalParameter(distributionCollection_[i].getParameter());
    const Description marginalParameterDescription(BuildConsistentMarginalParameterDescription(distributionCollection_[i]));
    for (UnsignedInteger j = 0; j < marginalParameter.getDimension(); ++j)
    {
      inverseMarginalParameters.add(marginalParameter[j]);
      // Suffix as in getParametersCollection so AnalyticalResult sensitivities
      // match the marginalName_marginalParameter convention
      inverseMarginalDescription.add(OSS() << jointDescription[i] << "_" << marginalParameterDescription[j] << "_marginal_" << i);
    }
  }
  // Special case for the independent copula case: marginal transformations only to go back from the spherical distribution
  if (core_.isCopula() && hasIndependentCopula())
  {
    // Get the evaluation implementations
    MarginalTransformationEvaluation evaluation(distributionCollection_, MarginalTransformationEvaluation::TO, Normal());
    IsoProbabilisticTransformation marginalTransformation(evaluation.clone(), new MarginalTransformationGradient(evaluation), new MarginalTransformationHessian(evaluation));
    marginalTransformation.setParameter(inverseMarginalParameters);
    marginalTransformation.setParameterDescription(inverseMarginalDescription);
    return marginalTransformation;
  }
  // Special case for the elliptical distribution case: linear transformation
  if (isElliptical())
  {
    const TriangularMatrix cholesky(getCholesky());
    const Point mean(getMean());
    // The Nataf transformation only involves (mu, sigma), stored as the
    // mean vector followed by the marginal scales. In the elliptical case
    // the marginals are Normal or Student distributions, accessed through
    // the EllipticalDistribution interface.
    Point natafParameters(2 * dimension);
    Description natafDescription(2 * dimension);
    for (UnsignedInteger i = 0; i < dimension; ++i)
    {
      natafParameters[i] = mean[i];
      const EllipticalDistribution* p_marginal = dynamic_cast<const EllipticalDistribution*>(distributionCollection_[i].getImplementation().get());
      natafParameters[dimension + i] = (p_marginal ? p_marginal->getSigma()[0] : cholesky(i, i));
      // The marginals are 1-d Normal or Student distributions: locate the
      // raw location/scale descriptions and suffix them as in
      // getParametersCollection so AnalyticalResult sensitivities match the
      // marginalName_marginalParameter convention
      const Description marginalParameterDescription(distributionCollection_[i].getParameterDescription());
      String muDescription("mu_0");
      String sigmaDescription("sigma_0");
      for (UnsignedInteger j = 0; j < marginalParameterDescription.getSize(); ++j)
      {
        if (marginalParameterDescription[j] == "mu_0") muDescription = marginalParameterDescription[j];
        if (marginalParameterDescription[j] == "sigma_0") sigmaDescription = marginalParameterDescription[j];
      }
      natafDescription[i] = (OSS() << jointDescription[i] << "_" << muDescription << "_marginal_" << i);
      natafDescription[dimension + i] = (OSS() << jointDescription[i] << "_" << sigmaDescription << "_marginal_" << i);
    }
    // Record the scales at construction, see EllipticalDistribution.
    InverseIsoProbabilisticTransformation inverseTransform;
    inverseTransform.setEvaluation(new InverseNatafEllipticalDistributionEvaluation(mean, cholesky, natafParameters));
    inverseTransform.setGradient(new InverseNatafEllipticalDistributionGradient(cholesky, natafParameters));
    inverseTransform.setHessian(new InverseNatafEllipticalDistributionHessian(dimension));
    inverseTransform.setParameter(natafParameters);
    inverseTransform.setParameterDescription(natafDescription);
    return inverseTransform;
  }
  // Special case for the elliptical copula case: generalized Nataf transformation (marginal transformations plus linear transformation)
  if (core_.isCopula() && hasEllipticalCopula())
  {
    // Standard distribution
    const Distribution standardDistribution(getStandardDistribution());
    // Get the evaluation implementations
    const Distribution standardMarginal(standardDistribution.getMarginal(0));
    MarginalTransformationEvaluation evaluation(distributionCollection_, MarginalTransformationEvaluation::TO, standardMarginal);
    InverseIsoProbabilisticTransformation marginalTransformation(evaluation.clone(), new MarginalTransformationGradient(evaluation), new MarginalTransformationHessian(evaluation));
    marginalTransformation.setParameter(inverseMarginalParameters);
    marginalTransformation.setParameterDescription(inverseMarginalDescription);
    // Suppress the correlation between the components.
    const TriangularMatrix cholesky(core_.getShapeMatrix().computeCholesky());
    LinearFunction linear(Point(dimension, 0.0), Point(dimension, 0.0), cholesky);
    return ComposedFunction(marginalTransformation, linear);
  }
  // General case: go to the core using its inverse isoprobabilistic transformation, then add the correct marginal distributions using marginal transformations
  // Get the InverseIsoProbabilisticTransformation from the copula
  const InverseIsoProbabilisticTransformation coreInverseIsoprobabilisticTransformation(core_.getInverseIsoProbabilisticTransformation());
  // Build the marginal transformation
  const MarginalTransformationEvaluation evaluation(distributionCollection_, MarginalTransformationEvaluation::TO);
  InverseIsoProbabilisticTransformation marginalTransformation(evaluation.clone(), new MarginalTransformationGradient(evaluation), new MarginalTransformationHessian(evaluation));
  marginalTransformation.setParameter(inverseMarginalParameters);
  marginalTransformation.setParameterDescription(inverseMarginalDescription);
  return ComposedFunction(marginalTransformation, coreInverseIsoprobabilisticTransformation);
}

/* Get the standard distribution */
Distribution JointDistribution::getStandardDistribution() const
{
  return getCopula().getStandardDistribution();
}

/* Parameters value and description accessor */
JointDistribution::PointWithDescriptionCollection JointDistribution::getParametersCollection() const
{
  const UnsignedInteger dimension = getDimension();
  PointWithDescriptionCollection parameters(dimension + (dimension > 1 ? 1 : 0));
  const Description description(getDescription());
  // First put the marginal parameters
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++marginalIndex)
  {
    // Each marginal distribution must output a collection of parameters of size 1, even if it contains an empty Point
    const PointWithDescriptionCollection marginalParameters(distributionCollection_[marginalIndex].getParametersCollection());
    PointWithDescription point(marginalParameters[0]);
    Description marginalParametersDescription(point.getDescription());
    // Here we must add a unique prefix to the marginal parameters description in order to desambiguate the parameters of different marginals sharing the same description
    for (UnsignedInteger i = 0; i < point.getDimension(); ++i) marginalParametersDescription[i] = (OSS() << marginalParametersDescription[i] << "_marginal_" << marginalIndex);
    point.setDescription(marginalParametersDescription);
    point.setName(description[marginalIndex]);
    parameters[marginalIndex] = point;
  } // marginalIndex
  if (dimension > 1)
  {
    // Second put the dependence parameters
    PointWithDescription point(core_.getParametersCollection()[0]);
    Description coreParametersDescription(point.getDescription());
    // Here we must add a unique prefix to the core parameters description in order to disambiguate the parameters of marginals sharing the same description
    for (UnsignedInteger i = 0; i < point.getDimension(); ++i) coreParametersDescription[i] = (OSS() << coreParametersDescription[i] << (core_.isCopula() ? "_copula" : "_core"));
    point.setDescription(coreParametersDescription);
    point.setName(core_.getName());
    parameters[dimension] = point;
  } // dimension > 1
  return parameters;
} // getParametersCollection


void JointDistribution::setParametersCollection(const PointCollection& parametersCollection)
{
  const UnsignedInteger dimension = getDimension();
  const UnsignedInteger parametersSize = dimension + (dimension > 1 ? 1 : 0);
  if (parametersCollection.getSize() != parametersSize) throw InvalidArgumentException(HERE) << "The collection has an invalid size(" << parametersCollection.getSize() << "). Expected (" << parametersSize << ")";

  // No partial update on error: work on copies before committing
  DistributionCollection newMarginals(dimension);
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++marginalIndex)
  {
    Distribution marginal(distributionCollection_[marginalIndex]);
    marginal.setParameter(parametersCollection[marginalIndex]);
    newMarginals[marginalIndex] = marginal;
  }
  Distribution newCore(core_);
  // set core parameters
  if (dimension > 1) newCore.setParameter(parametersCollection[dimension]);
  // All slices accepted: stage the commit on a copy so a throw in setCore
  // leaves *this unchanged (e.g. core with support outside the unit cube)
  const Description description(getDescription());
  JointDistribution stagedDistribution(*this);
  stagedDistribution.setDistributionCollection(newMarginals);
  stagedDistribution.setDescription(description);
  if (dimension > 1) stagedDistribution.setCore(newCore);
  *this = stagedDistribution;
}


Point JointDistribution::getParameter() const
{
  const UnsignedInteger dimension = getDimension();
  Point point;
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++ marginalIndex)
  {
    point.add(distributionCollection_[marginalIndex].getParameter());
  }
  if (dimension > 1)
  {
    point.add(core_.getParameter());
  }
  return point;
}

void JointDistribution::setParameter(const Point & parameter)
{
  if (SpecFunc::HasNaN(parameter)) throw InvalidArgumentException(HERE) << "Error: JointDistribution parameter must not contain NaN";
  // Check the size before updating any distribution: no partial update on error,
  // and no silently ignored extra values
  if (parameter.getSize() != getParameterDimension()) throw InvalidArgumentException(HERE) << "Error: expected " << getParameterDimension() << " values, got " << parameter.getSize();
  const UnsignedInteger dimension = getDimension();
  DistributionCollection newMarginals(dimension);
  UnsignedInteger globalIndex = 0;
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++ marginalIndex)
  {
    // Work on a copy: thanks to copy-on-write the stored distribution is left unchanged if a later distribution rejects its slice
    Distribution marginal(distributionCollection_[marginalIndex]);
    const UnsignedInteger parametersSize = marginal.getParameterDimension();
    Point newParameters(parametersSize);
    std::copy(parameter.begin() + globalIndex, parameter.begin() + globalIndex + parametersSize, newParameters.begin());
    marginal.setParameter(newParameters);
    newMarginals[marginalIndex] = marginal;
    globalIndex += parametersSize;
  }
  Distribution newCore(core_);
  if (dimension > 1)
  {
    const UnsignedInteger parametersSize = newCore.getParameterDimension();
    Point newParameters(parametersSize);
    std::copy(parameter.begin() + globalIndex, parameter.begin() + globalIndex + parametersSize, newParameters.begin());
    newCore.setParameter(newParameters);
  }
  // All slices accepted: stage the commit on a copy so a throw in setCore
  // leaves *this unchanged (e.g. core with support outside the unit cube)
  // setDistributionCollection rebuilds the description from the marginals: save/restore it,
  // before setCore so the core receives the original description
  const Description description(getDescription());
  JointDistribution stagedDistribution(*this);
  stagedDistribution.setDistributionCollection(newMarginals);
  stagedDistribution.setDescription(description);
  if (dimension > 1) stagedDistribution.setCore(newCore);
  *this = stagedDistribution;
}

Description JointDistribution::getParameterDescription() const
{
  const UnsignedInteger dimension = getDimension();
  Description description;
  const Description distributionDescription(getDescription());
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++ marginalIndex)
  {
    Description marginalParametersDescription(BuildConsistentMarginalParameterDescription(distributionCollection_[marginalIndex]));
    for (UnsignedInteger i = 0; i < marginalParametersDescription.getSize(); ++ i)
      description.add(OSS() << marginalParametersDescription[i] << "_" << distributionDescription[marginalIndex]);
  }
  if (dimension > 1)
  {
    Description coreParametersDescription(core_.getParameterDescription());
    for (UnsignedInteger i = 0; i < coreParametersDescription.getSize(); ++ i)
      description.add(OSS() << coreParametersDescription[i] << (core_.isCopula() ? "_copula" : "_core"));
  }
  return description;
}

/* Tell if the distribution has independent copula */
Bool JointDistribution::hasIndependentCopula() const
{
  return core_.hasIndependentCopula();
}

/* Tell if the distribution has elliptical copula */
Bool JointDistribution::hasEllipticalCopula() const
{
  return core_.hasEllipticalCopula();
}

/* Check if the distribution is elliptical */
Bool JointDistribution::isElliptical() const
{
  const Bool ellipticalCopula = core_.isCopula() && core_.hasEllipticalCopula();
  if (!ellipticalCopula) return false;
  // For now, we are not smart enough to detect a fully general elliptical copula. The general
  // way to do it is to compare the density generator of the marginals and the copula.
  // We will only check if the distribution is a multivariate normal distribution or a multivariate Student distribution
  // Easy case: Normal or independent copula with Normal marginals
  // More involved case: Student copula with compatible Student marginals. As we must check the degrees of freedom, a dynamic cast is needed
  const NormalCopula* p_normalCopula = dynamic_cast<const NormalCopula*>(core_.getImplementation().get());
  // If the copula is a NormalCopula, check the marginal distributions
  if (p_normalCopula || hasIndependentCopula())
  {
    Bool normalMarginals = true;
    for (UnsignedInteger i = 0; i < getDimension(); ++i)
    {
      const Normal* p_normal = dynamic_cast<const Normal*>(distributionCollection_[i].getImplementation().get());
      // The marginal is not a normal distribution
      if (!p_normal)
      {
        normalMarginals = false;
        break;
      }
    } // for i
    if (normalMarginals) return true;
  } // if (p_normalCopula || hasIndependentCopula())
  // More involved case: Student copula with compatible Student marginals. As we must check the degrees of freedom, a dynamic cast is needed
  const StudentCopula* p_studentCopula = dynamic_cast<const StudentCopula*>(core_.getImplementation().get());
  // The copula is not a StudentCopula, as it is the last case we test it ends the method
  if (!p_studentCopula) return false;
  const Scalar nu = p_studentCopula->getNu();
  for (UnsignedInteger i = 0; i < getDimension(); ++i)
  {
    const Student* p_student = dynamic_cast<const Student*>(distributionCollection_[i].getImplementation().get());
    // The marginal is not a Student distribution, we end the method
    if (!p_student) return false;
    // The marginal distribution is a Student distribution but the nu parameter is not the expected one
    if (!(p_student->getNu() == nu)) return false;
  }
  return true;
}

/* Check if the distribution is continuous */
Bool JointDistribution::isContinuous() const
{
  const UnsignedInteger dimension = getDimension();
  if (!core_.isContinuous()) return false;
  for (UnsignedInteger i = 0; i < dimension; ++i) if (!distributionCollection_[i].isContinuous()) return false;
  return true;
}

/* Check if the distribution is discrete */
Bool JointDistribution::isDiscrete() const
{
  const UnsignedInteger dimension = getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i) if (!distributionCollection_[i].isDiscrete()) return false;
  return true;
}

/* Tell if the distribution is integer valued */
Bool JointDistribution::isIntegral() const
{
  const UnsignedInteger dimension = getDimension();
  for (UnsignedInteger i = 0; i < dimension; ++i) if (!distributionCollection_[i].isIntegral()) return false;
  return true;
}

/* Method save() stores the object through the StorageManager */
void JointDistribution::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "distributionCollection_", distributionCollection_ );
  adv.saveAttribute( "core_", core_ );
}

/* Method load() reloads the object from the StorageManager */
void JointDistribution::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "distributionCollection_", distributionCollection_ );
  if (adv.hasAttribute("copula_"))
    adv.loadAttribute( "copula_", core_ );
  else
    adv.loadAttribute( "core_", core_ );
  computeRange();
}

END_NAMESPACE_OPENTURNS
