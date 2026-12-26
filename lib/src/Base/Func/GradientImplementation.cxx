//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for all gradient implementations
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
#include <map>
#include <utility>
#include "openturns/GradientImplementation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ComposedGradient.hxx"
#include "openturns/MarginalGradient.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace
{
using GradientEqualityPair = std::pair<const GradientImplementation *, const GradientImplementation *>;

struct GradientEqualityComparisonCache
{
  std::map<GradientEqualityPair, Bool> results;
  UnsignedInteger depth = 0;
};

thread_local GradientEqualityComparisonCache gradientEqualityComparisonCache;

class GradientEqualityDepthGuard
{
public:
  explicit GradientEqualityDepthGuard(GradientEqualityComparisonCache & cache)
    : cache_(cache)
  {
    ++cache_.depth;
    if (cache_.depth == 1)
      cache_.results.clear();
  }

  ~GradientEqualityDepthGuard()
  {
    --cache_.depth;
    if (cache_.depth == 0)
      cache_.results.clear();
  }

  GradientEqualityDepthGuard(const GradientEqualityDepthGuard &) = delete;
  GradientEqualityDepthGuard & operator=(const GradientEqualityDepthGuard &) = delete;

private:
  GradientEqualityComparisonCache & cache_;
};
} // namespace

CLASSNAMEINIT(GradientImplementation)

static const Factory<GradientImplementation> Factory_GradientImplementation;

/* Default constructor */
GradientImplementation::GradientImplementation()
  : PersistentObject()
  , callsNumber_(0)
  , parameter_(0)
{
  // Nothing to do
}

/* Virtual constructor */
GradientImplementation * GradientImplementation::clone() const
{
  return new GradientImplementation(*this);
}

/* Comparison operator */
Bool GradientImplementation::operator ==(const GradientImplementation & other) const
{
  if (this == &other) return true;
  GradientEqualityComparisonCache & cache = gradientEqualityComparisonCache;
  GradientEqualityDepthGuard depthGuard(cache);
  const GradientEqualityPair key(this, &other);
  const auto existing = cache.results.find(key);
  if (existing != cache.results.end())
    return existing->second;
  const GradientEqualityPair reverseKey(&other, this);
  // Record both directions while the constituents are compared so that the
  // symmetric dynamic-type check and the recursive constituents share one
  // traversal instead of repeating exponentially on deep compositions
  cache.results[key] = true;
  cache.results[reverseKey] = true;
  Bool equal = false;
  try
  {
    equal = equals(other) && other.equals(*this);
  }
  catch (...)
  {
    cache.results.erase(key);
    cache.results.erase(reverseKey);
    throw;
  }
  cache.results[key] = equal;
  cache.results[reverseKey] = equal;
  return equal;
}

Bool GradientImplementation::equals(const GradientImplementation & ) const
{
  throw NotYetImplementedException(HERE) << "In GradientImplementation::equals";
}

Bool GradientImplementation::hasEqualBase(const GradientImplementation & other) const
{
  return parameter_ == other.parameter_;
}

Bool GradientImplementation::operator !=(const GradientImplementation & other) const
{
  return !operator==(other);
}

/* String converter */
String GradientImplementation::__repr__() const
{
  OSS oss(true);
  oss << "class=" << GradientImplementation::GetClassName()
      << " name=" << getName();
  return oss;
}

/* String converter */
String GradientImplementation::__str__(const String & ) const
{
  return OSS(false) << "GradientImplementation";
}


/* Test for actual implementation */
Bool GradientImplementation::isActualImplementation() const
{
  return true;
}

/* Here is the interface that all derived class must implement */

/* Gradient method */
Matrix GradientImplementation::gradient(const Point & ) const
{
  throw NotYetImplementedException(HERE) << "In GradientImplementation::gradient(const Point & inP) const";
}

/* Batch gradient method: loop over the point-wise gradient by default */
Sample GradientImplementation::gradient(const Sample & inS) const
{
  const UnsignedInteger size = inS.getSize();
  const UnsignedInteger inputDimension = getInputDimension();
  const UnsignedInteger outputDimension = getOutputDimension();
  Sample result(size, inputDimension * outputDimension);
  for (UnsignedInteger k = 0; k < size; ++k)
  {
    const Matrix grad(gradient(inS[k]));
    for (UnsignedInteger j = 0; j < outputDimension; ++j)
      for (UnsignedInteger i = 0; i < inputDimension; ++i)
        result(k, j * inputDimension + i) = grad(i, j);
  }
  return result;
}

/* Accessor for input point dimension */
UnsignedInteger GradientImplementation::getInputDimension() const
{
  throw NotYetImplementedException(HERE) << "In GradientImplementation::getInputDimension() const";
}

/* Accessor for output point dimension */
UnsignedInteger GradientImplementation::getOutputDimension() const
{
  throw NotYetImplementedException(HERE) << "In GradientImplementation::getOutputDimension() const";
}

/* Get the number of calls to operator() */
UnsignedInteger GradientImplementation::getCallsNumber() const
{
  return callsNumber_.get();
}

/* Parameters value and description accessor */
Point GradientImplementation::getParameter() const
{
  return parameter_;
}

void GradientImplementation::setParameter(const Point & parameter)
{
  parameter_ = parameter;
}

/* Get the i-th marginal function */
Gradient GradientImplementation::getMarginal(const UnsignedInteger i) const
{
  if (!(i < getOutputDimension())) throw InvalidArgumentException(HERE) << "Error: the index of a marginal function must be in the range [0, outputDimension-1], here index=" << i << " and outputDimension=" << getOutputDimension();
  return getMarginal(Indices(1, i));
}

/* Get the function corresponding to indices components */
Gradient GradientImplementation::getMarginal(const Indices & indices) const
{
  if (!indices.check(getOutputDimension())) throw InvalidArgumentException(HERE) << "Error: the indices of a marginal gradient must be in the range [0, outputDimension-1] and must be different";
  Indices full(getOutputDimension());
  full.fill();
  if (indices == full) return clone();
  return new MarginalGradient(clone(), indices);
}

/* Method save() stores the object through the StorageManager */
void GradientImplementation::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute( "callsNumber_", static_cast<UnsignedInteger>(callsNumber_.get()) );
  adv.saveAttribute( "parameter_", parameter_ );
}

/* Method load() reloads the object from the StorageManager */
void GradientImplementation::load(Advocate & adv)
{
  PersistentObject::load(adv);
  UnsignedInteger callsNumber;
  adv.loadAttribute( "callsNumber_", callsNumber );
  callsNumber_ = callsNumber;
  adv.loadAttribute( "parameter_", parameter_ );
}

END_NAMESPACE_OPENTURNS
