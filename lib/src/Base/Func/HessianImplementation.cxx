//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for all hessian implementations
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
#include "openturns/HessianImplementation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/MarginalHessian.hxx"
#include "openturns/ComposedHessian.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace
{
using HessianEqualityPair = std::pair<const HessianImplementation *, const HessianImplementation *>;

struct HessianEqualityComparisonCache
{
  std::map<HessianEqualityPair, Bool> results;
  UnsignedInteger depth = 0;
};

thread_local HessianEqualityComparisonCache hessianEqualityComparisonCache;

class HessianEqualityDepthGuard
{
public:
  explicit HessianEqualityDepthGuard(HessianEqualityComparisonCache & cache)
    : cache_(cache)
  {
    ++cache_.depth;
    if (cache_.depth == 1)
      cache_.results.clear();
  }

  ~HessianEqualityDepthGuard()
  {
    --cache_.depth;
    if (cache_.depth == 0)
      cache_.results.clear();
  }

  HessianEqualityDepthGuard(const HessianEqualityDepthGuard &) = delete;
  HessianEqualityDepthGuard & operator=(const HessianEqualityDepthGuard &) = delete;

private:
  HessianEqualityComparisonCache & cache_;
};
} // namespace

CLASSNAMEINIT(HessianImplementation)

static const Factory<HessianImplementation> Factory_HessianImplementation;

/* Default constructor */
HessianImplementation::HessianImplementation()
  : PersistentObject()
  , callsNumber_(0)
{
  // Nothing to do
}

/* Virtual constructor */
HessianImplementation * HessianImplementation::clone() const
{
  return new HessianImplementation(*this);
}

/* Comparison operator */
Bool HessianImplementation::operator ==(const HessianImplementation & other) const
{
  if (this == &other) return true;
  HessianEqualityComparisonCache & cache = hessianEqualityComparisonCache;
  HessianEqualityDepthGuard depthGuard(cache);
  const HessianEqualityPair key(this, &other);
  const auto existing = cache.results.find(key);
  if (existing != cache.results.end())
    return existing->second;
  const HessianEqualityPair reverseKey(&other, this);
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

Bool HessianImplementation::equals(const HessianImplementation & ) const
{
  throw NotYetImplementedException(HERE) << "In HessianImplementation::equals";
}

Bool HessianImplementation::hasEqualBase(const HessianImplementation & other) const
{
  return parameter_ == other.parameter_;
}

Bool HessianImplementation::operator !=(const HessianImplementation & other) const
{
  return !operator==(other);
}

/* String converter */
String HessianImplementation::__repr__() const
{
  OSS oss(true);
  oss << "class=" << HessianImplementation::GetClassName()
      << " name=" << getName();
  return oss;
}

/* String converter */
String HessianImplementation::__str__(const String & ) const
{
  return OSS(false) << "HessianImplementation";
}

/* Test for actual implementation */
Bool HessianImplementation::isActualImplementation() const
{
  return true;
}

/* Here is the interface that all derived class must implement */

/* Hessian method */
SymmetricTensor HessianImplementation::hessian(const Point & ) const
{
  throw NotYetImplementedException(HERE) << "In HessianImplementation::hessian(const Point & inP) const";
}

/* Accessor for input point dimension */
UnsignedInteger HessianImplementation::getInputDimension() const
{
  throw NotYetImplementedException(HERE) << "In HessianImplementation::getInputDimension() const";
}

/* Accessor for output point dimension */
UnsignedInteger HessianImplementation::getOutputDimension() const
{
  throw NotYetImplementedException(HERE) << "In HessianImplementation::getOutputDimension() const";
}

/* Get the number of calls to operator() */
UnsignedInteger HessianImplementation::getCallsNumber() const
{
  return callsNumber_.get();
}

/* Parameters value and description accessor */
Point HessianImplementation::getParameter() const
{
  return parameter_;
}

void HessianImplementation::setParameter(const Point & parameter)
{
  parameter_ = parameter;
}

/* Get the i-th marginal function */
Hessian HessianImplementation::getMarginal(const UnsignedInteger i) const
{
  if (!(i < getOutputDimension())) throw InvalidArgumentException(HERE) << "Error: the index of a marginal function must be in the range [0, outputDimension-1], here index=" << i << " and outputDimension=" << getOutputDimension();
  return getMarginal(Indices(1, i));
}

/* Get the function corresponding to indices components */
Hessian HessianImplementation::getMarginal(const Indices & indices) const
{
  if (!indices.check(getOutputDimension())) throw InvalidArgumentException(HERE) << "Error: the indices of a marginal hessian must be in the range [0, outputDimension-1] and must be different";
  Indices full(getOutputDimension());
  full.fill();
  if (indices == full) return clone();
  return new MarginalHessian(clone(), indices);
}

/* Method save() stores the object through the StorageManager */
void HessianImplementation::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute( "callsNumber_", static_cast<UnsignedInteger>(callsNumber_.get()) );
  adv.saveAttribute( "parameter_", parameter_ );
}

/* Method load() reloads the object from the StorageManager */
void HessianImplementation::load(Advocate & adv)
{
  PersistentObject::load(adv);
  UnsignedInteger callsNumber;
  adv.loadAttribute( "callsNumber_", callsNumber );
  callsNumber_ = callsNumber;
  adv.loadAttribute( "parameter_", parameter_ );
}


END_NAMESPACE_OPENTURNS
