//                                               -*- C++ -*-
/**
 *  @brief The GalambosCopula distribution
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
#include "openturns/GalambosCopula.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/SymbolicFunction.hxx"
#include "openturns/SpecFunc.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GalambosCopula)

static const Factory<GalambosCopula> Factory_GalambosCopula;

/* Default constructor */
GalambosCopula::GalambosCopula()
  : ExtremeValueCopula()
  , theta_(0.5)
{
  setName("GalambosCopula");
  // update function wrt parameters
  updatePickandFunction();
}

/* Parameters constructor */
GalambosCopula::GalambosCopula(const Scalar theta)
  : ExtremeValueCopula()
  , theta_(0.0) // To force the update in the accessor
{
  setTheta(theta);

  setName("GalambosCopula");
  // update function wrt parameters
  updatePickandFunction();
}

/* update function wrt parameters */
void GalambosCopula::updatePickandFunction()
{
  String formula(OSS() << "1-(t^(-" << theta_ << ") + (1-t)^(-" << theta_ << "))^(-1.0/" << theta_ << ")");

  ExtremeValueCopula::setPickandFunction(SymbolicFunction("t", formula), false);

  computeRange();
}

/* Get the CDF of the distribution: C(u,v) = u*v*exp([(a^-theta+b^-theta]^{-1/theta})
 * with a=-log(u), b=-log(v). The naive pow() overflows to inf for a,b>1 and
 * huge theta (then inf^{-1/theta} underflows to 0, collapsing to independence
 * instead of the comonotonic limit min(u,v)). Factor m=min(a,b):
 * S^{-1/theta} = m*(1+(m/M)^theta)^{-1/theta}, evaluated in log-scale. */
Scalar GalambosCopula::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  const Scalar u = point[0];
  const Scalar v = point[1];
  if (std::isnan(u) || std::isnan(v)) return u + v; // propagate nan
  if (!((u > 0.0) && (v > 0.0))) return 0.0;
  if (!((u < 1.0) || (v < 1.0))) return 1.0;
  if (!(u < 1.0)) return v;
  if (!(v < 1.0)) return u;
  const Scalar a = -std::log(u);
  const Scalar b = -std::log(v);
  if (std::isnan(a) || std::isnan(b)) return a + b;
  const Scalar m = std::min(a, b);
  const Scalar M = std::max(a, b);
  const Scalar w = std::pow(m / M, theta_);
  if (!std::isfinite(w)) return std::min(u, v); // comonotonic limit
  const Scalar E = m * std::pow(1.0 + w, -1.0 / theta_);
  if (!std::isfinite(E)) return std::min(u, v);
  return std::exp(-a - b + E);
}

/* Get the PDF of the distribution, stable factored form (see computeCDF).
 * With p=A^-theta/S, q=B^-theta/S and E=S^{-1/theta}, the density is
 * exp(E)*[(1-E*p/A)*(1-E*q/B)+E*p*q*(1+theta)/(A*B)], where p=1/(1+w) on the
 * min side and w/(1+w) on the max side. The limit is 0 off-diagonal and +inf
 * on the diagonal (singular comonotonic law). */
Scalar GalambosCopula::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  const Scalar u = point[0];
  const Scalar v = point[1];
  if ((u <= 0.0) || (u >= 1.0) || (v <= 0.0) || (v >= 1.0)) return 0.0;
  const Scalar a = -std::log(u);
  const Scalar b = -std::log(v);
  if (std::isnan(a) || std::isnan(b)) return a + b;
  const Scalar m = std::min(a, b);
  const Scalar M = std::max(a, b);
  const Scalar w = std::pow(m / M, theta_);
  if (!std::isfinite(w)) return (a == b ? SpecFunc::Infinity : 0.0);
  const Scalar denom = 1.0 + w;
  const Scalar p = (a <= b ? 1.0 : w) / denom;
  const Scalar q = (b <= a ? 1.0 : w) / denom;
  const Scalar E = m * std::pow(denom, -1.0 / theta_);
  if (!std::isfinite(E)) return (a == b ? SpecFunc::Infinity : 0.0);
  const Scalar expE = std::exp(E);
  const Scalar term1 = 1.0 - E * p / a;
  const Scalar term2 = 1.0 - E * q / b;
  const Scalar pq = p * q;
  const Scalar third = (pq == 0.0 ? 0.0 : E * pq * (1.0 + theta_) / (a * b));
  if (std::isnan(term1) || std::isnan(term2) || std::isnan(third)) return (a == b ? SpecFunc::Infinity : 0.0);
  return expE * (term1 * term2 + third);
}

/* Get the log-PDF of the distribution (stable, see computePDF) */
Scalar GalambosCopula::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();
  const Scalar u = point[0];
  const Scalar v = point[1];
  if ((u <= 0.0) || (u >= 1.0) || (v <= 0.0) || (v >= 1.0)) return SpecFunc::LowestScalar;
  const Scalar a = -std::log(u);
  const Scalar b = -std::log(v);
  if (std::isnan(a) || std::isnan(b)) return a + b;
  const Scalar m = std::min(a, b);
  const Scalar M = std::max(a, b);
  const Scalar w = std::pow(m / M, theta_);
  if (!std::isfinite(w)) return (a == b ? SpecFunc::Infinity : SpecFunc::LowestScalar);
  const Scalar denom = 1.0 + w;
  const Scalar p = (a <= b ? 1.0 : w) / denom;
  const Scalar q = (b <= a ? 1.0 : w) / denom;
  const Scalar E = m * std::pow(denom, -1.0 / theta_);
  if (!std::isfinite(E)) return (a == b ? SpecFunc::Infinity : SpecFunc::LowestScalar);
  const Scalar term1 = 1.0 - E * p / a;
  const Scalar term2 = 1.0 - E * q / b;
  const Scalar pq = p * q;
  const Scalar third = (pq == 0.0 ? 0.0 : E * pq * (1.0 + theta_) / (a * b));
  const Scalar bracket = term1 * term2 + third;
  if (!(bracket > 0.0)) return (bracket == 0.0 ? SpecFunc::LowestScalar : a + b);
  if (std::isinf(bracket)) return SpecFunc::Infinity;
  return E + std::log(bracket);
}


/* Comparison operator */
Bool GalambosCopula::operator ==(const GalambosCopula & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (theta_ == other.theta_);
}

/* String converter */
String GalambosCopula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << GalambosCopula::GetClassName()
      << ", name=" << getName()
      << ", dimension=" << getDimension()
      << ", theta=" << theta_;
  return oss;
}

String GalambosCopula::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
GalambosCopula * GalambosCopula::clone() const
{
  return new GalambosCopula(*this);
}

/* Parameters value accessor */
Point GalambosCopula::getParameter() const
{
  Point result;
  result.add(theta_);
  return result;
}

void GalambosCopula::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 1) throw InvalidArgumentException(HERE) << "Error: expected only 1 value, got " << parameter.getSize();
  setTheta(parameter[0]);
}

/* Parameters description accessor */
Description GalambosCopula::getParameterDescription() const
{
  Description result;
  result.add("theta");
  return result;
}

/* theta parameter accessor */
Scalar GalambosCopula::getTheta() const
{
  return theta_;
}

/* theta parameter accessor */
void GalambosCopula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0))
    throw InvalidArgumentException(HERE) << "Theta must be positive";
  if (std::isinf(theta))
    throw InvalidArgumentException(HERE) << "Theta must be finite (infinite Pickands function is not supported, use a large finite value)";
  if (theta != theta_)
  {
    theta_ = theta;
    updatePickandFunction();
  }
}

/* Tell if the distribution has independent copula */
Bool GalambosCopula::hasIndependentCopula() const
{
  // The parameter is strictly positive, the independent case is never reached
  return false;
}

/* Method save() stores the object through the StorageManager */
void GalambosCopula::save(Advocate & adv) const
{
  ExtremeValueCopula::save(adv);
  adv.saveAttribute( "theta_", theta_ );
}

/* Method load() reloads the object from the StorageManager */
void GalambosCopula::load(Advocate & adv)
{
  ExtremeValueCopula::load(adv);
  adv.loadAttribute( "theta_", theta_ );
  updatePickandFunction();
}


END_NAMESPACE_OPENTURNS
