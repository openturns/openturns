//                                               -*- C++ -*-
/**
 *  @brief The Nelsen1Copula distribution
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
#include "openturns/Nelsen1Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen1Copula)

static const Factory<Nelsen1Copula> Factory_Nelsen1Copula;

namespace
{

/** Log-sum-exp of two logs, evaluated in the max-shifted form */
Scalar Nelsen1CopulaLogSumExp2(const Scalar la, const Scalar lb)
{
  const Scalar m = std::max(la, lb);
  return m + std::log1p(std::exp(-std::fabs(la - lb)));
}

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar Nelsen1CopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

} // namespace

/* Default constructor */
Nelsen1Copula::Nelsen1Copula() : ArchimedeanCopula(), theta_(2.0)
{
  setName("Nelsen1Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen1Copula::Nelsen1Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen1Copula");
  // We set the dimension of the Nelsen1Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen1Copula::operator==(const Nelsen1Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen1Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen1Copula *p_other = dynamic_cast<const Nelsen1Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen1Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen1Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen1Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen1Copula *Nelsen1Copula::clone() const { return new Nelsen1Copula(*this); }

/* Tell if the distribution is continuous
 *
 * The copula measure has a singular component on the curve
 * (1-u)^theta+(1-v)^theta=1: the conditional law of V given U=u has an atom
 * of mass (1-u)^{theta-1} there, hence the distribution is not continuous in
 * the measure-theoretic sense. The CDF of a copula is its copula function, not
 * the integral of the PDF, so nothing else changes.
 */
Bool Nelsen1Copula::isContinuous() const { return false; }

/* Get one realization of the distribution
 */
Point Nelsen1Copula::getRealization() const
{
  Point realization(2);
  // We use the general algorithm based on conditional CDF inversion
  const Scalar u = RandomGenerator::Generate();
  const Scalar w = RandomGenerator::Generate();
  realization[0] = u;
  // W case: the conditional distribution is the degenerate one at v=1-u
  if (theta_ == 1.0)
  {
    realization[1] = std::max(0.0, 1.0 - u);
    return realization;
  }
  const Scalar a = 1.0 - u;
  if (a <= 0.0)
  {
    realization[1] = 1.0;
    return realization;
  }
  // The conditional CDF F(v|u) = (1-u)^{theta-1} *
  // ((1-u)^theta+(1-v)^theta)^{(1-theta)/theta} has range [(1-u)^{theta-1}, 1]
  // on the support, hence the singular component (atom of mass (1-u)^{theta-1})
  // on the curve (1-u)^theta+(1-v)^theta=1. All powers are combined in log
  // space so that (1-u)^theta underflowing at large theta does not lose them.
  const Scalar logA = theta_ * std::log(a);
  const Scalar logAtom = (theta_ - 1.0) * std::log(a);
  const Scalar logW = (w > 0.0) ? std::log(w) : -SpecFunc::Infinity;
  if (logW < logAtom)
  {
    const Scalar logB = Nelsen1CopulaLog1mExp(logA) / theta_;
    realization[1] = SpecFunc::Clip01(-std::expm1(logB));
    return realization;
  }
  // Invert F(v|u)=w on the absolutely continuous part:
  // log S = (log(atom)-log(w))*theta/(theta-1), (1-v)^theta = S-(1-u)^theta
  const Scalar logS = (logAtom - logW) * theta_ / (theta_ - 1.0);
  const Scalar diff = -theta_ * logW / (theta_ - 1.0);
  const Scalar logB = (logS + Nelsen1CopulaLog1mExp(-diff)) / theta_;
  realization[1] = SpecFunc::Clip01(-std::expm1(logB));
  return realization;
}

/* Get the DDF of the distribution */
Point Nelsen1Copula::computeDDF(const Point &point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();

  const Scalar u = point[0];
  const Scalar v = point[1];
  // A copula has a null DDF outside of ]0, 1[^2
  if ((u <= 0.0) || (u >= 1.0) || (v <= 0.0) || (v >= 1.0))
    return Point(2, 0.0);
  const Scalar a = 1.0 - u;
  const Scalar b = 1.0 - v;
  const Scalar logA = theta_ * std::log(a);
  const Scalar logB = theta_ * std::log(b);
  const Scalar logS = Nelsen1CopulaLogSumExp2(logA, logB);
  // The copula measure has a singular component on the curve S=1: follow the
  // Clayton W convention (Infinity on the curve, 0 where the CDF vanishes)
  if (std::fabs(std::expm1(logS)) <= 1.0e-12)
    return Point(2, SpecFunc::Infinity);
  if (logS > 0.0)
    return Point(2, 0.0);
  if (theta_ == 1.0)
    return Point(2, 0.0);
  // Density c(u,v) = (theta-1) * (1-u)^{theta-1} * (1-v)^{theta-1} *
  // S^{1/theta-2}, evaluated in log space
  const Scalar logDensity =
      std::log(theta_ - 1.0) + (theta_ - 1.0) * (std::log(a) + std::log(b)) + (1.0 / theta_ - 2.0) * logS;
  const Scalar density = std::exp(logDensity);
  // OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF):
  // dc/du = density*((2*theta-1)*a^{theta-1}/S-(theta-1)/a) and symmetrically
  // for dc/dv
  const Scalar ratioA = std::exp((theta_ - 1.0) * std::log(a) - logS);
  const Scalar ratioB = std::exp((theta_ - 1.0) * std::log(b) - logS);
  Point ddf(2);
  ddf[0] = density * ((2.0 * theta_ - 1.0) * ratioA - (theta_ - 1.0) / a);
  ddf[1] = density * ((2.0 * theta_ - 1.0) * ratioB - (theta_ - 1.0) / b);
  return ddf;
}

/* Get the PDF of the distribution */
Scalar Nelsen1Copula::computePDF(const Point &point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();

  const Scalar u = point[0];
  const Scalar v = point[1];
  // A copula has a null PDF outside of ]0, 1[^2
  if ((u <= 0.0) || (u >= 1.0) || (v <= 0.0) || (v >= 1.0))
    return 0.0;
  const Scalar a = 1.0 - u;
  const Scalar b = 1.0 - v;
  const Scalar logA = theta_ * std::log(a);
  const Scalar logB = theta_ * std::log(b);
  const Scalar logS = Nelsen1CopulaLogSumExp2(logA, logB);
  // The copula measure has a singular component on the curve S=1: follow the
  // Clayton W convention (Infinity on the curve, 0 where the CDF vanishes)
  if (std::fabs(std::expm1(logS)) <= 1.0e-12)
    return SpecFunc::Infinity;
  if (logS > 0.0)
    return 0.0;
  if (theta_ == 1.0)
    return 0.0;
  return std::exp(std::log(theta_ - 1.0) + (theta_ - 1.0) * (std::log(a) + std::log(b)) + (1.0 / theta_ - 2.0) * logS);
}

/* Get the CDF of the distribution */
Scalar Nelsen1Copula::computeCDF(const Point &point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();

  const Scalar u = point[0];
  const Scalar v = point[1];
  // If we are outside of the support, in the lower parts
  if ((u <= 0.0) || (v <= 0.0))
    return 0.0;
  // If we are outside of the support, in the upper part
  if ((u >= 1.0) && (v >= 1.0))
    return 1.0;
  // If we are outside of the support for u, in the upper part
  if (u >= 1.0)
    return v;
  // If we are outside of the support for v, in the upper part
  if (v >= 1.0)
    return u;
  // If we are in the support: C=1-S^{1/theta}=-expm1(log(S)/theta), with
  // log(S) evaluated without underflow
  const Scalar logS = Nelsen1CopulaLogSumExp2(theta_ * std::log1p(-u), theta_ * std::log1p(-v));
  if (logS >= 0.0)
    return 0.0;
  return SpecFunc::Clip01(-std::expm1(logS / theta_));
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix Nelsen1Copula::getKendallTau() const
{
  // tau = 1 + 4 * int_0^1 phi/phi' dt = (theta-2)/theta, see Nelsen 2006,
  // Table 4.1
  CorrelationMatrix tau(2);
  tau(0, 1) = (theta_ - 2.0) / theta_;
  return tau;
}

/* Get the quantile of the distribution */
Point Nelsen1Copula::computeQuantile(const Scalar prob, const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a quantile for a probability level outside "
                                            "of [0, 1]";
  const Scalar q = tail ? 1.0 - prob : prob;
  // Special case for boundary values
  if (prob == 0.0)
    return tail ? getRange().getUpperBound() : getRange().getLowerBound();
  if (prob == 1.0)
    return tail ? getRange().getLowerBound() : getRange().getUpperBound();
  // Diagonal quantile: C(u,u) = 1 - 2^{1/theta}(1-u) = q
  return Point(2, 1.0 - (1.0 - q) * std::pow(2.0, -1.0 / theta_));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen1Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point "
                                            "of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || hasIndependentCopula())
    return SpecFunc::Clip01(xj);
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    return 0.0;
  const Scalar v = xj;
  if (!(v > 0.0))
    return 0.0;
  if (!(v < 1.0))
    return 1.0;
  // If we are in the support
  const Scalar a = 1.0 - u;
  // Degenerate conditioning u=1: C(1,v)=v
  if (a <= 0.0)
    return SpecFunc::Clip01(v);
  const Scalar logA = theta_ * std::log(a);
  const Scalar logB = theta_ * std::log1p(-v);
  const Scalar logS = Nelsen1CopulaLogSumExp2(logA, logB);
  // The conditional CDF has an atom of mass a^{theta-1} on the curve S=1; the
  // value at the atom is the atom mass itself (right-continuity), so only S
  // strictly above 1 (up to rounding) gives the zero branch.
  if (std::expm1(logS) > 4.0 * SpecFunc::Precision)
    return 0.0;
  return SpecFunc::Clip01(std::exp((theta_ - 1.0) * std::log(a) + ((1.0 - theta_) / theta_) * logS));
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q
 * with x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen1Copula::computeConditionalQuantile(const Scalar p, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning "
                                            "point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability "
                                            "level outside of [0, 1]";
  if (p == 0.0)
    return 0.0;
  if (p == 1.0)
    return 1.0;
  // Special case when no conditioning or independent copula
  if ((conditioningDimension == 0) || hasIndependentCopula())
    return p;
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning "
                                            "component outside of [0, 1]";
  const Scalar a = 1.0 - u;
  // Degenerate conditioning u=1: C(1,v)=v
  if (a <= 0.0)
    return p;
  // W case: degenerate conditional distribution
  if (theta_ == 1.0)
    return 1.0 - u;
  // The conditional CDF has an atom of mass a^{theta-1} at the support boundary
  const Scalar logA = theta_ * std::log(a);
  const Scalar logAtom = (theta_ - 1.0) * std::log(a);
  const Scalar logP = std::log(p);
  if (logP < logAtom)
  {
    const Scalar logB = Nelsen1CopulaLog1mExp(logA) / theta_;
    return -std::expm1(logB);
  }
  const Scalar logS = (logAtom - logP) * theta_ / (theta_ - 1.0);
  const Scalar diff = -theta_ * logP / (theta_ - 1.0);
  const Scalar logB = (logS + Nelsen1CopulaLog1mExp(-diff)) / theta_;
  return -std::expm1(logB);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = (1-t)^theta
 */
Scalar Nelsen1Copula::computeArchimedeanGenerator(const Scalar t) const { return std::pow(1.0 - t, theta_); }

/* Compute the inverse of the archimedean generator */
Scalar Nelsen1Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return 1.0 - std::pow(t, 1.0 / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen1Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::pow(1.0 - t, theta_ - 1.0);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen1Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return theta_ * (theta_ - 1.0) * std::pow(1.0 - t, theta_ - 2.0);
}

/* Tell if the distribution has independent copula */
Bool Nelsen1Copula::hasIndependentCopula() const { return false; }

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen1Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2 - 2^{1/theta}; the base class numerical evaluation is invalid
  // here because the generator is not strict (phi(0)=1)
  CorrelationMatrix result(getDimension());
  const Scalar lambdaU = 2.0 - std::pow(2.0, 1.0 / theta_);
  for (UnsignedInteger j = 0; j < getDimension(); ++j)
    for (UnsignedInteger i = j + 1; i < getDimension(); ++i)
      result(i, j) = lambdaU;
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen1Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0: C(u,u) vanishes identically near 0 for this family
  CorrelationMatrix result(getDimension());
  return result;
}

/* Parameters value accessors */
void Nelsen1Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen1Copula(parameter[0]);
}

Point Nelsen1Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen1Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen1Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 1.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen1Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen1Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen1Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS