//                                               -*- C++ -*-
/**
 *  @brief The Joe93Copula distribution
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
#include "openturns/Joe93Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Joe93Copula)

static const Factory<Joe93Copula> Factory_Joe93Copula;

/* Default constructor */
Joe93Copula::Joe93Copula() : ArchimedeanCopula(), theta_(2.0)
{
  setName("Joe93Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Joe93Copula::Joe93Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Joe93Copula");
  // We set the dimension of the Joe93Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Joe93Copula::operator==(const Joe93Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Joe93Copula::equals(const DistributionImplementation &other) const
{
  const Joe93Copula *p_other = dynamic_cast<const Joe93Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Joe93Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Joe93Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Joe93Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Joe93Copula *Joe93Copula::clone() const { return new Joe93Copula(*this); }

/* Get one realization of the distribution
 *
 * No override here: the base DistributionImplementation::getRealization
 * performs a Rosenblatt inversion (getRealizationByInversion ->
 * computeSequentialConditionalQuantile -> computeConditionalQuantile),
 * which in turn relies on the Brent solver of the base
 * computeConditionalQuantile to invert computeConditionalCDF. The Joe
 * conditional CDF is continuous and strictly increasing in the conditioned
 * component, so this generic machinery is both correct and efficient;
 * see Nelsen, "An Introduction to Copulas", 2nd ed., Springer, 2006,
 * exercises 4.15/4.16 for the general Archimedean sampling algorithms.
 */

/* Get the DDF of the distribution */
Point Joe93Copula::computeDDF(const Point &point) const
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
  const Scalar A = std::pow(a, theta_);
  const Scalar B = std::pow(b, theta_);
  const Scalar S = A + B - A * B;
  // c(u,v) = (1-u)^{theta-1}(1-v)^{theta-1} S^{1/theta-2} T with
  // T = theta S + (theta-1) (1-A)(1-B); the derivative T_u of T wrt u equals
  // S_u = -theta a^{theta-1} (1-B), and symmetrically for v
  const Scalar T = theta_ * S + (theta_ - 1.0) * (1.0 - A) * (1.0 - B);
  const Scalar density = std::pow(a, theta_ - 1.0) * std::pow(b, theta_ - 1.0) * std::pow(S, 1.0 / theta_ - 2.0) * T;
  const Scalar Su = -theta_ * std::pow(a, theta_ - 1.0) * (1.0 - B);
  const Scalar Sv = -theta_ * std::pow(b, theta_ - 1.0) * (1.0 - A);
  Point ddf(2);
  ddf[0] = density * (-(theta_ - 1.0) / a + (1.0 / theta_ - 2.0) * Su / S + Su / T);
  ddf[1] = density * (-(theta_ - 1.0) / b + (1.0 / theta_ - 2.0) * Sv / S + Sv / T);
  return ddf;
}

/* Get the PDF of the distribution */
Scalar Joe93Copula::computePDF(const Point &point) const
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
  const Scalar A = std::pow(a, theta_);
  const Scalar B = std::pow(b, theta_);
  const Scalar S = A + B - A * B;
  return std::pow(a, theta_ - 1.0) * std::pow(b, theta_ - 1.0) * std::pow(S, 1.0 / theta_ - 2.0) *
         (theta_ * S + (theta_ - 1.0) * (1.0 - A) * (1.0 - B));
}

/* Get the CDF of the distribution */
Scalar Joe93Copula::computeCDF(const Point &point) const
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
  // If we are in the support
  const Scalar a = 1.0 - u;
  const Scalar b = 1.0 - v;
  const Scalar A = std::pow(a, theta_);
  const Scalar B = std::pow(b, theta_);
  return SpecFunc::Clip01(1.0 - std::pow(A + B - A * B, 1.0 / theta_));
}

/* Get the quantile of the distribution */
Point Joe93Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // Diagonal quantile: C(u,u)=1-[2(1-u)^theta-(1-u)^{2theta}]^{1/theta}=q
  // with z=(1-u)^theta: 2z-z^2=1-(1-z)^2, hence (1-z)^2=1-(1-q)^theta and
  // u = 1-(1-sqrt(1-(1-q)^theta))^{1/theta}. The differences 1-sqrt(1-x) and
  // 1-(1-q)^theta cancel catastrophically in the tails, so use the stable
  // complementary forms 1-sqrt(1-x) = x/(1+sqrt(1-x)) and
  // 1-(1-q)^theta = -expm1(theta*log1p(-q)).
  const Scalar logTerm = std::log1p(-q);
  const Scalar x = std::exp(theta_ * logTerm);
  const Scalar oneMinusX = -std::expm1(theta_ * logTerm);
  const Scalar oneMinusSqrt = oneMinusX == 0.0 ? 0.0 : x / (1.0 + std::sqrt(oneMinusX));
  return Point(2, 1.0 - std::pow(oneMinusSqrt, 1.0 / theta_));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Joe93Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  const Scalar A = std::pow(a, theta_);
  const Scalar B = std::pow(1.0 - v, theta_);
  const Scalar S = A + B - A * B;
  return SpecFunc::Clip01(std::pow(a, theta_ - 1.0) * (1.0 - B) * std::pow(S, 1.0 / theta_ - 1.0));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = -log(1-(1-t)^theta)
 */
Scalar Joe93Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return -std::log(1.0 - std::pow(1.0 - t, theta_));
}

/* Compute the inverse of the archimedean generator */
Scalar Joe93Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return 1.0 - std::pow(1.0 - std::exp(-t), 1.0 / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Joe93Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::pow(1.0 - t, theta_ - 1.0) / (1.0 - std::pow(1.0 - t, theta_));
}

/* Compute the second derivative of the archimedean generator */
Scalar Joe93Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar z = std::pow(1.0 - t, theta_);
  return theta_ * std::pow(1.0 - t, theta_ - 2.0) * (theta_ - 1.0 + z) / std::pow(1.0 - z, 2.0);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Joe93Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  const Scalar lambdaU = 2.0 - std::pow(2.0, 1.0 / theta_);
  for (UnsignedInteger j = 0; j < getDimension(); ++j)
    for (UnsignedInteger i = j + 1; i < getDimension(); ++i)
      result(i, j) = lambdaU;
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Joe93Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 6: C_1=Pi, attained at theta=1.
 */
Bool Joe93Copula::hasIndependentCopula() const { return (theta_ == 1.0); }

/* Parameters value accessors */
void Joe93Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Joe93Copula(parameter[0]);
}

Point Joe93Copula::getParameter() const { return Point(1, theta_); }

Description Joe93Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Joe93Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 1.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Joe93Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Joe93Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Joe93Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS