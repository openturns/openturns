//                                               -*- C++ -*-
/**
 *  @brief The Nelsen4Copula distribution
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
#include "openturns/Nelsen4Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen4Copula)

static const Factory<Nelsen4Copula> Factory_Nelsen4Copula;

/* Default constructor */
Nelsen4Copula::Nelsen4Copula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("Nelsen4Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen4Copula::Nelsen4Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen4Copula");
  // We set the dimension of the Nelsen4Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen4Copula::operator==(const Nelsen4Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen4Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen4Copula *p_other = dynamic_cast<const Nelsen4Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen4Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen4Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen4Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen4Copula *Nelsen4Copula::clone() const { return new Nelsen4Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=u^2*[1+(1-u^theta)^2]^{-1/theta}=q. With x=u^theta
 * the equation reads (1-q^theta)x^2+2*q^theta*x-2*q^theta=0, a quadratic whose
 * positive root is evaluated in the cancellation-free form
 * x=2*sqrt(q^theta)/(sqrt(2-q^theta)+sqrt(q^theta)). Sampling needs no
 * override: the conditional CDF of V given U=u,
 * v*(2-v^theta)*D^{-(theta+1)/theta}, has no elementary inverse in v (M2 would
 * require (phi')^{-1}, also transcendental here), so the base Rosenblatt
 * inversion with the Brent conditional quantile (method M6) is used.
 */
Point Nelsen4Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // q^theta, cancellation-free
  const Scalar qth = std::exp(theta_ * std::log1p(q - 1.0));
  const Scalar root = std::sqrt(qth);
  const Scalar x = 2.0 * root / (std::sqrt(2.0 - qth) + root);
  return Point(2, std::exp(std::log(x) / theta_));
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF. With c=bracket*G^{-(2+1/theta)}, G=1+(1-x)(1-y), x=u^theta,
 * y=v^theta, the chain rule gives ddc/du =
 * c*(bracket_u/bracket+(2+1/theta)*x_u*(1-y)/G) and symmetrically for ddc/dv.
 */
Point Nelsen4Copula::computeDDF(const Point &point) const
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
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar x = std::exp(theta_ * logU);
  const Scalar y = std::exp(theta_ * logV);
  const Scalar xU = theta_ * std::pow(u, theta_ - 1.0);
  const Scalar yV = theta_ * std::pow(v, theta_ - 1.0);
  const Scalar product = (1.0 - x) * (1.0 - y);
  const Scalar logG = std::log1p(product);
  const Scalar bracket = 4.0 - 2.0 * x - 2.0 * y + (1.0 - theta_) * x * y;
  const Scalar density = bracket * std::exp(-(2.0 + 1.0 / theta_) * logG);
  Point ddf(2);
  ddf[0] =
      density * (xU * ((1.0 - theta_) * y - 2.0) / bracket + (2.0 + 1.0 / theta_) * xU * (1.0 - y) / (1.0 + product));
  ddf[1] =
      density * (yV * ((1.0 - theta_) * x - 2.0) / bracket + (2.0 + 1.0 / theta_) * yV * (1.0 - x) / (1.0 + product));
  return ddf;
}

/* Get the PDF of the distribution */
Scalar Nelsen4Copula::computePDF(const Point &point) const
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
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar x = std::exp(theta_ * logU);
  const Scalar y = std::exp(theta_ * logV);
  const Scalar product = (1.0 - x) * (1.0 - y);
  const Scalar logG = std::log1p(product);
  const Scalar bracket = 4.0 - 2.0 * x - 2.0 * y + (1.0 - theta_) * x * y;
  return bracket * std::exp(-(2.0 + 1.0 / theta_) * logG);
}

/* Get the CDF of the distribution */
Scalar Nelsen4Copula::computeCDF(const Point &point) const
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
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar x = std::exp(theta_ * logU);
  const Scalar y = std::exp(theta_ * logV);
  const Scalar product = (1.0 - x) * (1.0 - y);
  return u * v * std::exp(-(1.0 / theta_) * std::log1p(product));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen4Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point "
                                            "of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if (conditioningDimension == 0)
    return SpecFunc::Clip01(xj);
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    return 0.0;
  const Scalar v = xj;
  if (!(v > 0.0))
    return 0.0;
  if (!(v < 1.0))
    return 1.0;
  // F(v|u) = v*(2-v^theta)*G^{-(theta+1)/theta} with G=1+(1-u^theta)(1-v^theta)
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar x = std::exp(theta_ * logU);
  const Scalar y = std::exp(theta_ * logV);
  const Scalar product = (1.0 - x) * (1.0 - y);
  return v * (2.0 - y) * std::exp(-((theta_ + 1.0) / theta_) * std::log1p(product));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = log(2*t^(-theta)-1)
 *
 * log(t) is evaluated as log1p(t-1) and 2*t^(-theta)-1 as
 * 1+2*expm1(-theta*log(t)) so that t close to 1 keeps full precision.
 */
Scalar Nelsen4Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return std::log1p(2.0 * std::expm1(-theta_ * std::log1p(t - 1.0)));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s) = (2/(1+exp(s)))^{1/theta}; the log-sum-exp log(1+exp(s)) is evaluated
 * in the max-shifted form so that large s does not overflow.
 */
Scalar Nelsen4Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  const Scalar logSum = (t > 0.0) ? t + std::log1p(std::exp(-t)) : std::log1p(std::exp(t));
  return std::exp((std::log(2.0) - logSum) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen4Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar tth = std::exp(theta_ * std::log1p(t - 1.0));
  return 2.0 * theta_ / (t * (tth - 2.0));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen4Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar tth = std::exp(theta_ * std::log1p(t - 1.0));
  const Scalar denominator = tth - 2.0;
  return -2.0 * theta_ * (2.0 * theta_ + denominator * (theta_ + 1.0)) / (t * t * denominator * denominator);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen4Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen4Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 10: C_0=Pi is a limit as theta->0+, not attained (theta>0).
 */
Bool Nelsen4Copula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void Nelsen4Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen4Copula(parameter[0]);
}

Point Nelsen4Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen4Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen4Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0 && theta <= 1.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, 1], here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen4Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen4Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen4Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS