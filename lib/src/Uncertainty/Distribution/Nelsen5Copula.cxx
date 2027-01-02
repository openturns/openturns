//                                               -*- C++ -*-
/**
 *  @brief The Nelsen5Copula distribution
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
#include "openturns/Nelsen5Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen5Copula)

static const Factory<Nelsen5Copula> Factory_Nelsen5Copula;

/* Default constructor */
Nelsen5Copula::Nelsen5Copula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("Nelsen5Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen5Copula::Nelsen5Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen5Copula");
  // We set the dimension of the Nelsen5Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen5Copula::operator==(const Nelsen5Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen5Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen5Copula *p_other = dynamic_cast<const Nelsen5Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen5Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen5Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen5Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen5Copula *Nelsen5Copula::clone() const { return new Nelsen5Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[max(4u^theta-u^{2theta}-2,0)]^{1/theta}=q, hence
 * with x=u^theta the quadratic x^2-4x+2+q^theta=0 whose admissible root is
 * x=2-sqrt(2-q^theta). Sampling needs no override: the conditional CDF of V
 * given U=u, u^{theta-1}(2-v^theta)*B^{(1-theta)/theta}, inverts through
 * v -> (2-v^theta)^{theta/(1-theta)} * B(v), i.e. a transcendental equation
 * in v for a general theta (the exponent theta/(1-theta) is not 1 except at
 * theta=1/2), so the base Rosenblatt inversion with the Brent conditional
 * quantile (method M6) is used.
 */
Point Nelsen5Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // q^theta, then the admissible root of x^2-4x+2+q^theta=0
  const Scalar qth = std::exp(theta_ * std::log1p(q - 1.0));
  const Scalar x = 2.0 - std::sqrt(2.0 - qth);
  return Point(2, std::exp(std::log(x) / theta_));
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF. With c=(1/theta)*P*B^{1/theta-2}, P=(1/theta-1)*Bu*Bv-Xu*Yv*B,
 * the chain rule gives ddc/du = c*(Pu/P+(1/theta-2)*Bu/B) and symmetrically
 * for ddc/dv.
 */
Point Nelsen5Copula::computeDDF(const Point &point) const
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
  const Scalar xu = theta_ * std::exp((theta_ - 1.0) * logU);
  const Scalar yv = theta_ * std::exp((theta_ - 1.0) * logV);
  const Scalar xuu = theta_ * (theta_ - 1.0) * std::exp((theta_ - 2.0) * logU);
  const Scalar yvv = theta_ * (theta_ - 1.0) * std::exp((theta_ - 2.0) * logV);
  const Scalar bu = xu * (2.0 - y);
  const Scalar bv = yv * (2.0 - x);
  const Scalar buv = -xu * yv;
  const Scalar b = 2.0 - (2.0 - x) * (2.0 - y);
  if (b < 0.0)
    return Point(2, 0.0);
  if (std::fabs(b) <= 1e-12)
    return Point(2, SpecFunc::Infinity);
  const Scalar oneOverTheta = 1.0 / theta_;
  const Scalar p = (oneOverTheta - 1.0) * bu * bv - xu * yv * b;
  const Scalar logB = std::log(b);
  const Scalar density = oneOverTheta * p * std::exp((oneOverTheta - 2.0) * logB);
  Point ddf(2);
  // Pu = (1/theta-1)*(Buu*Bv+Bu*Buv) - Xuu*Yv*B - Xu*Yv*Bu
  const Scalar pu = (oneOverTheta - 1.0) * (xuu * (2.0 - y) * bv + bu * buv) - xuu * yv * b - xu * yv * bu;
  const Scalar pv = (oneOverTheta - 1.0) * (yvv * (2.0 - x) * bu + bv * buv) - yvv * xu * b - xu * yv * bv;
  ddf[0] = (p > 0.0) ? density * (pu / p + (oneOverTheta - 2.0) * bu / b) : 0.0;
  ddf[1] = (p > 0.0) ? density * (pv / p + (oneOverTheta - 2.0) * bv / b) : 0.0;
  return ddf;
}

/* Get the PDF of the distribution */
Scalar Nelsen5Copula::computePDF(const Point &point) const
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
  const Scalar b = 2.0 - (2.0 - x) * (2.0 - y);
  if (b < 0.0)
    return 0.0;
  if (std::fabs(b) <= 1e-12)
    return SpecFunc::Infinity;
  const Scalar xu = theta_ * std::exp((theta_ - 1.0) * logU);
  const Scalar yv = theta_ * std::exp((theta_ - 1.0) * logV);
  const Scalar p = (1.0 / theta_ - 1.0) * xu * (2.0 - y) * yv * (2.0 - x) - xu * yv * b;
  return (1.0 / theta_) * p * std::exp((1.0 / theta_ - 2.0) * std::log(b));
}

/* Get the CDF of the distribution */
Scalar Nelsen5Copula::computeCDF(const Point &point) const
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
  const Scalar b = 2.0 - (2.0 - x) * (2.0 - y);
  if (b <= 0.0)
    return 0.0;
  return std::exp(std::log(b) / theta_);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen5Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u) = u^{theta-1}*(2-v^theta)*B^{(1-theta)/theta} with B=2-(2-u^theta)(2-v^theta)
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar x = std::exp(theta_ * logU);
  const Scalar y = std::exp(theta_ * logV);
  const Scalar b = 2.0 - (2.0 - x) * (2.0 - y);
  if (b <= 0.0)
    return 0.0;
  return std::exp((theta_ - 1.0) * logU) * (2.0 - y) * std::exp(((1.0 - theta_) / theta_) * std::log(b));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = log(2-t^theta)
 *
 * 2-t^theta is evaluated as 1-expm1(theta*log(t)) so that t close to 1 keeps
 * full precision.
 */
Scalar Nelsen5Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return std::log1p(-std::expm1(theta_ * std::log1p(t - 1.0)));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s) = (2-exp(s))^{1/theta}; the generator is bounded (phi maps ]0,1] onto
 * [0,log(2)]), so exp(s) cannot overflow.
 */
Scalar Nelsen5Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return std::exp(std::log(2.0 - std::exp(t)) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen5Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar tth = std::exp(theta_ * std::log1p(t - 1.0));
  return -theta_ * tth / (t * (2.0 - tth));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen5Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar tth = std::exp(theta_ * std::log1p(t - 1.0));
  const Scalar denominator = 2.0 - tth;
  return -theta_ * (theta_ - 1.0) * tth / (t * t * denominator) -
         theta_ * theta_ * tth * tth / (t * t * denominator * denominator);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen5Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen5Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 11: C_0=Pi is a limit as theta->0+, not attained (theta>0).
 */
Bool Nelsen5Copula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void Nelsen5Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen5Copula(parameter[0]);
}

Point Nelsen5Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen5Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen5Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0 && theta <= 0.5))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, 1/2], here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen5Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen5Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen5Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS