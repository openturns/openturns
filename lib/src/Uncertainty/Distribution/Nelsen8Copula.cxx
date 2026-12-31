//                                               -*- C++ -*-
/**
 *  @brief The Nelsen8Copula distribution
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
#include "openturns/Nelsen8Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen8Copula)

static const Factory<Nelsen8Copula> Factory_Nelsen8Copula;

/* Default constructor */
Nelsen8Copula::Nelsen8Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen8Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen8Copula::Nelsen8Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen8Copula");
  // We set the dimension of the Nelsen8Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen8Copula::operator==(const Nelsen8Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen8Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen8Copula *p_other = dynamic_cast<const Nelsen8Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen8Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen8Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen8Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen8Copula *Nelsen8Copula::clone() const { return new Nelsen8Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[1+2^{1/theta}*(u^(-1/theta)-1)]^{-theta}=q, hence
 * u^(-1/theta)-1=(q^(-1/theta)-1)/2^{1/theta} and u=(1+A)^{-theta} with
 * A=expm1(-(log(q)+log(2))/theta). Sampling needs no override: the conditional
 * CDF of V given U=u mixes v and (1-v^{1/theta}) and is not invertible in
 * closed form; the base Rosenblatt inversion with the Brent conditional quantile
 * (method M6) is used.
 */
Point Nelsen8Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // A=(q^{-1/theta}-1)/2^{1/theta}, evaluated with expm1 and log
  const Scalar Lq = std::log1p(q - 1.0);
  const Scalar A = std::expm1(-Lq / theta_) * std::exp(-std::log(2.0) / theta_);
  return Point(2, std::exp(-theta_ * std::log1p(A)));
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF. With c=-Q*pu*pv/P^3, P=phi'(psi), Q=phi''(psi), the product rule
 * gives dc/du=-R*psu*pu*pv/P^3-Q*phi2u*pv/P^3+3*Q^2*psu*pu*pv/P^4, where
 * psu=pu/P is the derivative of psi along u and phi2u=phi''(u); dc/dv is
 * symmetric.
 */
Point Nelsen8Copula::computeDDF(const Point &point) const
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
  const Scalar s = computeArchimedeanGenerator(u) + computeArchimedeanGenerator(v);
  const Scalar psi = computeInverseArchimedeanGenerator(s);
  const Scalar P = computeArchimedeanGeneratorDerivative(psi);
  const Scalar Q = computeArchimedeanGeneratorSecondDerivative(psi);
  const Scalar R = computeArchimedeanGeneratorThirdDerivative(psi);
  const Scalar pu = computeArchimedeanGeneratorDerivative(u);
  const Scalar pv = computeArchimedeanGeneratorDerivative(v);
  const Scalar phi2u = computeArchimedeanGeneratorSecondDerivative(u);
  const Scalar phi2v = computeArchimedeanGeneratorSecondDerivative(v);
  const Scalar psu = pu / P;
  const Scalar psv = pv / P;
  const Scalar P3 = P * P * P;
  const Scalar P4 = P3 * P;
  Point ddf(2);
  ddf[0] = (-R * psu * pu * pv / P3) + (-Q * phi2u * pv / P3) + (3.0 * Q * Q * psu * pu * pv / P4);
  ddf[1] = (-R * psv * pu * pv / P3) + (-Q * phi2v * pu / P3) + (3.0 * Q * Q * psv * pu * pv / P4);
  return ddf;
}

/* Get the CDF of the distribution */
Scalar Nelsen8Copula::computeCDF(const Point &point) const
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
  // C=[1+(g^theta+h^theta)^{1/theta}]^{-theta} with g=u^(-1/theta)-1,
  // h=v^(-1/theta)-1
  const Scalar g = std::expm1(-std::log1p(u - 1.0) / theta_);
  const Scalar h = std::expm1(-std::log1p(v - 1.0) / theta_);
  const Scalar logS = SpecFunc::LogSumExp(theta_ * std::log(g), theta_ * std::log(h));
  const Scalar W = std::exp(logS / theta_);
  return std::exp(-theta_ * std::log1p(W));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen8Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=v^2*(1-u^{1/theta})^{theta-1}*((uv)^{1/theta}+W)^{-theta-1}*
  // W0^{(1-theta)/theta} with W0=u(1-v^{1/theta})^theta+v(1-u^{1/theta})^theta
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar du = 1.0 - std::exp(logU / theta_);
  const Scalar dv = 1.0 - std::exp(logV / theta_);
  const Scalar logW0 = SpecFunc::LogSumExp(std::log(u) + theta_ * std::log(dv), std::log(v) + theta_ * std::log(du));
  const Scalar W = std::exp(logW0 / theta_);
  const Scalar logF = 2.0 * std::log(v) + (theta_ - 1.0) * std::log(du) -
                      (theta_ + 1.0) * std::log(std::exp((logU + logV) / theta_) + W) +
                      ((1.0 - theta_) / theta_) * logW0;
  return std::exp(logF);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(t^(-1/theta)-1)^theta
 *
 * t^(-1/theta)-1 is evaluated with expm1 so that t close to 1 keeps full
 * precision.
 */
Scalar Nelsen8Copula::computeArchimedeanGenerator(const Scalar t) const
{
  const Scalar g = std::expm1(-std::log1p(t - 1.0) / theta_);
  return std::exp(theta_ * std::log(g));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=(1+s^{1/theta})^{-theta}.
 */
Scalar Nelsen8Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return std::exp(-theta_ * std::log1p(std::exp(std::log(t) / theta_)));
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen8Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar d = -std::expm1(std::log1p(t - 1.0) / theta_);
  return -std::exp((theta_ - 1.0) * std::log(d) - 2.0 * std::log1p(t - 1.0));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen8Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar x = std::exp(logT / theta_);
  const Scalar d = -std::expm1(logT / theta_);
  const Scalar polynomial = (theta_ + 1.0) * x * x - (3.0 * theta_ + 1.0) * x + 2.0 * theta_;
  return std::exp((theta_ - 3.0) * std::log(d)) * polynomial / (theta_ * std::exp(3.0 * logT));
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen8Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar x = std::exp(logT / theta_);
  const Scalar d = -std::expm1(logT / theta_);
  const Scalar polynomial = -(2.0 * theta_ * theta_ + 3.0 * theta_ + 1.0) * x * x +
                            (7.0 * theta_ * theta_ + 6.0 * theta_ - 1.0) * x - 6.0 * theta_ * theta_;
  return std::exp((theta_ - 3.0) * std::log(d)) * polynomial / (theta_ * theta_ * std::exp(4.0 * logT));
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen8Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  result(0, 1) = 2.0 - std::exp(std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen8Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 1/2
  CorrelationMatrix result(getDimension());
  result(0, 1) = 0.5;
  result(1, 0) = 0.5;
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 14: C_1=Pi/(Sigma-Pi) and C_inf=M; no theta gives C=uv.
 */
Bool Nelsen8Copula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void Nelsen8Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen8Copula(parameter[0]);
}

Point Nelsen8Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen8Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen8Copula::setTheta(const Scalar theta)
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
Scalar Nelsen8Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen8Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen8Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS