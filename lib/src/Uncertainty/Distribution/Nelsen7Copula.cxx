//                                               -*- C++ -*-
/**
 *  @brief The Nelsen7Copula distribution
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
#include "openturns/Nelsen7Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen7Copula)

static const Factory<Nelsen7Copula> Factory_Nelsen7Copula;

namespace
{

/** log of the generator argument A(t)=1-ln(t), cancellation-free near t=1 */
Scalar logGeneratorA(const Scalar t)
{
  // A-1=-ln(t)=-log1p(t-1) so that t close to 1 keeps full precision
  return std::log1p(-std::log1p(t - 1.0));
}

} // namespace

/* Default constructor */
Nelsen7Copula::Nelsen7Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen7Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen7Copula::Nelsen7Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen7Copula");
  // We set the dimension of the Nelsen7Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen7Copula::operator==(const Nelsen7Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen7Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen7Copula *p_other = dynamic_cast<const Nelsen7Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen7Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen7Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen7Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen7Copula *Nelsen7Copula::clone() const { return new Nelsen7Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[1+(2*(1-ln u)^theta-1)^{1/theta}]^{-1}=q, hence
 * (1-ln u)^theta=((1-ln q)^theta+1)/2 and u=exp(1-((1-ln q)^theta+1)/2)^{1/theta}).
 * Sampling needs no override: the conditional CDF of V given U=u mixes v and
 * (1-ln v) through (1-ln v)^theta inside the sum, so F(v|u)=p is not
 * invertible in closed form; the base Rosenblatt inversion with the Brent
 * conditional quantile (method M6) is used.
 */
Point Nelsen7Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // (1-ln q)^theta, then ((1-ln q)^theta+1)/2 to the power 1/theta
  const Scalar logA = std::log1p(-std::log1p(q - 1.0));
  const Scalar logE = theta_ * logA;
  const Scalar logM = std::log1p(std::exp(logE)) - std::log(2.0);
  const Scalar A = std::exp(logM / theta_);
  return Point(2, std::exp(1.0 - A));
}

/* Get the PDF of the distribution
 *
 * The density is evaluated through logarithmic derivative ratios so that the
 * large generator powers cancel before exponentiation.
 */
Scalar Nelsen7Copula::computePDF(const Point &point) const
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
  const Scalar psi = computeCDF(point);
  const Scalar logApsi = logGeneratorA(psi);
  const Scalar logQOverP = -std::log(psi) - logApsi + std::log(std::exp(logApsi) + theta_ - 1.0);
  const Scalar logRatioU = std::log(psi / u) + (theta_ - 1.0) * (logGeneratorA(u) - logApsi);
  const Scalar logRatioV = std::log(psi / v) + (theta_ - 1.0) * (logGeneratorA(v) - logApsi);
  return std::exp(logQOverP + logRatioU + logRatioV);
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
Point Nelsen7Copula::computeDDF(const Point &point) const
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
  const Scalar psi = computeCDF(point);
  const Scalar density = computePDF(point);
  const Scalar logApsi = logGeneratorA(psi);
  const Scalar Apsi = std::exp(logApsi);
  // Q/P=-(Apsi+theta-1)/(psi*Apsi),
  // R/Q=-(2*Apsi^2+3*(theta-1)*Apsi+(theta-1)*(theta-2))/(psi*Apsi*(Apsi+theta-1))
  const Scalar QOverP = -(Apsi + theta_ - 1.0) / (psi * Apsi);
  const Scalar polynomial = 2.0 * Apsi * Apsi + 3.0 * (theta_ - 1.0) * Apsi + (theta_ - 1.0) * (theta_ - 2.0);
  const Scalar ROverQ = -polynomial / (psi * Apsi * (Apsi + theta_ - 1.0));
  const Scalar Au = std::exp(logGeneratorA(u));
  const Scalar Av = std::exp(logGeneratorA(v));
  const Scalar ratioU = std::exp(std::log(psi / u) + (theta_ - 1.0) * (logGeneratorA(u) - logApsi));
  const Scalar ratioV = std::exp(std::log(psi / v) + (theta_ - 1.0) * (logGeneratorA(v) - logApsi));
  const Scalar commonRatio = ROverQ - 3.0 * QOverP;
  Point ddf(2);
  ddf[0] = density * (commonRatio * ratioU - (Au + theta_ - 1.0) / (u * Au));
  ddf[1] = density * (commonRatio * ratioV - (Av + theta_ - 1.0) / (v * Av));
  return ddf;
}

/* Get the CDF of the distribution */
Scalar Nelsen7Copula::computeCDF(const Point &point) const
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
  // C=exp(1-W) with W=(A^theta+B^theta-1)^{1/theta}, A=1-ln(u), B=1-ln(v)
  const Scalar logA = logGeneratorA(u);
  const Scalar logB = logGeneratorA(v);
  const Scalar SA = std::exp(theta_ * logA);
  const Scalar SB = std::exp(theta_ * logB);
  const Scalar logS = std::log(SA + SB - 1.0);
  const Scalar W = std::exp(logS / theta_);
  return std::exp(1.0 - W);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen7Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=A^{theta-1}*S^{(1-theta)/theta}*exp(1-W)/u with A=1-ln(u),
  // S=A^theta+B^theta-1, B=1-ln(v), W=S^{1/theta}
  const Scalar logA = logGeneratorA(u);
  const Scalar logB = logGeneratorA(v);
  const Scalar SA = std::exp(theta_ * logA);
  const Scalar SB = std::exp(theta_ * logB);
  const Scalar logS = std::log(SA + SB - 1.0);
  const Scalar W = std::exp(logS / theta_);
  const Scalar logF = (theta_ - 1.0) * logA + ((1.0 - theta_) / theta_) * logS + (1.0 - W) - std::log(u);
  return std::exp(logF);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(1-ln t)^theta-1
 *
 * (1-ln t)^theta is evaluated as exp(theta*log1p(-log1p(t-1))) so that t close
 * to 1 keeps full precision.
 */
Scalar Nelsen7Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return std::expm1(theta_ * logGeneratorA(t));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=exp(1-(1+s)^{1/theta}).
 */
Scalar Nelsen7Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return std::exp(1.0 - std::exp(std::log1p(t) / theta_));
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen7Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::exp(-std::log(t) + (theta_ - 1.0) * logGeneratorA(t));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen7Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logA = logGeneratorA(t);
  const Scalar A = std::exp(logA);
  return theta_ * std::exp(-2.0 * std::log(t) + (theta_ - 2.0) * logA) * (A + theta_ - 1.0);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen7Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar logA = logGeneratorA(t);
  const Scalar A = std::exp(logA);
  const Scalar polynomial = 2.0 * A * A + 3.0 * (theta_ - 1.0) * A + (theta_ - 1.0) * (theta_ - 2.0);
  return -theta_ * std::exp(-3.0 * std::log(t) + (theta_ - 3.0) * logA) * polynomial;
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen7Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen7Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 13: C_1=Pi, attained at theta=1.
 */
Bool Nelsen7Copula::hasIndependentCopula() const { return (theta_ == 1.0); }

/* Parameters value accessors */
void Nelsen7Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen7Copula(parameter[0]);
}

Point Nelsen7Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen7Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen7Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen7Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen7Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen7Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS