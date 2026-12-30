//                                               -*- C++ -*-
/**
 *  @brief The Nelsen11Copula distribution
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
#include "openturns/Nelsen11Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen11Copula)

static const Factory<Nelsen11Copula> Factory_Nelsen11Copula;

/* Default constructor */
Nelsen11Copula::Nelsen11Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen11Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen11Copula::Nelsen11Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen11Copula");
  // We set the dimension of the Nelsen11Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen11Copula::operator==(const Nelsen11Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen11Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen11Copula *p_other = dynamic_cast<const Nelsen11Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen11Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen11Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen11Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen11Copula *Nelsen11Copula::clone() const { return new Nelsen11Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=(1+A(u)^2/A1)^{-1/theta}-1=q with A(t)=(1+t)^{-theta}-1
 * and A1=2^{-theta}-1 gives A(u)^2=A1*((1+q)^{-theta}-1), hence
 * (1+u)^{-theta}=1+sign(A1)*sqrt(A1*x) and u=(1+sign(A1)*sqrt(A1*x))^{-1/theta}-1
 * with x=(1+q)^{-theta}-1. The argument of the outer power is bounded away
 * from 0 by 2^{-theta}, so no cancellation occurs. Sampling needs no override:
 * the conditional CDF of V given U=u is not invertible in closed form; the base
 * Rosenblatt inversion with the Brent conditional quantile (method M6) is used.
 */
Point Nelsen11Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  const Scalar A1 = std::expm1(-theta_ * std::log(2.0));
  const Scalar x = std::expm1(-theta_ * std::log1p(q));
  const Scalar signA1 = (A1 < 0.0) ? -1.0 : 1.0;
  const Scalar oneMinus = 1.0 + signA1 * std::sqrt(A1 * x);
  return Point(2, std::exp(-std::log(oneMinus) / theta_) - 1.0);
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
Point Nelsen11Copula::computeDDF(const Point &point) const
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
Scalar Nelsen11Copula::computeCDF(const Point &point) const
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
  // C=(1+x)^{-1/theta}-1 with x=A(u)*A(v)/A1; the power is evaluated in log
  // space, C=expm1(-log1p(x)/theta), to keep full precision for x tiny
  const Scalar A1 = std::expm1(-theta_ * std::log(2.0));
  const Scalar Au = std::expm1(-theta_ * std::log1p(u));
  const Scalar Av = std::expm1(-theta_ * std::log1p(v));
  const Scalar x = Au * Av / A1;
  return std::expm1(-std::log1p(x) / theta_);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen11Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=dC/du=(1+x)^{-(theta+1)/theta}*(1+u)^{-theta-1}*A(v)/A1 with
  // x=A(u)*A(v)/A1; the power of (1+x) is evaluated in log space
  const Scalar A1 = std::expm1(-theta_ * std::log(2.0));
  const Scalar Au = std::expm1(-theta_ * std::log1p(u));
  const Scalar Av = std::expm1(-theta_ * std::log1p(v));
  const Scalar x = Au * Av / A1;
  const Scalar logOnePlusX = std::log1p(x);
  return std::exp(-(theta_ + 1.0) / theta_ * logOnePlusX) * std::exp(-(theta_ + 1.0) * std::log1p(u)) * Av / A1;
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=-log(((1+t)^{-theta}-1)/(2^{-theta}-1))
 *
 * A(t)=(1+t)^{-theta}-1 is evaluated with expm1 so that t close to 0 keeps
 * full precision; A1=2^{-theta}-1 shares the same evaluation.
 */
Scalar Nelsen11Copula::computeArchimedeanGenerator(const Scalar t) const
{
  const Scalar A1 = std::expm1(-theta_ * std::log(2.0));
  const Scalar A = std::expm1(-theta_ * std::log1p(t));
  return -std::log(A / A1);
}

/* Compute the inverse of the archimedean generator
 *
 * phi(t)=s gives A(t)=A1*exp(-s), hence (1+t)^{-theta}=1+A1*exp(-s) and
 * t=(1+A1*exp(-s))^{-1/theta}-1.
 */
Scalar Nelsen11Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  const Scalar A1 = std::expm1(-theta_ * std::log(2.0));
  return std::exp(-std::log1p(A1 * std::exp(-t)) / theta_) - 1.0;
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen11Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  // phi'(t)=-theta/((1+t)*((1+t)^theta-1))
  return -theta_ / ((1.0 + t) * std::expm1(theta_ * std::log1p(t)));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen11Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar B = std::expm1(theta_ * std::log1p(t));
  return theta_ * (theta_ + (theta_ + 1.0) * B) / ((1.0 + t) * (1.0 + t) * B * B);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen11Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar B = std::expm1(theta_ * std::log1p(t));
  const Scalar coef =
      2.0 * theta_ * theta_ + 3.0 * theta_ * (theta_ + 1.0) * B + B * B * (theta_ * theta_ + 3.0 * theta_ + 2.0);
  return -theta_ * coef / ((1.0 + t) * (1.0 + t) * (1.0 + t) * B * B * B);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen11Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen11Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 17: C_{-1}=Pi, attained exactly at theta=-1.
 */
Bool Nelsen11Copula::hasIndependentCopula() const { return theta_ == -1.0; }

/* Tell if the distribution is continuous
 *
 * The generator is strict (phi(0)=+infinity), so the copula is absolutely
 * continuous.
 */
Bool Nelsen11Copula::isContinuous() const { return true; }

/* Parameters value accessors */
void Nelsen11Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen11Copula(parameter[0]);
}

Point Nelsen11Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen11Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen11Copula::setTheta(const Scalar theta)
{
  if (std::isnan(theta) || theta == 0.0)
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]-inf,+inf]\\{0}, here theta=" << theta;
  if (theta != theta_)
    theta_ = theta;
}

/* Theta accessor */
Scalar Nelsen11Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen11Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen11Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS