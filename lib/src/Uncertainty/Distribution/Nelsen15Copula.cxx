//                                               -*- C++ -*-
/**
 *  @brief The Nelsen15Copula distribution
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
#include "openturns/Nelsen15Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen15Copula)

static const Factory<Nelsen15Copula> Factory_Nelsen15Copula;

/* Default constructor */
Nelsen15Copula::Nelsen15Copula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("Nelsen15Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen15Copula::Nelsen15Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen15Copula");
  // We set the dimension of the Nelsen15Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen15Copula::operator==(const Nelsen15Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen15Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen15Copula *p_other = dynamic_cast<const Nelsen15Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen15Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen15Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen15Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen15Copula *Nelsen15Copula::clone() const { return new Nelsen15Copula(*this); }

/* Get the PDF of the distribution
 *
 * The density c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 is evaluated from the
 * logarithms of |phi'| and phi'' so that the endpoint singularities of the
 * generator (phi'(0+)=-inf, phi''(0+)=+inf) never produce an intermediate
 * overflow. Outside the support (1-u^theta)^2+(1-v^theta)^2>1 the CDF vanishes
 * and so does the density.
 */
Scalar Nelsen15Copula::computePDF(const Point &point) const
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
  if (psi <= 0.0)
    return 0.0;
  const Scalar theta = theta_;
  // log|phi'(t)|=log(theta)+(theta/2-1)*log(t)-log(2-t^theta)/2
  const Scalar logPhi1U =
      std::log(theta) + (0.5 * theta - 1.0) * std::log(u) - 0.5 * std::log(2.0 - std::pow(u, theta));
  const Scalar logPhi1V =
      std::log(theta) + (0.5 * theta - 1.0) * std::log(v) - 0.5 * std::log(2.0 - std::pow(v, theta));
  const Scalar logPhi1Psi =
      std::log(theta) + (0.5 * theta - 1.0) * std::log(psi) - 0.5 * std::log(2.0 - std::pow(psi, theta));
  // log(phi''(t))=log(theta)+(theta/2-2)*log(t)+log(2-theta-t^theta)-1.5*log(2-t^theta)
  const Scalar logPhi2Psi = std::log(theta) + (0.5 * theta - 2.0) * std::log(psi) +
                            std::log(2.0 - theta - std::pow(psi, theta)) - 1.5 * std::log(2.0 - std::pow(psi, theta));
  return std::exp(logPhi2Psi + logPhi1U + logPhi1V - 3.0 * logPhi1Psi);
}

/* Get the CDF of the distribution
 *
 * C(u,v)=[1-(1-u^theta)*sqrt(1-(1-v^theta)^2)-(1-v^theta)*sqrt(1-(1-u^theta)^2)]^{1/theta}
 * on the support (1-u^theta)^2+(1-v^theta)^2<=1 and 0 outside of it.
 */
Scalar Nelsen15Copula::computeCDF(const Point &point) const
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
  const Scalar theta = theta_;
  // 1-u^theta=-expm1(theta*log(u)) keeps the O(theta) increment near zero
  const Scalar a = -std::expm1(theta * std::log(u));
  const Scalar b = -std::expm1(theta * std::log(v));
  if (a * a + b * b > 1.0)
    return 0.0;
  const Scalar cosA = std::sqrt((1.0 - a) * (1.0 + a));
  const Scalar cosB = std::sqrt((1.0 - b) * (1.0 + b));
  const Scalar sinSum = a * cosB + b * cosA;
  // 1-sin(A+B) is evaluated from log1p near 1 and from
  // 2*log(cos(A+B))-log1p(sin(A+B)) when the bracket is small
  Scalar logBracket = 0.0;
  if (sinSum <= 0.5)
    logBracket = std::log1p(-sinSum);
  else
  {
    const Scalar denominator = cosA * cosB + a * b;
    if (!(denominator > 0.0))
      return 0.0;
    const Scalar cosSum = (1.0 - a * a - b * b) / denominator;
    if (!(cosSum > 0.0))
      return 0.0;
    logBracket = 2.0 * std::log(cosSum) - std::log1p(sinSum);
  }
  return std::exp(logBracket / theta);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1)
 *
 * F(v|u)=phi'(u)/phi'(C(u,v)) for the Archimedean generator
 * phi(t)=arcsin(1-t^theta).
 */
Scalar Nelsen15Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  const Scalar theta = theta_;
  // phi'(t)=-theta*t^{theta/2-1}/sqrt(2-t^theta): the ratio of two negative
  // quantities, evaluated from logarithms to avoid the endpoint singularities
  const Scalar logPhi1U =
      std::log(theta) + (0.5 * theta - 1.0) * std::log(u) - 0.5 * std::log(2.0 - std::pow(u, theta));
  Point conditioning(2);
  conditioning[0] = u;
  conditioning[1] = v;
  const Scalar psi = computeCDF(conditioning);
  if (psi <= 0.0)
    return 0.0;
  const Scalar logPhi1Psi =
      std::log(theta) + (0.5 * theta - 1.0) * std::log(psi) - 0.5 * std::log(2.0 - std::pow(psi, theta));
  return SpecFunc::Clip01(std::exp(logPhi1U - logPhi1Psi));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=arcsin(1-t^theta)
 *
 * The generator is not strict: phi(0)=pi/2. Its first derivative blows up at
 * t=0 as -theta*t^{theta/2-1}/sqrt(2), which is what makes the copula
 * absolutely continuous despite the non-strict generator.
 */
Scalar Nelsen15Copula::computeArchimedeanGenerator(const Scalar t) const
{
  if (t <= 0.0)
    return M_PI_2;
  if (t >= 1.0)
    return 0.0;
  return std::asin(-std::expm1(theta_ * std::log(t)));
}

/* Compute the inverse of the archimedean generator
 *
 * phi(t)=s gives t=(1-sin(s))^{1/theta}. The pseudo-inverse cutoff
 * phi^{[-1]}(s)=0 for s>=phi(0)=pi/2 is what turns the printed table
 * expression into a genuine copula.
 */
Scalar Nelsen15Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (t >= M_PI_2)
    return 0.0;
  if (t <= 0.0)
    return 1.0;
  // 1-sin(t) through cos(t)^2/(1+sin(t)): sin(t) rounds to one near pi/2
  const Scalar sinT = std::sin(t);
  const Scalar logOneMinusSin = (t > M_PI_4) ? 2.0 * std::log(std::cos(t)) - std::log1p(sinT) : std::log1p(-sinT);
  return std::exp(logOneMinusSin / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  if (t <= 0.0)
    return -SpecFunc::Infinity;
  if (t >= 1.0)
    return -theta_;
  return -theta_ * std::pow(t, 0.5 * theta_ - 1.0) / std::sqrt(2.0 - std::pow(t, theta_));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  if (t <= 0.0)
    return SpecFunc::Infinity;
  if (t >= 1.0)
    return theta_ * (1.0 - theta_); // phi''(1)=theta*(1-theta)
  const Scalar x = std::pow(t, theta_);
  return theta_ * std::pow(t, 0.5 * theta_ - 2.0) * (2.0 - theta_ - x) / std::pow(2.0 - x, 1.5);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen15Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen15Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * The independence copula Pi is only the limiting case theta->0+, no theta in
 * ]0,1] gives C=uv.
 */
Bool Nelsen15Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is not strict, phi(0)=pi/2<+infty, but phi'(0+)=-infinity, so
 * the copula is absolutely continuous (Nelsen's Example 4.6(a)).
 */
Bool Nelsen15Copula::isContinuous() const { return true; }

/* Parameters value accessors */
void Nelsen15Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen15Copula(parameter[0]);
}

Point Nelsen15Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen15Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen15Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0 && theta <= 1.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0,1], here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen15Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen15Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen15Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS