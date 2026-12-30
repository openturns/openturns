//                                               -*- C++ -*-
/**
 *  @brief The Nelsen13Copula distribution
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
#include "openturns/Nelsen13Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen13Copula)

static const Factory<Nelsen13Copula> Factory_Nelsen13Copula;

/* Default constructor */
Nelsen13Copula::Nelsen13Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen13Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen13Copula::Nelsen13Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen13Copula");
  // We set the dimension of the Nelsen13Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen13Copula::operator==(const Nelsen13Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen13Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen13Copula *p_other = dynamic_cast<const Nelsen13Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen13Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen13Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen13Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen13Copula *Nelsen13Copula::clone() const { return new Nelsen13Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=theta/log(2*exp(theta/u)-exp(theta))=q gives
 * 2*exp(theta/u)=exp(theta)+exp(theta/q), hence u=theta/log((exp(theta)+
 * exp(theta/q))/2). The logarithm of a sum of exponentials is evaluated with the
 * max-shift trick so that theta/q, which explodes as q->0, never overflows.
 * Sampling needs no override: the conditional CDF of V given U=u is not
 * invertible in closed form; the base Rosenblatt inversion with the Brent
 * conditional quantile (method M6) is used.
 */
Point Nelsen13Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // u=theta/log((exp(theta)+exp(theta/q))/2); the max shift keeps exp(theta/q)
  // finite when q is tiny
  const Scalar A = theta_;
  const Scalar B = theta_ / q;
  const Scalar M = std::max(A, B);
  const Scalar L = M + std::log((std::exp(A - M) + std::exp(B - M)) / 2.0);
  return Point(2, theta_ / L);
}

/* Get the PDF of the distribution
 *
 * The generator exp(theta/t) overflows the double precision range for
 * t<theta/709, so the product form of the density would produce inf/inf there.
 * Below the guard threshold theta/min(u,v)>200 the density is returned as 0:
 * the exact density is <exp(-200)<1e-86 there, far below any tolerance.
 */
Scalar Nelsen13Copula::computePDF(const Point &point) const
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
  if ((theta_ / u > 200.0) || (theta_ / v > 200.0))
    return 0.0;
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with psi=phi^{-1}(S)
  const Scalar psi =
      computeInverseArchimedeanGenerator(computeArchimedeanGenerator(u) + computeArchimedeanGenerator(v));
  const Scalar P = computeArchimedeanGeneratorDerivative(psi);
  const Scalar Q = computeArchimedeanGeneratorSecondDerivative(psi);
  return -Q * computeArchimedeanGeneratorDerivative(u) * computeArchimedeanGeneratorDerivative(v) / (P * P * P);
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF. With c=-Q*pu*pv/P^3, P=phi'(psi), Q=phi''(psi), the product rule
 * gives dc/du=-R*psu*pu*pv/P^3-Q*phi2u*pv/P^3+3*Q^2*psu*pu*pv/P^4, where
 * psu=pu/P is the derivative of psi along u and phi2u=phi''(u); dc/dv is
 * symmetric. As in computePDF, the density vanishes below the overflow guard
 * threshold theta/min(u,v)>200.
 */
Point Nelsen13Copula::computeDDF(const Point &point) const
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
  if ((theta_ / u > 200.0) || (theta_ / v > 200.0))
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
Scalar Nelsen13Copula::computeCDF(const Point &point) const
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
  // C=theta/log(exp(theta/u)+exp(theta/v)-exp(theta)): the sum of exponentials
  // is evaluated with the max-shift trick, so log(exp(a)+exp(b)-exp(theta))=
  // M+log(exp(a-M)+exp(b-M)-exp(theta-M)) stays finite as a=theta/u explodes
  const Scalar A = theta_ / u;
  const Scalar B = theta_ / v;
  const Scalar M = std::max(A, B);
  const Scalar L = M + std::log(std::exp(A - M) + std::exp(B - M) - std::exp(theta_ - M));
  return theta_ / L;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen13Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=dC/du=theta^2*exp(theta/u)/(u^2*(exp(theta/u)+exp(theta/v)-exp(theta))
  // *log(...)^2); dividing the numerator and the exponential sum by exp(max)
  // keeps every exponential argument <=0
  const Scalar A = theta_ / u;
  const Scalar B = theta_ / v;
  const Scalar M = std::max(A, B);
  const Scalar X = std::exp(A - M) + std::exp(B - M) - std::exp(theta_ - M);
  const Scalar L = M + std::log(X);
  return theta_ * theta_ * std::exp(A - M) / (u * u * X * L * L);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(theta/t)-exp(theta)
 *
 * exp(theta/t) overflows for t<theta/709: the exponent is capped at 200, which
 * keeps every product of three generator derivatives below DBL_MAX (exp(200)^3
 * ~ 4e260) while leaving phi unchanged on the region where the density is
 * non-negligible.
 */
Scalar Nelsen13Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return std::exp(std::min(theta_ / t, 200.0)) - std::exp(theta_);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=theta/log(s+exp(theta)).
 */
Scalar Nelsen13Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return theta_ / std::log(t + std::exp(theta_));
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::exp(std::min(theta_ / t, 200.0)) / (t * t);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return theta_ * (2.0 * t + theta_) * std::exp(std::min(theta_ / t, 200.0)) / (t * t * t * t);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  return -theta_ * (6.0 * t * t + 6.0 * theta_ * t + theta_ * theta_) * std::exp(std::min(theta_ / t, 200.0)) /
         (t * t * t * t * t * t);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen13Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen13Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 19: C_0=Pi/(Sigma-Pi) and C_inf=M; theta=0 is not admissible,
 * so no theta gives C=uv.
 */
Bool Nelsen13Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is strict for every admissible theta>0, so the copula is
 * absolutely continuous.
 */
Bool Nelsen13Copula::isContinuous() const { return theta_ > 0.0; }

/* Parameters value accessors */
void Nelsen13Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen13Copula(parameter[0]);
}

Point Nelsen13Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen13Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen13Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, +inf[, here theta=" << theta;
  if (theta != theta_)
    theta_ = theta;
}

/* Theta accessor */
Scalar Nelsen13Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen13Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen13Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS