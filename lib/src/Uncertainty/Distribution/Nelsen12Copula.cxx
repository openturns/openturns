//                                               -*- C++ -*-
/**
 *  @brief The Nelsen12Copula distribution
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
#include "openturns/Nelsen12Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen12Copula)

static const Factory<Nelsen12Copula> Factory_Nelsen12Copula;

namespace
{

/** Log-sum-exp of two logs, evaluated in the max-shifted form */
Scalar Nelsen12CopulaLogSumExp2(const Scalar la, const Scalar lb)
{
  const Scalar m = std::max(la, lb);
  return m + std::log1p(std::exp(-std::fabs(la - lb)));
}

} // namespace

/* Default constructor */
Nelsen12Copula::Nelsen12Copula() : ArchimedeanCopula(), theta_(2.0)
{
  setName("Nelsen12Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen12Copula::Nelsen12Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen12Copula");
  // We set the dimension of the Nelsen12Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen12Copula::operator==(const Nelsen12Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen12Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen12Copula *p_other = dynamic_cast<const Nelsen12Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen12Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen12Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen12Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen12Copula *Nelsen12Copula::clone() const { return new Nelsen12Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=max(1+theta/log(S),0) with S=2*exp(theta/(u-1))
 * gives log(S)=theta/(q-1), hence theta/(u-1)=theta/(q-1)-log(2) and
 * u=1+theta*(q-1)/(theta-(q-1)*log(2)). Sampling needs no override: the
 * conditional CDF of V given U=u involves log(S) with S depending on both u
 * and v and is not invertible in closed form; the base Rosenblatt inversion
 * with the Brent conditional quantile (method M6) is used.
 */
Point Nelsen12Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // u=1+theta*(q-1)/(theta-(q-1)*log(2)); the denominator is theta+log(2)
  // when q->0, so no cancellation occurs for q in ]0,1[
  const Scalar D = theta_ - (q - 1.0) * std::log(2.0);
  return Point(2, 1.0 + theta_ * (q - 1.0) / D);
}

/* Get the PDF of the distribution */
Scalar Nelsen12Copula::computePDF(const Point &point) const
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
  // log S = log(exp(theta/(u-1)) + exp(theta/(v-1))), evaluated without
  // underflow; the clip curve is S=exp(-theta), i.e. log S = -theta
  const Scalar logS = Nelsen12CopulaLogSumExp2(theta_ / (u - 1.0), theta_ / (v - 1.0));
  const Scalar delta = logS + theta_;
  // Relative tolerance on S/exp(-theta)=exp(delta): the Rosenblatt sampler
  // lands on the singular curve within a few 1e-12 in relative terms
  if (std::fabs(std::expm1(delta)) <= 1.0e-10)
    return SpecFunc::Infinity;
  if (delta >= 0.0)
    return 0.0;
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with psi=1+theta/log(S).
  // Every factor is evaluated through its logarithm so that exp(theta/(t-1))
  // underflowing individually does not produce 0/0.
  const Scalar Dpsi = theta_ / logS;
  const Scalar psi = 1.0 + Dpsi;
  const Scalar logPhi2 = std::log(theta_) + std::log(2.0 * psi + theta_ - 2.0) + logS - 4.0 * std::log(-Dpsi);
  const Scalar logPu = std::log(theta_) + theta_ / (u - 1.0) - 2.0 * std::log(1.0 - u);
  const Scalar logPv = std::log(theta_) + theta_ / (v - 1.0) - 2.0 * std::log(1.0 - v);
  const Scalar logPpsi = std::log(theta_) + logS - 2.0 * std::log(-Dpsi);
  return std::exp(logPhi2 + logPu + logPv - 3.0 * logPpsi);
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
Point Nelsen12Copula::computeDDF(const Point &point) const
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
  const Scalar logS = Nelsen12CopulaLogSumExp2(theta_ / (u - 1.0), theta_ / (v - 1.0));
  const Scalar delta = logS + theta_;
  if (std::fabs(std::expm1(delta)) <= 1.0e-10)
    return Point(2, SpecFunc::Infinity);
  if (delta >= 0.0)
    return Point(2, 0.0);
  const Scalar Du = u - 1.0;
  const Scalar Dv = v - 1.0;
  const Scalar Dpsi = theta_ / logS;
  const Scalar psi = 1.0 + Dpsi;
  const Scalar logPhi2 = std::log(theta_) + std::log(2.0 * psi + theta_ - 2.0) + logS - 4.0 * std::log(-Dpsi);
  const Scalar logPu = std::log(theta_) + theta_ / Du - 2.0 * std::log(-Du);
  const Scalar logPv = std::log(theta_) + theta_ / Dv - 2.0 * std::log(-Dv);
  const Scalar logPpsi = std::log(theta_) + logS - 2.0 * std::log(-Dpsi);
  const Scalar density = std::exp(logPhi2 + logPu + logPv - 3.0 * logPpsi);
  // logarithmic derivatives of the density factors, using
  // Q/P = -(theta+2D)/D^2 and R/Q = -(theta^2+6theta D+6D^2)/(D^2(theta+2D))
  const Scalar QoverPpsi = -(theta_ + 2.0 * Dpsi) / (Dpsi * Dpsi);
  const Scalar RoverQpsi =
      -(theta_ * theta_ + 6.0 * theta_ * Dpsi + 6.0 * Dpsi * Dpsi) / (Dpsi * Dpsi * (theta_ + 2.0 * Dpsi));
  const Scalar ratioPu = std::exp(theta_ / Du - logS) * (Dpsi * Dpsi) / (Du * Du);
  const Scalar ratioPv = std::exp(theta_ / Dv - logS) * (Dpsi * Dpsi) / (Dv * Dv);
  const Scalar dlogcdu = (RoverQpsi - 3.0 * QoverPpsi) * ratioPu - (theta_ + 2.0 * Du) / (Du * Du);
  const Scalar dlogcdv = (RoverQpsi - 3.0 * QoverPpsi) * ratioPv - (theta_ + 2.0 * Dv) / (Dv * Dv);
  Point ddf(2);
  ddf[0] = density * dlogcdu;
  ddf[1] = density * dlogcdv;
  return ddf;
}

/* Get the CDF of the distribution */
Scalar Nelsen12Copula::computeCDF(const Point &point) const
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
  // C=max(1+theta/log(S),0); log(S) is evaluated without underflow
  const Scalar logS = Nelsen12CopulaLogSumExp2(theta_ / (u - 1.0), theta_ / (v - 1.0));
  const Scalar B = 1.0 + theta_ / logS;
  if (B <= 0.0)
    return 0.0;
  return B;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen12Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=dC/du=theta^2*exp(theta/(u-1))/((u-1)^2*S*log(S)^2) in the
  // support S<exp(-theta) and 0 in the clip region; evaluated in log space
  const Scalar Du = u - 1.0;
  const Scalar logS = Nelsen12CopulaLogSumExp2(theta_ / Du, theta_ / (v - 1.0));
  if (logS > -theta_)
    return 0.0;
  const Scalar logF =
      2.0 * std::log(theta_) + theta_ / Du - 2.0 * std::log(-Du) - logS - 2.0 * std::log(-logS);
  return SpecFunc::Clip01(std::exp(logF));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(theta/(t-1))
 *
 * The exponent theta/(t-1) is negative on ]0,1[ so the exponential underflows
 * gracefully to 0 as t->1; no cancellation occurs.
 */
Scalar Nelsen12Copula::computeArchimedeanGenerator(const Scalar t) const { return std::exp(theta_ / (t - 1.0)); }

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=1+theta/log(s).
 */
Scalar Nelsen12Copula::computeInverseArchimedeanGenerator(const Scalar t) const { return 1.0 + theta_ / std::log(t); }

/* Compute the derivative of the archimedean generator */
Scalar Nelsen12Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar E = std::exp(theta_ / (t - 1.0));
  return -theta_ * E / ((t - 1.0) * (t - 1.0));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen12Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar E = std::exp(theta_ / (t - 1.0));
  const Scalar D = t - 1.0;
  return theta_ * (2.0 * t + theta_ - 2.0) * E / (D * D * D * D);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen12Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar E = std::exp(theta_ / (t - 1.0));
  const Scalar D = t - 1.0;
  return -theta_ * (theta_ * theta_ + 6.0 * theta_ * D + 6.0 * D * D) * E / (D * D * D * D * D * D);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen12Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 1: C(u,1-u)~u as u->1, since 1+theta/log(2*exp(theta/(u-1)))
  // behaves like u up to o(1-u)
  CorrelationMatrix result(getDimension());
  result(0, 1) = 1.0;
  result(1, 0) = result(0, 1);
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen12Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0: the clip region C=0 touches the origin
  CorrelationMatrix result(getDimension());
  return result;
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix Nelsen12Copula::getKendallTau() const
{
  // tau=1+4*int_0^1 phi/phi' dt with phi/phi'=-(t-1)^2/theta, hence
  // tau=1-4/(3*theta); the base numerical evaluation integrates the density
  // across the clip region and the singular curve and is wrong here
  CorrelationMatrix tau(2);
  tau(0, 1) = 1.0 - 4.0 / (3.0 * theta_);
  return tau;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 18: only the limit theta->+infinity gives M; no theta gives
 * C=uv.
 */
Bool Nelsen12Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is not strict (phi(0)=exp(-theta)<+infinity): the copula has
 * a singular component on the clip curve S=exp(-theta).
 */
Bool Nelsen12Copula::isContinuous() const { return false; }

/* Parameters value accessors */
void Nelsen12Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen12Copula(parameter[0]);
}

Point Nelsen12Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen12Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen12Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 2.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in [2, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen12Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen12Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen12Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS