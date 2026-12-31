//                                               -*- C++ -*-
/**
 *  @brief The GenestGhoudiCopula distribution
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
#include "openturns/GenestGhoudiCopula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GenestGhoudiCopula)

static const Factory<GenestGhoudiCopula> Factory_GenestGhoudiCopula;

namespace
{

/** Log-sum-exp of two logs, evaluated in the max-shifted form */
Scalar GenestGhoudiCopulaLogSumExp2(const Scalar la, const Scalar lb)
{
  const Scalar m = std::max(la, lb);
  return m + std::log1p(std::exp(-std::fabs(la - lb)));
}

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar GenestGhoudiCopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

/** log(1-t^{1/theta}), cancellation-free near t=1 */
Scalar GenestGhoudiCopulaLogGeneratorTerm(const Scalar t, const Scalar theta)
{
  return std::log(-std::expm1(std::log(t) / theta));
}

} // namespace

/* Default constructor */
GenestGhoudiCopula::GenestGhoudiCopula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("GenestGhoudiCopula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
GenestGhoudiCopula::GenestGhoudiCopula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("GenestGhoudiCopula");
  // We set the dimension of the GenestGhoudiCopula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool GenestGhoudiCopula::operator==(const GenestGhoudiCopula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool GenestGhoudiCopula::equals(const DistributionImplementation &other) const
{
  const GenestGhoudiCopula *p_other = dynamic_cast<const GenestGhoudiCopula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String GenestGhoudiCopula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << GenestGhoudiCopula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String GenestGhoudiCopula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
GenestGhoudiCopula *GenestGhoudiCopula::clone() const { return new GenestGhoudiCopula(*this); }

/* Get the Kendall concordance of the distribution */
CorrelationMatrix GenestGhoudiCopula::getKendallTau() const
{
  // tau = 1 + 4 * int_0^1 phi/phi' dt = (2*theta-3)/(2*theta-1), obtained
  // symbolically; the outer power ^theta of row 15 makes it differ from row 2's
  // (theta-2)/theta
  CorrelationMatrix tau(2);
  tau(0, 1) = (2.0 * theta_ - 3.0) / (2.0 * theta_ - 1.0);
  return tau;
}

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[max(1-2^{1/theta}(1-u^{1/theta}),0)]^theta=q, hence
 * 1-u^{1/theta}=(1-q^{1/theta})/2^{1/theta} and u=[1-(1-q^{1/theta})/2^{1/theta}]^theta.
 * Sampling needs no override: the conditional CDF of V given U=u mixes v and
 * (1-v^{1/theta}) inside W0 and is not invertible in closed form; the base
 * Rosenblatt inversion with the Brent conditional quantile (method M6) is used.
 */
Point GenestGhoudiCopula::computeQuantile(const Scalar prob, const Bool tail) const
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
  const Scalar X = -std::expm1(std::log(q) / theta_) / std::exp(std::log(2.0) / theta_);
  return Point(2, std::exp(theta_ * std::log1p(-X)));
}

/* Get the PDF of the distribution */
Scalar GenestGhoudiCopula::computePDF(const Point &point) const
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
  const Scalar logT = std::log(u);
  const Scalar logU = std::log(v);
  const Scalar logXu = GenestGhoudiCopulaLogGeneratorTerm(u, theta_);
  const Scalar logYv = GenestGhoudiCopulaLogGeneratorTerm(v, theta_);
  const Scalar logS = GenestGhoudiCopulaLogSumExp2(theta_ * logXu, theta_ * logYv);
  // The copula is singular only at theta=1 (W), along the curve S=1, where
  // the Clayton W convention returns Infinity. For theta>1 it is absolutely
  // continuous; the density behaves like psi^{1-2/theta} as psi->0, so its
  // boundary limit is infinite for theta<2, finite for theta=2 and zero for
  // theta>2.
  if (theta_ == 1.0)
  {
    if (std::fabs(std::expm1(logS)) <= 1.0e-12)
      return SpecFunc::Infinity;
    return 0.0;
  }
  if (logS > 0.0)
    return 0.0;
  if (logS == 0.0)
  {
    if (theta_ < 2.0)
      return SpecFunc::Infinity;
    if (theta_ > 2.0)
      return 0.0;
    // theta=2: c_limit=((theta-1)/theta)*|phi'(u)*phi'(v)|
    const Scalar logPu = (theta_ - 1.0) * logXu + ((1.0 - theta_) / theta_) * logT;
    const Scalar logPv = (theta_ - 1.0) * logYv + ((1.0 - theta_) / theta_) * logU;
    return std::exp(std::log((theta_ - 1.0) / theta_) + logPu + logPv);
  }
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with psi=phi^{-1}(S).
  // Everything is evaluated through logarithms: psi=B^theta, X(psi)=S^{1/theta}
  // with B=1-S^{1/theta}, so log(psi)=theta*log(B), log(X(psi))=log(S)/theta.
  const Scalar logW = logS / theta_;
  const Scalar logB = GenestGhoudiCopulaLog1mExp(logW);
  const Scalar logPsi = theta_ * logB;
  const Scalar logPu = (theta_ - 1.0) * logXu + ((1.0 - theta_) / theta_) * logT;
  const Scalar logPv = (theta_ - 1.0) * logYv + ((1.0 - theta_) / theta_) * logU;
  const Scalar logPpsi = (theta_ - 1.0) * logW + ((1.0 - theta_) / theta_) * logPsi;
  const Scalar logQpsi = std::log((theta_ - 1.0) / theta_) + (theta_ - 2.0) * logW + (1.0 / theta_ - 2.0) * logPsi;
  return std::exp(logQpsi + logPu + logPv - 3.0 * logPpsi);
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
Point GenestGhoudiCopula::computeDDF(const Point &point) const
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
  const Scalar logT = std::log(u);
  const Scalar logU = std::log(v);
  const Scalar logXu = GenestGhoudiCopulaLogGeneratorTerm(u, theta_);
  const Scalar logYv = GenestGhoudiCopulaLogGeneratorTerm(v, theta_);
  const Scalar logS = GenestGhoudiCopulaLogSumExp2(theta_ * logXu, theta_ * logYv);
  // Same boundary convention as computePDF; the density and its gradient are
  // regular on theta>1 and singular only on the theta=1 clip curve
  if (theta_ == 1.0)
  {
    if (std::fabs(std::expm1(logS)) <= 1.0e-12)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  if (logS > 0.0)
    return Point(2, 0.0);
  if (logS == 0.0)
  {
    if (theta_ < 2.0)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  const Scalar logW = logS / theta_;
  const Scalar logB = GenestGhoudiCopulaLog1mExp(logW);
  const Scalar logPsi = theta_ * logB;
  const Scalar logPu = (theta_ - 1.0) * logXu + ((1.0 - theta_) / theta_) * logT;
  const Scalar logPv = (theta_ - 1.0) * logYv + ((1.0 - theta_) / theta_) * logU;
  const Scalar logPpsi = (theta_ - 1.0) * logW + ((1.0 - theta_) / theta_) * logPsi;
  const Scalar logQpsi = std::log((theta_ - 1.0) / theta_) + (theta_ - 2.0) * logW + (1.0 / theta_ - 2.0) * logPsi;
  const Scalar density = std::exp(logQpsi + logPu + logPv - 3.0 * logPpsi);
  // dlog(c)/du = (R/Q - 3*Q/P)*(phi'(u)/phi'(psi)) + phi''(u)/phi'(u), with
  // Q/P = -((theta-1)/theta)/(psi*W) and
  // R/Q = ((theta+1)*B-(2*theta-1))/(theta*psi*W), psi*W=exp(logPsi+logW)
  const Scalar invPsiW = std::exp(-(logPsi + logW));
  const Scalar QoverP = -((theta_ - 1.0) / theta_) * invPsiW;
  const Scalar B = std::exp(logB);
  const Scalar RoverQ = ((theta_ + 1.0) * B - (2.0 * theta_ - 1.0)) / theta_ * invPsiW;
  const Scalar psu = std::exp(logPu - logPpsi);
  const Scalar psv = std::exp(logPv - logPpsi);
  const Scalar phi2uOverPhiu = -((theta_ - 1.0) / theta_) * std::exp(-logXu - logT);
  const Scalar phi2vOverPhiv = -((theta_ - 1.0) / theta_) * std::exp(-logYv - logU);
  Point ddf(2);
  ddf[0] = density * ((RoverQ - 3.0 * QoverP) * psu + phi2uOverPhiu);
  ddf[1] = density * ((RoverQ - 3.0 * QoverP) * psv + phi2vOverPhiv);
  return ddf;
}

/* Get the CDF of the distribution */
Scalar GenestGhoudiCopula::computeCDF(const Point &point) const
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
  // C=[max(1-S^{1/theta},0)]^theta with S=(1-u^{1/theta})^theta+(1-v^{1/theta})^theta,
  // evaluated in log space so that S never underflows
  const Scalar logXu = GenestGhoudiCopulaLogGeneratorTerm(u, theta_);
  const Scalar logYv = GenestGhoudiCopulaLogGeneratorTerm(v, theta_);
  const Scalar logS = GenestGhoudiCopulaLogSumExp2(theta_ * logXu, theta_ * logYv);
  if (logS >= 0.0)
    return 0.0;
  return SpecFunc::Clip01(std::exp(theta_ * GenestGhoudiCopulaLog1mExp(logS / theta_)));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar GenestGhoudiCopula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // The W copula at theta=1 is countermonotonic: V=1-U with a point mass,
  // so the right-continuous conditional CDF is a step at v=1-u
  if (theta_ == 1.0)
    return (u + v >= 1.0) ? 1.0 : 0.0;
  // F(v|u)=[max(1-S^{1/theta},0)]^{theta-1}*(u*S)^{(1-theta)/theta}*
  // (1-u^{1/theta})^{theta-1}, with S=(1-u^{1/theta})^theta+
  // (1-v^{1/theta})^theta evaluated in log space
  const Scalar logXu = GenestGhoudiCopulaLogGeneratorTerm(u, theta_);
  const Scalar logYv = GenestGhoudiCopulaLogGeneratorTerm(v, theta_);
  const Scalar logS = GenestGhoudiCopulaLogSumExp2(theta_ * logXu, theta_ * logYv);
  if (logS >= 0.0)
    return 0.0;
  const Scalar logB = GenestGhoudiCopulaLog1mExp(logS / theta_);
  const Scalar logF = ((1.0 - theta_) / theta_) * (std::log(u) + logS) + (theta_ - 1.0) * (logXu + logB);
  return SpecFunc::Clip01(std::exp(logF));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(1-t^{1/theta})^theta
 *
 * 1-t^{1/theta} is evaluated with expm1 so that t close to 1 keeps full
 * precision.
 */
Scalar GenestGhoudiCopula::computeArchimedeanGenerator(const Scalar t) const
{
  const Scalar X = -std::expm1(std::log(t) / theta_);
  return std::exp(theta_ * std::log(X));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=(1-s^{1/theta})^theta.
 */
Scalar GenestGhoudiCopula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  // 1-t^{1/theta} is clipped at 0 so that t>1 (outside the range of phi) maps
  // to 0 instead of a complex power
  const Scalar base = std::max(0.0, 1.0 - std::exp(std::log(t) / theta_));
  return std::pow(base, theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar logT = std::log(t);
  const Scalar X = -std::expm1(logT / theta_);
  return -std::exp((theta_ - 1.0) * std::log(X) + ((1.0 - theta_) / theta_) * logT);
}

/* Compute the second derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logT = std::log(t);
  const Scalar X = -std::expm1(logT / theta_);
  return ((theta_ - 1.0) / theta_) * std::exp((theta_ - 2.0) * std::log(X) + ((1.0 / theta_) - 2.0) * logT);
}

/* Compute the third derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar logT = std::log(t);
  const Scalar X = -std::expm1(logT / theta_);
  const Scalar coef =
      (theta_ - 1.0) * ((theta_ + 1.0) * std::exp(logT / theta_) - (2.0 * theta_ - 1.0)) / (theta_ * theta_);
  return coef * std::exp((theta_ - 3.0) * std::log(X) + ((1.0 - 3.0 * theta_) / theta_) * logT);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix GenestGhoudiCopula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  result(0, 1) = 2.0 - std::exp(std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix GenestGhoudiCopula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 15: C_1=W and C_inf=M; no theta gives C=uv.
 */
Bool GenestGhoudiCopula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * For theta>1 the conditional CDF tends continuously to zero at the clip
 * curve (1-u^{1/theta})^theta+(1-v^{1/theta})^theta=1; only theta=1 reduces
 * to the singular countermonotonic W copula.
 */
Bool GenestGhoudiCopula::isContinuous() const { return theta_ > 1.0; }

/* Parameters value accessors */
void GenestGhoudiCopula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = GenestGhoudiCopula(parameter[0]);
}

Point GenestGhoudiCopula::getParameter() const { return Point(1, theta_); }

Description GenestGhoudiCopula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void GenestGhoudiCopula::setTheta(const Scalar theta)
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
Scalar GenestGhoudiCopula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void GenestGhoudiCopula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void GenestGhoudiCopula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS