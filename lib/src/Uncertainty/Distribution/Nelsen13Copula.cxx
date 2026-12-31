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

namespace
{

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar Nelsen13CopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

/** log(exp(A)+exp(B)-exp(theta)), cancellation-free near small theta and overflow-free for large exponents */
Scalar Nelsen13CopulaLogSum(const Scalar A, const Scalar B, const Scalar theta)
{
  const Scalar M = std::max(A, B);
  if (M < 1.0)
    return std::log1p(std::expm1(A) + std::expm1(B) - std::expm1(theta));
  const Scalar N = std::min(A, B);
  const Scalar X = 1.0 + std::expm1(N - M) - std::expm1(theta - M);
  return M + std::log(X);
}

} // namespace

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
  // finite when q is tiny, and expm1 keeps the small-theta correction
  const Scalar A = theta_;
  const Scalar B = theta_ / q;
  const Scalar M = std::max(A, B);
  const Scalar L = M + std::log1p(0.5 * std::expm1(std::min(A, B) - M));
  return Point(2, theta_ / L);
}

/* Get the PDF of the distribution
 *
 * The exponential factors of the generator cancel in the density, so the
 * combined expression is evaluated in logarithmic form: with
 * L=log(exp(theta/u)+exp(theta/v)-exp(theta)) and psi=theta/L,
 * log(c)=log(2*psi+theta)-2*L+2*log(psi)+theta/u+theta/v-2*log(u)-2*log(v).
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
  const Scalar A = theta_ / u;
  const Scalar B = theta_ / v;
  const Scalar L = Nelsen13CopulaLogSum(A, B, theta_);
  const Scalar psi = theta_ / L;
  const Scalar logDensity =
      std::log(2.0 * psi + theta_) - 2.0 * L + 2.0 * std::log(psi) + A + B - 2.0 * std::log(u) - 2.0 * std::log(v);
  return std::exp(logDensity);
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF).
 * The density is evaluated in log space as in computePDF, and its logarithmic
 * derivative is
 * dlog(c)/du=(R/Q-3*Q/P)*(phi'(u)/phi'(psi))+phi''(u)/phi'(u),
 * with Q/P=-(2*t+theta)/t^2 and R/Q=-(6*t^2+6*theta*t+theta^2)/
 * (t^2*(2*t+theta)).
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
  const Scalar A = theta_ / u;
  const Scalar B = theta_ / v;
  const Scalar L = Nelsen13CopulaLogSum(A, B, theta_);
  const Scalar psi = theta_ / L;
  const Scalar logDensity =
      std::log(2.0 * psi + theta_) - 2.0 * L + 2.0 * std::log(psi) + A + B - 2.0 * std::log(u) - 2.0 * std::log(v);
  const Scalar density = std::exp(logDensity);
  const Scalar logPpsi = std::log(theta_) + L - 2.0 * std::log(psi);
  const Scalar logPu = std::log(theta_) + A - 2.0 * std::log(u);
  const Scalar logPv = std::log(theta_) + B - 2.0 * std::log(v);
  const Scalar psu = std::exp(logPu - logPpsi);
  const Scalar psv = std::exp(logPv - logPpsi);
  const Scalar qOverPPsi = -(2.0 * psi + theta_) / (psi * psi);
  const Scalar rOverQPpsi =
      -(6.0 * psi * psi + 6.0 * theta_ * psi + theta_ * theta_) / (psi * psi * (2.0 * psi + theta_));
  const Scalar commonRatio = rOverQPpsi - 3.0 * qOverPPsi;
  Point ddf(2);
  ddf[0] = density * (commonRatio * psu - (2.0 * u + theta_) / (u * u));
  ddf[1] = density * (commonRatio * psv - (2.0 * v + theta_) / (v * v));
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
  // is evaluated with the max-shift trick and expm1 so that both tiny theta and
  // large theta keep full precision
  const Scalar L = Nelsen13CopulaLogSum(theta_ / u, theta_ / v, theta_);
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
  // F(v|u) tends to 1 as u->0+ for 0<v<1
  if (u == 0.0)
    return 1.0;
  // F(v|u)=dC/du=theta^2*exp(theta/u)/(u^2*S*log(S)^2), with S=exp(A)+
  // exp(B)-exp(theta); for small exponents the log sum uses expm1/log1p,
  // and for large ones the numerator is scaled by exp(max(A,B))
  const Scalar A = theta_ / u;
  const Scalar B = theta_ / v;
  const Scalar M = std::max(A, B);
  Scalar logF = 0.0;
  if (M < 1.0)
  {
    const Scalar logS = Nelsen13CopulaLogSum(A, B, theta_);
    logF = 2.0 * std::log(theta_) + A - 2.0 * std::log(u) - logS - 2.0 * std::log(logS);
  }
  else
  {
    const Scalar N = std::min(A, B);
    const Scalar X = 1.0 + std::expm1(N - M) - std::expm1(theta_ - M);
    const Scalar logX = std::log(X);
    const Scalar logS = M + logX;
    logF = 2.0 * std::log(theta_) + (A - M) - 2.0 * std::log(u) - logX - 2.0 * std::log(logS);
  }
  return SpecFunc::Clip01(std::exp(logF));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(theta/t)-exp(theta)=exp(theta)*(exp(theta*(1/t-1))-1)
 *
 * The factored logarithmic form avoids the inf-inf cancellation when
 * exp(theta/t) and exp(theta) both overflow.
 */
Scalar Nelsen13Copula::computeArchimedeanGenerator(const Scalar t) const
{
  if (t <= 0.0)
    return SpecFunc::Infinity;
  const Scalar x = theta_ * (1.0 / t - 1.0);
  const Scalar logExpm1 = x + Nelsen13CopulaLog1mExp(-x);
  return std::exp(theta_ + logExpm1);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=theta/log(s+exp(theta)); the logarithm of the sum is evaluated with
 * the max-shift trick so that exp(theta) never overflows.
 */
Scalar Nelsen13Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (t <= 0.0)
    return 1.0;
  if (t == SpecFunc::Infinity)
    return 0.0;
  const Scalar logT = std::log(t);
  const Scalar M = std::max(theta_, logT);
  const Scalar logSum = M + std::log1p(std::exp(-std::fabs(theta_ - logT)));
  return theta_ / logSum;
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -std::exp(std::log(theta_) + theta_ / t - 2.0 * std::log(t));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return std::exp(std::log(theta_) + std::log(2.0 * t + theta_) - 4.0 * std::log(t) + theta_ / t);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen13Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  return -std::exp(std::log(theta_) + std::log(6.0 * t * t + 6.0 * theta_ * t + theta_ * theta_) - 6.0 * std::log(t) +
                   theta_ / t);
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
  // lambdaL = 1: C(t,t)=theta/(theta/t+log(2-exp(theta-theta/t)))~t
  CorrelationMatrix result(getDimension());
  result(0, 1) = 1.0;
  result(1, 0) = result(0, 1);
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
  if (!(theta > 0.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in ]0, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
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