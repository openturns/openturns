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

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar Nelsen12CopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

/** Normalized scales of S=exp(theta/u)+exp(theta/v)-exp(theta).
 *
 * With m=min(u,v), w=max(u,v), M=theta/m, N=theta/w and
 * X=1+exp(N-M)-exp(theta-M), we have S=exp(M)*X, L=log(S)=M+log(X) and
 * psi=theta/L. The differences N-M, theta-N and theta-M are formed directly
 * from u and v, so theta/u and theta/v may overflow without losing psi.
 */
struct Nelsen12CopulaNormalized
{
  Scalar delta;       // N-M <= 0
  Scalar thetaMinusM; // theta-M <= 0
  Scalar logX;        // log(X), with X in [1, 2]
  Scalar psi;         // theta/L
};

Nelsen12CopulaNormalized Nelsen12CopulaNormalize(const Scalar theta, const Scalar u, const Scalar v)
{
  const Scalar minCoordinate = std::min(u, v);
  const Scalar maxCoordinate = std::max(u, v);
  // N-M=theta/maxCoordinate-theta/minCoordinate
  const Scalar delta = -theta * (maxCoordinate - minCoordinate) / (u * v);
  // theta-N=theta-theta/maxCoordinate
  const Scalar thetaMinusN = -theta * (1.0 - maxCoordinate) / maxCoordinate;
  // exp(delta)-exp(theta-M)=exp(delta)*(1-exp(theta-N)), both factors in [0,1]
  const Scalar xMinusOne = std::exp(delta) * (-std::expm1(thetaMinusN));
  const Scalar logX = std::log1p(xMinusOne);
  // theta/(M+logX)=minCoordinate/(1+minCoordinate*logX/theta)
  Nelsen12CopulaNormalized normalized;
  normalized.delta = delta;
  normalized.thetaMinusM = -theta * (1.0 - minCoordinate) / minCoordinate;
  normalized.logX = logX;
  normalized.psi = minCoordinate / (1.0 + minCoordinate * logX / theta);
  return normalized;
}

/** Coordinate factors e=exp(theta/x-L) and 2*e-1, with A=theta/x.
 *
 * For the minimum coordinate A=M, hence e=1/X and 2*e-1=(2-X)/X. For the
 * maximum coordinate A=N, hence e=exp(N-M)/X and 2*e-1=(exp(theta-M)-(1-exp(N-M)))/X.
 */
struct Nelsen12CopulaCoordinateWeight
{
  Scalar e;            // exp(A-L)
  Scalar twoEMinusOne; // 2*exp(A-L)-1
};

Nelsen12CopulaCoordinateWeight Nelsen12CopulaComputeWeight(const Nelsen12CopulaNormalized &normalized,
                                                            const Bool isMinimum)
{
  const Scalar inverseX = std::exp(-normalized.logX);
  Nelsen12CopulaCoordinateWeight weight;
  if (isMinimum)
  {
    weight.e = inverseX;
    // 2-X=(1-exp(delta))+exp(theta-M), a sum of two nonnegative terms
    const Scalar twoMinusX = -std::expm1(normalized.delta) + std::exp(normalized.thetaMinusM);
    weight.twoEMinusOne = twoMinusX * inverseX;
  }
  else
  {
    const Scalar expDelta = std::exp(normalized.delta);
    weight.e = expDelta * inverseX;
    // 2*exp(N-M)-X=exp(theta-M)-(1-exp(N-M))
    const Scalar positive = std::exp(normalized.thetaMinusM);
    const Scalar negative = -std::expm1(normalized.delta);
    Scalar difference = positive - negative;
    if ((positive > 0.0) && (negative > 0.0))
    {
      const Scalar logRatio = normalized.thetaMinusM - std::log(negative);
      if (logRatio <= 0.0)
        difference = negative * std::expm1(logRatio);
      else
        difference = -positive * std::expm1(-logRatio);
    }
    weight.twoEMinusOne = difference * inverseX;
  }
  return weight;
}

} // namespace

/* Default constructor */
Nelsen12Copula::Nelsen12Copula() : ArchimedeanCopula(), theta_(1.0)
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
 * Diagonal quantile: C(u,u)=theta/log(2*exp(theta/u)-exp(theta))=q gives
 * 2*exp(theta/u)=exp(theta)+exp(theta/q), hence u=theta/log((exp(theta)+
 * exp(theta/q))/2). Writing y=theta*(1-q)/q and theta/q omitted, this is
 * u=q/(1+q*log((1+exp(-y))/2)/theta), so theta/q never overflows as q->0.
 * Sampling needs no override: the conditional CDF of V given U=u is not
 * invertible in closed form; the base Rosenblatt inversion with the Brent
 * conditional quantile (method M6) is used.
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
  // u=theta/log((exp(theta)+exp(theta/q))/2). With y=theta*(1-q)/q and
  // theta/q omitted, this is u=q/(1+q*log((1+exp(-y))/2)/theta), so the ratio
  // stays finite even when theta/q overflows
  const Scalar exponent = theta_ * ((1.0 - q) / q);
  const Scalar logAverage = std::log1p(0.5 * std::expm1(-exponent));
  const Scalar coordinate = q / (1.0 + q * logAverage / theta_);
  return Point(2, coordinate);
}

/* Get the PDF of the distribution
 *
 * The exponential factors of the generator cancel in the density, so the
 * combined expression is evaluated in logarithmic form: with
 * L=log(exp(theta/u)+exp(theta/v)-exp(theta)) and psi=theta/L,
 * log(c)=log(2*psi+theta)+2*log(psi)+(A+B-2*L)-2*log(u)-2*log(v).
 * Writing S=exp(M)*X, A+B-2*L=(N-M)-2*log(X), which avoids cancelling the
 * large exponents theta/u and theta/v.
 */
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
  const Nelsen12CopulaNormalized normalized = Nelsen12CopulaNormalize(theta_, u, v);
  const Scalar logDensity = std::log(2.0 * normalized.psi + theta_) + 2.0 * std::log(normalized.psi) +
                            normalized.delta - 2.0 * normalized.logX - 2.0 * std::log(u) - 2.0 * std::log(v);
  return std::exp(logDensity);
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF).
 * With e=exp(A-L), so phi'(u)/phi'(psi)=e*psi^2/u^2, and
 * commonRatio=R/Q-3*Q/P=2*(3*psi^2+3*theta*psi+theta^2)/(psi^2*(2*psi+theta)),
 * the logarithmic derivative simplifies to
 * dlog(c)/du=(2*psi^2*e/(2*psi+theta)+2*psi*e+theta*(2*e-1)-2*u)/u^2.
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
  const Nelsen12CopulaNormalized normalized = Nelsen12CopulaNormalize(theta_, u, v);
  const Scalar psi = normalized.psi;
  const Scalar logDensity = std::log(2.0 * psi + theta_) + 2.0 * std::log(psi) + normalized.delta -
                            2.0 * normalized.logX - 2.0 * std::log(u) - 2.0 * std::log(v);
  const Scalar density = std::exp(logDensity);
  const Nelsen12CopulaCoordinateWeight weightU = Nelsen12CopulaComputeWeight(normalized, u <= v);
  const Nelsen12CopulaCoordinateWeight weightV = Nelsen12CopulaComputeWeight(normalized, v <= u);
  const Scalar leadingTerm = 2.0 * psi * psi / (2.0 * psi + theta_);
  Point ddf(2);
  ddf[0] = density * (leadingTerm * weightU.e + 2.0 * psi * weightU.e + theta_ * weightU.twoEMinusOne - 2.0 * u) /
           (u * u);
  ddf[1] = density * (leadingTerm * weightV.e + 2.0 * psi * weightV.e + theta_ * weightV.twoEMinusOne - 2.0 * v) /
           (v * v);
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
  // C=theta/log(exp(theta/u)+exp(theta/v)-exp(theta))=psi, with the sum of
  // exponentials normalized so that the coordinate exponents may overflow
  return Nelsen12CopulaNormalize(theta_, u, v).psi;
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
  // F(v|u) tends to 1 as u->0+ for 0<v<1
  if (u == 0.0)
    return 1.0;
  // F(v|u)=dC/du=exp(theta/u-L)*psi^2/u^2, where exp(theta/u-L) is evaluated
  // from the normalized scales and psi=theta/L
  const Nelsen12CopulaNormalized normalized = Nelsen12CopulaNormalize(theta_, u, v);
  const Nelsen12CopulaCoordinateWeight weight = Nelsen12CopulaComputeWeight(normalized, u <= v);
  const Scalar ratio = normalized.psi / u;
  return SpecFunc::Clip01(weight.e * ratio * ratio);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(theta/t)-exp(theta)=exp(theta)*(exp(theta*(1/t-1))-1)
 *
 * The factored logarithmic form avoids the inf-inf cancellation when
 * exp(theta/t) and exp(theta) both overflow.
 */
Scalar Nelsen12Copula::computeArchimedeanGenerator(const Scalar t) const
{
  if (t <= 0.0)
    return SpecFunc::Infinity;
  const Scalar x = theta_ * (1.0 / t - 1.0);
  const Scalar logExpm1 = x + Nelsen12CopulaLog1mExp(-x);
  return std::exp(theta_ + logExpm1);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=theta/log(s+exp(theta)); the logarithm of the sum is evaluated with
 * the max-shift trick so that exp(theta) never overflows.
 */
Scalar Nelsen12Copula::computeInverseArchimedeanGenerator(const Scalar t) const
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
Scalar Nelsen12Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -std::exp(std::log(theta_) + theta_ / t - 2.0 * std::log(t));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen12Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return std::exp(std::log(theta_) + std::log(2.0 * t + theta_) - 4.0 * std::log(t) + theta_ / t);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen12Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  return -std::exp(std::log(theta_) + std::log(6.0 * t * t + 6.0 * theta_ * t + theta_ * theta_) - 6.0 * std::log(t) +
                   theta_ / t);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen12Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen12Copula::computeLowerTailDependenceMatrix() const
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
Bool Nelsen12Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is strict for every admissible theta>0, so the copula is
 * absolutely continuous.
 */
Bool Nelsen12Copula::isContinuous() const { return theta_ > 0.0; }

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
  if (!(theta > 0.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in ]0, +inf[, here theta=" << theta;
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