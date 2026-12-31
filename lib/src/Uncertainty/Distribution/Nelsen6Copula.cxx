//                                               -*- C++ -*-
/**
 *  @brief The Nelsen6Copula distribution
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
#include "openturns/Nelsen6Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/RandomGenerator.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen6Copula)

static const Factory<Nelsen6Copula> Factory_Nelsen6Copula;

namespace
{

/** Log-sum-exp of two positive logs, evaluated in the max-shifted form */
Scalar Nelsen6CopulaLogSumExp2(const Scalar la, const Scalar lb)
{
  const Scalar m = std::max(la, lb);
  return m + std::log1p(std::exp(-std::fabs(la - lb)));
}

/** log of the generator argument A(t)=t^(-1)-1, cancellation-free */
Scalar Nelsen6CopulaLogGeneratorArgument(const Scalar t)
{
  // A(t)=(1-t)/t; 1-t is evaluated as -expm1(log(t)) so that t close to 1
  // keeps full precision
  return std::log(-std::expm1(std::log(t))) - std::log(t);
}

} // namespace

/* Default constructor */
Nelsen6Copula::Nelsen6Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen6Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen6Copula::Nelsen6Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen6Copula");
  // We set the dimension of the Nelsen6Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen6Copula::operator==(const Nelsen6Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen6Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen6Copula *p_other = dynamic_cast<const Nelsen6Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen6Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen6Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen6Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen6Copula *Nelsen6Copula::clone() const { return new Nelsen6Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[1+(2*(u^(-1)-1)^theta)^{1/theta}]^{-1}
 * =[1+2^{1/theta}(u^(-1)-1)]^{-1}=q, hence u^(-1)-1=(1-q)/(q*2^{1/theta})
 * and u=q*2^{1/theta}/(q*2^{1/theta}+1-q).
 * Sampling needs no override: the conditional CDF of V given U=u mixes v and
 * (1-v) through v^theta inside W0=u^theta(1-v)^theta+v^theta(1-u)^theta, so
 * F(v|u)=p is transcendental in v; the base Rosenblatt inversion with the Brent
 * conditional quantile (method M6) is used.
 */
Point Nelsen6Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // u=q*t/(q*t+1-q) with t=2^{1/theta}; cancellation-free for every q in ]0,1[
  const Scalar t = std::exp(std::log(2.0) / theta_);
  const Scalar u = q * t / (q * t + 1.0 - q);
  return Point(2, u);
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
Point Nelsen6Copula::computeDDF(const Point &point) const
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
  const Scalar phi2u =
      -theta_ * std::exp(-(theta_ + 2.0) * std::log(u) + (theta_ - 2.0) * std::log1p(-u)) * (2.0 * u - theta_ - 1.0);
  const Scalar phi2v =
      -theta_ * std::exp(-(theta_ + 2.0) * std::log(v) + (theta_ - 2.0) * std::log1p(-v)) * (2.0 * v - theta_ - 1.0);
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
Scalar Nelsen6Copula::computeCDF(const Point &point) const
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
  // C=[1+(A^theta+B^theta)^{1/theta}]^{-1} with A=u^(-1)-1, B=v^(-1)-1
  const Scalar logA = Nelsen6CopulaLogGeneratorArgument(u);
  const Scalar logB = Nelsen6CopulaLogGeneratorArgument(v);
  const Scalar logW0 = Nelsen6CopulaLogSumExp2(theta_ * logA, theta_ * logB);
  const Scalar W = std::exp(logW0 / theta_);
  return 1.0 / (1.0 + W);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen6Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // Theta=1 gives C=uv/(u+v-uv): use the closed form so that the vanishing
  // coefficient (theta-1) never multiplies log1p(-u) at u=1
  if (theta_ == 1.0)
  {
    const Scalar denominator = u + v - u * v;
    const Scalar ratio = v / denominator;
    return ratio * ratio;
  }
  // F(v|u)=v^{theta+1}(1-u)^{theta-1}*W0^{(1-theta)/theta}/(u*v+W)^2 with
  // W0=u^theta(1-v)^theta+v^theta(1-u)^theta and W=W0^{1/theta}
  const Scalar logW0 =
      Nelsen6CopulaLogSumExp2(theta_ * std::log(u) + theta_ * std::log1p(-v), theta_ * std::log(v) + theta_ * std::log1p(-u));
  const Scalar W = std::exp(logW0 / theta_);
  const Scalar logF = (theta_ + 1.0) * std::log(v) + (theta_ - 1.0) * std::log1p(-u) +
                      ((1.0 - theta_) / theta_) * logW0 - 2.0 * std::log(u * v + W);
  return std::exp(logF);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(t^(-1)-1)^theta
 *
 * t^(-1)-1 is evaluated as -expm1(log(t))/t so that t close to 1 keeps full
 * precision.
 */
Scalar Nelsen6Copula::computeArchimedeanGenerator(const Scalar t) const
{
  const Scalar g = -std::expm1(std::log(t)) / t;
  return std::exp(theta_ * std::log(g));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=(1+s^{1/theta})^{-1}; s=0 gives psi=1.
 */
Scalar Nelsen6Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (t == 0.0)
    return 1.0;
  return 1.0 / (1.0 + std::exp(std::log(t) / theta_));
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen6Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::exp(-(theta_ + 1.0) * std::log(t) + (theta_ - 1.0) * std::log1p(-t));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen6Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar factor = -theta_ * std::exp(-(theta_ + 2.0) * std::log(t) + (theta_ - 2.0) * std::log1p(-t));
  return factor * (2.0 * t - theta_ - 1.0);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen6Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar factor = -theta_ * std::exp(-(theta_ + 3.0) * std::log(t) + (theta_ - 3.0) * std::log1p(-t));
  return factor * (6.0 * t * t - 6.0 * t * theta_ - 6.0 * t + theta_ * theta_ + 3.0 * theta_ + 2.0);
}

/* Sample accessor
 *
 * Wu-Valdez-Sherris (Kendall distribution) sampler: K(t)=t+t*(1-t)/theta is
 * the CDF of T=C(U,V) on [0,1] for this family, so t=K^{-1}(w1) solves the
 * quadratic t^2-(theta+1)*t+theta*w1=0. The smaller root is taken in the
 * rationalized (stable) form t=2*theta*w1/((theta+1)+sqrt((theta+1)^2-4*theta*w1)),
 * which suffers no cancellation as w1->0; then (U,V)=(psi(s*phi(t)),
 * psi((1-s)*phi(t))) with s~Uniform(0,1) independent of w1.
 */
Sample Nelsen6Copula::getSample(const UnsignedInteger size) const
{
  const Scalar theta = theta_;
  Sample result(size, 2);
  const Point uniforms = RandomGenerator::Generate(2 * size);
  auto data = result.getImplementation()->data_begin();
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar w1 = uniforms[2 * i];
    const Scalar s = uniforms[2 * i + 1];
    // Divide the quadratic through by theta: with r=1/theta the stable root
    // t=2*w1/(1+r+sqrt((1+r)^2-4*r*w1)) never squares theta, so finite
    // parameters far above sqrt(MaxScalar) still sample correctly
    const Scalar invTheta = 1.0 / theta;
    const Scalar D = std::sqrt((1.0 + invTheta) * (1.0 + invTheta) - 4.0 * invTheta * w1);
    const Scalar t = 2.0 * w1 / (1.0 + invTheta + D);
    // psi(a*phi(t)) = 1 / (1 + exp(log(A(t)) + log(a)/theta)); keep the
    // logarithmic form so that phi(t) never overflows or underflows
    const Scalar logGenerator = Nelsen6CopulaLogGeneratorArgument(t);
    const Scalar logTermU = logGenerator + std::log(s) / theta;
    const Scalar logTermV = logGenerator + std::log1p(-s) / theta;
    data[0] = (logTermU > 0.0) ? std::exp(-logTermU) / (1.0 + std::exp(-logTermU))
                               : 1.0 / (1.0 + std::exp(logTermU));
    data[1] = (logTermV > 0.0) ? std::exp(-logTermV) / (1.0 + std::exp(-logTermV))
                               : 1.0 / (1.0 + std::exp(logTermV));
    data += 2;
  }
  result.setName(getName());
  result.setDescription(getDescription());
  return result;
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen6Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  result(0, 1) = 2.0 - std::exp(std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen6Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 2^(-1/theta)
  CorrelationMatrix result(getDimension());
  result(0, 1) = std::exp(-std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 12: C_1=Pi/(Sigma-Pi) and C_inf=M; no theta gives C=uv.
 */
Bool Nelsen6Copula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void Nelsen6Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen6Copula(parameter[0]);
}

Point Nelsen6Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen6Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen6Copula::setTheta(const Scalar theta)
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
Scalar Nelsen6Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen6Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen6Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS