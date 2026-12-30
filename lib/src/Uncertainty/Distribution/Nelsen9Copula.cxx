//                                               -*- C++ -*-
/**
 *  @brief The Nelsen9Copula distribution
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
#include "openturns/Nelsen9Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen9Copula)

static const Factory<Nelsen9Copula> Factory_Nelsen9Copula;

/* Default constructor */
Nelsen9Copula::Nelsen9Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen9Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen9Copula::Nelsen9Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen9Copula");
  // We set the dimension of the Nelsen9Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen9Copula::operator==(const Nelsen9Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen9Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen9Copula *p_other = dynamic_cast<const Nelsen9Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen9Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen9Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen9Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen9Copula *Nelsen9Copula::clone() const { return new Nelsen9Copula(*this); }

/* Get the Kendall concordance of the distribution */
CorrelationMatrix Nelsen9Copula::getKendallTau() const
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
Point Nelsen9Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  const Scalar qth = std::exp(std::log1p(q - 1.0) / theta_);
  const Scalar X = (1.0 - qth) / std::exp(std::log(2.0) / theta_);
  return Point(2, std::exp(theta_ * std::log1p(-X)));
}

/* Get the PDF of the distribution */
Scalar Nelsen9Copula::computePDF(const Point &point) const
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
  const Scalar Xu = -std::expm1(std::log1p(u - 1.0) / theta_);
  const Scalar Yv = -std::expm1(std::log1p(v - 1.0) / theta_);
  const Scalar S = std::exp(theta_ * std::log(Xu)) + std::exp(theta_ * std::log(Yv));
  // The copula measure has a singular component on the curve S=1: follow the
  // Clayton W convention (Infinity on the curve, 0 where the CDF vanishes)
  if (std::abs(S - 1.0) <= 1.0e-12)
    return SpecFunc::Infinity;
  if (S > 1.0)
    return 0.0;
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with psi=phi^{-1}(S)
  const Scalar psi = computeInverseArchimedeanGenerator(S);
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
 * symmetric.
 */
Point Nelsen9Copula::computeDDF(const Point &point) const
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
  const Scalar Xu0 = -std::expm1(std::log1p(u - 1.0) / theta_);
  const Scalar Yv0 = -std::expm1(std::log1p(v - 1.0) / theta_);
  const Scalar S = std::exp(theta_ * std::log(Xu0)) + std::exp(theta_ * std::log(Yv0));
  // The copula measure has a singular component on the curve S=1: follow the
  // Clayton W convention (Infinity on the curve, 0 where the CDF vanishes)
  if (std::abs(S - 1.0) <= 1.0e-12)
    return Point(2, SpecFunc::Infinity);
  if (S > 1.0)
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
Scalar Nelsen9Copula::computeCDF(const Point &point) const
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
  // C=[max(1-W0^{1/theta},0)]^theta with W0=(1-u^{1/theta})^theta+(1-v^{1/theta})^theta
  const Scalar Xu = -std::expm1(std::log1p(u - 1.0) / theta_);
  const Scalar Yv = -std::expm1(std::log1p(v - 1.0) / theta_);
  const Scalar W0 = std::exp(theta_ * std::log(Xu)) + std::exp(theta_ * std::log(Yv));
  const Scalar W = std::exp(std::log(W0) / theta_);
  const Scalar B = 1.0 - W;
  if (B <= 0.0)
    return 0.0;
  return std::exp(theta_ * std::log(B));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen9Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=[max(1-W0^{1/theta},0)]^{theta-1}*(u*W0)^{(1-theta)/theta}*
  // (1-u^{1/theta})^{theta-1}, i.e. in log space
  const Scalar Xu = -std::expm1(std::log1p(u - 1.0) / theta_);
  const Scalar Yv = -std::expm1(std::log1p(v - 1.0) / theta_);
  const Scalar W0 = std::exp(theta_ * std::log(Xu)) + std::exp(theta_ * std::log(Yv));
  const Scalar W = std::exp(std::log(W0) / theta_);
  const Scalar B = 1.0 - W;
  if (B <= 0.0)
    return 0.0;
  const Scalar logF =
      ((1.0 - theta_) / theta_) * (std::log(u) + std::log(W0)) + (theta_ - 1.0) * (std::log(Xu) + std::log(B));
  return std::exp(logF);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(1-t^{1/theta})^theta
 *
 * 1-t^{1/theta} is evaluated with expm1 so that t close to 1 keeps full
 * precision.
 */
Scalar Nelsen9Copula::computeArchimedeanGenerator(const Scalar t) const
{
  const Scalar X = -std::expm1(std::log1p(t - 1.0) / theta_);
  return std::exp(theta_ * std::log(X));
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=(1-s^{1/theta})^theta.
 */
Scalar Nelsen9Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  // 1-t^{1/theta} is clipped at 0 so that t>1 (outside the range of phi) maps
  // to 0 instead of a complex power
  const Scalar base = std::max(0.0, 1.0 - std::exp(std::log(t) / theta_));
  return std::pow(base, theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen9Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar X = -std::expm1(logT / theta_);
  return -std::exp((theta_ - 1.0) * std::log(X) + ((1.0 - theta_) / theta_) * logT);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen9Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar X = -std::expm1(logT / theta_);
  return ((theta_ - 1.0) / theta_) * std::exp((theta_ - 2.0) * std::log(X) + ((1.0 / theta_) - 2.0) * logT);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen9Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar X = -std::expm1(logT / theta_);
  const Scalar coef =
      (theta_ - 1.0) * ((theta_ + 1.0) * std::exp(logT / theta_) - (2.0 * theta_ - 1.0)) / (theta_ * theta_);
  return coef * std::exp((theta_ - 3.0) * std::log(X) + ((1.0 - 3.0 * theta_) / theta_) * logT);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen9Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  result(0, 1) = 2.0 - std::exp(std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen9Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 15: C_1=W and C_inf=M; no theta gives C=uv.
 */
Bool Nelsen9Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is not strict (phi(0)=1<+infinity): the copula has a singular
 * component on the clip curve (1-u^{1/theta})^theta+(1-v^{1/theta})^theta=1.
 */
Bool Nelsen9Copula::isContinuous() const { return false; }

/* Parameters value accessors */
void Nelsen9Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen9Copula(parameter[0]);
}

Point Nelsen9Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen9Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen9Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 1.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
    theta_ = theta;
}

/* Theta accessor */
Scalar Nelsen9Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen9Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen9Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS