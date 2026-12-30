//                                               -*- C++ -*-
/**
 *  @brief The Nelsen14Copula distribution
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
#include "openturns/Nelsen14Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen14Copula)

static const Factory<Nelsen14Copula> Factory_Nelsen14Copula;

namespace
{
// exp(t^{-theta}) with the inner exponent capped at 200: t^{-theta} overflows
// the double precision range for t<exp(-200/theta) and the cap keeps every
// product of three generator derivatives below DBL_MAX (exp(200)^3 ~ 4e260)
inline Scalar generatorExponent(const Scalar t, const Scalar theta)
{
  return std::exp(std::min(std::exp(-theta * std::log1p(t - 1.0)), 200.0));
}
} // namespace

/* Default constructor */
Nelsen14Copula::Nelsen14Copula() : ArchimedeanCopula(), theta_(1.0)
{
  setName("Nelsen14Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen14Copula::Nelsen14Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen14Copula");
  // We set the dimension of the Nelsen14Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen14Copula::operator==(const Nelsen14Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen14Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen14Copula *p_other = dynamic_cast<const Nelsen14Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen14Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen14Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen14Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen14Copula *Nelsen14Copula::clone() const { return new Nelsen14Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=[log(2*exp(u^{-theta})-e)]^{-1/theta}=q gives
 * u^{-theta}=log((e+exp(q^{-theta}))/2), hence u=(log((e+exp(q^{-theta}))/2))
 * ^{-1/theta}. The logarithm of the sum of exponentials is evaluated with the
 * max-shift trick so that q^{-theta}, which explodes as q->0, never overflows.
 * Sampling needs no override: the conditional CDF of V given U=u is not
 * invertible in closed form; the base Rosenblatt inversion with the Brent
 * conditional quantile (method M6) is used.
 */
Point Nelsen14Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // u=(log((e+exp(q^{-theta}))/2))^{-1/theta}; the max shift keeps exp(q^{-
  // theta}) finite when q is tiny
  const Scalar Q = std::exp(-theta_ * std::log1p(q - 1.0));
  if (!std::isfinite(Q))
    // q^{-theta} overflows: the exact quantile u=Q^{-1/theta} underflows too
    return Point(2, 0.0);
  const Scalar M = std::max(1.0, Q);
  const Scalar A = M + std::log((std::exp(1.0 - M) + std::exp(Q - M)) / 2.0);
  return Point(2, std::exp(-std::log(A) / theta_));
}

/* Get the PDF of the distribution
 *
 * The generator exp(t^{-theta}) overflows the double precision range for
 * t<exp(-200/theta), so the product form of the density would produce inf/inf
 * there. Below the guard threshold u^{-theta}>200 the density is returned as
 * 0: the exact density is <exp(-200)<1e-86 there, far below any tolerance.
 */
Scalar Nelsen14Copula::computePDF(const Point &point) const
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
  if ((std::exp(-theta_ * std::log1p(u - 1.0)) > 200.0) || (std::exp(-theta_ * std::log1p(v - 1.0)) > 200.0))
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
 * threshold u^{-theta}>200.
 */
Point Nelsen14Copula::computeDDF(const Point &point) const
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
  if ((std::exp(-theta_ * std::log1p(u - 1.0)) > 200.0) || (std::exp(-theta_ * std::log1p(v - 1.0)) > 200.0))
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
Scalar Nelsen14Copula::computeCDF(const Point &point) const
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
  // C=[log(exp(u^{-theta})+exp(v^{-theta})-e)]^{-1/theta}: the sum of
  // exponentials is evaluated with the max-shift trick so that log(...) stays
  // finite as u^{-theta} explodes
  const Scalar A = std::exp(-theta_ * std::log1p(u - 1.0));
  const Scalar B = std::exp(-theta_ * std::log1p(v - 1.0));
  const Scalar M = std::max(A, B);
  if (!std::isfinite(M))
    return 0.0;
  const Scalar L = M + std::log(std::exp(A - M) + std::exp(B - M) - std::exp(1.0 - M));
  return std::exp(-std::log(L) / theta_);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen14Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u)=u^{-theta-1}*exp(u^{-theta})/((exp(u^{-theta})+exp(v^{-theta})-e)
  // *log(...)^{(theta+1)/theta}); dividing the numerator exponential by
  // exp(max(a,b)) keeps every exponential argument <=0
  const Scalar A = std::exp(-theta_ * std::log1p(u - 1.0));
  const Scalar B = std::exp(-theta_ * std::log1p(v - 1.0));
  if (!std::isfinite(A) || !std::isfinite(B))
    // u^{-theta} or v^{-theta} overflows: u or v is at the lower boundary of
    // the support and F(v|u) is the indicator of {v>u}
    return (v > u) ? 1.0 : 0.0;
  const Scalar M = std::max(A, B);
  const Scalar X = std::exp(A - M) + std::exp(B - M) - std::exp(1.0 - M);
  const Scalar L = M + std::log(X);
  const Scalar UA = std::exp((-(theta_ + 1.0)) * std::log1p(u - 1.0));
  return UA * std::exp(A - M) / (X * std::exp(std::log(L) * (theta_ + 1.0) / theta_));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(t^{-theta})-e
 *
 * exp(t^{-theta}) overflows for t<exp(-200/theta): the exponent is capped at
 * 200, which keeps every product of three generator derivatives below
 * DBL_MAX (exp(200)^3 ~ 4e260) while leaving phi unchanged on the region
 * where the density is non-negligible.
 */
Scalar Nelsen14Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return generatorExponent(t, theta_) - std::exp(1.0);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=[log(s+e)]^{-1/theta}.
 */
Scalar Nelsen14Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return std::exp(-std::log(std::log(t + std::exp(1.0))) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ * std::exp((-(theta_ + 1.0)) * std::log1p(t - 1.0)) * generatorExponent(t, theta_);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar E = generatorExponent(t, theta_);
  const Scalar T = std::exp(-(theta_ + 1.0) * std::log1p(t - 1.0));
  return theta_ * T * T * (std::exp(theta_ * std::log1p(t - 1.0)) * (theta_ + 1.0) + theta_) * E;
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar E = generatorExponent(t, theta_);
  const Scalar T = std::exp(-(theta_ + 1.0) * std::log1p(t - 1.0));
  const Scalar T2 = std::exp(theta_ * std::log1p(t - 1.0));
  return -theta_ * T * T * T *
         (T2 * T2 * (theta_ * theta_ + 3.0 * theta_ + 2.0) + 3.0 * T2 * theta_ * (theta_ + 1.0) + theta_ * theta_) * E;
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen14Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen14Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 1: near the origin C_theta(u,u)~u, since log(2*exp(u^{-theta})
  // -e)=u^{-theta}+log(2)+o(1)
  CorrelationMatrix result(getDimension());
  result(0, 1) = 1.0;
  result(1, 0) = result(0, 1);
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 20: C_0=Pi and C_inf=M; theta=0 is not admissible, so no
 * admissible theta gives C=uv.
 */
Bool Nelsen14Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is strict for every admissible theta>0, so the copula is
 * absolutely continuous.
 */
Bool Nelsen14Copula::isContinuous() const { return theta_ > 0.0; }

/* Parameters value accessors */
void Nelsen14Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen14Copula(parameter[0]);
}

Point Nelsen14Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen14Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen14Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, +inf[, here theta=" << theta;
  if (theta != theta_)
    theta_ = theta;
}

/* Theta accessor */
Scalar Nelsen14Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen14Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen14Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS