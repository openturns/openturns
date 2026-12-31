//                                               -*- C++ -*-
/**
 *  @brief The Nelsen10Copula distribution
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
#include "openturns/Nelsen10Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen10Copula)

static const Factory<Nelsen10Copula> Factory_Nelsen10Copula;

/* Default constructor */
Nelsen10Copula::Nelsen10Copula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("Nelsen10Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen10Copula::Nelsen10Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen10Copula");
  // We set the dimension of the Nelsen10Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen10Copula::operator==(const Nelsen10Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen10Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen10Copula *p_other = dynamic_cast<const Nelsen10Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen10Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen10Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen10Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen10Copula *Nelsen10Copula::clone() const { return new Nelsen10Copula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=q reads S=q-theta/q with S=2u-1-theta*(2/u-1),
 * i.e. the quadratic 2*u^2+B*u-2*theta=0 with B=theta-1-q+theta/q, whose
 * admissible root is u=(-B+sqrt(B^2+4*theta*4))/4; the root is evaluated in the
 * cancellation-free form 4*theta/(sqrt(B^2+4*theta*4)+B) when B>=0 and
 * (-B+sqrt(...))/4 when B<0. Sampling needs no override: the conditional CDF of
 * V given U=u mixes v and 1/v and is not invertible in closed form; the base
 * Rosenblatt inversion with the Brent conditional quantile (method M6) is used.
 */
Point Nelsen10Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  const Scalar B = theta_ - 1.0 - q + theta_ / q;
  const Scalar root = std::hypot(B, 4.0 * std::sqrt(theta_));
  const Scalar u = (B >= 0.0) ? 4.0 * theta_ / (root + B) : (-B + root) / 4.0;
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
Point Nelsen10Copula::computeDDF(const Point &point) const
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
Scalar Nelsen10Copula::computeCDF(const Point &point) const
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
  // C=(S+sqrt(S^2+4*theta))/2 with S=u+v-1-theta*(1/u+1/v-1); for S<0 the
  // sum S+sqrt(S^2+4*theta) cancels, so use the rationalized form -2*theta/
  // (sqrt(S^2+4*theta)-S)
  const Scalar S = u + v - 1.0 - theta_ * (1.0 / u + 1.0 / v - 1.0);
  const Scalar root = std::hypot(S, 2.0 * std::sqrt(theta_));
  if (S >= 0.0)
    return 0.5 * (S + root);
  return 2.0 * theta_ / (root - S);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen10Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u) tends to 1 as u->0+ for positive theta and 0<v<1
  if ((u == 0.0) && (theta_ > 0.0))
    return 1.0;
  // F(v|u)=0.5*(1+theta/u^2)*(1+S/sqrt(S^2+4*theta)) with S as in computeCDF
  const Scalar S = u + v - 1.0 - theta_ * (1.0 / u + 1.0 / v - 1.0);
  const Scalar root = std::hypot(S, 2.0 * std::sqrt(theta_));
  return 0.5 * (1.0 + theta_ / (u * u)) * (1.0 + S / root);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=(theta/t+1)(1-t)=(theta+t)(1-t)/t
 */
Scalar Nelsen10Copula::computeArchimedeanGenerator(const Scalar t) const { return (theta_ + t) * (-(t - 1.0)) / t; }

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=(sqrt((s+theta-1)^2+4*theta)-(s+theta-1))/2, rationalized as
 * 2*theta/(sqrt(...)+s+theta-1) for nonnegative x=s+theta-1 and with the
 * opposite sign kept for x<0 so that neither branch cancels near theta=0;
 * theta=0 gives the product-copula limit W, psi(s)=1-s.
 */
Scalar Nelsen10Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (t == SpecFunc::Infinity)
    return 0.0;
  if (theta_ == 0.0)
    return 1.0 - t;
  const Scalar x = t + theta_ - 1.0;
  const Scalar twoRoot = 2.0 * std::sqrt(theta_);
  const Scalar root = std::hypot(x, twoRoot);
  if (x < 0.0)
    return 0.5 * (root - x);
  // Scale x and 2*sqrt(theta) before forming 2*theta/(root+x), whose raw
  // numerator and denominator overflow for large finite theta.
  const Scalar scale = std::max(x, twoRoot);
  const Scalar scaledX = x / scale;
  const Scalar scaledTwoRoot = twoRoot / scale;
  return 2.0 * (theta_ / scale) / (std::hypot(scaledX, scaledTwoRoot) + scaledX);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -(t * t + theta_) / (t * t);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return 2.0 * theta_ / (t * t * t);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  return -6.0 * theta_ / (t * t * t * t);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen10Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen10Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0 at theta=0 (W), 1/2 for theta>0
  CorrelationMatrix result(getDimension());
  if (theta_ > 0.0)
  {
    result(0, 1) = 0.5;
    result(1, 0) = 0.5;
  }
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 16: C_0=W and C_inf=Pi/(Sigma-Pi); no theta gives C=uv.
 */
Bool Nelsen10Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is strict for theta>0 (phi(0)=+infinity) but at theta=0 it
 * reduces to phi(t)=1-t with phi(0)=1: the copula is then W, which is not
 * continuous.
 */
Bool Nelsen10Copula::isContinuous() const { return theta_ > 0.0; }

/* Get the Kendall concordance of the distribution */
CorrelationMatrix Nelsen10Copula::getKendallTau() const
{
  // tau = 1 + 4 * int_0^1 phi/phi' dt, obtained symbolically:
  // tau = 4*theta - 4*theta*log((theta+1)/theta) - 4*sqrt(theta)*(theta-1)*
  //       atan(1/sqrt(theta)) - 1; the limit is -1 at theta=0 (the W copula)
  CorrelationMatrix tau(2);
  if (theta_ == 0.0)
  {
    tau(0, 1) = -1.0;
    tau(1, 0) = -1.0;
    return tau;
  }
  tau(0, 1) = 4.0 * theta_ - 4.0 * theta_ * std::log1p(1.0 / theta_) -
              4.0 * std::sqrt(theta_) * (theta_ - 1.0) * std::atan(1.0 / std::sqrt(theta_)) - 1.0;
  return tau;
}

/* Parameters value accessors */
void Nelsen10Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen10Copula(parameter[0]);
}

Point Nelsen10Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen10Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen10Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 0.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be in [0, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen10Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen10Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen10Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS