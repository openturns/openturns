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
#include "openturns/GaussKronrod.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

namespace
{

// tau=1+4*int_0^1 phi/phi' dt: the integrand phi/phi' is bounded on [0,1]
// (it vanishes at both ends for theta>1 and equals -(1-t) for theta=1), so
// the adaptive Gauss-Kronrod quadrature converges without the singularity
// subtraction trick
class TauIntegrand : public EvaluationImplementation
{
public:
  TauIntegrand(const Scalar theta) : theta_(theta)
  {
    // Nothing to do
  }

  EvaluationImplementation *clone() const override { return new TauIntegrand(*this); }

  UnsignedInteger getInputDimension() const override { return 1; }

  UnsignedInteger getOutputDimension() const override { return 1; }

  Point operator()(const Point &point) const override
  {
    const Scalar t = point[0];
    const Scalar logT = std::log1p(-t);
    const Scalar Z = -std::expm1(theta_ * logT);
    // phi'(t)=-(1-t)^{theta-1}*Z^{(1-theta)/theta}; phi(t)=1-Z^{1/theta}
    const Scalar dphi = -std::exp((theta_ - 1.0) * logT) * std::exp(((1.0 - theta_) / theta_) * std::log(Z));
    const Scalar phi = 1.0 - std::exp(std::log(Z) / theta_);
    return Point(1, phi / dphi);
  }

private:
  Scalar theta_;
};

} // namespace

CLASSNAMEINIT(Nelsen15Copula)

static const Factory<Nelsen15Copula> Factory_Nelsen15Copula;

/* Default constructor */
Nelsen15Copula::Nelsen15Copula() : ArchimedeanCopula(), theta_(1.0)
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

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=1-(1-max(2X-1,0)^theta)^{1/theta}=q with
 * X=[1-(1-u)^theta]^{1/theta} gives max(2X-1,0)^theta=1-(1-q)^theta, hence
 * X=(1+(1-(1-q)^theta)^{1/theta})/2 and u=(1-X^theta)^{1/theta}. Sampling
 * needs no override: the conditional CDF of V given U=u mixes v and
 * (1-v^{1/theta}) inside X and is not invertible in closed form; the base
 * Rosenblatt inversion with the Brent conditional quantile (method M6) is used.
 */
Point Nelsen15Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // max(2X-1,0)^theta=1-(1-q)^theta: the right hand side vanishes as q->0, so
  // X->1/2 and u->(1-2^{-theta})^{1/theta} there, which is exact
  const Scalar X = 0.5 * (1.0 + std::exp(std::log1p(-std::exp(theta_ * std::log1p(-q))) / theta_));
  // u=(1-X^theta)^{1/theta}: X^theta is computed in log space to avoid the
  // cancellation of 1-X^theta when X is close to 1
  const Scalar logX = std::log(X);
  const Scalar Xth = std::exp(theta_ * logX);
  const Scalar oneMinusXth = -std::expm1(std::log(Xth));
  return Point(2, 1.0 - std::exp(std::log(oneMinusXth) / theta_));
}

/* Get the PDF of the distribution */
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
  // The copula measure has a singular component on the clip curve X+Y=1:
  // follow the Clayton W convention (Infinity on the curve, 0 where the CDF
  // vanishes)
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * std::log1p(-u))) / theta_);
  const Scalar Y = std::exp(std::log(-std::expm1(theta_ * std::log1p(-v))) / theta_);
  const Scalar W = X + Y - 1.0;
  if (std::abs(W) <= 1.0e-12)
    return SpecFunc::Infinity;
  if (W < 0.0)
    return 0.0;
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3 with psi=phi^{-1}(S),
  // S=phi(u)+phi(v)
  const Scalar S = computeArchimedeanGenerator(u) + computeArchimedeanGenerator(v);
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
Point Nelsen15Copula::computeDDF(const Point &point) const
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
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * std::log1p(-u))) / theta_);
  const Scalar Y = std::exp(std::log(-std::expm1(theta_ * std::log1p(-v))) / theta_);
  const Scalar W = X + Y - 1.0;
  if (std::abs(W) <= 1.0e-12)
    return Point(2, SpecFunc::Infinity);
  if (W < 0.0)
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
  // C=1-(1-max(X+Y-1,0)^theta)^{1/theta}
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * std::log1p(-u))) / theta_);
  const Scalar Y = std::exp(std::log(-std::expm1(theta_ * std::log1p(-v))) / theta_);
  const Scalar W = std::max(0.0, X + Y - 1.0);
  const Scalar WPower = std::exp(theta_ * std::log(W));
  const Scalar B = 1.0 - WPower;
  if (B <= 0.0)
    return 0.0;
  return 1.0 - std::exp(std::log(B) / theta_);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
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
  // F(v|u)=((1-u)W)^{theta-1}*(1-(1-u)^theta)^{(1-theta)/theta}*
  // (1-W^theta)^{(1-theta)/theta} in the support W>0 and 0 in the clip
  // region, where W=max(X+Y-1,0)
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * std::log1p(-u))) / theta_);
  const Scalar Y = std::exp(std::log(-std::expm1(theta_ * std::log1p(-v))) / theta_);
  const Scalar W = X + Y - 1.0;
  if (W <= 0.0)
    return 0.0;
  const Scalar logW = std::log(W);
  const Scalar logOneMinusU = std::log1p(-u);
  const Scalar logA = std::log(-std::expm1(theta_ * logOneMinusU));
  const Scalar logB = std::log1p(-std::exp(theta_ * logW));
  const Scalar logF = (theta_ - 1.0) * (logOneMinusU + logW) + ((1.0 - theta_) / theta_) * (logA + logB);
  return std::exp(logF);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=1-[1-(1-t)^theta]^{1/theta}
 *
 * 1-(1-t)^theta is evaluated with expm1 so that t close to 1 keeps full
 * precision.
 */
Scalar Nelsen15Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return 1.0 - std::exp(std::log(-std::expm1(theta_ * std::log1p(-t))) / theta_);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=1-[1-(1-s)^theta]^{1/theta}, the same shape as phi.
 */
Scalar Nelsen15Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return 1.0 - std::exp(std::log(-std::expm1(theta_ * std::log1p(-t))) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(-t);
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * logT)) / theta_);
  // phi'(t)=-(1-t)^{theta-1}*Z^{(1-theta)/theta} with Z=1-(1-t)^theta=X^theta
  return -std::exp((theta_ - 1.0) * logT) * std::exp((1.0 - theta_) * std::log(X));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(-t);
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * logT)) / theta_);
  // phi''(t)=(theta-1)*(1-t)^{theta-2}*Z^{(1-2*theta)/theta}
  return (theta_ - 1.0) * std::exp((theta_ - 2.0) * logT) * std::exp((1.0 - 2.0 * theta_) * std::log(X));
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(-t);
  const Scalar X = std::exp(std::log(-std::expm1(theta_ * logT)) / theta_);
  const Scalar T = std::exp(theta_ * logT);
  // phi'''(t)=(1-t)^{theta-3}*Z^{(1-4*theta)/theta}*poly with
  // poly=theta^2*T^2-theta^2-3*theta*T+3*theta-T^2+3*T-2 and T=(1-t)^theta
  const Scalar poly =
      theta_ * theta_ * T * T - theta_ * theta_ - 3.0 * theta_ * T + 3.0 * theta_ - T * T + 3.0 * T - 2.0;
  return std::exp((theta_ - 3.0) * logT) * std::exp((1.0 - 4.0 * theta_) * std::log(X)) * poly;
}

/* Get the Kendall concordance of the distribution
 *
 * tau=1+4*int_0^1 phi/phi' dt evaluated with the adaptive Gauss-Kronrod
 * quadrature: the default numerical evaluation of the Archimedean base class
 * uses a finite difference gradient of the CDF, which produces NaN at the clip
 * curve and fails for large theta.
 */
CorrelationMatrix Nelsen15Copula::getKendallTau() const
{
  const Function integrand = Function(TauIntegrand(theta_));
  const Scalar I = GaussKronrod().integrate(integrand, Interval(0.0, 1.0))[0];
  CorrelationMatrix tau(2);
  tau(0, 1) = 1.0 + 4.0 * I;
  return tau;
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen15Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 2-2^{1/theta}
  CorrelationMatrix result(getDimension());
  result(0, 1) = 2.0 - std::exp(std::log(2.0) / theta_);
  result(1, 0) = result(0, 1);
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
 * Table 4.1 row 21: C_1=W and C_inf=M; no theta gives C=uv.
 */
Bool Nelsen15Copula::hasIndependentCopula() const { return false; }

/* Tell if the distribution is continuous
 *
 * The generator is not strict (phi(0)=1<+infinity): the copula has a singular
 * component on the clip curve X+Y=1.
 */
Bool Nelsen15Copula::isContinuous() const { return false; }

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
  if (!(theta >= 1.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
    theta_ = theta;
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