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

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar Nelsen15CopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

/** log(exp(a)+exp(b)) evaluated in the max-shifted form */
Scalar Nelsen15CopulaLogSumExp2(const Scalar logA, const Scalar logB)
{
  if (logA == -SpecFunc::Infinity)
    return logB;
  if (logB == -SpecFunc::Infinity)
    return logA;
  const Scalar maximum = std::max(logA, logB);
  return maximum + std::log1p(std::exp(-std::fabs(logA - logB)));
}

/** Signed magnitude exp(x), clipped to the double range */
Scalar Nelsen15CopulaClippedExp(const Scalar x, const Scalar sign)
{
  if (x > std::log(SpecFunc::MaxScalar))
    return sign * SpecFunc::Infinity;
  return sign * std::exp(x);
}

/**
 * Logarithmic quantities of the generator phi(t)=1-X(t),
 * X(t)=[1-(1-t)^{theta}]^{1/theta}.
 *
 * logTPow is log((1-t)^{theta}), logZ is log(1-(1-t)^{theta}),
 * logX is log(X) and logDelta is log(1-X).  All of them are formed with
 * Nelsen15CopulaLog1mExp so that a tiny complement stays available in logarithmic form
 * instead of rounding X to 1.
 */
struct Nelsen15CopulaGeneratorTerms
{
  Scalar logTPow = 0.0;
  Scalar logZ = 0.0;
  Scalar logX = 0.0;
  Scalar logDelta = 0.0;
};

Nelsen15CopulaGeneratorTerms Nelsen15CopulaComputeGeneratorTerms(const Scalar t, const Scalar theta)
{
  Nelsen15CopulaGeneratorTerms terms;
  if (t <= 0.0)
  {
    terms.logTPow = 0.0;
    terms.logZ = -SpecFunc::Infinity;
    terms.logX = -SpecFunc::Infinity;
    terms.logDelta = 0.0;
    return terms;
  }
  if (t >= 1.0)
  {
    terms.logTPow = -SpecFunc::Infinity;
    terms.logZ = 0.0;
    terms.logX = 0.0;
    terms.logDelta = -SpecFunc::Infinity;
    return terms;
  }
  terms.logTPow = theta * std::log1p(-t);
  if (terms.logTPow < -700.0)
  {
    // (1-t)^{theta} is below exp(-700): Z=1-(1-t)^{theta}=1 to double
    // precision and phi(t) ~ (1-t)^{theta}/theta
    terms.logZ = 0.0;
    terms.logX = 0.0;
    terms.logDelta = terms.logTPow - std::log(theta);
  }
  else
  {
    terms.logZ = Nelsen15CopulaLog1mExp(terms.logTPow);
    terms.logX = terms.logZ / theta;
    terms.logDelta = Nelsen15CopulaLog1mExp(terms.logX);
  }
  return terms;
}

/**
 * Logarithmic quantities of the copula at (u, v) from logH=log(1-W), where
 * W=max(X(u)+X(v)-1,0).  logW is log(W), logR is log(1-W^{theta}) and
 * logL stores log(-log(W)) so that a tiny H never disappears when W rounds
 * to 1.  Caller guarantees logH<0 (interior W>0).
 */
struct Nelsen15CopulaCopulaTerms
{
  Scalar logW = 0.0;
  Scalar logR = 0.0;
  Scalar logL = 0.0;
};

Nelsen15CopulaCopulaTerms Nelsen15CopulaComputeCopulaTerms(const Scalar logH, const Scalar theta)
{
  Nelsen15CopulaCopulaTerms terms;
  // L=-log(W)=-log(1-H), equal to H+O(H^2) when H is tiny
  if (logH < -37.0)
    terms.logL = logH;
  else
  {
    Scalar logW = 0.0;
    if (logH < -std::log(2.0))
      logW = std::log1p(-std::exp(logH));
    else
      logW = std::log(-std::expm1(logH));
    terms.logL = std::log(-logW);
  }
  const Scalar logQ = std::log(theta) + terms.logL;
  if (logQ < -700.0)
    terms.logR = logQ;
  else
    terms.logR = Nelsen15CopulaLog1mExp(-std::exp(logQ));
  terms.logW = (terms.logL > -745.0) ? -std::exp(terms.logL) : 0.0;
  return terms;
}

/** log|phi'(t)| for theta>1 */
Scalar Nelsen15CopulaLogAbsGeneratorFirst(const Scalar t, const Nelsen15CopulaGeneratorTerms &terms, const Scalar theta)
{
  return (theta - 1.0) * (std::log1p(-t) - terms.logX);
}

/** log|phi''(t)| for theta>1 */
Scalar Nelsen15CopulaLogAbsGeneratorSecond(const Scalar t, const Nelsen15CopulaGeneratorTerms &terms,
                                           const Scalar theta)
{
  if (t >= 1.0)
  {
    if (theta == 2.0)
      return std::log(theta - 1.0);
    return (theta > 2.0) ? -SpecFunc::Infinity : SpecFunc::Infinity;
  }
  return std::log(theta - 1.0) + (theta - 2.0) * std::log1p(-t) + (1.0 - 2.0 * theta) * terms.logX;
}

// tau=1+4*int_0^1 phi/phi' dt: the integrand phi/phi' is bounded on [0,1]
// (it vanishes at both ends for theta>1 and equals -(1-t) for theta=1), so
// the adaptive Gauss-Kronrod quadrature converges without the singularity
// subtraction trick
class Nelsen15CopulaTauIntegrand : public EvaluationImplementation
{
public:
  Nelsen15CopulaTauIntegrand(const Scalar theta) : theta_(theta)
  {
    // Nothing to do
  }

  EvaluationImplementation *clone() const override { return new Nelsen15CopulaTauIntegrand(*this); }

  UnsignedInteger getInputDimension() const override { return 1; }

  UnsignedInteger getOutputDimension() const override { return 1; }

  Point operator()(const Point &point) const override
  {
    const Scalar t = point[0];
    const Scalar logT = std::log1p(-t);
    const Scalar logZ = Nelsen15CopulaLog1mExp(theta_ * logT);
    const Scalar logX = logZ / theta_;
    // phi'(t)=-(1-t)^{theta-1}*X^{1-theta}; phi(t)=1-X
    const Scalar dphi = -std::exp((theta_ - 1.0) * logT + (1.0 - theta_) * logX);
    const Scalar phi = -std::expm1(logX);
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
  // max(2X-1,0)^theta=1-(1-q)^theta=B: the right hand side vanishes as q->0
  // and W=B^{1/theta} is close to 1 for large theta, so the complements are
  // carried in logarithmic form. With B tiny, R=1-X^theta=B/2 to relative
  // O(B); otherwise R is formed from logX=log((1+W)/2), avoiding rounding
  const Scalar logB = theta_ * std::log1p(-q);
  Scalar logR = 0.0;
  if (logB < -37.0)
    logR = logB - std::log(2.0);
  else
  {
    const Scalar logA = Nelsen15CopulaLog1mExp(logB);
    const Scalar logW = logA / theta_;
    const Scalar delta = -0.5 * std::expm1(logW);
    const Scalar logX = std::log1p(-delta);
    logR = Nelsen15CopulaLog1mExp(theta_ * logX);
  }
  // u=1-R^{1/theta}
  return Point(2, -std::expm1(logR / theta_));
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
  const Nelsen15CopulaGeneratorTerms termsU = Nelsen15CopulaComputeGeneratorTerms(u, theta_);
  const Nelsen15CopulaGeneratorTerms termsV = Nelsen15CopulaComputeGeneratorTerms(v, theta_);
  const Scalar logH = Nelsen15CopulaLogSumExp2(termsU.logDelta, termsV.logDelta);
  const Scalar W = -std::expm1(logH);
  // The copula is singular only at theta=1 (W), along the clip curve W=0,
  // where the Clayton W convention returns Infinity. For theta>1 it is
  // absolutely continuous; the density behaves like psi^{1-2/theta} as
  // psi->0, so its boundary limit is infinite for theta<2, finite for theta=2
  // and zero for theta>2.
  if (theta_ == 1.0)
  {
    if (std::fabs(W) <= 1.0e-12)
      return SpecFunc::Infinity;
    return 0.0;
  }
  if (logH > 0.0)
    return 0.0;
  if (logH == 0.0)
  {
    if (theta_ < 2.0)
      return SpecFunc::Infinity;
    if (theta_ > 2.0)
      return 0.0;
    const Scalar logBoundary =
        Nelsen15CopulaLogAbsGeneratorFirst(u, termsU, theta_) + Nelsen15CopulaLogAbsGeneratorFirst(v, termsV, theta_);
    return Nelsen15CopulaClippedExp(logBoundary, 1.0);
  }
  const Nelsen15CopulaCopulaTerms copula = Nelsen15CopulaComputeCopulaTerms(logH, theta_);
  // psi=phi^{-1}(phi(u)+phi(v)) is the CDF, carried by logR
  const Scalar psi = -std::expm1(copula.logR / theta_);
  if (psi <= 0.0)
    return 0.0;
  const Nelsen15CopulaGeneratorTerms termsPsi = Nelsen15CopulaComputeGeneratorTerms(psi, theta_);
  // c=-phi''(psi)*phi'(u)*phi'(v)/phi'(psi)^3
  const Scalar logDensity = Nelsen15CopulaLogAbsGeneratorSecond(psi, termsPsi, theta_) +
                            Nelsen15CopulaLogAbsGeneratorFirst(u, termsU, theta_) +
                            Nelsen15CopulaLogAbsGeneratorFirst(v, termsV, theta_) -
                            3.0 * Nelsen15CopulaLogAbsGeneratorFirst(psi, termsPsi, theta_);
  return Nelsen15CopulaClippedExp(logDensity, 1.0);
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
  const Nelsen15CopulaGeneratorTerms termsU = Nelsen15CopulaComputeGeneratorTerms(u, theta_);
  const Nelsen15CopulaGeneratorTerms termsV = Nelsen15CopulaComputeGeneratorTerms(v, theta_);
  const Scalar logH = Nelsen15CopulaLogSumExp2(termsU.logDelta, termsV.logDelta);
  const Scalar W = -std::expm1(logH);
  // Same boundary convention as computePDF
  if (theta_ == 1.0)
  {
    if (std::fabs(W) <= 1.0e-12)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  if (logH > 0.0)
    return Point(2, 0.0);
  if (logH == 0.0)
  {
    if (theta_ < 2.0)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  const Nelsen15CopulaCopulaTerms copula = Nelsen15CopulaComputeCopulaTerms(logH, theta_);
  const Scalar psi = -std::expm1(copula.logR / theta_);
  if (psi <= 0.0)
    return Point(2, 0.0);
  const Nelsen15CopulaGeneratorTerms termsPsi = Nelsen15CopulaComputeGeneratorTerms(psi, theta_);
  const Scalar logDensity = Nelsen15CopulaLogAbsGeneratorSecond(psi, termsPsi, theta_) +
                            Nelsen15CopulaLogAbsGeneratorFirst(u, termsU, theta_) +
                            Nelsen15CopulaLogAbsGeneratorFirst(v, termsV, theta_) -
                            3.0 * Nelsen15CopulaLogAbsGeneratorFirst(psi, termsPsi, theta_);
  const Scalar density = Nelsen15CopulaClippedExp(logDensity, 1.0);
  // dlog(c)/du=(R/Q-3*Q/P)*(phi'(u)/phi'(psi))+phi''(u)/phi'(u), with
  // R/Q-3*Q/P=(2*theta-1-(theta+1)*(1-psi)^theta)/((1-psi)*(1-(1-psi)^theta))
  // and phi''(u)/phi'(u)=-(theta-1)/((1-u)*(1-(1-u)^theta))
  const Scalar tTheta = (termsPsi.logTPow < -745.0) ? 0.0 : std::exp(termsPsi.logTPow);
  const Scalar logZPsi = termsPsi.logZ;
  const Scalar common = (2.0 * theta_ - 1.0 - (theta_ + 1.0) * tTheta) * std::exp(-std::log1p(-psi) - logZPsi);
  const Scalar logRatioU =
      Nelsen15CopulaLogAbsGeneratorFirst(u, termsU, theta_) - Nelsen15CopulaLogAbsGeneratorFirst(psi, termsPsi, theta_);
  const Scalar logRatioV =
      Nelsen15CopulaLogAbsGeneratorFirst(v, termsV, theta_) - Nelsen15CopulaLogAbsGeneratorFirst(psi, termsPsi, theta_);
  const Scalar ratioU = Nelsen15CopulaClippedExp(logRatioU, 1.0);
  const Scalar ratioV = Nelsen15CopulaClippedExp(logRatioV, 1.0);
  const Scalar dlogU = common * ratioU - (theta_ - 1.0) * std::exp(-std::log1p(-u) - termsU.logZ);
  const Scalar dlogV = common * ratioV - (theta_ - 1.0) * std::exp(-std::log1p(-v) - termsV.logZ);
  Point ddf(2);
  ddf[0] = (dlogU == 0.0) ? 0.0 : density * dlogU;
  ddf[1] = (dlogV == 0.0) ? 0.0 : density * dlogV;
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
  // C=1-(1-W^theta)^{1/theta} with W=max(X(u)+X(v)-1,0) and
  // 1-W=phi(u)+phi(v); logH=log(1-W) keeps the tiny weights in log space
  const Nelsen15CopulaGeneratorTerms termsU = Nelsen15CopulaComputeGeneratorTerms(u, theta_);
  const Nelsen15CopulaGeneratorTerms termsV = Nelsen15CopulaComputeGeneratorTerms(v, theta_);
  const Scalar logH = Nelsen15CopulaLogSumExp2(termsU.logDelta, termsV.logDelta);
  if (logH >= 0.0)
    return 0.0;
  const Nelsen15CopulaCopulaTerms copula = Nelsen15CopulaComputeCopulaTerms(logH, theta_);
  return SpecFunc::Clip01(-std::expm1(copula.logR / theta_));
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
  // The W copula at theta=1 is countermonotonic: V=1-U with a point mass,
  // so the right-continuous conditional CDF is a step at v=1-u
  if (theta_ == 1.0)
    return (u + v >= 1.0) ? 1.0 : 0.0;
  // F(v|u)=((1-u)W)^{theta-1}*(1-(1-u)^theta)^{(1-theta)/theta}*
  // (1-W^theta)^{(1-theta)/theta} in the support W>0 and 0 in the clip
  // region; every weight is carried in log space
  const Nelsen15CopulaGeneratorTerms termsU = Nelsen15CopulaComputeGeneratorTerms(u, theta_);
  const Nelsen15CopulaGeneratorTerms termsV = Nelsen15CopulaComputeGeneratorTerms(v, theta_);
  const Scalar logH = Nelsen15CopulaLogSumExp2(termsU.logDelta, termsV.logDelta);
  if (logH >= 0.0)
    return 0.0;
  const Nelsen15CopulaCopulaTerms copula = Nelsen15CopulaComputeCopulaTerms(logH, theta_);
  const Scalar logOneMinusU = std::log1p(-u);
  const Scalar logF =
      (theta_ - 1.0) * (logOneMinusU + copula.logW) + ((1.0 - theta_) / theta_) * (termsU.logZ + copula.logR);
  return SpecFunc::Clip01(Nelsen15CopulaClippedExp(logF, 1.0));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=1-[1-(1-t)^theta]^{1/theta}
 *
 * The complement 1-X(t) is evaluated through its logarithm so that a tiny
 * value near t=1 is not destroyed by the cancellation 1-X.
 */
Scalar Nelsen15Copula::computeArchimedeanGenerator(const Scalar t) const
{
  const Nelsen15CopulaGeneratorTerms terms = Nelsen15CopulaComputeGeneratorTerms(t, theta_);
  if (terms.logDelta == -SpecFunc::Infinity)
    return 0.0;
  return Nelsen15CopulaClippedExp(terms.logDelta, 1.0);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=1-[1-(1-s)^theta]^{1/theta}, the same shape as phi.
 */
Scalar Nelsen15Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  const Nelsen15CopulaGeneratorTerms terms = Nelsen15CopulaComputeGeneratorTerms(t, theta_);
  if (terms.logDelta == -SpecFunc::Infinity)
    return 0.0;
  return Nelsen15CopulaClippedExp(terms.logDelta, 1.0);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  if (theta_ == 1.0)
    return -1.0;
  const Nelsen15CopulaGeneratorTerms terms = Nelsen15CopulaComputeGeneratorTerms(t, theta_);
  // phi'(t)=-(1-t)^{theta-1}*X^{1-theta}
  return -Nelsen15CopulaClippedExp(Nelsen15CopulaLogAbsGeneratorFirst(t, terms, theta_), 1.0);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  if (theta_ == 1.0)
    return 0.0;
  const Nelsen15CopulaGeneratorTerms terms = Nelsen15CopulaComputeGeneratorTerms(t, theta_);
  return Nelsen15CopulaClippedExp(Nelsen15CopulaLogAbsGeneratorSecond(t, terms, theta_), 1.0);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen15Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  if (theta_ == 1.0 || theta_ == 2.0)
    return 0.0;
  if (t <= 0.0)
    return -SpecFunc::Infinity;
  if (t >= 1.0)
  {
    if (theta_ == 3.0)
      return -(theta_ - 1.0) * (theta_ - 2.0);
    if (theta_ > 3.0)
      return 0.0;
    return (theta_ > 2.0) ? -SpecFunc::Infinity : SpecFunc::Infinity;
  }
  const Nelsen15CopulaGeneratorTerms terms = Nelsen15CopulaComputeGeneratorTerms(t, theta_);
  const Scalar T = (terms.logTPow < -745.0) ? 0.0 : std::exp(terms.logTPow);
  const Scalar lastFactor = T * (theta_ + 1.0) + theta_ - 2.0;
  if (lastFactor == 0.0)
    return 0.0;
  // phi^(3)(t)=(1-t)^{theta-3}*X^{1-4*theta}*(T-1)*(theta-1)*(T*(theta+1)+theta-2)
  const Scalar logAbs = (theta_ - 3.0) * std::log1p(-t) + (1.0 - 4.0 * theta_) * terms.logX + std::log1p(-T) +
                        std::log(theta_ - 1.0) + std::log(std::fabs(lastFactor));
  const Scalar sign = (lastFactor > 0.0) ? -1.0 : 1.0;
  return Nelsen15CopulaClippedExp(logAbs, sign);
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
  const Function integrand = Function(Nelsen15CopulaTauIntegrand(theta_));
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
 * For theta>1 the conditional CDF tends continuously to zero at the clip
 * curve; only theta=1 reduces to the singular countermonotonic W copula.
 */
Bool Nelsen15Copula::isContinuous() const { return theta_ > 1.0; }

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
  if (!(theta >= 1.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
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