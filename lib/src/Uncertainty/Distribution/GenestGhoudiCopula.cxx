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

/**
 * Scaled quantities of the GenestGhoudi copula at (u, v).
 *
 * With L_u=log(1-u^{1/theta}), L_v=log(1-v^{1/theta}) and
 * S=(1-u^{1/theta})^theta+(1-v^{1/theta})^theta, the generator sum S may
 * overflow or underflow before log(S)/theta is taken.  The fields below keep
 * log(S)/theta, log(1-S^{1/theta}) and the small offsets L_u-log(S)/theta,
 * L_v-log(S)/theta bounded, so that the cancelling theta-scaled terms of the
 * density and its gradient are combined without forming the overflowing
 * products theta*L_u and theta*L_v.
 */
struct GenestGhoudiCopulaScaledTerms
{
  Scalar logT = 0.0;
  Scalar logU = 0.0;
  Scalar logXu = 0.0;
  Scalar logYv = 0.0;
  Scalar logW = 0.0;
  Scalar logB = 0.0;
  Scalar diffU = 0.0;
  Scalar diffV = 0.0;
  Scalar weightU = 0.5;
  Scalar weightV = 0.5;
  Scalar oneMinus2WeightU = 0.0;
};

GenestGhoudiCopulaScaledTerms GenestGhoudiCopulaComputeScaledTerms(const Scalar u, const Scalar v, const Scalar theta)
{
  GenestGhoudiCopulaScaledTerms terms;
  terms.logT = std::log(u);
  terms.logU = std::log(v);
  terms.logXu = GenestGhoudiCopulaLogGeneratorTerm(u, theta);
  terms.logYv = GenestGhoudiCopulaLogGeneratorTerm(v, theta);
  const Scalar gap = std::fabs(terms.logXu - terms.logYv);
  const Scalar softplus = (gap == 0.0) ? std::log(2.0) : std::log1p(std::exp(-theta * gap));
  terms.logW = std::max(terms.logXu, terms.logYv) + softplus / theta;
  if (terms.logW <= 0.0)
    terms.logB = GenestGhoudiCopulaLog1mExp(terms.logW);
  if (terms.logXu == terms.logYv)
  {
    terms.diffU = -softplus / theta;
    terms.diffV = terms.diffU;
  }
  else if (terms.logXu > terms.logYv)
  {
    terms.diffU = -softplus / theta;
    terms.diffV = -gap - softplus / theta;
  }
  else
  {
    terms.diffV = -softplus / theta;
    terms.diffU = -gap - softplus / theta;
  }
  const Scalar delta = theta * (terms.logXu - terms.logYv);
  if (terms.logXu == terms.logYv)
  {
    terms.weightU = 0.5;
    terms.weightV = 0.5;
    terms.oneMinus2WeightU = 0.0;
  }
  else if (delta > 0.0)
  {
    const Scalar ratio = std::exp(-delta);
    terms.weightU = 1.0 / (1.0 + ratio);
    terms.weightV = ratio / (1.0 + ratio);
    terms.oneMinus2WeightU = -std::tanh(0.5 * delta);
  }
  else
  {
    const Scalar ratio = std::exp(delta);
    terms.weightV = 1.0 / (1.0 + ratio);
    terms.weightU = ratio / (1.0 + ratio);
    terms.oneMinus2WeightU = -std::tanh(0.5 * delta);
  }
  return terms;
}

/** Signed magnitude exp(x), clipped to the double range */
Scalar GenestGhoudiCopulaClippedExp(const Scalar x, const Scalar sign)
{
  if (x > std::log(SpecFunc::MaxScalar))
    return sign * SpecFunc::Infinity;
  return sign * std::exp(x);
}

/** Combine two signed magnitudes exp(logAbsA)*signA + exp(logAbsB)*signB */
void GenestGhoudiCopulaCombineSigned(const Scalar signA, const Scalar logAbsA, const Scalar signB, const Scalar logAbsB,
                                     Scalar &signSum, Scalar &logAbsSum)
{
  if (signA == 0.0)
  {
    signSum = signB;
    logAbsSum = logAbsB;
    return;
  }
  if (signB == 0.0)
  {
    signSum = signA;
    logAbsSum = logAbsA;
    return;
  }
  if (signA == signB)
  {
    signSum = signA;
    if (logAbsA >= logAbsB)
      logAbsSum = logAbsA + std::log1p(std::exp(logAbsB - logAbsA));
    else
      logAbsSum = logAbsB + std::log1p(std::exp(logAbsA - logAbsB));
    return;
  }
  if (logAbsA == logAbsB)
  {
    signSum = 0.0;
    logAbsSum = -SpecFunc::Infinity;
    return;
  }
  if (logAbsA > logAbsB)
  {
    signSum = signA;
    logAbsSum = logAbsA + std::log(-std::expm1(logAbsB - logAbsA));
  }
  else
  {
    signSum = signB;
    logAbsSum = logAbsB + std::log(-std::expm1(logAbsA - logAbsB));
  }
}

/** Signed derivative density*logDerivative from a signed log-derivative magnitude */
Scalar GenestGhoudiCopulaClippedDerivative(const Scalar logDensity, const Scalar logAbsDerivative,
                                           const Scalar signDerivative)
{
  if (logDensity != logDensity)
    return logDensity;
  if (logAbsDerivative != logAbsDerivative)
    return logAbsDerivative;
  if ((signDerivative == 0.0) || (logAbsDerivative == -SpecFunc::Infinity))
    return 0.0;
  if (logDensity == -SpecFunc::Infinity)
    return 0.0;
  if (logDensity == SpecFunc::Infinity || logAbsDerivative == SpecFunc::Infinity)
    return signDerivative * SpecFunc::Infinity;
  return GenestGhoudiCopulaClippedExp(logDensity + logAbsDerivative, signDerivative);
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
  tau(0, 1) = 1.0 - 1.0 / (theta_ - 0.5);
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
  const GenestGhoudiCopulaScaledTerms terms = GenestGhoudiCopulaComputeScaledTerms(u, v, theta_);
  // The copula is singular only at theta=1 (W), along the curve S=1, where
  // the Clayton W convention returns Infinity. For theta>1 it is absolutely
  // continuous; the density behaves like psi^{1-2/theta} as psi->0, so its
  // boundary limit is infinite for theta<2, finite for theta=2 and zero for
  // theta>2.
  if (theta_ == 1.0)
  {
    if (std::fabs(std::expm1(terms.logW)) <= 1.0e-12)
      return SpecFunc::Infinity;
    return 0.0;
  }
  if (terms.logW > 0.0)
    return 0.0;
  if (terms.logW == 0.0)
  {
    if (theta_ < 2.0)
      return SpecFunc::Infinity;
    if (theta_ > 2.0)
      return 0.0;
    // theta=2: c_limit=((theta-1)/theta)*|phi'(u)*phi'(v)|
    const Scalar logPu = (theta_ - 1.0) * terms.logXu + ((1.0 - theta_) / theta_) * terms.logT;
    const Scalar logPv = (theta_ - 1.0) * terms.logYv + ((1.0 - theta_) / theta_) * terms.logU;
    return std::exp(std::log((theta_ - 1.0) / theta_) + logPu + logPv);
  }
  // Write c=((theta-1)/theta)*X(psi)^{theta-2}*... and cancel the
  // theta-scaled logs analytically.  With w=log(S)/theta, b=log(1-exp(w))
  // and d_u=log(1-u^{1/theta})-w, the density is
  // log(c)=log((theta-1)/theta)-w+(theta-2)*b
  //        +(theta-1)*(d_u+d_v)+(1/theta-1)*(log(u)+log(v)).
  const Scalar logDensity = std::log((theta_ - 1.0) / theta_) - terms.logW + (theta_ - 2.0) * terms.logB +
                            (theta_ - 1.0) * (terms.diffU + terms.diffV) +
                            (1.0 / theta_ - 1.0) * (terms.logT + terms.logU);
  return std::exp(logDensity);
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF.  Differentiating the stable log-density expression gives
 * dlog(c)/du = L_u' * [(theta-1)-p_u*A] + (1/theta-1)/u, where
 * L_u'=dlog(1-u^{1/theta})/du, p_u=(1-u^{1/theta})^theta/S is the weight of u
 * in S, and A=(2*theta-1)+(theta-2)*S^{1/theta}/(1-S^{1/theta}).  The
 * coefficient is regrouped with 1-2*p_u to retain its residual when p_u is
 * close to 1/2.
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
  const GenestGhoudiCopulaScaledTerms terms = GenestGhoudiCopulaComputeScaledTerms(u, v, theta_);
  // Same boundary convention as computePDF; the density and its gradient are
  // regular on theta>1 and singular only on the theta=1 clip curve
  if (theta_ == 1.0)
  {
    if (std::fabs(std::expm1(terms.logW)) <= 1.0e-12)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  if (terms.logW > 0.0)
    return Point(2, 0.0);
  if (terms.logW == 0.0)
  {
    if (theta_ < 2.0)
      return Point(2, SpecFunc::Infinity);
    return Point(2, 0.0);
  }
  const Scalar logDensity = std::log((theta_ - 1.0) / theta_) - terms.logW + (theta_ - 2.0) * terms.logB +
                            (theta_ - 1.0) * (terms.diffU + terms.diffV) +
                            (1.0 / theta_ - 1.0) * (terms.logT + terms.logU);
  const Scalar W = std::exp(terms.logW);
  const Scalar B = -std::expm1(terms.logW);
  const Scalar scaledCoefficient = (B > 0.0) ? (theta_ - 2.0) * W / B : SpecFunc::Infinity;
  const Scalar bracketU = theta_ * terms.oneMinus2WeightU - terms.weightV - terms.weightU * scaledCoefficient;
  const Scalar bracketV = -theta_ * terms.oneMinus2WeightU - terms.weightU - terms.weightV * scaledCoefficient;
  const Scalar logAbsLprimeU = -std::log(theta_) + terms.logT / theta_ - terms.logT - terms.logXu;
  const Scalar logAbsLprimeV = -std::log(theta_) + terms.logU / theta_ - terms.logU - terms.logYv;
  // theta_ > 1 here: sign(1/theta - 1) is negative and |1/theta - 1| = 1 - 1/theta
  const Scalar logAbsSecond = std::log1p(-1.0 / theta_);
  const Scalar signSecond = -1.0;
  Point ddf(2);
  const Scalar bracketValues[2] = {bracketU, bracketV};
  const Scalar logAbsLprime[2] = {logAbsLprimeU, logAbsLprimeV};
  const Scalar logCoordinates[2] = {terms.logT, terms.logU};
  for (UnsignedInteger component = 0; component < 2; ++component)
  {
    const Scalar bracket = bracketValues[component];
    const Scalar signFirst = (bracket > 0.0) ? -1.0 : ((bracket < 0.0) ? 1.0 : 0.0);
    const Scalar logAbsFirst =
        (bracket == 0.0) ? -SpecFunc::Infinity : logAbsLprime[component] + std::log(std::abs(bracket));
    const Scalar logAbsSecondComponent = logAbsSecond - logCoordinates[component];
    Scalar signDlog = 0.0;
    Scalar logAbsDlog = -SpecFunc::Infinity;
    GenestGhoudiCopulaCombineSigned(signFirst, logAbsFirst, signSecond, logAbsSecondComponent, signDlog, logAbsDlog);
    ddf[component] = GenestGhoudiCopulaClippedDerivative(logDensity, logAbsDlog, signDlog);
  }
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
  // evaluated through log(S)/theta so that S never overflows or underflows
  const GenestGhoudiCopulaScaledTerms terms = GenestGhoudiCopulaComputeScaledTerms(u, v, theta_);
  if (terms.logW >= 0.0)
    return 0.0;
  return SpecFunc::Clip01(std::exp(theta_ * terms.logB));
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
  // F(v|u)=B^{theta-1}*S^{(1-theta)/theta}*X_u^{theta-1}*u^{(1-theta)/theta};
  // combine X_u and S through d_u=log(X_u)-log(S)/theta before multiplying by
  // theta, so that the large cancelling terms never discard the bounded factor.
  const GenestGhoudiCopulaScaledTerms terms = GenestGhoudiCopulaComputeScaledTerms(u, v, theta_);
  if (terms.logW >= 0.0)
    return 0.0;
  const Scalar logF = (theta_ - 1.0) * (terms.diffU + terms.logB) + (1.0 / theta_ - 1.0) * terms.logT;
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
  // to 0 instead of a complex power; expm1 keeps a small base near t=1
  const Scalar base = std::max(0.0, -std::expm1(std::log(t) / theta_));
  return std::pow(base, theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  // At theta=1 the generator is 1-t, whose derivative is -1 at both endpoints
  if (theta_ == 1.0)
    return -1.0;
  const Scalar logT = std::log(t);
  const Scalar X = -std::expm1(logT / theta_);
  return -std::exp((theta_ - 1.0) * std::log(X) + ((1.0 - theta_) / theta_) * logT);
}

/* Compute the second derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  // At theta=1 the generator is linear, so the second derivative vanishes
  if (theta_ == 1.0)
    return 0.0;
  // At theta=2 and t=1, (theta-2)*log(X) is 0*(-inf)
  if ((theta_ == 2.0) && (t == 1.0))
    return 0.5;
  const Scalar logT = std::log(t);
  const Scalar X = -std::expm1(logT / theta_);
  return ((theta_ - 1.0) / theta_) * std::exp((theta_ - 2.0) * std::log(X) + ((1.0 / theta_) - 2.0) * logT);
}

/* Compute the third derivative of the archimedean generator */
Scalar GenestGhoudiCopula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  // At theta=1 the generator is linear, so the third derivative vanishes
  if (theta_ == 1.0)
    return 0.0;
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