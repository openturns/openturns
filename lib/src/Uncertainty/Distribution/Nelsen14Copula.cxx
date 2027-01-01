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

// Below this threshold the Nelsen14 copula differs from the product copula by
// O(theta), far below double precision, while 1/theta would overflow for
// accepted subnormal parameters.
const Scalar Nelsen14CopulaProductLimitTheta = 1.0e-150;

// For theta below this threshold the general gradient expression subtracts
// O(1/theta) terms, so the cancellation-free small-theta grouping is used.
// The scaled terms stay O(1) there: theta*(-log u) < 1e-1 for every double u.
const Scalar Nelsen14CopulaSmallThetaGradient = 1.0e-4;

/**
 * Scaled quantities of the Nelsen14 copula at (u, v).
 *
 * With A=u^{-theta}=exp(logA), B=v^{-theta}=exp(logB) and M=max(A,B),
 * Z=exp(A-M)+exp(B-M)-exp(1-M) and L=log(exp(A)+exp(B)-e)=M+log(Z), which
 * cannot be represented when A or B overflows.  The fields below store
 * logL=log(L), zeta=log(Z) and the offsets offsetA=A-M, offsetB=B-M, so
 * that every downstream quantity is formed from bounded factors only.
 */
struct Nelsen14CopulaScaledTerms
{
  Scalar logA = 0.0;
  Scalar logB = 0.0;
  Scalar maxLog = 0.0;
  Scalar offsetA = 0.0;
  Scalar offsetB = 0.0;
  Scalar logZ = 0.0;
  Scalar sumTerms = 0.0;
  Scalar logL = 0.0;
  Bool overflow = false;
  Scalar logLOverTheta = 0.0;
};

Nelsen14CopulaScaledTerms Nelsen14CopulaComputeScaledTerms(const Scalar u, const Scalar v, const Scalar theta)
{
  Nelsen14CopulaScaledTerms terms;
  const Scalar negLogU = -std::log(u);
  const Scalar negLogV = -std::log(v);
  const Scalar maxNegLog = std::max(negLogU, negLogV);
  if (theta > SpecFunc::MaxScalar / maxNegLog)
  {
    // log(A)=theta*(-log(u)) exceeds the double range: log(L)/theta is
    // asymptotically max(-log(u),-log(v)), while the finite offsets of A
    // and B are exponentially out of reach.
    terms.overflow = true;
    terms.logLOverTheta = maxNegLog;
    return terms;
  }
  terms.logA = theta * negLogU;
  terms.logB = theta * negLogV;
  terms.maxLog = std::max(terms.logA, terms.logB);
  if (terms.logA == terms.logB)
  {
    terms.offsetA = 0.0;
    terms.offsetB = 0.0;
  }
  else if (terms.logA > terms.logB)
  {
    terms.offsetA = 0.0;
    terms.offsetB = std::exp(terms.logA) * std::expm1(terms.logB - terms.logA);
  }
  else
  {
    terms.offsetA = std::exp(terms.logB) * std::expm1(terms.logA - terms.logB);
    terms.offsetB = 0.0;
  }
  // Z=1+exp(m-M)-exp(1-M)=1+exp(m-M)*(-expm1(1-m)) with m=min(A,B);
  // expm1/log1p preserve the O(theta) corrections as theta approaches zero
  const Scalar minLog = std::min(terms.logA, terms.logB);
  const Scalar offsetMin = (terms.logA >= terms.logB) ? terms.offsetB : terms.offsetA;
  const Scalar deltaZ = std::exp(offsetMin) * (-std::expm1(-std::expm1(minLog)));
  terms.sumTerms = 1.0 + deltaZ;
  terms.logZ = std::log1p(deltaZ);
  terms.logL = terms.maxLog + std::log1p(terms.logZ * std::exp(-terms.maxLog));
  return terms;
}

/** Signed magnitude exp(x), clipped to the double range */
Scalar Nelsen14CopulaClippedExp(const Scalar x, const Scalar sign)
{
  if (x > std::log(SpecFunc::MaxScalar))
    return sign * SpecFunc::Infinity;
  return sign * std::exp(x);
}

/** Signed derivative density*logDerivative combined in the exponent domain */
Scalar Nelsen14CopulaClippedDerivative(const Scalar logDensity, const Scalar logDerivative)
{
  if (logDensity != logDensity)
    return logDensity;
  if (logDerivative != logDerivative)
    return logDerivative;
  if (logDerivative == 0.0)
    return 0.0;
  const Scalar sign = (logDerivative > 0.0) ? 1.0 : -1.0;
  // An underflowed density times an overflowed derivative still decays to zero
  if (logDensity == -SpecFunc::Infinity)
    return 0.0;
  if (logDensity == SpecFunc::Infinity || !std::isfinite(logDerivative))
    return sign * SpecFunc::Infinity;
  return Nelsen14CopulaClippedExp(logDensity + std::log(std::abs(logDerivative)), sign);
}

/** Cancellation-free gradient component of the Nelsen14 density for small theta */
Scalar Nelsen14CopulaSmallThetaGradientComponent(const Scalar sideLog, const Scalar sideOffset, const Scalar coordinate,
                                                 const Scalar logZ, const Scalar logL, const Scalar theta)
{
  const Scalar sideValue = std::exp(sideLog);
  const Scalar expSideMinusL = std::exp(sideOffset - logZ);
  const Scalar ratioLog = sideLog + sideOffset - logZ - logL;
  const Scalar generatorValue = std::exp(logL);
  const Scalar denominator = 1.0 + theta + theta * generatorValue;
  return ((2.0 * theta + 1.0) * std::expm1(ratioLog) + theta +
          theta * sideValue * (-1.0 + 2.0 * expSideMinusL - theta * expSideMinusL / denominator)) /
         coordinate;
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
  // u=A^{-1/theta} with A=log((e+exp(E))/2) and E=q^{-theta}=exp(logQ).
  // A=E+log1p(expm1(1-E)/2); both the small-theta increment of A and the
  // large-theta log(A) are evaluated without materializing exp(E) when it
  // overflows.
  const Scalar logQ = -theta_ * std::log(q);
  if (!std::isfinite(logQ))
    return Point(2, q);
  Scalar logA = 0.0;
  if (logQ > 40.0)
    logA = logQ + std::log1p(-std::log(2.0) * std::exp(-logQ));
  else
  {
    const Scalar oneMinusE = -std::expm1(logQ);
    const Scalar delta = std::log1p(0.5 * std::expm1(oneMinusE));
    logA = std::log1p(std::expm1(logQ) + delta);
  }
  return Point(2, std::exp(-logA / theta_));
}

/* Get the PDF of the distribution
 *
 * The exponential factors of the generator cancel in the density, so the
 * combined expression is evaluated in logarithmic form. With A=u^{-theta},
 * B=v^{-theta}, L=log(exp(A)+exp(B)-e) and Z=L-east, the density is
 * c=-(2*theta+1)/theta*log(L)*... i.e.
 * log(c)=-(2*theta+1)/theta*log(L)+log(theta+1+theta*L)+(A-L)+(B-L)
 *        -(theta+1)*(log(u)+log(v)).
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
  if (theta_ < Nelsen14CopulaProductLimitTheta)
    return 1.0;
  const Nelsen14CopulaScaledTerms terms = Nelsen14CopulaComputeScaledTerms(u, v, theta_);
  if (terms.overflow)
    return (u == v) ? SpecFunc::Infinity : 0.0;
  const Scalar inverseTheta = 1.0 / theta_;
  Scalar logThetaL = 0.0;
  if ((theta_ < 1.0) && (terms.logL <= 40.0))
    logThetaL = std::log1p(theta_ * (1.0 + std::exp(terms.logL)));
  else
    logThetaL = std::log(theta_) + terms.logL + std::log1p((1.0 + inverseTheta) * std::exp(-terms.logL));
  const Scalar logDensity = logThetaL - 2.0 * terms.logL + terms.offsetA + terms.offsetB - 2.0 * terms.logZ +
                            terms.logA + terms.logB + inverseTheta * (terms.logA + terms.logB - terms.logL);
  return Nelsen14CopulaClippedExp(logDensity, 1.0);
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF).
 * The density is evaluated in log space as in computePDF, and its logarithmic
 * derivative is
 * dlog(c)/du = (-theta*A/u)*K - (theta+1)/u,
 * where K=(E_B-E_A-E_e+E_A*delta)/Z with E_A=exp(A-M), E_B=exp(B-M),
 * E_e=exp(1-M), delta=1/(L+1+1/theta)-(2+1/theta)/L. The products are formed
 * from the bounded scaled terms so that no overflow appears before the final
 * density scaling.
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
  if (theta_ < Nelsen14CopulaSmallThetaGradient)
  {
    const Nelsen14CopulaScaledTerms terms = Nelsen14CopulaComputeScaledTerms(u, v, theta_);
    const Scalar density = computePDF(point);
    Point ddf(2);
    ddf[0] = density *
             Nelsen14CopulaSmallThetaGradientComponent(terms.logA, terms.offsetA, u, terms.logZ, terms.logL, theta_);
    ddf[1] = density *
             Nelsen14CopulaSmallThetaGradientComponent(terms.logB, terms.offsetB, v, terms.logZ, terms.logL, theta_);
    return ddf;
  }
  const Nelsen14CopulaScaledTerms terms = Nelsen14CopulaComputeScaledTerms(u, v, theta_);
  if (terms.overflow)
  {
    const Scalar component = (u == v) ? -SpecFunc::Infinity : 0.0;
    return Point(2, component);
  }
  const Scalar inverseTheta = 1.0 / theta_;
  Scalar logThetaL = 0.0;
  if ((theta_ < 1.0) && (terms.logL <= 40.0))
    logThetaL = std::log1p(theta_ * (1.0 + std::exp(terms.logL)));
  else
    logThetaL = std::log(theta_) + terms.logL + std::log1p((1.0 + inverseTheta) * std::exp(-terms.logL));
  const Scalar logDensity = logThetaL - 2.0 * terms.logL + terms.offsetA + terms.offsetB - 2.0 * terms.logZ +
                            terms.logA + terms.logB + inverseTheta * (terms.logA + terms.logB - terms.logL);
  const Scalar expNegativeLogL = std::exp(-terms.logL);
  // A*K_u and B*K_v are formed from the scaled differences:
  // diffU=A*(E_B-E_A), diffV=B*(E_A-E_B), third=A*E_e or B*E_e and
  // fourth=A*E_A*delta or B*E_B*delta with
  // delta=1/(L+1+1/theta)-(2+1/theta)/L
  // = (1/L)*(1/(1+(1+1/theta)/L)-(2+1/theta)),
  // and divided by Z=sumTerms. Here log(A*E_A/L)=logA+offsetA-logL and
  // log(B*E_B/L)=logB+offsetB-logL.
  Scalar diffU = 0.0;
  Scalar diffV = 0.0;
  if (terms.logA >= terms.logB)
  {
    if (terms.offsetB < 0.0)
    {
      const Scalar oneMinusEB = -std::expm1(terms.offsetB);
      diffU = -Nelsen14CopulaClippedExp(terms.logA + std::log(oneMinusEB), 1.0);
      diffV = Nelsen14CopulaClippedExp(terms.logB + std::log(oneMinusEB), 1.0);
    }
  }
  else
  {
    if (terms.offsetA < 0.0)
    {
      const Scalar oneMinusEA = -std::expm1(terms.offsetA);
      diffU = Nelsen14CopulaClippedExp(terms.logA + std::log(oneMinusEA), 1.0);
      diffV = -Nelsen14CopulaClippedExp(terms.logB + std::log(oneMinusEA), 1.0);
    }
  }
  Scalar thirdU = 0.0;
  Scalar thirdV = 0.0;
  if (terms.maxLog <= 37.0)
  {
    const Scalar eMinusE = -std::expm1(terms.maxLog);
    thirdU = std::exp(terms.logA + eMinusE);
    thirdV = std::exp(terms.logB + eMinusE);
  }
  const Scalar deltaBracket = 1.0 / (1.0 + (1.0 + 1.0 / theta_) * expNegativeLogL) - (2.0 + 1.0 / theta_);
  const Scalar fourthU = Nelsen14CopulaClippedExp(terms.logA + terms.offsetA - terms.logL, 1.0) * deltaBracket;
  const Scalar fourthV = Nelsen14CopulaClippedExp(terms.logB + terms.offsetB - terms.logL, 1.0) * deltaBracket;
  const Scalar scaledKU = (diffU - thirdU + fourthU) / terms.sumTerms;
  const Scalar scaledKV = (diffV - thirdV + fourthV) / terms.sumTerms;
  const Scalar dlogU = -(theta_ * (scaledKU + 1.0) + 1.0) / u;
  const Scalar dlogV = -(theta_ * (scaledKV + 1.0) + 1.0) / v;
  Point ddf(2);
  ddf[0] = Nelsen14CopulaClippedDerivative(logDensity, dlogU);
  ddf[1] = Nelsen14CopulaClippedDerivative(logDensity, dlogV);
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
  // C=[log(exp(u^{-theta})+exp(v^{-theta})-e)]^{-1/theta}=exp(-log(L)/theta),
  // with log(L) evaluated through the scaled terms so that no intermediate
  // exponential overflows
  const Nelsen14CopulaScaledTerms terms = Nelsen14CopulaComputeScaledTerms(u, v, theta_);
  if (terms.overflow)
    return SpecFunc::Clip01(std::exp(-terms.logLOverTheta));
  return SpecFunc::Clip01(std::exp(-terms.logL / theta_));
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
  // F(v|u) tends to 1 as u->0+ for 0<v<1
  if (u == 0.0)
    return 1.0;
  // F(v|u)=u^{-theta-1}*exp(u^{-theta})/((exp(u^{-theta})+exp(v^{-theta})-e)
  // *log(...)^{(theta+1)/theta}); in log space the numerator ratio
  // exp(A-log D) is exp(offsetA-zeta), bounded and never overflowing
  if (theta_ < Nelsen14CopulaProductLimitTheta)
    return v;
  const Nelsen14CopulaScaledTerms terms = Nelsen14CopulaComputeScaledTerms(u, v, theta_);
  if (terms.overflow)
  {
    if (u < v)
      return 1.0;
    if (u > v)
      return 0.0;
    return 0.5;
  }
  const Scalar logF = (1.0 + 1.0 / theta_) * (terms.logA - terms.logL) + terms.offsetA - terms.logZ;
  return SpecFunc::Clip01(Nelsen14CopulaClippedExp(logF, 1.0));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=exp(t^{-theta})-e
 *
 * The value is written as e*expm1(expm1(logX)) with logX=-theta*log(t), so
 * neither t^{-theta}-1 nor exp(t^{-theta})-e cancels near t=1 or theta=0; it
 * overflows to Infinity where the exact value exceeds the double range.
 */
Scalar Nelsen14Copula::computeArchimedeanGenerator(const Scalar t) const
{
  if (t <= 0.0)
    return SpecFunc::Infinity;
  const Scalar logX = -theta_ * std::log(t);
  if (logX > std::log(SpecFunc::MaxScalar))
    return SpecFunc::Infinity;
  const Scalar XminusOne = std::expm1(logX);
  return std::exp(1.0) * std::expm1(XminusOne);
}

/* Compute the inverse of the archimedean generator
 *
 * psi(s)=[log(s+e)]^{-1/theta}=[1+log1p(s/e)]^{-1/theta}; the nested log1p
 * preserves the small increment when theta approaches zero.
 */
Scalar Nelsen14Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  const Scalar logLog = std::log1p(std::log1p(t / std::exp(1.0)));
  return std::exp(-logLog / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  if (t <= 0.0)
    return -SpecFunc::Infinity;
  const Scalar logX = -theta_ * std::log(t);
  if (logX > std::log(SpecFunc::MaxScalar))
    return -SpecFunc::Infinity;
  const Scalar X = std::exp(logX);
  const Scalar logDerivative = std::log(theta_) - (theta_ + 1.0) * std::log(t) + X;
  return Nelsen14CopulaClippedExp(logDerivative, -1.0);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  if (t <= 0.0)
    return SpecFunc::Infinity;
  const Scalar logX = -theta_ * std::log(t);
  if (logX > std::log(SpecFunc::MaxScalar))
    return SpecFunc::Infinity;
  const Scalar X = std::exp(logX);
  const Scalar logBracket = std::log(theta_ + (theta_ + 1.0) * std::exp(theta_ * std::log(t)));
  const Scalar logDerivative = std::log(theta_) - 2.0 * (theta_ + 1.0) * std::log(t) + logBracket + X;
  return Nelsen14CopulaClippedExp(logDerivative, 1.0);
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen14Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  if (t <= 0.0)
    return -SpecFunc::Infinity;
  const Scalar logX = -theta_ * std::log(t);
  if (logX > std::log(SpecFunc::MaxScalar))
    return -SpecFunc::Infinity;
  const Scalar X = std::exp(logX);
  const Scalar y = std::exp(theta_ * std::log(t));
  const Scalar bracket =
      y * y * (theta_ * theta_ + 3.0 * theta_ + 2.0) + 3.0 * y * theta_ * (theta_ + 1.0) + theta_ * theta_;
  const Scalar logDerivative = std::log(theta_) - 3.0 * (theta_ + 1.0) * std::log(t) + std::log(bracket) + X;
  return Nelsen14CopulaClippedExp(logDerivative, -1.0);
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
  if (!(theta > 0.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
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