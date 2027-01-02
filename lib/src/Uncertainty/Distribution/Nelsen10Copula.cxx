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
#include <limits>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen10Copula)

static const Factory<Nelsen10Copula> Factory_Nelsen10Copula;

namespace
{

/** log(1-exp(x)) for x<=0, cancellation-free near 0 and without underflow */
Scalar Nelsen10CopulaLog1mExp(const Scalar x)
{
  if (x == 0.0)
    return -SpecFunc::Infinity;
  if (x < -std::log(2.0))
    return std::log1p(-std::exp(x));
  return std::log(-std::expm1(x));
}

/** log(1+exp(x)), overflow-free for large x */
Scalar Nelsen10CopulaLog1pExp(const Scalar x)
{
  if (x > 0.0)
    return x + std::log1p(std::exp(-x));
  return std::log1p(std::exp(x));
}

/** log(exp(x)+exp(y)), handling infinite arguments */
Scalar Nelsen10CopulaLogAdd(const Scalar x, const Scalar y)
{
  if (x == -SpecFunc::Infinity)
    return y;
  if (y == -SpecFunc::Infinity)
    return x;
  const Scalar maximum = std::max(x, y);
  return maximum + std::log1p(std::exp(std::min(x, y) - maximum));
}

/** log |A(t)| with A(t)=(1+t)^(-theta)-1, cancellation-free near t=1 */
Scalar Nelsen10CopulaLogAbsA(const Scalar t, const Scalar theta)
{
  const Scalar z = theta * std::log1p(t);
  if (z > 0.0)
    return Nelsen10CopulaLog1mExp(-z);
  return -z + Nelsen10CopulaLog1mExp(z);
}

/**
 * log(1+x) with x=A(u)*A(v)/A1 and A(t)=(1+t)^(-theta)-1,
 * A1=2^(-theta)-1, for theta>0.
 *
 * For moderate exponents the ratio |x|=a*b/c1 with a=1-exp(-theta*log1p(u))
 * is formed from its logarithm, which keeps a coordinate close to zero (a
 * tiny a) accurate. When both exponents are so negative that exp underflows,
 * the numerator c1-a*b=e^logU+e^logV-e^(logU+logV)-e^logC is factored by its
 * largest term so that the tiny 1+x survives.
 */
Scalar Nelsen10CopulaLogOnePlusX(const Scalar u, const Scalar v, const Scalar theta)
{
  const Scalar logU = -theta * std::log1p(u);
  const Scalar logV = -theta * std::log1p(v);
  const Scalar logC = -theta * std::log(2.0);
  const Scalar logA = std::max(logU, logV);
  if (logA > SpecFunc::LogMinScalar)
  {
    const Scalar logR = Nelsen10CopulaLog1mExp(logU) + Nelsen10CopulaLog1mExp(logV) - Nelsen10CopulaLog1mExp(logC);
    return Nelsen10CopulaLog1mExp(logR);
  }
  const Scalar logB = std::min(logU, logV);
  const Scalar logNumerator = logA + std::log(1.0 + std::exp(logB - logA) - std::exp(logB) - std::exp(logC - logA));
  return logNumerator - Nelsen10CopulaLog1mExp(logC);
}

/** log |B(t)| with B(t)=(1+t)^theta-1 */
Scalar Nelsen10CopulaLogAbsB(const Scalar t, const Scalar theta)
{
  const Scalar z = theta * std::log1p(t);
  if (z > 0.0)
    return z + Nelsen10CopulaLog1mExp(-z);
  return Nelsen10CopulaLog1mExp(z);
}

/** log |C(t)| with C(t)=(theta+1)(1+t)^theta-1, the numerator of the second derivative */
Scalar Nelsen10CopulaLogAbsC(const Scalar t, const Scalar theta)
{
  const Scalar z = theta * std::log1p(t);
  if (theta > 0.0)
    return z + std::log(theta - std::expm1(-z));
  if (theta == -1.0)
    return 0.0;
  if (theta > -1.0)
    return Nelsen10CopulaLog1mExp(std::log1p(theta) + z);
  return Nelsen10CopulaLog1pExp(std::log(-(theta + 1.0)) + z);
}

/** log |phi'(t)| for the generator phi(t)=-log(A(t)/A(1)) */
Scalar Nelsen10CopulaLogAbsGeneratorDerivative(const Scalar t, const Scalar theta)
{
  return std::log(std::fabs(theta)) - std::log1p(t) - Nelsen10CopulaLogAbsB(t, theta);
}

/** phi''(t)/phi'(t), negative for every admissible theta */
Scalar Nelsen10CopulaGeneratorSecondOverFirst(const Scalar t, const Scalar theta)
{
  return -std::exp(Nelsen10CopulaLogAbsC(t, theta) - std::log1p(t) - Nelsen10CopulaLogAbsB(t, theta));
}

/** phi^(3)(t)/phi''(t), obtained from the logarithmic derivative of phi''/phi' */
Scalar Nelsen10CopulaGeneratorThirdOverSecond(const Scalar t, const Scalar theta)
{
  const Scalar z = theta * std::log1p(t);
  const Scalar ratio = Nelsen10CopulaGeneratorSecondOverFirst(t, theta);
  Scalar cOverC = 0.0;
  const Scalar thetaPlusOne = theta + 1.0;
  if (thetaPlusOne != 0.0)
  {
    // C=(theta+1)(1+t)^theta-1 has the sign of theta, so the sign of
    // theta*(theta+1)/C is the sign of theta+1
    const Scalar sign = (thetaPlusOne > 0.0) ? 1.0 : -1.0;
    cOverC = sign * std::exp(std::log(std::fabs(theta)) + std::log(std::fabs(thetaPlusOne)) + z - std::log1p(t) -
                             Nelsen10CopulaLogAbsC(t, theta));
  }
  // B'/B = theta*(1+t)^theta/((1+t)*B), positive since sign(B)=sign(theta)
  const Scalar bOverB = std::exp(std::log(std::fabs(theta)) + z - std::log1p(t) - Nelsen10CopulaLogAbsB(t, theta));
  return ratio + cOverC - 1.0 / (1.0 + t) - bOverB;
}

/** Logistic function 1/(1+exp(-x)), overflow-free */
Scalar Nelsen10CopulaLogistic(const Scalar x)
{
  if (x >= 0.0)
    return 1.0 / (1.0 + std::exp(-x));
  const Scalar e = std::exp(x);
  return e / (1.0 + e);
}

/** Data of the factored bracket B for theta>0 */
struct Nelsen10CopulaLogBData
{
  Scalar logB;
  Scalar B;
  Scalar m;
  Scalar M;
  Scalar D;
};

/**
 * B=1+exp(-theta*D)-exp(-theta*M)-exp(-theta*(log(2)-m)) with
 * m=min(log(1+u),log(1+v)), M=max(...), D=M-m. It equals
 * |A1+A(u)*A(v)|/exp(-theta*m) for theta>0 and stays finite when the
 * exponentials underflow or exp(theta*m) overflows.
 */
Nelsen10CopulaLogBData Nelsen10CopulaComputeLogB(const Scalar lu, const Scalar lv, const Scalar theta)
{
  const Scalar lc = std::log(2.0);
  const Scalar m = std::min(lu, lv);
  const Scalar M = std::max(lu, lv);
  const Scalar D = M - m;
  const Scalar termA = -std::expm1(-theta * (lc - m));
  Scalar termB = 0.0;
  const Scalar maxLog = std::log(std::numeric_limits<Scalar>::max());
  if (theta * m <= maxLog)
    termB = std::exp(-theta * M) * std::expm1(theta * m);
  else
    termB = std::exp(-theta * D) - std::exp(-theta * M);
  const Scalar B = termA + termB;
  return {std::log(B), B, m, M, D};
}

/** Derivative of the log density along x for theta>0 */
Scalar Nelsen10CopulaPositiveDLogDensity(const Scalar x, const Scalar lx, const Scalar lOther, const Scalar ax,
                                         const Scalar aOther, const Scalar a1, const Scalar theta,
                                         const Nelsen10CopulaLogBData &bData)
{
  const Scalar lc = std::log(2.0);
  const Scalar r = 1.0 / (1.0 + x);
  const Scalar term1 = r * theta * std::exp(-theta * lx) * aOther / (theta * a1 + ax * aOther);
  const Scalar thetaD = theta * bData.D;
  const Scalar ED = std::exp(-thetaD);
  const Scalar EM = std::exp(-theta * bData.M);
  const Scalar EC = std::exp(-theta * (lc - bData.m));
  Scalar numerator = 0.0;
  if (lx <= lOther)
  {
    const Scalar inside = -std::expm1(-thetaD) - EM + EC;
    numerator = theta * inside + (EC - ED);
  }
  else
    numerator = theta * (std::expm1(-thetaD) - EM + EC) + std::expm1(-theta * (lc - bData.m));
  return term1 + r * numerator / bData.B;
}

/** Log density and its logarithmic derivatives for theta>0 and theta<0 */
struct Nelsen10CopulaDensityData
{
  Scalar logDensity;
  Scalar dLogDU;
  Scalar dLogDV;
};

Nelsen10CopulaDensityData Nelsen10CopulaComputeDensityData(const Scalar u, const Scalar v, const Scalar theta)
{
  const Scalar lu = std::log1p(u);
  const Scalar lv = std::log1p(v);
  const Scalar la1 = Nelsen10CopulaLogAbsA(1.0, theta);
  const Scalar lau = Nelsen10CopulaLogAbsA(u, theta);
  const Scalar lav = Nelsen10CopulaLogAbsA(v, theta);
  const Scalar logAbsTheta = std::log(std::fabs(theta));
  const Scalar logNumC = Nelsen10CopulaLogAdd(logAbsTheta + la1, lau + lav);
  Nelsen10CopulaDensityData data;
  if ((theta > 0.0) && (theta < 1.0))
  {
    // For small theta the factored bracket B loses the O(theta) correction
    // when logB-la1 is divided by theta; use the |A| logarithms there
    const Scalar logOnePlusX = Nelsen10CopulaLogOnePlusX(u, v, theta);
    const Scalar psi = SpecFunc::Clip01(std::expm1(-logOnePlusX / theta));
    const Scalar logPpsi = Nelsen10CopulaLogAbsGeneratorDerivative(psi, theta);
    const Scalar logQpsi = std::log(theta) + Nelsen10CopulaLogAbsC(psi, theta) - 2.0 * std::log1p(psi) -
                           2.0 * Nelsen10CopulaLogAbsB(psi, theta);
    const Scalar logPu = Nelsen10CopulaLogAbsGeneratorDerivative(u, theta);
    const Scalar logPv = Nelsen10CopulaLogAbsGeneratorDerivative(v, theta);
    data.logDensity = logQpsi + logPu + logPv - 3.0 * logPpsi;
    const Scalar ratioOverP =
        Nelsen10CopulaGeneratorThirdOverSecond(psi, theta) - 3.0 * Nelsen10CopulaGeneratorSecondOverFirst(psi, theta);
    data.dLogDU = ratioOverP * std::exp(logPu - logPpsi) + Nelsen10CopulaGeneratorSecondOverFirst(u, theta);
    data.dLogDV = ratioOverP * std::exp(logPv - logPpsi) + Nelsen10CopulaGeneratorSecondOverFirst(v, theta);
  }
  else if (theta > 0.0)
  {
    const Nelsen10CopulaLogBData bData = Nelsen10CopulaComputeLogB(lu, lv, theta);
    data.logDensity = logNumC - theta * bData.D - 2.0 * bData.logB - bData.M - (bData.logB - la1) / theta;
    const Scalar au = std::exp(lau);
    const Scalar av = std::exp(lav);
    const Scalar a1 = std::exp(la1);
    data.dLogDU = Nelsen10CopulaPositiveDLogDensity(u, lu, lv, au, av, a1, theta, bData);
    data.dLogDV = Nelsen10CopulaPositiveDLogDensity(v, lv, lu, av, au, a1, theta, bData);
  }
  else
  {
    const Scalar logN = Nelsen10CopulaLogAdd(la1, lau + lav);
    const Scalar logOnePlusX = Nelsen10CopulaLog1pExp(lau + lav - la1);
    data.logDensity = logNumC - 2.0 * logN - logOnePlusX / theta - (theta + 1.0) * (lu + lv);
    const Scalar pC = Nelsen10CopulaLogistic(lau + lav - (logAbsTheta + la1));
    const Scalar pN = Nelsen10CopulaLogistic(lau + lav - la1);
    const Scalar factor = pC - 2.0 * pN - pN / theta;
    const Scalar alpha = -theta;
    const Scalar dLogAu = alpha / (1.0 + u) / (-std::expm1(theta * lu));
    const Scalar dLogAv = alpha / (1.0 + v) / (-std::expm1(theta * lv));
    data.dLogDU = dLogAu * factor - (theta + 1.0) / (1.0 + u);
    data.dLogDV = dLogAv * factor - (theta + 1.0) / (1.0 + v);
  }
  return data;
}

} // namespace

/* Default constructor */
Nelsen10Copula::Nelsen10Copula() : ArchimedeanCopula(), theta_(1.0)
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
 * Diagonal quantile: C(u,u)=(1+A(u)^2/A1)^{-1/theta}-1=q with A(t)=(1+t)^{-theta}-1
 * and A1=2^{-theta}-1 gives A(u)^2=A1*((1+q)^{-theta}-1), hence
 * (1+u)^{-theta}=1+sign(A1)*sqrt(A1*x) and u=(1+sign(A1)*sqrt(A1*x))^{-1/theta}-1
 * with x=(1+q)^{-theta}-1. The argument of the outer power is bounded away
 * from 0 by 2^{-theta}, so no cancellation occurs. Sampling needs no override:
 * the conditional CDF of V given U=u is not invertible in closed form; the base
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
  // For large theta, c=2^-theta and qhat=(1+q)^-theta are tiny, so
  // 1-sqrt((1-c)(1-qhat)) and its logarithm are evaluated from logarithms of
  // the powers. For small theta the powers are close to 1 and rounding their
  // difference would dominate after division by theta, so the |A| logarithms
  // are used there instead.
  if (theta_ >= 1.0)
  {
    // 1-sqrt((1-c)(1-qhat))=(c+qhat-c*qhat)/(1+sqrt((1-c)(1-qhat))):
    // evaluate the numerator and the square root from logarithms so the
    // tiny powers neither cancel nor underflow
    const Scalar logC = -theta_ * std::log(2.0);
    const Scalar logQhat = -theta_ * std::log1p(q);
    const Scalar M = std::max(logC, logQhat);
    const Scalar N = std::min(logC, logQhat);
    const Scalar logNumerator = M + std::log1p(std::exp(N - M) - std::exp(N));
    const Scalar logD = Nelsen10CopulaLog1mExp(logC) + Nelsen10CopulaLog1mExp(logQhat);
    const Scalar logDenominator = Nelsen10CopulaLog1pExp(0.5 * logD);
    const Scalar logOneMinus = logNumerator - logDenominator;
    return Point(2, std::expm1(-logOneMinus / theta_));
  }
  const Scalar logA1 = Nelsen10CopulaLogAbsA(1.0, theta_);
  const Scalar logAq = Nelsen10CopulaLogAbsA(q, theta_);
  const Scalar logHalf = 0.5 * (logA1 + logAq);
  const Scalar logOne = (theta_ > 0.0) ? Nelsen10CopulaLog1mExp(logHalf) : Nelsen10CopulaLog1pExp(logHalf);
  return Point(2, std::expm1(-logOne / theta_));
}

/* Get the PDF of the distribution */
Scalar Nelsen10Copula::computePDF(const Point &point) const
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
  const Nelsen10CopulaDensityData data = Nelsen10CopulaComputeDensityData(u, v, theta_);
  return std::exp(data.logDensity);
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
  const Nelsen10CopulaDensityData data = Nelsen10CopulaComputeDensityData(u, v, theta_);
  const Scalar density = std::exp(data.logDensity);
  Point ddf(2);
  ddf[0] = density * data.dLogDU;
  ddf[1] = density * data.dLogDV;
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
  // C=(1+x)^{-1/theta}-1 with x=A(u)*A(v)/A1. The logarithms of |A| keep
  // small differences from 1 accurate; for theta>0 the helper switches to
  // the factored log-sum when the powers are too small for exp.
  Scalar logOnePlusX = 0.0;
  if (theta_ > 0.0)
    logOnePlusX = Nelsen10CopulaLogOnePlusX(u, v, theta_);
  else
  {
    const Scalar logA1 = Nelsen10CopulaLogAbsA(1.0, theta_);
    const Scalar logAu = Nelsen10CopulaLogAbsA(u, theta_);
    const Scalar logAv = Nelsen10CopulaLogAbsA(v, theta_);
    logOnePlusX = Nelsen10CopulaLog1pExp(logAu + logAv - logA1);
  }
  return SpecFunc::Clip01(std::expm1(-logOnePlusX / theta_));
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
  // F(v|u)=dC/du=(1+x)^{-(theta+1)/theta}*(1+u)^{-theta-1}*A(v)/A1 with
  // x=A(u)*A(v)/A1. For theta>0 the common parameter-scaled terms are
  // cancelled through the factored bracket B; for theta<0 the direct
  // logarithmic expression is already free of cancellation.
  const Scalar logA1 = Nelsen10CopulaLogAbsA(1.0, theta_);
  const Scalar logAv = Nelsen10CopulaLogAbsA(v, theta_);
  Scalar logF = 0.0;
  if (theta_ >= 1.0)
  {
    const Scalar lu = std::log1p(u);
    const Scalar lv = std::log1p(v);
    const Nelsen10CopulaLogBData bData = Nelsen10CopulaComputeLogB(lu, lv, theta_);
    logF = -(theta_ + 1.0) * std::max(0.0, lu - lv) + logAv - (1.0 + 1.0 / theta_) * bData.logB + logA1 / theta_;
  }
  else if (theta_ > 0.0)
  {
    const Scalar logOnePlusX = Nelsen10CopulaLogOnePlusX(u, v, theta_);
    logF = -((theta_ + 1.0) / theta_) * logOnePlusX - (theta_ + 1.0) * std::log1p(u) + (logAv - logA1);
  }
  else
  {
    const Scalar logAu = Nelsen10CopulaLogAbsA(u, theta_);
    const Scalar logOnePlusX = Nelsen10CopulaLog1pExp(logAu + logAv - logA1);
    logF = -((theta_ + 1.0) / theta_) * logOnePlusX - (theta_ + 1.0) * std::log1p(u) + (logAv - logA1);
  }
  return SpecFunc::Clip01(std::exp(logF));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t)=-log(((1+t)^{-theta}-1)/(2^{-theta}-1))
 *
 * A(t)=(1+t)^{-theta}-1 is evaluated with expm1 so that t close to 0 keeps
 * full precision; A1=2^{-theta}-1 shares the same evaluation.
 */
Scalar Nelsen10Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return Nelsen10CopulaLogAbsA(1.0, theta_) - Nelsen10CopulaLogAbsA(t, theta_);
}

/* Compute the inverse of the archimedean generator
 *
 * phi(t)=s gives A(t)=A1*exp(-s), hence (1+t)^{-theta}=1+A1*exp(-s) and
 * t=(1+A1*exp(-s))^{-1/theta}-1. For theta>=1 the two positive terms are
 * summed in log space so that large theta and s=0 stay finite; for smaller
 * theta the |A1| logarithm preserves the O(theta) correction in 1+A1*exp(-s).
 */
Scalar Nelsen10Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (theta_ >= 1.0)
  {
    // 1+A1*exp(-s)=(1-exp(-s))+2^-theta*exp(-s); evaluate the two positive
    // terms in log space to avoid cancellation for small s
    const Scalar logC = -theta_ * std::log(2.0);
    const Scalar logOneMinusExp = (t > 0.0) ? std::log(-std::expm1(-t)) : -SpecFunc::Infinity;
    const Scalar logArgument = Nelsen10CopulaLogAdd(logC - t, logOneMinusExp);
    return std::expm1(-logArgument / theta_);
  }
  const Scalar logA1 = Nelsen10CopulaLogAbsA(1.0, theta_);
  const Scalar logOne = (theta_ > 0.0) ? Nelsen10CopulaLog1mExp(logA1 - t) : Nelsen10CopulaLog1pExp(logA1 - t);
  return std::expm1(-logOne / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  // phi'(t)=-theta/((1+t)*((1+t)^theta-1))
  return -std::exp(Nelsen10CopulaLogAbsGeneratorDerivative(t, theta_));
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  return std::exp(std::log(std::fabs(theta_)) + Nelsen10CopulaLogAbsC(t, theta_) - 2.0 * std::log1p(t) -
                  2.0 * Nelsen10CopulaLogAbsB(t, theta_));
}

/* Compute the third derivative of the archimedean generator */
Scalar Nelsen10Copula::computeArchimedeanGeneratorThirdDerivative(const Scalar t) const
{
  return computeArchimedeanGeneratorSecondDerivative(t) * Nelsen10CopulaGeneratorThirdOverSecond(t, theta_);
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
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 17: C_{-1}=Pi, attained exactly at theta=-1.
 */
Bool Nelsen10Copula::hasIndependentCopula() const { return theta_ == -1.0; }

/* Tell if the distribution is continuous
 *
 * The generator is strict (phi(0)=+infinity), so the copula is absolutely
 * continuous.
 */
Bool Nelsen10Copula::isContinuous() const { return true; }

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
  if (!std::isfinite(theta) || theta == 0.0)
    throw InvalidArgumentException(HERE) << "Theta MUST be finite and in ]-inf,+inf[\\{0}, here theta=" << theta;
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