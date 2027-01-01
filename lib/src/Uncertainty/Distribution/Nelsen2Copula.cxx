//                                               -*- C++ -*-
/**
 *  @brief The Nelsen2Copula distribution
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
#include "openturns/Nelsen2Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen2Copula)

static const Factory<Nelsen2Copula> Factory_Nelsen2Copula;

/* Default constructor */
Nelsen2Copula::Nelsen2Copula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("Nelsen2Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen2Copula::Nelsen2Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen2Copula");
  // We set the dimension of the Nelsen2Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen2Copula::operator==(const Nelsen2Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen2Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen2Copula *p_other = dynamic_cast<const Nelsen2Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen2Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen2Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen2Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen2Copula *Nelsen2Copula::clone() const { return new Nelsen2Copula(*this); }

/* Tell if the distribution is continuous
 *
 * The copula measure has a singular component on the curve
 * theta*u*v+(1-theta)*(u+v-1)=0: the conditional law of V given U=u has an
 * atom of mass theta*v0(u)+1-theta there, so the distribution is not
 * continuous in the measure-theoretic sense (same situation as the Clayton
 * W copula, which however keeps isContinuous()=true; here the atom makes
 * CDF(quantile(p)) != p inside the jump, hence the validation skips).
 */
Bool Nelsen2Copula::isContinuous() const { return false; }

/* Get one realization of the distribution
 *
 * Closed form, more efficient than the base Rosenblatt inversion of
 * DistributionImplementation::getRealization (which calls a Brent solver per
 * sample): the conditional CDF of V given U=u is piecewise linear in v,
 * F(v|u) = 0 below the support boundary v0(u) and theta*v+1-theta above,
 * so the inversion is exact with no iteration. The non-strict generator
 * (phi(0) = -log(1-theta) < inf) produces a singular component (atom of
 * conditional mass theta*v0+1-theta) on the curve
 * theta*u*v+(1-theta)*(u+v-1)=0.
 */
Point Nelsen2Copula::getRealization() const
{
  Point realization(2);
  const Scalar u = RandomGenerator::Generate();
  const Scalar w = RandomGenerator::Generate();
  realization[0] = u;
  // Independent case theta=1: C=u*v
  if (theta_ == 1.0)
  {
    realization[1] = w;
    return realization;
  }
  // Support boundary v0(u) and atom mass of the conditional law
  const Scalar denominator = 1.0 - theta_ * (1.0 - u);
  const Scalar v0 = (1.0 - theta_) * (1.0 - u) / denominator;
  const Scalar atom = theta_ * v0 + 1.0 - theta_;
  if (w < atom)
  {
    realization[1] = v0;
  }
  else
  {
    realization[1] = (w + theta_ - 1.0) / theta_;
  }
  return realization;
}

/* Get the DDF of the distribution */
Point Nelsen2Copula::computeDDF(const Point &point) const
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
  // The density is the constant theta on the unclipped region and 0 on the
  // clipped one, so its gradient (OT's DDF convention, see ClaytonCopula)
  // vanishes; the copula measure has a singular component on the curve expr=0,
  // follow the Clayton W convention (Infinity on the curve)
  const Scalar expr = theta_ * u * v + (1.0 - theta_) * (u + v - 1.0);
  if (std::abs(expr) <= 1.0e-12)
    return Point(2, SpecFunc::Infinity);
  return Point(2, 0.0);
}

/* Get the PDF of the distribution */
Scalar Nelsen2Copula::computePDF(const Point &point) const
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
  // The density is the constant theta on the unclipped region; the copula
  // measure has a singular component on the curve expr=0, follow the Clayton W
  // convention (Infinity on the curve, 0 where the CDF vanishes)
  const Scalar expr = theta_ * u * v + (1.0 - theta_) * (u + v - 1.0);
  if (std::abs(expr) <= 1.0e-12)
    return SpecFunc::Infinity;
  return (expr > 0.0) ? theta_ : 0.0;
}

/* Get the CDF of the distribution */
Scalar Nelsen2Copula::computeCDF(const Point &point) const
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
  // If we are in the support
  return SpecFunc::Clip01(theta_ * u * v + (1.0 - theta_) * (u + v - 1.0));
}

/* Get the Kendall concordance of the distribution */
CorrelationMatrix Nelsen2Copula::getKendallTau() const
{
  // tau = 1 + 4 * int_0^1 phi/phi' dt = 2 - 2/theta - 2(theta-1)^2
  // log(1-theta)/theta^2. The closed form suffers catastrophic cancellation as
  // theta -> 0 (the two dominant terms are O(1/theta) while the result is
  // O(1)), so use its Taylor series -1 + 2theta/3 + theta^2/6 + theta^3/15 +
  // theta^4/30 + 2theta^5/105 + theta^6/84 + theta^7/126 + O(theta^8) below
  // 1e-3 (truncation error < 1e-21).
  CorrelationMatrix tau(2);
  if (theta_ >= 1.0)
  {
    tau(0, 1) = 0.0;
  }
  else if (theta_ < 1.0e-3)
  {
    const Scalar t = theta_;
    tau(0, 1) =
        -1.0 +
        t * (2.0 / 3.0 +
             t * (1.0 / 6.0 + t * (1.0 / 15.0 + t * (1.0 / 30.0 + t * (2.0 / 105.0 + t * (1.0 / 84.0 + t / 126.0))))));
  }
  else
  {
    tau(0, 1) = 2.0 - 2.0 / theta_ - 2.0 * (theta_ - 1.0) * (theta_ - 1.0) * std::log(1.0 - theta_) / (theta_ * theta_);
  }
  return tau;
}

/* Get the quantile of the distribution */
Point Nelsen2Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // Diagonal quantile: theta u^2 + (1-theta)(2u-1) = q, positive root
  // u = (theta-1+sqrt(1-theta(1-q)))/theta. The numerator subtracts two nearly
  // equal quantities when theta is small, so rationalize
  // sqrt(1-x)-(1-theta) = (x'-(1-theta)^2)/(sqrt(1-x)+(1-theta)) with
  // x=theta(1-q), which gives the stable form below.
  const Scalar oneMinusTheta = 1.0 - theta_;
  return Point(2, (1.0 + q - theta_) / (std::sqrt(1.0 - theta_ * (1.0 - q)) + oneMinusTheta));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen2Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point "
                                            "of dimension greater or equal to the distribution dimension.";
  // Special case for no conditioning or independent copula
  if ((conditioningDimension == 0) || hasIndependentCopula())
    return SpecFunc::Clip01(xj);
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    return 0.0;
  const Scalar v = xj;
  if ((v < 0.0) || (v != v))
    return 0.0;
  if (!(v < 1.0))
    return 1.0;
  // If we are in the support
  const Scalar denominator = 1.0 - theta_ * (1.0 - u);
  const Scalar v0 = (1.0 - theta_) * (1.0 - u) / denominator;
  // Right-continuous CDF: at the support boundary v0 the CDF jumps to the atom
  // mass, so the comparison is strict
  if (v < v0)
    return 0.0;
  return SpecFunc::Clip01(theta_ * v + 1.0 - theta_);
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q
 * with x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen2Copula::computeConditionalQuantile(const Scalar p, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning "
                                            "point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability "
                                            "level outside of [0, 1]";
  if (p == 0.0)
    return 0.0;
  if (p == 1.0)
    return 1.0;
  // Special case when no conditioning or independent copula
  if ((conditioningDimension == 0) || hasIndependentCopula())
    return p;
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning "
                                            "component outside of [0, 1]";
  // Closed form inversion of the piecewise linear conditional CDF, more
  // efficient than the Brent solver of the base implementation
  const Scalar denominator = 1.0 - theta_ * (1.0 - u);
  const Scalar v0 = (1.0 - theta_) * (1.0 - u) / denominator;
  const Scalar atom = theta_ * v0 + 1.0 - theta_;
  if (p <= atom)
    return v0;
  return (p + theta_ - 1.0) / theta_;
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = -log(theta*t + 1 - theta)
 */
Scalar Nelsen2Copula::computeArchimedeanGenerator(const Scalar t) const
{
  if (theta_ == 1.0)
    return -std::log(t);
  if (theta_ < 0.5)
    return -std::log1p(-theta_ * (1.0 - t));
  return -std::log((1.0 - theta_) + theta_ * t);
}

/* Compute the inverse of the archimedean generator
 *
 * The finite generator endpoint phi(0)=-log(1-theta) clips the pseudo-inverse
 * to zero for t>=phi(0) when theta<1.  The independent case theta=1 uses
 * exp(-t) directly so small representable values are not lost to cancellation.
 */
Scalar Nelsen2Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (theta_ == 1.0)
    return std::exp(-t);
  return std::max(0.0, (std::expm1(-t) + theta_) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen2Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  return -theta_ / ((1.0 - theta_) + theta_ * t);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen2Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar denominator = (1.0 - theta_) + theta_ * t;
  return theta_ * theta_ / (denominator * denominator);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen2Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen2Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula */
Bool Nelsen2Copula::hasIndependentCopula() const { return theta_ == 1.0; }

/* Parameters value accessors */
void Nelsen2Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen2Copula(parameter[0]);
}

Point Nelsen2Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen2Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen2Copula::setTheta(const Scalar theta)
{
  if (!(theta > 0.0 && theta <= 1.0))
    throw InvalidArgumentException(HERE) << "Theta MUST be in ]0, 1], here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen2Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen2Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen2Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS