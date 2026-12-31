//                                               -*- C++ -*-
/**
 *  @brief The Nelsen3Copula distribution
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
#include "openturns/Nelsen3Copula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Nelsen3Copula)

static const Factory<Nelsen3Copula> Factory_Nelsen3Copula;

/* Default constructor */
Nelsen3Copula::Nelsen3Copula() : ArchimedeanCopula(), theta_(2.0)
{
  setName("Nelsen3Copula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
Nelsen3Copula::Nelsen3Copula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("Nelsen3Copula");
  // We set the dimension of the Nelsen3Copula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool Nelsen3Copula::operator==(const Nelsen3Copula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Nelsen3Copula::equals(const DistributionImplementation &other) const
{
  const Nelsen3Copula *p_other = dynamic_cast<const Nelsen3Copula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Nelsen3Copula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Nelsen3Copula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Nelsen3Copula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
Nelsen3Copula *Nelsen3Copula::clone() const { return new Nelsen3Copula(*this); }

/* Tell if the distribution is continuous
 *
 * The copula measure has a singular component on the clip curve
 * theta^2*u*v=(1-u)(1-v): the conditional law of V given U=u has an atom
 * there (the conditional CDF jumps from 0 to the atom mass when v crosses
 * the support boundary v0(u)), hence the distribution is not continuous in
 * the measure-theoretic sense and the CDF is the copula function itself, not
 * the integral of the PDF.
 */
Bool Nelsen3Copula::isContinuous() const { return false; }

/* Get one realization of the distribution
 *
 * Closed form, more efficient than the base Rosenblatt inversion of
 * DistributionImplementation::getRealization (which calls a Brent solver per
 * sample): the conditional CDF of V given U=u is a quadratic rational function
 * of v, so the inversion solves a quadratic equation with no iteration. The
 * non-strict generator (phi(0) = 1 < inf) produces a singular component (atom
 * of conditional mass m(u)) on the curve theta^2*u*v=(1-u)(1-v).
 */
Point Nelsen3Copula::getRealization() const
{
  Point realization(2);
  const Scalar u = RandomGenerator::Generate();
  const Scalar w = RandomGenerator::Generate();
  realization[0] = u;
  // Support boundary v0(u) of the conditional law and its atom mass
  const Scalar beta = 1.0 - u;
  const Scalar alpha = theta_ * theta_ * u + beta;
  const Scalar v0 = beta / alpha;
  const Scalar theta2minus1 = theta_ * theta_ - 1.0;
  const Scalar theta1sq = (theta_ - 1.0) * (theta_ - 1.0);
  const Scalar atom = (1.0 + theta2minus1 * v0) / (theta_ * theta_ - theta1sq * (1.0 - u) * (1.0 - v0));
  if (w < atom)
  {
    realization[1] = v0;
  }
  else
  {
    realization[1] = computeConditionalQuantile(w, Point(1, u));
  }
  return realization;
}

/* Get the DDF of the distribution */
Point Nelsen3Copula::computeDDF(const Point &point) const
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
  // Density c(u,v) = 2*theta^3*(theta-1)*(1+(theta-1)u)*(1+(theta-1)v)/den^3
  // on the unclipped region; the copula measure has a singular component on the
  // curve num=0, follow the Clayton W convention (Infinity on the curve, 0
  // where the CDF vanishes)
  const Scalar num = theta_ * theta_ * u * v - (1.0 - u) * (1.0 - v);
  if (std::abs(num) <= 1.0e-12)
    return Point(2, SpecFunc::Infinity);
  if (num <= 0.0)
    return Point(2, 0.0);
  const Scalar den = theta_ * theta_ - (theta_ - 1.0) * (theta_ - 1.0) * (1.0 - u) * (1.0 - v);
  const Scalar density = 2.0 * theta_ * theta_ * theta_ * (theta_ - 1.0) * (1.0 + (theta_ - 1.0) * u) *
                         (1.0 + (theta_ - 1.0) * v) / (den * den * den);
  // OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF):
  // d log c/du = (theta-1)/(1+(theta-1)u)-3*(theta-1)*(1-v)/den, symmetrically
  // for d log c/dv
  Point ddf(2);
  ddf[0] = density * (theta_ - 1.0) * (1.0 / (1.0 + (theta_ - 1.0) * u) - 3.0 * (theta_ - 1.0) * (1.0 - v) / den);
  ddf[1] = density * (theta_ - 1.0) * (1.0 / (1.0 + (theta_ - 1.0) * v) - 3.0 * (theta_ - 1.0) * (1.0 - u) / den);
  return ddf;
}

/* Get the PDF of the distribution */
Scalar Nelsen3Copula::computePDF(const Point &point) const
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
  // Density c(u,v) = 2*theta^3*(theta-1)*(1+(theta-1)u)*(1+(theta-1)v)/den^3
  // on the unclipped region; the copula measure has a singular component on the
  // curve num=0, follow the Clayton W convention (Infinity on the curve, 0
  // where the CDF vanishes)
  const Scalar num = theta_ * theta_ * u * v - (1.0 - u) * (1.0 - v);
  if (std::abs(num) <= 1.0e-12)
    return SpecFunc::Infinity;
  const Scalar den = theta_ * theta_ - (theta_ - 1.0) * (theta_ - 1.0) * (1.0 - u) * (1.0 - v);
  return (num > 0.0) ? 2.0 * theta_ * theta_ * theta_ * (theta_ - 1.0) * (1.0 + (theta_ - 1.0) * u) *
                           (1.0 + (theta_ - 1.0) * v) / (den * den * den)
                     : 0.0;
}

/* Get the CDF of the distribution */
Scalar Nelsen3Copula::computeCDF(const Point &point) const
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
  // If we are in the support: C = max(num/den, 0), den > 0 always for theta>=1
  const Scalar num = theta_ * theta_ * u * v - (1.0 - u) * (1.0 - v);
  const Scalar den = theta_ * theta_ - (theta_ - 1.0) * (theta_ - 1.0) * (1.0 - u) * (1.0 - v);
  return SpecFunc::Clip01(num / den);
}

/* Get the Kendall concordance of the distribution
 *
 * tau = 1/3 - 4/(3*theta), derived symbolically with sympy from
 * tau = 4*E[C(U,V)] - 1 over the unclipped region (the singular component lies
 * on C=0 and contributes nothing). The base numerical evaluation of
 * DistributionImplementation::getKendallTau is unusable here: the nested
 * quadrature produces NaN or Inf (theta=1, theta=5) where the closed form gives
 * -1 and 1/15.
 */
CorrelationMatrix Nelsen3Copula::getKendallTau() const
{
  CorrelationMatrix tau(2);
  tau(0, 1) = (theta_ - 4.0) / (3.0 * theta_);
  return tau;
}

/* Get the quantile of the distribution */
Point Nelsen3Copula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // Diagonal quantile: (theta^2*u^2-(1-u)^2)/(theta^2-(theta-1)^2(1-u)^2)=q,
  // a quadratic equation in u with the single root in [0, 1]
  const Scalar numerator = 2.0 * q * theta_ - q + 1.0;
  const Scalar denominator = q * theta_ - q + theta_ + 1.0;
  return Point(2, numerator / denominator);
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Nelsen3Copula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  if (!(v < 1.0))
    return 1.0;
  // The conditional CDF is dC/du evaluated at (u,v) on the unclipped region and
  // vanishes on the clip region num<0; at the support boundary num=0 it equals
  // the atom mass (right-continuous CDF). Points within the 1e-12 band of the
  // clip curve are treated as being on it, like computePDF does.
  const Scalar num = theta_ * theta_ * u * v - (1.0 - u) * (1.0 - v);
  if (num < -1.0e-12)
    return 0.0;
  const Scalar num_u = theta_ * theta_ * v + 1.0 - v;
  const Scalar den = theta_ * theta_ - (theta_ - 1.0) * (theta_ - 1.0) * (1.0 - u) * (1.0 - v);
  const Scalar den_u = (theta_ - 1.0) * (theta_ - 1.0) * (1.0 - v);
  return SpecFunc::Clip01((num_u * den - num * den_u) / (den * den));
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q
 * with x = Xi, y = (X1,...,Xi-1)
 *
 * Closed form inversion of the conditional CDF, more efficient than the Brent
 * solver of the base implementation: F(v|u)=p is a quadratic equation in v,
 * A*v^2+B*v+C=0, whose unique root in [v0(u), 1] is the generalized inverse.
 */
Scalar Nelsen3Copula::computeConditionalQuantile(const Scalar p, const Point &xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension())
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning "
                                            "point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability "
                                            "level outside of [0, 1]";
  // Special case when no conditioning
  if (conditioningDimension == 0)
    return p;
  const Scalar u = xcond[0];
  if (!((u >= 0.0) && (u <= 1.0)))
    throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning "
                                            "component outside of [0, 1]";
  // Support boundary v0(u)=(1-u)/(theta^2*u+1-u) of the conditional law and its
  // atom mass: for p inside the jump of the conditional CDF the generalized
  // inverse is v0
  const Scalar beta = 1.0 - u;
  const Scalar alpha = theta_ * theta_ * u + beta;
  const Scalar v0 = beta / alpha;
  const Scalar theta2minus1 = theta_ * theta_ - 1.0;
  const Scalar theta1sq = (theta_ - 1.0) * (theta_ - 1.0);
  const Scalar delta = theta_ * theta_ - theta1sq * beta;
  const Scalar epsilon = theta1sq * beta;
  const Scalar atom = (1.0 + theta2minus1 * v0) / (theta_ * theta_ - theta1sq * beta * (1.0 - v0));
  if (p <= atom)
    return v0;
  if (p == 1.0)
    return 1.0;
  // F(v|u)=p reads A*v^2+B*v+C=0 with
  // A = epsilon*(theta^2-1)+theta1sq*alpha-p*epsilon^2
  // B = epsilon+(theta^2-1)*delta-theta1sq*(alpha+beta)-2*p*delta*epsilon
  // C = delta+theta1sq*beta-p*delta^2
  const Scalar A = epsilon * theta2minus1 + theta1sq * alpha - p * epsilon * epsilon;
  const Scalar B = epsilon + theta2minus1 * delta - theta1sq * (alpha + beta) - 2.0 * p * delta * epsilon;
  const Scalar C = delta + theta1sq * beta - p * delta * delta;
  Scalar v;
  if (std::abs(A) <= 1.0e-12)
  {
    // Degenerate quadratic: the equation is linear, B*v+C=0
    v = -C / B;
  }
  else
  {
    // Stable quadratic roots: q = -0.5*(B + copysign(sqrt(discriminant), B)),
    // the two roots being q/A and C/q (0 and -B/A when C=0), so that no
    // cancellation occurs and a zero q cannot produce 0/0
    const Scalar discriminant = std::max(0.0, B * B - 4.0 * A * C);
    const Scalar rootFactor = -0.5 * (B + std::copysign(std::sqrt(discriminant), B));
    const Scalar root1 = (C == 0.0) ? 0.0 : rootFactor / A;
    const Scalar root2 = (C == 0.0) ? -B / A : C / rootFactor;
    // The conditional CDF is increasing on [v0, 1], so the equation has a
    // unique root there; pick it
    const Scalar tolerance = 1.0e-12;
    v = (root1 >= v0 - tolerance) && (root1 <= 1.0 + tolerance) ? root1 : root2;
  }
  return SpecFunc::Clip01(v);
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = (1-t)/(1+(theta-1)t)
 */
Scalar Nelsen3Copula::computeArchimedeanGenerator(const Scalar t) const
{
  return (1.0 - t) / (1.0 + (theta_ - 1.0) * t);
}

/* Compute the inverse of the archimedean generator */
Scalar Nelsen3Copula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  if (t >= 1.0)
    return 0.0;
  return (1.0 - t) / (1.0 + (theta_ - 1.0) * t);
}

/* Compute the derivative of the archimedean generator */
Scalar Nelsen3Copula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar denominator = 1.0 + (theta_ - 1.0) * t;
  return -theta_ / (denominator * denominator);
}

/* Compute the second derivative of the archimedean generator */
Scalar Nelsen3Copula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar denominator = 1.0 + (theta_ - 1.0) * t;
  return 2.0 * theta_ * (theta_ - 1.0) / (denominator * denominator * denominator);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix Nelsen3Copula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix Nelsen3Copula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 8: C_1=W and C_inf=Pi/(Sigma-Pi); no theta gives C=uv.
 */
Bool Nelsen3Copula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void Nelsen3Copula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = Nelsen3Copula(parameter[0]);
}

Point Nelsen3Copula::getParameter() const { return Point(1, theta_); }

Description Nelsen3Copula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void Nelsen3Copula::setTheta(const Scalar theta)
{
  if (!(theta >= 1.0) || !std::isfinite(theta))
    throw InvalidArgumentException(HERE) << "Theta MUST be in [1, +inf[, here theta=" << theta;
  if (theta != theta_)
  {
    theta_ = theta;
    isAlreadyComputedCovariance_ = false;
  }
}

/* Theta accessor */
Scalar Nelsen3Copula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void Nelsen3Copula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void Nelsen3Copula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS