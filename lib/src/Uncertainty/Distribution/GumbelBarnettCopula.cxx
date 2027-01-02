//                                               -*- C++ -*-
/**
 *  @brief The GumbelBarnettCopula distribution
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
#include "openturns/GumbelBarnettCopula.hxx"
#include "openturns/Exception.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/SpecFunc.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GumbelBarnettCopula)

static const Factory<GumbelBarnettCopula> Factory_GumbelBarnettCopula;

/* Default constructor */
GumbelBarnettCopula::GumbelBarnettCopula() : ArchimedeanCopula(), theta_(0.5)
{
  setName("GumbelBarnettCopula");
  setDimension(2);
  computeRange();
}

/* Parameters constructor */
GumbelBarnettCopula::GumbelBarnettCopula(const Scalar theta) : ArchimedeanCopula(), theta_(0.0)
{
  setName("GumbelBarnettCopula");
  // We set the dimension of the GumbelBarnettCopula distribution
  setDimension(2);
  setTheta(theta);
  computeRange();
}

/* Comparison operator */
Bool GumbelBarnettCopula::operator==(const GumbelBarnettCopula &other) const
{
  if (this == &other)
    return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool GumbelBarnettCopula::equals(const DistributionImplementation &other) const
{
  const GumbelBarnettCopula *p_other = dynamic_cast<const GumbelBarnettCopula *>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String GumbelBarnettCopula::__repr__() const
{
  OSS oss(true);
  oss << "class=" << GumbelBarnettCopula::GetClassName() << " name=" << getName() << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String GumbelBarnettCopula::__str__(const String &) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_ << ")";
  return oss;
}

/* Virtual constructor */
GumbelBarnettCopula *GumbelBarnettCopula::clone() const { return new GumbelBarnettCopula(*this); }

/* Get the quantile of the distribution
 *
 * Diagonal quantile: C(u,u)=u^2*exp(-theta*log(u)^2)=q. With w=-log(u) the
 * equation reads theta*w^2+2*w=-log(q), a quadratic in w whose nonnegative
 * root w=(-1+sqrt(1+x))/theta (x=-theta*log(q)) is evaluated in the stable
 * form w=x/(theta*(1+sqrt(1+x))) to avoid the cancellation of sqrt(1+x)-1.
 * Sampling needs no override: the generator is strict and the conditional CDF
 * of V given U=u is v^(1-theta*log(u))*(1-theta*log(v)), whose inversion in v
 * is a Lambert-W equation with no elementary closed form, so the base
 * Rosenblatt inversion with the Brent conditional quantile (method M6) is used;
 * the Genest-MacKay inversion (M2) would require (phi')^{-1}, also
 * transcendental here.
 */
Point GumbelBarnettCopula::computeQuantile(const Scalar prob, const Bool tail) const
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
  // x = -theta*log(q), computed as -theta*log1p(q-1) for q close to 1
  const Scalar x = -theta_ * std::log1p(q - 1.0);
  // Stable form of w = (-1+sqrt(1+x))/theta
  const Scalar w = x / (theta_ * (1.0 + std::sqrt(1.0 + x)));
  return Point(2, std::exp(-w));
}

/* Get the DDF of the distribution
 *
 * OT's DDF convention is the gradient of the PDF (ClaytonCopula::computeDDF),
 * verified by DistributionValidation::checkDDF against a finite difference of
 * the PDF: ddf = (dc/du, dc/dv). With c = E*B, E = exp(-theta*log(u)*log(v))
 * and B = theta^2*log(u)*log(v)-theta*log(u)-theta*log(v)-theta+1, the chain
 * rule gives dc/du = E*theta*(theta*log(v)-1-log(v)*B)/u and symmetrically
 * dc/dv = E*theta*(theta*log(u)-1-log(u)*B)/v.
 */
Point GumbelBarnettCopula::computeDDF(const Point &point) const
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
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar E = std::exp(-theta_ * logU * logV);
  const Scalar B = theta_ * theta_ * logU * logV - theta_ * logU - theta_ * logV - theta_ + 1.0;
  Point ddf(2);
  ddf[0] = E * theta_ * (theta_ * logV - 1.0 - logV * B) / u;
  ddf[1] = E * theta_ * (theta_ * logU - 1.0 - logU * B) / v;
  return ddf;
}

/* Get the PDF of the distribution */
Scalar GumbelBarnettCopula::computePDF(const Point &point) const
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
  // c(u,v) = E*(theta^2*log(u)*log(v)-theta*log(u)-theta*log(v)-theta+1) with
  // E = exp(-theta*log(u)*log(v)); the bracket is nonnegative on ]0,1[^2
  const Scalar logU = std::log1p(u - 1.0);
  const Scalar logV = std::log1p(v - 1.0);
  const Scalar E = std::exp(-theta_ * logU * logV);
  return E * (theta_ * theta_ * logU * logV - theta_ * logU - theta_ * logV - theta_ + 1.0);
}

/* Get the log-PDF of the distribution
 *
 * The density is c=exp(-theta*log(u)*log(v))*((1-theta*log(u))*(1-theta*
 * log(v))-theta); the logarithm is returned directly so that extreme theta
 * values do not underflow the density before it is logged.
 */
Scalar GumbelBarnettCopula::computeLogPDF(const Point &point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension
                                         << ", here dimension=" << point.getDimension();
  const Scalar u = point[0];
  const Scalar v = point[1];
  if ((u <= 0.0) || (u >= 1.0) || (v <= 0.0) || (v >= 1.0))
    return -SpecFunc::Infinity;
  const Scalar theta = theta_;
  const Scalar logU = std::log(u);
  const Scalar logV = std::log(v);
  const Scalar poly = (1.0 - theta * logU) * (1.0 - theta * logV) - theta;
  if (poly <= 0.0)
    return -SpecFunc::Infinity;
  return -theta * logU * logV + std::log(poly);
}

/* Get the CDF of the distribution */
Scalar GumbelBarnettCopula::computeCDF(const Point &point) const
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
  return u * v * std::exp(-theta_ * std::log1p(u - 1.0) * std::log1p(v - 1.0));
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar GumbelBarnettCopula::computeConditionalCDF(const Scalar xj, const Point &xcond) const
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
  // F(v|u) = v^(1-theta*log(u))*(1-theta*log(v))
  return std::pow(v, 1.0 - theta_ * std::log1p(u - 1.0)) * (1.0 - theta_ * std::log1p(v - 1.0));
}

/* Compute the archimedean generator of the archimedean copula, i.e.
 * phi(t) = log(1-theta*log(t))
 *
 * log(t) is evaluated as log1p(t-1) so that t close to 1 keeps full precision.
 */
Scalar GumbelBarnettCopula::computeArchimedeanGenerator(const Scalar t) const
{
  return std::log1p(-theta_ * std::log1p(t - 1.0));
}

/* Compute the inverse of the archimedean generator */
Scalar GumbelBarnettCopula::computeInverseArchimedeanGenerator(const Scalar t) const
{
  return std::exp((1.0 - std::exp(t)) / theta_);
}

/* Compute the derivative of the archimedean generator */
Scalar GumbelBarnettCopula::computeArchimedeanGeneratorDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  return theta_ / (t * (theta_ * logT - 1.0));
}

/* Compute the second derivative of the archimedean generator */
Scalar GumbelBarnettCopula::computeArchimedeanGeneratorSecondDerivative(const Scalar t) const
{
  const Scalar logT = std::log1p(t - 1.0);
  const Scalar denominator = theta_ * logT - 1.0;
  return -theta_ * (theta_ * logT + theta_ - 1.0) / (t * t * denominator * denominator);
}

/* Compute the upper tail dependence matrix */
CorrelationMatrix GumbelBarnettCopula::computeUpperTailDependenceMatrix() const
{
  // lambdaU = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Compute the lower tail dependence matrix */
CorrelationMatrix GumbelBarnettCopula::computeLowerTailDependenceMatrix() const
{
  // lambdaL = 0
  CorrelationMatrix result(getDimension());
  return result;
}

/* Tell if the distribution has independent copula
 *
 * Table 4.1 row 9: C_0=Pi is a limit as theta->0+, not attained (theta>0).
 */
Bool GumbelBarnettCopula::hasIndependentCopula() const { return false; }

/* Parameters value accessors */
void GumbelBarnettCopula::setParameter(const Point &parameter)
{
  if (parameter.getSize() != 1)
    throw InvalidArgumentException(HERE) << "Error: expected 1 value, got " << parameter.getSize();
  *this = GumbelBarnettCopula(parameter[0]);
}

Point GumbelBarnettCopula::getParameter() const { return Point(1, theta_); }

Description GumbelBarnettCopula::getParameterDescription() const { return Description(1, "theta"); }

/* Theta accessor */
void GumbelBarnettCopula::setTheta(const Scalar theta)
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
Scalar GumbelBarnettCopula::getTheta() const { return theta_; }

/* Method save() stores the object through the StorageManager */
void GumbelBarnettCopula::save(Advocate &adv) const
{
  ArchimedeanCopula::save(adv);
  adv.saveAttribute("theta_", theta_);
}

/* Method load() reloads the object from the StorageManager */
void GumbelBarnettCopula::load(Advocate &adv)
{
  ArchimedeanCopula::load(adv);
  adv.loadAttribute("theta_", theta_);
  computeRange();
}

END_NAMESPACE_OPENTURNS