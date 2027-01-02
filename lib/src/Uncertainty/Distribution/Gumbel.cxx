//                                               -*- C++ -*-
/**
 *  @brief The Gumbel distribution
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
#include <cmath>
#include "openturns/Gumbel.hxx"
#include "openturns/RandomGenerator.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Distribution.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Gumbel)

static const Factory<Gumbel> Factory_Gumbel;

/* Default constructor */
Gumbel::Gumbel()
  : DistributionImplementation()
  , beta_(1.0)
  , gamma_(0.0)
{
  setName( "Gumbel" );
  setDimension( 1 );
  computeRange();
}

/* Parameters constructor */
Gumbel::Gumbel(const Scalar beta,
               const Scalar gamma)
  : DistributionImplementation()
  , beta_(0.0)
  , gamma_(gamma)
{
  setName("Gumbel");
  if (std::isnan(gamma)) throw InvalidArgumentException(HERE) << "Gamma MUST not be NaN";
  setBeta(beta);
  setDimension( 1 );
}

/* Comparison operator */
Bool Gumbel::operator ==(const Gumbel & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (beta_ == other.beta_) && (gamma_ == other.gamma_);
}

Bool Gumbel::equals(const DistributionImplementation & other) const
{
  const Gumbel* p_other = dynamic_cast<const Gumbel*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Gumbel::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Gumbel::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " beta=" << beta_
      << " gamma=" << gamma_;
  return oss;
}

String Gumbel::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(beta = " << beta_ << ", gamma = " << gamma_ << ")";
  return oss;
}

/* Virtual constructor */
Gumbel * Gumbel::clone() const
{
  return new Gumbel(*this);
}

/* Get one realization of the distribution */
Point Gumbel::getRealization() const
{
  return Point(1, gamma_ - beta_ * std::log(-std::log(RandomGenerator::Generate())));
}



/* Get the DDF of the distribution */
Point Gumbel::computeDDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar X = -(1.0 / beta_) * (point[0] - gamma_);
  if (X > SpecFunc::LogMaxScalar) return Point(1, 0.0);
  const Scalar expX = std::exp(X);
  return Point(1, (1.0 / beta_) * (1.0 / beta_) * (expX - 1.0) * expX * std::exp(-expX));
}


/* Get the PDF of the distribution */
Scalar Gumbel::computePDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  return computePDF(point[0]);
}

Scalar Gumbel::computePDF(const Scalar u) const
{
  const Scalar X = -(1.0 / beta_) * (u - gamma_);
  if (X > SpecFunc::LogMaxScalar) return 0.0;
  const Scalar expX = std::exp(X);
  return (1.0 / beta_) * expX * std::exp(-expX);
}

Scalar Gumbel::computeLogPDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  return computeLogPDF(point[0]);
}

Scalar Gumbel::computeLogPDF(const Scalar u) const
{
  const Scalar X = -(1.0 / beta_) * (u - gamma_);
  return std::log((1.0 / beta_)) + X - std::exp(X);
}


/* Get the CDF of the distribution */
Scalar Gumbel::computeCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  return computeCDF(point[0]);
}

Scalar Gumbel::computeCDF(const Scalar u) const
{
  const Scalar x = -(1.0 / beta_) * (u - gamma_);
  const Scalar expX = std::exp(x);
  return std::exp(-expX);
}

Scalar Gumbel::computeComplementaryCDF(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  return computeComplementaryCDF(point[0]);
}

Scalar Gumbel::computeComplementaryCDF(const Scalar u) const
{
  const Scalar x = -(1.0 / beta_) * (u - gamma_);
  const Scalar expX = std::exp(x);
  // -2.419227917539996841 = numerical bound for which the approximation has a relative error less than 1e-16
  if (x < -2.419227917539996841)
  {
    Scalar value = expX;
    Scalar coeff = expX;
    for (UnsignedInteger i = 2; i < 10; ++i)
    {
      coeff *= -expX / static_cast<Scalar>(i);
      value += coeff;
    }
    return value;
  }
  return 1.0 - std::exp(-expX);
}

/* Compute the entropy of the distribution */
Scalar Gumbel::computeEntropy() const
{
  return -std::log((1.0 / beta_)) + SpecFunc::EulerConstant + 1.0;
}

/* Get the characteristic function of the distribution, i.e. phi(u) = E(exp(I*u*X)) */
Complex Gumbel::computeCharacteristicFunction(const Scalar x) const
{
  // Multiply the centered log-domain exponential and the location phase
  // separately so that a large location keeps its phase.
  const Complex centeredLog = SpecFunc::LogGamma(Complex(1.0, -x * beta_));
  return std::exp(centeredLog) * std::exp(Complex(0.0, gamma_ * x));
}

Complex Gumbel::computeLogCharacteristicFunction(const Scalar x) const
{
  const Complex centeredLog = SpecFunc::LogGamma(Complex(1.0, -x * beta_));
  Scalar phase = centeredLog.imag() + gamma_ * x;
  const Complex direction = std::exp(Complex(0.0, centeredLog.imag()))
                            * std::exp(Complex(0.0, gamma_ * x));
  if (std::abs(std::exp(Complex(0.0, phase)) - direction) > 1.0e-8)
    phase = std::atan2(direction.imag(), direction.real());
  return Complex(centeredLog.real(), phase);
}

/* Get the PDFGradient of the distribution */
Point Gumbel::computePDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar X = -(1.0 / beta_) * (point[0] - gamma_);
  if (X > SpecFunc::LogMaxScalar) return Point(2, 0.0);
  const Scalar x = point[0] - gamma_;
  const Scalar expX = std::exp(X);
  const Scalar pdf = (1.0 / beta_) * expX * std::exp(-expX);
  Point pdfGradient(2);
  pdfGradient[0] = (x * (1.0 - expX) - beta_) * std::exp((-beta_ * expX - x) / beta_) / (beta_ * beta_ * beta_);
  pdfGradient[1] = (1.0 / beta_) * (1.0 - expX) * pdf;
  return pdfGradient;
}

/* Get the CDFGradient of the distribution */
Point Gumbel::computeCDFGradient(const Point & point) const
{
  if (point.getDimension() != 1) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=1, here dimension=" << point.getDimension();

  const Scalar X = -(1.0 / beta_) * (point[0] - gamma_);
  if (X > SpecFunc::LogMaxScalar) return Point(2, 0.0);
  const Scalar x = point[0] - gamma_;
  const Scalar expX = std::exp(X);
  const Scalar cdf = std::exp(-expX);
  Point cdfGradient(2);
  cdfGradient[0] = -x * expX * std::exp(-expX) / (beta_ * beta_);
  cdfGradient[1] = -(1.0 / beta_) * expX * cdf;
  return cdfGradient;
}

/* Get the quantile of the distribution */
Scalar Gumbel::computeScalarQuantile(const Scalar prob,
                                     const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  if (tail) return gamma_ - std::log(-log1p(-prob)) / (1.0 / beta_);
  return gamma_ - std::log(-std::log(prob)) / (1.0 / beta_);
}

Scalar Gumbel::computeProbability(const Interval & interval) const
{
  if (interval.getDimension() != 1)
    throw InvalidArgumentException(HERE) << "computeProbability expected an interval of dimension=" << dimension_ << ", got dimension=" << interval.getDimension();
  return computeProbabilityGeneral1D(interval);
}

/* Compute the mean of the distribution */
void Gumbel::computeMean() const
{
  mean_ = Point(1, gamma_ + SpecFunc::EulerConstant / (1.0 / beta_));
  isAlreadyComputedMean_ = true;
}

/* Get the standard deviation of the distribution */
Point Gumbel::getStandardDeviation() const
{
  return Point(1, SpecFunc::PI_SQRT6 / (1.0 / beta_));
}

/* Get the skewness of the distribution */
Point Gumbel::getSkewness() const
{
  // 1.139547099404648657492793 = 12 * sqrt(6) * Zeta(3) / Pi^3
  return Point(1, 1.139547099404648657492793);
}

/* Get the kurtosis of the distribution */
Point Gumbel::getKurtosis() const
{
  // 5.4 = 27/5
  return Point(1, 5.4);
}

/* Get the standard representative in the parametric family, associated with the standard moments */
Distribution Gumbel::getStandardRepresentative() const
{
  Gumbel standard(1.0, 0.0);
  standard.setDescription(getDescription());
  return standard;
}

/* Compute the covariance of the distribution */
void Gumbel::computeCovariance() const
{
  covariance_ = CovarianceMatrix(1);
  covariance_(0, 0) = SpecFunc::PI2_6 / ((1.0 / beta_) * (1.0 / beta_));
  isAlreadyComputedCovariance_ = true;
}

/* Parameters value accessor */
Point Gumbel::getParameter() const
{
  return {beta_, gamma_};
}

void Gumbel::setParameter(const Point & parameter)
{
  if (parameter.getSize() != 2) throw InvalidArgumentException(HERE) << "Error: expected 2 parameters, got " << parameter.getSize();
  *this = Gumbel(parameter[0], parameter[1]);
}

/* Parameters description accessor */
Description Gumbel::getParameterDescription() const
{
  return {"beta", "gamma"};
}

/* M accessor */
void Gumbel::setBeta(const Scalar beta)
{
  if (!(beta > 0.0)) throw InvalidArgumentException(HERE) << "Beta MUST be positive";
  if (beta != beta_)
  {
    beta_ = beta;
    isAlreadyComputedMean_ = false;
    isAlreadyComputedCovariance_ = false;
    computeRange();
  }
}

Scalar Gumbel::getBeta() const
{
  return beta_;
}

void Gumbel::setGamma(const Scalar gamma)
{
  if (std::isnan(gamma)) throw InvalidArgumentException(HERE) << "Gamma MUST not be NaN";
  if (gamma != gamma_)
  {
    gamma_ = gamma;
    isAlreadyComputedMean_ = false;
    // The covariance does not depend on gamma
    computeRange();
  }
}

Scalar Gumbel::getGamma() const
{
  return gamma_;
}

/* Method save() stores the object through the StorageManager */
void Gumbel::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "beta_", beta_ );
  adv.saveAttribute( "gamma_", gamma_ );
}

/* Method load() reloads the object from the StorageManager */
void Gumbel::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  if (adv.hasAttribute("alpha_"))
  {
    LOGINFO("in Gumbel::load, using old parametrization");
    Scalar alpha = 0.0;
    Scalar beta = 0.0;
    adv.loadAttribute( "alpha_", alpha );
    adv.loadAttribute( "beta_", beta );
    beta_ = 1.0 / alpha;
    gamma_ = beta;
  }
  else
  {
    adv.loadAttribute( "beta_", beta_ );
    adv.loadAttribute( "gamma_", gamma_ );
  }
  computeRange();
}



END_NAMESPACE_OPENTURNS
