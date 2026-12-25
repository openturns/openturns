//                                               -*- C++ -*-
/**
 *  @brief The Dirichlet distribution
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
#include <algorithm>
#include <cmath>
#include "openturns/Indices.hxx"
#include "openturns/Dirichlet.hxx"
#include "openturns/DirichletCDF.hxx"
#include "openturns/Beta.hxx"
#include "openturns/Distribution.hxx"
#include "openturns/CovarianceMatrix.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/OSS.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(Dirichlet)

static const Factory<Dirichlet> Factory_Dirichlet;



/* Default constructor */
Dirichlet::Dirichlet()
  : DistributionImplementation()
{
  setName("Dirichlet");
  setTheta(Point(2, 1.0));
  isParallel_ = false;
}

/* Parameters constructor */
Dirichlet::Dirichlet(const Point & theta)
  : DistributionImplementation()
{
  setName("Dirichlet");
  setTheta(theta);
  isParallel_ = false;
}

/* Comparison operator */
Bool Dirichlet::operator ==(const Dirichlet & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && theta_ == other.theta_;
}

Bool Dirichlet::equals(const DistributionImplementation & other) const
{
  const Dirichlet* p_other = dynamic_cast<const Dirichlet*>(&other);
  return p_other && (*this == *p_other);
}

/* String converter */
String Dirichlet::__repr__() const
{
  OSS oss(true);
  oss << "class=" << Dirichlet::GetClassName()
      << " name=" << getName()
      << " dimension=" << getDimension()
      << " theta=" << theta_;
  return oss;
}

String Dirichlet::__str__(const String & ) const
{
  OSS oss(false);
  oss << getClassName() << "(theta = " << theta_.__str__() << ")";
  return oss;
}

/* Virtual constructor */
Dirichlet * Dirichlet::clone() const
{
  return new Dirichlet(*this);
}

/* Compute the numerical range of the distribution given the parameters values */
void Dirichlet::computeRange()
{
  setRange(Interval(Point(theta_.getSize() - 1, 0.0), Point(theta_.getSize() - 1, 1.0)));
}

/* Get one realization of the distribution. We use the representation:
 * X_k = Y_k / (Y_1 + ... + Y_{d+1}) where the Y_i are independent and
 * Y_i has a Gamma(theta_i) distribution
 */
Point Dirichlet::getRealization() const
{
  const UnsignedInteger dimension = getDimension();
  if (dimension == 1) return Point(1, DistFunc::rBeta(theta_[0], theta_[1]));
  Point realization(dimension);
  Scalar sum = DistFunc::rGamma(theta_[dimension]);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar yI = DistFunc::rGamma(theta_[i]);
    sum += yI;
    realization[i] = yI;
  }
  return realization * (1.0 / sum);
}

/* Get the PDF of the distribution */
Scalar Dirichlet::computePDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  const Scalar logPDF = computeLogPDF(point);
  return std::exp(logPDF);
}

Scalar Dirichlet::computeLogPDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  Scalar sum = 0.0;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar xI = point[i];
    // Also rejects NaN.
    if (!(xI >= 0.0)) return SpecFunc::LowestScalar;
    sum += xI;
  }
  if (sum > 1.0) return SpecFunc::LowestScalar;

  /* Evaluate the continuous extension of the density on the closed simplex
     when it is finite: a zero component with a positive exponent contributes
     a zero factor, while a unit exponent contributes a unit factor. Singular
     exponents keep the zero convention of the Beta distribution. */
  Scalar logPDF = normalizationFactor_;
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar exponent = theta_[i] - 1.0;
    if (point[i] > 0.0) logPDF += exponent * std::log(point[i]);
    else if (exponent != 0.0) return SpecFunc::LowestScalar;
  }
  const Scalar slack = 1.0 - sum;
  const Scalar lastExponent = theta_[dimension] - 1.0;
  if (slack > 0.0) logPDF += lastExponent * log1p(-sum);
  else if (lastExponent != 0.0) return SpecFunc::LowestScalar;
  return logPDF;
}

/* Get the CDF of the distribution.  The dedicated numerical routes and the
   dispatcher are implemented in DirichletCDF.cxx and are described in:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005;
     G. Lauricella, "Sulle funzioni ipergeometriche a piu variabili",
     Rendiconti del Circolo Matematico di Palermo, 7, 111-158, 1893,
     DOI: 10.1007/BF03012437;
     H. Exton, "Multiple Hypergeometric Functions and Applications",
     Ellis Horwood, Chichester, 1976. */
Scalar Dirichlet::computeCDF(const Point & point) const
{
  const UnsignedInteger dimension = getDimension();
  if (point.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given point must have dimension=" << dimension << ", here dimension=" << point.getDimension();

  const Point theta(theta_.begin(), theta_.begin() + dimension);
  const Scalar beta = theta_[dimension];
  /* A quadrature rule needs at least three nodes, and a zero order would
     divide by zero in the tensor-product node count. */
  const UnsignedInteger maximumOrder = std::max(3UL, ResourceMap::GetAsUnsignedInteger("Dirichlet-DefaultIntegrationSize"));
  return DirichletCDF(point, theta, beta, maximumOrder);
}

/* Compute the probability content of an interval.  The dedicated box and
   corner routes in DirichletCDF.cxx follow:
     A. A. Gouda and T. Szántai, "On numerical calculation of probabilities
     according to Dirichlet distribution", Annals of Operations Research,
     177(1), 185-200, 2010, DOI: 10.1007/s10479-009-0601-9;
     A. A. E. M. Gouda, "Probability estimation and its applications", PhD
     thesis, Budapest University of Technology and Economics, 2005;
     H. Exton, "Multiple Hypergeometric Functions and Applications",
     Ellis Horwood, Chichester, 1976. */
Scalar Dirichlet::computeProbability(const Interval & interval) const
{
  const UnsignedInteger dimension = getDimension();
  if (interval.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: the given interval must have dimension=" << dimension << ", here dimension=" << interval.getDimension();

  const Interval reducedInterval(interval.intersect(getRange()));
  if (reducedInterval.isEmpty()) return 0.0;
  if (reducedInterval == getRange()) return 1.0;

  const Point theta(theta_.begin(), theta_.begin() + dimension);
  const Scalar beta = theta_[dimension];
  const UnsignedInteger maximumOrder = std::max(3UL, ResourceMap::GetAsUnsignedInteger("Dirichlet-DefaultIntegrationSize"));
  Scalar probability = 0.0;
  if (DirichletProbability(reducedInterval, theta, beta, maximumOrder, probability)) return probability;
  /* The dedicated rules only cover a bounded number of dimensions; beyond, the
     generic multidimensional integration of the density is used. */
  return DistributionImplementation::computeProbability(reducedInterval);
}

/* Get the quantile of the distribution */
Scalar Dirichlet::computeScalarQuantile(const Scalar prob,
                                        const Bool tail) const
{
  if (!((prob >= 0.0) && (prob <= 1.0)))
    throw InvalidArgumentException(HERE) << "computeScalarQuantile expected prob to belong to [0,1], but is " << prob;
  return DistFunc::qBeta(theta_[0], theta_[1], prob, tail);
}

/* Compute the PDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Dirichlet::computeConditionalPDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional PDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  const Scalar r = theta_[conditioningDimension];
  Scalar s = sumTheta_ - r;
  if (conditioningDimension == 0) return DistFunc::dBeta(r, s, xj);
  Scalar sumThetaConditioning = 0.0;
  Scalar sumY = 0.0;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (xcond[i] < 0.0) return 0.0;
    sumThetaConditioning += theta_[i];
    sumY += xcond[i];
  }
  if (sumY >= 1.0) return 0.0;
  s -= sumThetaConditioning;
  const Scalar z = xj / (1.0 - sumY);
  if (!((z > 0.0) && (z < 1.0))) return 0.0;
  return DistFunc::dBeta(r, s, z) / (1.0 - sumY);
}

Point Dirichlet::computeSequentialConditionalPDF(const Point & x) const
{
  const UnsignedInteger dimension = getDimension();
  if (x.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional PDF at a point of dimension=" << x.getDimension() << " not equal to the distribution dimension=" << dimension;
  Point result(dimension);
  Scalar sumY = 0.0;
  Scalar r = theta_[0];
  Scalar s = sumTheta_ - r;
  result[0] = DistFunc::dBeta(r, s, x[0]);
  for (UnsignedInteger conditioningDimension = 1; conditioningDimension < dimension; ++conditioningDimension)
  {
    sumY += x[conditioningDimension - 1];
    if (sumY < 0.0) return result;
    if (sumY >= 1.0) return result;
    r = theta_[conditioningDimension];
    s -= r;
    const Scalar z = x[conditioningDimension] / (1.0 - sumY);
    if (!((z > 0.0) && (z < 1.0))) break;
    result[conditioningDimension] = DistFunc::dBeta(r, s, z) / (1.0 - sumY);
  }
  return result;
}

/* Compute the CDF of Xi | X1, ..., Xi-1. x = Xi, y = (X1,...,Xi-1) */
Scalar Dirichlet::computeConditionalCDF(const Scalar xj, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional CDF with a conditioning point of dimension greater or equal to the distribution dimension.";
  const Scalar r = theta_[conditioningDimension];
  Scalar s = sumTheta_ - r;
  if (conditioningDimension == 0) return DistFunc::pBeta(r, s, xj);
  Scalar sumThetaConditioning = 0.0;
  Scalar sumY = 0.0;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (xcond[i] < 0.0) return 0.0;
    sumThetaConditioning += theta_[i];
    sumY += xcond[i];
  }
  if (!(sumY < 1.0)) return 1.0;
  s -= sumThetaConditioning;
  return DistFunc::pBeta(r, s, xj / (1.0 - sumY));
}

Point Dirichlet::computeSequentialConditionalCDF(const Point & x) const
{
  const UnsignedInteger dimension = getDimension();
  if (x.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional CDF at a point of dimension=" << x.getDimension() << " not equal to the distribution dimension=" << dimension;
  Point result(dimension);
  Scalar sumY = 0.0;
  Scalar r = theta_[0];
  Scalar s = sumTheta_ - r;
  result[0] = DistFunc::pBeta(r, s, x[0]);
  for (UnsignedInteger conditioningDimension = 1; conditioningDimension < dimension; ++conditioningDimension)
  {
    sumY += x[conditioningDimension - 1];
    if (sumY < 0.0) return result;
    if (sumY >= 1.0)
    {
      for (UnsignedInteger i = conditioningDimension; i < dimension; ++i) result[i] = 1.0;
      return result;
    }
    r = theta_[conditioningDimension];
    s -= r;
    const Scalar z = x[conditioningDimension] / (1.0 - sumY);
    result[conditioningDimension] = DistFunc::pBeta(r, s, z);
  }
  return result;
}

/* Compute the quantile of Xi | X1, ..., Xi-1, i.e. x such that CDF(x|y) = q with x = Xi, y = (X1,...,Xi-1) */
Scalar Dirichlet::computeConditionalQuantile(const Scalar p, const Point & xcond) const
{
  const UnsignedInteger conditioningDimension = xcond.getDimension();
  if (conditioningDimension >= getDimension()) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile with a conditioning point of dimension greater or equal to the distribution dimension.";
  if (!((p >= 0.0) && (p <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a probability level q=" << p << " outside of [0, 1]";
  Scalar sumThetaConditioning = 0.0;
  Scalar sumY = 0.0;
  for (UnsignedInteger i = 0; i < conditioningDimension; ++i)
  {
    if (!((xcond[i] >= 0.0) && (xcond[i] <= 1.0))) throw InvalidArgumentException(HERE) << "Error: cannot compute a conditional quantile for a conditioning point outside of the conditioning distribution range";
    sumThetaConditioning += theta_[i];
    sumY += xcond[i];
  }
  if (sumY >= 1.0) return 0.0;
  const Scalar r = theta_[conditioningDimension];
  const Scalar s = sumTheta_ - sumThetaConditioning - r;
  return (1.0 - sumY) * DistFunc::qBeta(r, s, p);
}

Point Dirichlet::computeSequentialConditionalQuantile(const Point & q) const
{
  const UnsignedInteger dimension = getDimension();
  if (q.getDimension() != dimension) throw InvalidArgumentException(HERE) << "Error: cannot compute a sequential conditional PDF at a quantile level vector of dimension=" << q.getDimension() << " not equal to the distribution dimension=" << dimension;
  Point result(dimension);
  Scalar sumY = 0.0;
  Scalar r = theta_[0];
  Scalar s = sumTheta_ - r;
  result[0] = DistFunc::qBeta(r, s, q[0]);
  for (UnsignedInteger conditioningDimension = 1; conditioningDimension < dimension; ++conditioningDimension)
  {
    sumY += result[conditioningDimension - 1];
    if (sumY < 0.0) return result;
    if (sumY >= 1.0) return result;
    r = theta_[conditioningDimension];
    s -= r;
    result[conditioningDimension] = (1.0 - sumY) * DistFunc::qBeta(r, s, q[conditioningDimension]);
  }
  return result;
}

/* Compute the mean of the distribution */
void Dirichlet::computeMean() const
{
  const UnsignedInteger dimension = getDimension();
  mean_ = Point(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i) mean_[i] = theta_[i] / sumTheta_;
  isAlreadyComputedMean_ = true;
}

/* Get the roughness, i.e. the L2-norm of the PDF */
Scalar Dirichlet::getRoughness() const
{
  const UnsignedInteger size = theta_.getSize();
  Scalar logNumerator = 0.0;
  Scalar sumTheta = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    if (theta_[i] <= 0.5) throw NotDefinedException(HERE) << "Error: the roughness is not defined for theta <= 0.5.";
    logNumerator += SpecFunc::LogGamma(2.0 * theta_[i] - 1.0);
    sumTheta += theta_[i];
  }
  Scalar logDenominator = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i) logDenominator += SpecFunc::LogGamma(theta_[i]);
  return std::exp(logNumerator - SpecFunc::LogGamma(2.0 * sumTheta - size) - 2.0 * (logDenominator - SpecFunc::LogGamma(sumTheta)));
}

/* Compute the entropy of the distribution */
Scalar Dirichlet::computeEntropy() const
{
  const UnsignedInteger dimension = getDimension();
  Scalar entropy = -normalizationFactor_ - (dimension + 1 - sumTheta_) * SpecFunc::Psi(sumTheta_);
  for (UnsignedInteger i = 0; i <= dimension; ++i)
    entropy -= (theta_[i] - 1.0) * SpecFunc::Psi(theta_[i]);
  return entropy;
}

/* Get the standard deviation of the distribution */
Point Dirichlet::getStandardDeviation() const
{
  const UnsignedInteger dimension = getDimension();
  Point sigma(dimension);
  Scalar factor = 1.0 / (sumTheta_ * std::sqrt(1.0 + sumTheta_));
  for (UnsignedInteger i = 0; i < dimension; ++i) sigma[i] = std::sqrt(theta_[i] * (sumTheta_ - theta_[i])) * factor;
  return sigma;
}

/* Get the skewness of the distribution */
Point Dirichlet::getSkewness() const
{
  const UnsignedInteger dimension = getDimension();
  Point skewness(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar thetaI = theta_[i];
    skewness[i] = 2.0 * (sumTheta_ - 2.0 * thetaI) / (sumTheta_ + 2.0) * std::sqrt((sumTheta_ + 1.0) / (thetaI * (sumTheta_ - thetaI)));
  }
  return skewness;
}

/* Get the kurtosis of the distribution */
Point Dirichlet::getKurtosis() const
{
  const UnsignedInteger dimension = getDimension();
  Point kurtosis(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar thetaI = theta_[i];
    kurtosis[i] = 3.0 * (sumTheta_ + 1.0) * (2.0 * sumTheta_ * sumTheta_ + thetaI * (sumTheta_ - 6.0) * (sumTheta_ - thetaI)) / (thetaI * (sumTheta_ - thetaI) * (3.0 + sumTheta_) * (2.0 + sumTheta_));
  }
  return kurtosis;
}

/* Compute the covariance of the distribution */
void Dirichlet::computeCovariance() const
{
  const UnsignedInteger dimension = getDimension();
  covariance_ = CovarianceMatrix(dimension);
  Scalar factor = 1.0 / (sumTheta_ * sumTheta_ * (1.0 + sumTheta_));
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    const Scalar thetaI = theta_[i];
    covariance_(i, i) = factor * (thetaI * (sumTheta_ - thetaI));
    for (UnsignedInteger j = 0; j < i; ++j) covariance_(i, j) = -factor * thetaI * theta_[j];
  }
  isAlreadyComputedCovariance_ = true;
}

/* Theta accessor */
void Dirichlet::setTheta(const Point & theta)
{
  const UnsignedInteger size = theta.getSize();
  if (size <= 1) throw InvalidArgumentException(HERE) << "Error: the parameter theta must be of size at least 2.";
  for (UnsignedInteger i = 0; i < size; ++i) if (!(theta[i] > 0.0)) throw InvalidArgumentException(HERE) << "Error: all the components of theta must be positive";
  // Compute the derived values in locals first: a rejected update must
  // leave the previous (valid) distribution unchanged.
  Scalar candidateSumTheta = 0.0;
  Scalar candidateNormalizationFactor = 0.0;
  for (UnsignedInteger i = 0; i < size; ++i)
  {
    const Scalar thetaI = theta[i];
    if (!(thetaI > 0.0)) throw InvalidArgumentException(HERE) << "Error: the vector theta must have positive components, here theta(" << i << ")=" << thetaI;
    candidateNormalizationFactor -= SpecFunc::LogGamma(thetaI);
    candidateSumTheta += thetaI;
  }
  candidateNormalizationFactor += SpecFunc::LogGamma(candidateSumTheta);
  // Huge theta overflows LogGamma/sum to inf/nan: the density and moments
  // are no longer representable in double, reject instead of propagating nan.
  if (!std::isfinite(candidateSumTheta) || !std::isfinite(candidateNormalizationFactor)) throw InvalidArgumentException(HERE) << "Error: Dirichlet theta is too large to be represented, got theta=" << theta;
  theta_ = theta;
  sumTheta_ = candidateSumTheta;
  normalizationFactor_ = candidateNormalizationFactor;
  setDimension(size - 1);
  isAlreadyComputedMean_ = false;
  isAlreadyComputedCovariance_ = false;
  computeRange();
}

Point Dirichlet::getTheta() const
{
  return theta_;
}

/* Get the distribution of the marginal distribution corresponding to indices dimensions */
Distribution Dirichlet::getMarginal(const Indices & indices) const
{
  const UnsignedInteger dimension = getDimension();
  if (!indices.check(dimension)) throw InvalidArgumentException(HERE) << "The indices of a marginal distribution must be in the range [0, dim-1] and must be different";
  if (dimension == 1) return clone();
  const UnsignedInteger outputDimension = indices.getSize();
  if (outputDimension == 1)
  {
    const UnsignedInteger index_i = indices[0];
    Beta marginal(theta_[index_i], sumTheta_ - theta_[index_i], 0.0, 1.0);
    marginal.setDescription({getDescription()[index_i]});
    return marginal;
  }
  Point thetaMarginal(outputDimension + 1);
  Scalar sumMarginal = 0.0;
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
  {
    const UnsignedInteger index_i = indices[i];
    const Scalar thetaI = theta_[index_i];
    sumMarginal += thetaI;
    thetaMarginal[i] = thetaI;
  }
  thetaMarginal[outputDimension] = sumTheta_ - sumMarginal;
  Dirichlet* marginal(new Dirichlet(thetaMarginal));
  marginal->setDescription(getDescription().select(indices));
  return marginal;
} // getMarginal(Indices)

/* Tell if the distribution has independent marginals */
Bool Dirichlet::hasIndependentCopula() const
{
  return getDimension() == 1;
}

/* Tell if the distribution has an elliptical copula */
Bool Dirichlet::hasEllipticalCopula() const
{
  return hasIndependentCopula();
}

DistributionImplementation::PointWithDescriptionCollection Dirichlet::getParametersCollection() const
{
  const UnsignedInteger dimension = getDimension();
  PointWithDescriptionCollection parameters(dimension);
  const Description description(getDescription());
  for (UnsignedInteger marginalIndex = 0; marginalIndex < dimension; ++marginalIndex)
  {
    PointWithDescription point(2);
    Description marginalDescription(point.getDimension());
    point[0] = theta_[marginalIndex];
    point[1] = sumTheta_ - theta_[marginalIndex];
    marginalDescription[0] = "theta";
    marginalDescription[1] = "sum theta";
    point.setDescription(marginalDescription);
    point.setName(description[marginalIndex]);
    parameters[marginalIndex] = point;
  } // marginalIndex
  return parameters;
}


void Dirichlet::setParametersCollection(const PointCollection & parametersCollection)
{
  const UnsignedInteger size = parametersCollection.getSize();
  const UnsignedInteger dimension = size;
  Point theta(dimension + 1);
  if ( size == 0 ) throw InvalidArgumentException(HERE) << "The collection is empty.";
  if ( parametersCollection[0].getSize() < 2 ) throw InvalidArgumentException(HERE) << "The collection is too small.";
  Scalar lastTheta = parametersCollection[0][0] + parametersCollection[0][1];// sum of all thetas
  for (UnsignedInteger i = 0; i < dimension; ++i)
  {
    theta[i] = parametersCollection[i][0];
    lastTheta -= theta[i]; // subtract each theta except the last one
  }
  theta[dimension] = lastTheta;
  setTheta(theta);
}

Point Dirichlet::getParameter() const
{
  return theta_;
}

void Dirichlet::setParameter(const Point & parameter)
{
  setTheta(parameter);
}

Description Dirichlet::getParameterDescription() const
{
  const UnsignedInteger dimension = getDimension();
  Description description(dimension + 1);
  for (UnsignedInteger i = 0; i <= dimension; ++ i)
  {
    description[i] = (OSS() << "theta_" << i);
  }
  return description;
}

/* Method save() stores the object through the StorageManager */
void Dirichlet::save(Advocate & adv) const
{
  DistributionImplementation::save(adv);
  adv.saveAttribute( "theta_", theta_ );
  adv.saveAttribute( "sumTheta_", sumTheta_ );
  adv.saveAttribute( "normalizationFactor_", normalizationFactor_ );
}

/* Method load() reloads the object from the StorageManager */
void Dirichlet::load(Advocate & adv)
{
  DistributionImplementation::load(adv);
  adv.loadAttribute( "theta_", theta_ );
  adv.loadAttribute( "sumTheta_", sumTheta_ );
  adv.loadAttribute( "normalizationFactor_", normalizationFactor_ );
  computeRange();
}

END_NAMESPACE_OPENTURNS
