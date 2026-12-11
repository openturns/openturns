//                                               -*- C++ -*-
/**
 *  @brief A class which implements the Gaussian process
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

#include "openturns/GaussianProcess.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Log.hxx"
#include "openturns/CovarianceMatrix.hxx"
#include "openturns/DistFunc.hxx"
#include "openturns/TriangularMatrix.hxx"
#include "openturns/KPermutationsDistribution.hxx"
#include "openturns/HMatrixFactory.hxx"
#include "openturns/HODLRMatrixParameters.hxx"
#include "openturns/ConstantFunction.hxx"
#include "openturns/Normal.hxx"
#include <cmath>

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(GaussianProcess)

static const Factory<GaussianProcess> Factory_GaussianProcess;

GaussianProcess::GaussianProcess()
  : ProcessImplementation()
  , covarianceModel_()
  , covarianceCholeskyFactor_(0)
  , covarianceHMatrix_()
  , hasStationaryTrend_(true)
  , checkedStationaryTrend_(true)
  , trend_()
  , stationaryTrendValue_(0.0)
{
  trend_ = TrendTransform(ConstantFunction(covarianceModel_.getInputDimension(), Point(getOutputDimension(), 0.0)), getMesh());
  setDescription(trend_.getOutputDescription());
}

/* Standard constructor  */
GaussianProcess::GaussianProcess(const TrendTransform & trend,
                                 const CovarianceModel & covarianceModel,
                                 const Mesh & mesh)
  : ProcessImplementation()
  , covarianceModel_(covarianceModel)
  , covarianceCholeskyFactor_(0)
  , covarianceHMatrix_()
  , hasStationaryTrend_(false)
  , checkedStationaryTrend_(false)
  , trend_(trend)
  , stationaryTrendValue_(trend.getOutputDimension())
{
  if (trend.getTrendFunction().getInputDimension() != covarianceModel.getInputDimension()) throw InvalidArgumentException(HERE) << "Error: the given trend has an input dimension=" << trend.getTrendFunction().getInputDimension() << " different from the covariance model input dimension=" << covarianceModel.getInputDimension();
  if (trend.getOutputDimension() != covarianceModel.getOutputDimension()) throw InvalidArgumentException(HERE) << "Error: the given trend has an output dimension=" << trend.getOutputDimension() << " different from the covariance model dimension=" << covarianceModel.getOutputDimension();
  setMesh(mesh);
  setOutputDimension(covarianceModel.getOutputDimension());
  setDescription(trend_.getOutputDescription());
}

GaussianProcess::GaussianProcess(const CovarianceModel & covarianceModel,
                                 const Mesh & mesh)
  : ProcessImplementation()
  , covarianceModel_(covarianceModel)
  , covarianceCholeskyFactor_(0)
  , covarianceHMatrix_()
  , hasStationaryTrend_(true)
  , checkedStationaryTrend_(true)
  , trend_()
  , stationaryTrendValue_(covarianceModel.getOutputDimension())
{
  // We use the upper class accessor to prevent the reinitialization of the flags
  ProcessImplementation::setMesh(mesh);
  setOutputDimension(covarianceModel.getOutputDimension());
  trend_ = TrendTransform(ConstantFunction(getInputDimension(), Point(getOutputDimension(), 0.0)), getMesh());
  setDescription(trend_.getOutputDescription());
}

/* Virtual constructor */
GaussianProcess * GaussianProcess::clone() const
{
  return new GaussianProcess(*this);
}

/* Comparison operators */
Bool GaussianProcess::operator ==(const GaussianProcess & other) const
{
  if (this == &other) return true;
  return hasEqualBase(other) && (covarianceModel_ == other.covarianceModel_);
}

Bool GaussianProcess::equals(const ProcessImplementation & other) const
{
  const GaussianProcess * p_other = dynamic_cast<const GaussianProcess *>(&other);
  return p_other && (*this == *p_other);
}

void GaussianProcess::initialize() const
{
  // There is a specific regularization for h-matrices
  if (samplingMethod_ == SamplingMethod::HMAT)
  {
    HMatrixFactory hmatFactory;
    HMatrixParameters hmatrixParameters;
    LOGINFO(OSS() << "Assemble and factor the covariance matrix");
    covarianceHMatrix_ = hmatFactory.build(mesh_.getVertices(), covarianceModel_.getOutputDimension(), true, hmatrixParameters);
    if (covarianceModel_.getOutputDimension() == 1)
    {
      CovarianceAssemblyFunction simple(covarianceModel_, mesh_.getVertices());
      covarianceHMatrix_.assemble(simple, hmatrixParameters, 'L');
    }
    else
    {
      CovarianceBlockAssemblyFunction block(covarianceModel_, mesh_.getVertices());
      covarianceHMatrix_.assemble(block, hmatrixParameters, 'L');
    }
    // The factorization must be the Cholesky one: after an LLt factorization
    // hmat-oss stores the triangular factor, so gemv computes L.z which yields
    // a N(0, C) realization. An LU factorization would store the original
    // matrix, and gemv would compute C.z, i.e. a N(0, C^2) realization.
    covarianceHMatrix_.factorize("LLt");
  }
  else if (samplingMethod_ == SamplingMethod::HODLR)
  {
    LOGINFO(OSS() << "Assemble and factor the HODLR covariance matrix");
    HODLRMatrixParameters hodlrParameters;
    covarianceHODLRMatrix_ = covarianceModel_.discretizeHODLRMatrix(mesh_, hodlrParameters);
    covarianceHODLRMatrix_.factorize();
  }
  else
  {
    // LAPACK
    LOGINFO(OSS() << "Discretize the covariance model");
    CovarianceMatrix covarianceMatrix(covarianceModel_.discretize(mesh_));
    covarianceCholeskyFactor_ = covarianceMatrix.computeRegularizedCholesky();
  }

  // The process has been initialized
  isInitialized_ = true;
}

/* String converter */
String GaussianProcess::__repr__() const
{
  OSS oss(true);
  oss << "class=" << GaussianProcess::GetClassName();
  oss << " mesh=" << mesh_
      << " trend=" << trend_
      << " covarianceModel=" << covarianceModel_
      << " covarianceCholeskyFactor=" << covarianceCholeskyFactor_
      << " isInitialized=" << isInitialized_
      << " hasStationaryTrend=" << hasStationaryTrend_
      << " checkedStationaryTrend=" << checkedStationaryTrend_;
  return oss;
}

String GaussianProcess::__str__(const String & offset) const
{
  OSS oss(false);
  oss << "GaussianProcess("
      << "trend=" << trend_.__str__(offset)
      << ", covariance=" << covarianceModel_.__str__(offset)
      << ")";
  return oss;
}

/* Mesh accessor */
void GaussianProcess::setMesh(const Mesh & mesh)
{
  checkedStationaryTrend_ = false;
  ProcessImplementation::setMesh(mesh);
  isInitialized_ = false;
  covarianceCholeskyFactor_ = TriangularMatrix();
  covarianceHMatrix_ = HMatrix();
  covarianceHODLRMatrix_ = HODLRMatrix();
}

/* TimeGrid accessor */
void GaussianProcess::setTimeGrid(const RegularGrid & timeGrid)
{
  setMesh(timeGrid);
}

GaussianProcess::SamplingMethod GaussianProcess::getSamplingMethod() const
{
  const GaussianProcess::SamplingMethod output = static_cast<GaussianProcess::SamplingMethod>(samplingMethod_);
  return output;
}

/** Set sampling method accessor */
void GaussianProcess::setSamplingMethod(const SamplingMethod samplingMethod)
{
  if (samplingMethod > SamplingMethod::HODLR)
    throw InvalidArgumentException(HERE) << "Sampling method should be 0 (Cholesky), 1 (H-Matrix), 2 (Gibbs) or 3 (HODLR)";

  // Set the sampling method
  if (samplingMethod != samplingMethod_)
  {
    samplingMethod_ = samplingMethod;
    isInitialized_ = false;
    covarianceCholeskyFactor_ = TriangularMatrix();
    covarianceHMatrix_ = HMatrix();
    covarianceHODLRMatrix_ = HODLRMatrix();
  }

}

/* Realization generator */
Field GaussianProcess::getRealization() const
{
  Sample values;
  // Check if the process is a white noise
  if (covarianceModel_.getClassName() == "DiracCovarianceModel")
  {
    // In this case, the points attached to each vertex is a realization
    // of the centered Normal distribution with covariance equal to the
    // output covariance of the Dirac model
    const Point zero(getInputDimension());
    const CovarianceMatrix outputCovariance(covarianceModel_(zero).getImplementation());
    // We could avoid the cost of the creation of a Normal at each call
    // but is it worth the burden (new attribute, flag)?
    values = Normal(zero, outputCovariance).getSample(mesh_.getVerticesNumber());
  } // DiracCovarianceModel
  else
  {
    if (samplingMethod_ == SamplingMethod::GALLIGAOGIBBS)
      values = getRealizationGibbs();
    else if (samplingMethod_ == SamplingMethod::HMAT)
      values = getRealizationHMatrix();
    else if (samplingMethod_ == SamplingMethod::HODLR)
      values = getRealizationHODLR();
    else values = getRealizationCholesky();
  }
  // If constant trend
  if (isTrendStationary())
  {
    // If nonzero trend
    if (stationaryTrendValue_.norm() != 0.0) values += stationaryTrendValue_;
    values.setDescription(getDescription());
    return Field(mesh_, values);
  }
  // else apply the trend
  values.setDescription(getDescription());
  return Field(mesh_, trend_.getTrendFunction()(mesh_.getVertices()) + values);
}

/*
 * Propagative Gibbs update: D. Arroyo and X. Emery, Iterative algorithms
 * for non-conditional and conditional simulation of Gaussian random
 * vectors, Stochastic Environmental Research and Risk Assessment 34,
 * 1523-1541 (2020), equation (6) with rho=0 and a single coordinate.
 */
Sample GaussianProcess::getRealizationGibbs() const
{
  const Sample vertices(getMesh().getVertices());
  const UnsignedInteger outputDimension = getOutputDimension();
  const UnsignedInteger size = vertices.getSize();
  const UnsignedInteger fullSize = size * outputDimension;
  const UnsignedInteger nMax = std::max(static_cast<UnsignedInteger>(1), ResourceMap::GetAsUnsignedInteger("GaussianProcess-GibbsMaximumIteration"));

  Sample values(fullSize, 1);
  const KPermutationsDistribution permutationDistribution(fullSize, fullSize);
  const Sample permutationSample(permutationDistribution.getSample(nMax));
  for (UnsignedInteger n = 0; n < nMax; ++n)
  {
    LOGINFO(OSS() << "Gibbs sampler - start iteration " << n + 1 << " over " << nMax);
    for (UnsignedInteger i = 0; i < fullSize; ++i)
    {
      const UnsignedInteger index = static_cast< UnsignedInteger >(permutationSample(n, i));
      LOGDEBUG(OSS() << "Gibbs sampler - update " << i << " -> component " << index << " over " << fullSize - 1);
      if (outputDimension == 1)
      {
        const Sample covarianceRow(covarianceModel_.discretizeRow(vertices, index));
        const Scalar diagonalIndex = covarianceRow(index, 0);
        if (!(diagonalIndex > 0.0) || !std::isfinite(diagonalIndex))
          throw InvalidArgumentException(HERE) << "Gibbs sampling requires positive finite component variances";
        const Point delta(1, (std::sqrt(diagonalIndex) * DistFunc::rNormal() - values(index, 0)) / diagonalIndex);
        values += covarianceRow * delta;
      }
      else
      {
        // A scalar index chooses a vertex and an output component. Evaluate
        // the corresponding column by blocks, without a dense covariance.
        const UnsignedInteger vertex = index / outputDimension;
        const UnsignedInteger component = index % outputDimension;
        const Point site(vertices[vertex]);
        const SquareMatrix diagonalBlock(covarianceModel_(site, site));
        const Scalar variance = diagonalBlock(component, component);
        if (!(variance > 0.0) || !std::isfinite(variance))
          throw InvalidArgumentException(HERE) << "Gibbs sampling requires positive finite component variances";
        const Scalar delta = (std::sqrt(variance) * DistFunc::rNormal() - values(index, 0)) / variance;
        for (UnsignedInteger iVertex = 0; iVertex < size; ++iVertex)
        {
          const SquareMatrix covarianceBlock(iVertex == vertex
                                             ? diagonalBlock
                                             : covarianceModel_(vertices[iVertex], site));
          for (UnsignedInteger iOutput = 0; iOutput < outputDimension; ++iOutput)
            values(iVertex * outputDimension + iOutput, 0) += covarianceBlock(iOutput, component) * delta;
        }
      }
    }
  }
  // Reshape flattened (vertex, output component) values into the field.
  if (outputDimension == 1) return values;
  Sample outputValues(size, outputDimension);
  const Point rawData(values.getImplementation()->getData());
  outputValues.getImplementation()->setData(rawData);
  return outputValues;
}

Sample GaussianProcess::getRealizationCholesky() const
{
  if (!isInitialized_) initialize();
  // Constantes values
  const UnsignedInteger size = getMesh().getVerticesNumber();
  const UnsignedInteger fullSize = covarianceCholeskyFactor_.getDimension();
  const Point gaussianPoint(DistFunc::rNormal(fullSize));

  SampleImplementation values(size, getOutputDimension());
  const Point rawResult(covarianceCholeskyFactor_ * gaussianPoint);
  LOGINFO(OSS() << "In GaussianProcess::getRealizationCholesky(), size=" << size << ", fullSize=" << fullSize << ", gaussianPoint dimension=" << gaussianPoint.getDimension() << ", rawResult dimension=" << rawResult.getDimension());
  values.setData(rawResult);
  return values;
}

Sample GaussianProcess::getRealizationHMatrix() const
{
  if (!isInitialized_) initialize();
  const UnsignedInteger size = getMesh().getVerticesNumber();
  const UnsignedInteger fullSize = covarianceHMatrix_.getNbRows();
  const Point gaussianPoint(DistFunc::rNormal(fullSize));

  Point y(fullSize);
  covarianceHMatrix_.applyFactor(y, gaussianPoint);
  Sample values(size, getOutputDimension());
  values.getImplementation()->setData(y);
  return values;
}

Sample GaussianProcess::getRealizationHODLR() const
{
  if (!isInitialized_) initialize();
  const UnsignedInteger size = getMesh().getVerticesNumber();
  const UnsignedInteger fullSize = covarianceHODLRMatrix_.getNbRows();
  const Point gaussianPoint(DistFunc::rNormal(fullSize));

  Point y(fullSize);
  covarianceHODLRMatrix_.applyFactor(y, gaussianPoint);
  Sample values(size, getOutputDimension());
  values.getImplementation()->setData(y);
  return values;
}

/* Covariance model accessor */
CovarianceModel GaussianProcess::getCovarianceModel() const
{
  return covarianceModel_;
}

/* Trend accessor */
TrendTransform GaussianProcess::getTrend() const
{
  return trend_;
}

/* Check if the process is stationary */
Bool GaussianProcess::isStationary() const
{
  return covarianceModel_.isStationary() && isTrendStationary();
}

/* Tell if the process is trend stationary */
Bool GaussianProcess::isTrendStationary() const
{
  if (!checkedStationaryTrend_) checkStationaryTrend();
  return hasStationaryTrend_;
}

/* Check if the process is trend stationary */
void GaussianProcess::checkStationaryTrend() const
{
  hasStationaryTrend_ = true;
  checkedStationaryTrend_ = true;
  const UnsignedInteger n = mesh_.getVerticesNumber();
  if (n == 0) return;
  const Function trendFunction(trend_.getTrendFunction());
  if (trendFunction.getInputDimension() == 0) return;
  stationaryTrendValue_ = trendFunction(mesh_.getVertices()[0]);
  for (UnsignedInteger i = 1; i < n; ++i)
  {
    if (!(trendFunction(mesh_.getVertices()[i]) == stationaryTrendValue_))
    {
      hasStationaryTrend_ = false;
      return;
    }
  }
  return;
}

/* Check if the process is Normal */
Bool GaussianProcess::isNormal() const
{
  return true;
}

/* Get the random vector corresponding to the i-th marginal component */
Process GaussianProcess::getMarginal(const Indices & indices) const
{
  const UnsignedInteger outputDimension = getOutputDimension();
  if (!indices.check(outputDimension)) throw InvalidArgumentException(HERE) << "Error: the index must be less than the output dimension";
  if (outputDimension == 1) return clone();

  TrendTransform trend(getTrend().getTrendFunction().getMarginal(indices), getMesh());
  GaussianProcess result(trend, getCovarianceModel().getMarginal(indices), getMesh());
  result.hasStationaryTrend_ = hasStationaryTrend_;
  result.checkedStationaryTrend_ = checkedStationaryTrend_;
  if (hasStationaryTrend_)
  {
    Point stationaryTrendValue(indices.getSize());
    for (UnsignedInteger i = 0; i < indices.getSize(); ++i)
      stationaryTrendValue[i] = stationaryTrendValue_[indices[i]];
    result.stationaryTrendValue_ = stationaryTrendValue;
  }
  return result.clone();
}

/* Method save() stores the object through the StorageManager */
void GaussianProcess::save(Advocate & adv) const
{
  ProcessImplementation::save(adv);
  adv.saveAttribute("covarianceModel_", covarianceModel_);
  adv.saveAttribute("covarianceCholeskyFactor_", covarianceCholeskyFactor_);
  adv.saveAttribute("isInitialized_", isInitialized_);
  adv.saveAttribute("hasStationaryTrend_", hasStationaryTrend_);
  adv.saveAttribute("checkedStationaryTrend_", checkedStationaryTrend_);
  adv.saveAttribute("trend_", trend_);
  adv.saveAttribute("stationaryTrendValue_", stationaryTrendValue_);
  adv.saveAttribute("samplingMethod_", samplingMethod_);
}

/* Method load() reloads the object from the StorageManager */
void GaussianProcess::load(Advocate & adv)
{
  ProcessImplementation::load(adv);
  adv.loadAttribute("covarianceModel_", covarianceModel_);
  adv.loadAttribute("covarianceCholeskyFactor_", covarianceCholeskyFactor_);
  adv.loadAttribute("isInitialized_", isInitialized_);
  adv.loadAttribute("hasStationaryTrend_", hasStationaryTrend_);
  adv.loadAttribute("checkedStationaryTrend_", checkedStationaryTrend_);
  adv.loadAttribute("trend_", trend_);
  adv.loadAttribute("stationaryTrendValue_", stationaryTrendValue_);
  adv.loadAttribute("samplingMethod_", samplingMethod_);
}

END_NAMESPACE_OPENTURNS
