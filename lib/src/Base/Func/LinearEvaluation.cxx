//                                               -*- C++ -*-
/**
 * @brief Class for a linear function implementation
 *        of the form y = constant + linear.(x - c) where c is a
 *        dim(x) point, linear a dim(y) by dim(x) matrix
 *        and constant a dim(y) point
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

#include "openturns/LinearEvaluation.hxx"
#include "openturns/Evaluation.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS



CLASSNAMEINIT(LinearEvaluation)

static const Factory<LinearEvaluation> Factory_LinearEvaluation;

/* Default constructor */
LinearEvaluation::LinearEvaluation()
  : EvaluationImplementation()
{
  // Nothing to do
}

/* Parameter constructor */
LinearEvaluation::LinearEvaluation(const Point & center,
                                   const Point & constant,
                                   const Matrix & linear)
  : EvaluationImplementation()
  , center_(center)
  , constant_(constant)
  , linear_(linear)
{
  /* Check if the dimension of the constant term is compatible with the linear term */
  if (constant.getDimension() != linear.getNbRows())
    throw InvalidDimensionException(HERE) << "Constant term dimension is incompatible with the linear term. "
                                          << "The constant has dimension: " << constant.getDimension()
                                          << " but the number of rows in the linear matrix is: " << linear.getNbRows();
  /* Check if the dimension of the center term is compatible with the linear term */
  if (center.getDimension() != linear.getNbColumns())
    throw InvalidDimensionException(HERE) << "Center term dimension is incompatible with the linear term. "
                                          << "The dimension of the center is: " << center.getDimension()
                                          << " but the number of columns of the linear matrix is: " << linear.getNbColumns();
  setInputDescription(Description::BuildDefault(getInputDimension(), "x"));
  setOutputDescription(Description::BuildDefault(getOutputDimension(), "y"));
}

/* Virtual constructor */
LinearEvaluation * LinearEvaluation::clone() const
{
  return new LinearEvaluation(*this);
}

/* Comparison operator */
Bool LinearEvaluation::operator ==(const LinearEvaluation & other) const
{
  return hasEqualBase(other) && ((linear_ == other.linear_) && (constant_ == other.constant_) && (center_ == other.center_));
}

/* String converter */
String LinearEvaluation::__repr__() const
{
  OSS oss(true);
  oss << "class=" << LinearEvaluation::GetClassName()
      << " name=" << getName()
      << " center=" << center_
      << " constant=" << constant_
      << " linear=" << linear_;
  return oss;
}

String LinearEvaluation::__str__(const String & ) const
{
  OSS oss(false);
  oss << "class=" << LinearEvaluation::GetClassName()
      << " name=" << getName()
      << " center=" << center_
      << " constant=" << constant_
      << " linear=" << linear_;
  return oss;
}

/* Accessor for the center */
Point LinearEvaluation::getCenter() const
{
  return center_;
}

/* Accessor for the constant term */
Point LinearEvaluation::getConstant() const
{
  return constant_;
}

/* Accessor for the linear term */
Matrix LinearEvaluation::getLinear() const
{
  return linear_;
}

/* Accessor for the center */
void LinearEvaluation::setCenter(const Point & center)
{
  if (center.getDimension() != linear_.getNbColumns()) throw InvalidDimensionException(HERE) << "Center term dimension is incompatible with the linear term. "
        << "The dimension of the center is: " << center.getDimension()
        << " but the number of columns of the linear matrix is: " << linear_.getNbColumns();
  center_ = center;
}

/* Accessor for the constant term */
void LinearEvaluation::setConstant(const Point & constant)
{
  if (constant.getDimension() != linear_.getNbRows()) throw InvalidDimensionException(HERE) << "Constant term dimension is incompatible with the linear term. "
        << "The constant has dimension: " << constant.getDimension()
        << " but the number of rows in the linear matrix is: " << linear_.getNbRows();
  constant_ = constant;
}

/* Accessor for the linear term */
void LinearEvaluation::setLinear(const Matrix & linear)
{
  if (linear.getNbRows() != constant_.getDimension()) throw InvalidDimensionException(HERE) << "Linear term dimension is incompatible with the constant term. "
        << "The number of rows in the linear matrix is: " << linear.getNbRows()
        << " but the constant has dimension: " << constant_.getDimension();
  if (linear.getNbColumns() != center_.getDimension()) throw InvalidDimensionException(HERE) << "Linear term dimension is incompatible with the center term. "
        << "The number of columns of the linear matrix is: " << linear.getNbColumns()
        << " but the dimension of the center is: " << center_.getDimension();
  linear_ = linear;
}

/* Here is the interface that all derived class must implement */

/* Operator () */
Point LinearEvaluation::operator() (const Point & inP) const
{
  if (inP.getDimension() != center_.getDimension()) throw InvalidArgumentException(HERE) << "Invalid input dimension";
  const Point result(constant_ + linear_ * (inP - center_));
  callsNumber_.increment();
  return result;
}
/* Operator () */
Sample LinearEvaluation::operator() (const Sample & inS) const
{
  if (inS.getDimension() != center_.getDimension()) throw InvalidArgumentException(HERE) << "Invalid input dimension";
  const UnsignedInteger size = inS.getSize();
  if (size == 0) return Sample(0, getOutputDimension());
  const Sample centered(inS - center_);
  const Sample result(linear_.getImplementation()->genSampleProd(centered, true, false, 'R') + constant_);
  callsNumber_.fetchAndAdd(size);
  return result;
}

/* Accessor for input point dimension */
UnsignedInteger LinearEvaluation::getInputDimension() const
{
  return center_.getDimension();
}

/* Accessor for output point dimension */
UnsignedInteger LinearEvaluation::getOutputDimension() const
{
  return constant_.getDimension();
}

/* Get the evaluation corresponding to indices components */
Evaluation LinearEvaluation::getMarginal(const Indices & indices) const
{
  if (!indices.check(getOutputDimension()))
    throw InvalidArgumentException(HERE) << "Error: the indices of a marginal function must be in the range [0, outputDimension-1] and must be different";
  Indices full(getOutputDimension());
  full.fill();
  if (indices == full)
    return clone();
  // Derived evaluations may carry extra state or parameter accessors (e.g.
  // the Nataf elliptical transformations): keep the generic wrapper for them
  // so that these accessors are forwarded to the original object
  if (getClassName() != "LinearEvaluation")
    return EvaluationImplementation::getMarginal(indices);
  const UnsignedInteger outputDimension = indices.getSize();
  const UnsignedInteger inputDimension = getInputDimension();
  Matrix linear(outputDimension, inputDimension);
  for (UnsignedInteger i = 0; i < outputDimension; ++i)
  {
    const UnsignedInteger row = indices[i];
    for (UnsignedInteger j = 0; j < inputDimension; ++j)
      linear(i, j) = linear_(row, j);
  }
  LinearEvaluation * marginal = new LinearEvaluation(center_, constant_.select(indices), linear);
  marginal->setInputDescription(getInputDescription());
  marginal->setOutputDescription(getOutputDescription().select(indices));
  marginal->setParameter(getParameter());
  marginal->setParameterDescription(getParameterDescription());
  marginal->setCheckOutput(getCheckOutput());
  return marginal;
}

/* Linearity accessors */
Bool LinearEvaluation::isLinear() const
{
  return true;
}

Bool LinearEvaluation::isLinearlyDependent(const UnsignedInteger index) const
{
  if (!(index < getInputDimension()))
    throw InvalidDimensionException(HERE) << "index (" << index << ") exceeds function input dimension (" << getInputDimension() << ")";

  return true;
}

/* Method save() stores the object through the StorageManager */
void LinearEvaluation::save(Advocate & adv) const
{
  EvaluationImplementation::save(adv);
  adv.saveAttribute( "center_", center_ );
  adv.saveAttribute( "constant_", constant_ );
  adv.saveAttribute( "linear_", linear_ );
}

/* Method load() reloads the object from the StorageManager */
void LinearEvaluation::load(Advocate & adv)
{
  EvaluationImplementation::load(adv);
  adv.loadAttribute( "center_", center_ );
  adv.loadAttribute( "constant_", constant_ );
  adv.loadAttribute( "linear_", linear_ );
}

Bool LinearEvaluation::equals(const EvaluationImplementation & other) const
{
  const LinearEvaluation * p_other = dynamic_cast<const LinearEvaluation *>(&other);
  return p_other && (*this == *p_other);
}

END_NAMESPACE_OPENTURNS
