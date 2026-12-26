//                                               -*- C++ -*-
/**
 *  @brief Abstract top-level class for the gradient of composed functions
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
#include "openturns/ComposedGradient.hxx"
#include "openturns/PersistentObjectFactory.hxx"

BEGIN_NAMESPACE_OPENTURNS



CLASSNAMEINIT(ComposedGradient)

static const Factory<ComposedGradient> Factory_ComposedGradient;

/* Default constructor */
ComposedGradient::ComposedGradient(const Gradient & leftGradient,
                                   const Evaluation & rightFunction,
                                   const Gradient & rightGradient)
  : GradientImplementation(),
    leftGradient_(leftGradient),
    rightFunction_(rightFunction),
    rightGradient_(rightGradient)
{
  // We check that the dimensions of the input parameters are compatible
  // First, check the compatibility between the right function and the right gradient
  if (rightFunction.getInputDimension() != rightGradient.getInputDimension())
    throw InvalidArgumentException(HERE) << "Error: the right function has input dimension " << rightFunction.getInputDimension() << " while the right gradient has input dimension " << rightGradient.getInputDimension();
  if (rightFunction.getOutputDimension() != rightGradient.getOutputDimension())
    throw InvalidArgumentException(HERE) << "Error: the right function has output dimension " << rightFunction.getOutputDimension() << " while the right gradient has output dimension " << rightGradient.getOutputDimension();
  // Second, check the left gradient and the right function
  if (leftGradient.getInputDimension() != rightFunction.getOutputDimension())
    throw InvalidArgumentException(HERE) << "Error: the left gradient has input dimension " << leftGradient.getInputDimension() << " while the right function has output dimension " << rightFunction.getOutputDimension();
}

/* Virtual constructor */
ComposedGradient * ComposedGradient::clone() const
{
  return new ComposedGradient(*this);
}

/* Comparison operator */
Bool ComposedGradient::operator ==(const ComposedGradient & other) const
{
  if (this == &other) return true;
  return (getParameter() == other.getParameter()) && (leftGradient_ == other.leftGradient_) && (rightFunction_ == other.rightFunction_) && (rightGradient_ == other.rightGradient_);
}

/* String converter */
String ComposedGradient::__repr__() const
{
  OSS oss;
  oss << "class=" << ComposedGradient::GetClassName()
      << " name=" << getName()
      << " leftGradient=" << leftGradient_.getImplementation()->__repr__()
      << " rightFunction=" << rightFunction_.getImplementation()->__repr__()
      << " rightGradient=" << rightGradient_.getImplementation()->__repr__();
  return oss;
}

/* Method gradient() returns the Jacobian transposed matrix of the function at point
 * f goes from Rn to Rp and g from Rq to Rp, so h = f o g goes from Rq to Rn. Its
 * jacobian goes from Rq to L(Rq, Rn), thus its gradient goes from Rq to L(Rn, Rq):
 * it is an n by q matrix                                                            */
Matrix ComposedGradient::gradient(const Point & inP) const
{
  const UnsignedInteger inputDimension = getInputDimension();
  if (inP.getDimension() != inputDimension) throw InvalidArgumentException(HERE) << "Error: the given point has an invalid dimension. Expect a dimension " << inputDimension << ", got " << inP.getDimension();
  callsNumber_.increment();
  return  rightGradient_.gradient(inP) * leftGradient_.gradient(rightFunction_.operator()(inP));
}

/* Accessor for input point dimension */
UnsignedInteger ComposedGradient::getInputDimension() const
{
  return rightGradient_.getInputDimension();
}

/* Accessor for output point dimension */
UnsignedInteger ComposedGradient::getOutputDimension() const
{
  return leftGradient_.getOutputDimension();
}

/* Parameters value accessor */
Point ComposedGradient::getParameter() const
{
  Point parameter(rightFunction_.getParameter());
  parameter.add(leftGradient_.getParameter());
  return parameter;
}

void ComposedGradient::setParameter(const Point & parameter)
{
  // The slices follow the function parameter layout [right, left]. The total
  // is validated upfront against the components own dimensions and the updates
  // are staged on copies so a rejecting component leaves *this unchanged.
  const UnsignedInteger rightDimension = rightFunction_.getParameter().getDimension();
  const UnsignedInteger leftDimension = leftGradient_.getParameter().getDimension();
  if (parameter.getDimension() != rightDimension + leftDimension) throw InvalidArgumentException(HERE) << "Required parameter of dimension " << rightDimension + leftDimension << " provided " << parameter.getDimension();
  Point rightParameter(rightDimension);
  std::copy(parameter.begin(), parameter.begin() + rightDimension, rightParameter.begin());
  Point leftParameter(leftDimension);
  std::copy(parameter.begin() + rightDimension, parameter.end(), leftParameter.begin());
  // Stage the updates on copies so a rejecting component leaves *this unchanged
  Evaluation newRightFunction(rightFunction_);
  Gradient newRightGradient(rightGradient_);
  Gradient newLeftGradient(leftGradient_);
  newRightFunction.setParameter(rightParameter);
  newRightGradient.setParameter(rightParameter);
  newLeftGradient.setParameter(leftParameter);
  rightFunction_ = newRightFunction;
  rightGradient_ = newRightGradient;
  leftGradient_ = newLeftGradient;
  GradientImplementation::setParameter(parameter);
}

/* Method save() stores the object through the StorageManager */
void ComposedGradient::save(Advocate & adv) const
{
  GradientImplementation::save(adv);
  adv.saveAttribute( "leftGradient_", leftGradient_ );
  adv.saveAttribute( "rightFunction_", rightFunction_ );
  adv.saveAttribute( "rightGradient_", rightGradient_ );
}

/* Method load() reloads the object from the StorageManager */
void ComposedGradient::load(Advocate & adv)
{
  GradientImplementation::load(adv);
  adv.loadAttribute( "leftGradient_", leftGradient_ );
  adv.loadAttribute( "rightFunction_", rightFunction_ );
  adv.loadAttribute( "rightGradient_", rightGradient_ );
}

Bool ComposedGradient::equals(const GradientImplementation & other) const
{
  const ComposedGradient * p_other = dynamic_cast<const ComposedGradient *>(&other);
  return p_other && (*this == *p_other);
}

END_NAMESPACE_OPENTURNS
