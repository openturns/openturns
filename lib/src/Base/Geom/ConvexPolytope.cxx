//                                               -*- C++ -*-
/**
 *  @brief Convex polytope resulting from the intersection of convex meshes
 *
 *  Copyright 2026 Airbus-EDF-IMACS-ONERA-Phimeca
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
#include <limits>

#include "openturns/ConvexPolytope.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/Exception.hxx"
#include "ConvexIntersection.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(ConvexPolytope)

static const Factory<ConvexPolytope> Factory_ConvexPolytope;

/* Default constructor */
ConvexPolytope::ConvexPolytope()
  : ConvexPolytope(0)
{
  // Nothing to do
}

/* Constructor of an empty polytope of the given dimension */
ConvexPolytope::ConvexPolytope(const UnsignedInteger dimension)
  : PersistentObject()
  , dimension_(dimension)
  , vertices_(0, dimension)
  , halfSpaces_(0, dimension + 1)
  , activeHalfSpaces_()
{
  if (dimension == std::numeric_limits<UnsignedInteger>::max())
    throw InvalidArgumentException(HERE) << "The dimension must be less than " << std::numeric_limits<UnsignedInteger>::max();
}

/* Intersection of two full-dimensional convex meshes */
ConvexPolytope ConvexPolytope::Intersect(const Mesh & first,
                                         const Mesh & second)
{
  const UnsignedInteger dimension = first.getDimension();
  if (second.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "Cannot intersect meshes of different dimensions ("
                                          << dimension << " and " << second.getDimension() << ")";
  const Bool firstEmpty = (first.getSimplicesNumber() == 0);
  const Bool secondEmpty = (second.getSimplicesNumber() == 0);
  if (!firstEmpty && ((first.getIntrinsicDimension() != dimension) || !first.isConvex()))
    throw InvalidArgumentException(HERE) << "Cannot compute the convex polytope intersection of a mesh which is not a full-dimensional convex mesh";
  if (!secondEmpty && ((second.getIntrinsicDimension() != dimension) || !second.isConvex()))
    throw InvalidArgumentException(HERE) << "Cannot compute the convex polytope intersection of a mesh which is not a full-dimensional convex mesh";

  const ConvexIntersection::ConvexPolytope description =
    ConvexIntersection::IntersectPolytope(first, second);
  ConvexPolytope result(dimension);
  result.vertices_ = description.vertices;
  const UnsignedInteger halfSpaceCount = description.halfSpaces.getSize();
  result.halfSpaces_ = Sample(halfSpaceCount, dimension + 1);
  for (UnsignedInteger c = 0; c < halfSpaceCount; ++c)
  {
    const Collection<Scalar> & terms = description.halfSpaces[c];
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      result.halfSpaces_(c, k) = terms[k];
  }
  result.activeHalfSpaces_ = description.activeHalfSpaces;
  return result;
}

/* Intersection of a bounded box with half-spaces */
ConvexPolytope ConvexPolytope::FromBox(const Interval & box,
                                       const Sample & halfSpaces)
{
  const ConvexIntersection::ConvexPolytope description =
    ConvexIntersection::BoxPolytope(box, halfSpaces);
  const UnsignedInteger dimension = description.dimension;
  ConvexPolytope result(dimension);
  result.vertices_ = description.vertices;
  const UnsignedInteger halfSpaceCount = description.halfSpaces.getSize();
  result.halfSpaces_ = Sample(halfSpaceCount, dimension + 1);
  for (UnsignedInteger c = 0; c < halfSpaceCount; ++c)
  {
    const Collection<Scalar> & terms = description.halfSpaces[c];
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      result.halfSpaces_(c, k) = terms[k];
  }
  result.activeHalfSpaces_ = description.activeHalfSpaces;
  return result;
}

/* Clip the polytope by additional half-spaces */
ConvexPolytope ConvexPolytope::clip(const Sample & halfSpaces) const
{
  const ConvexIntersection::ConvexPolytope description =
    ConvexIntersection::ClipPolytope(*this, halfSpaces);
  const UnsignedInteger dimension = description.dimension;
  ConvexPolytope result(dimension);
  result.vertices_ = description.vertices;
  const UnsignedInteger halfSpaceCount = description.halfSpaces.getSize();
  result.halfSpaces_ = Sample(halfSpaceCount, dimension + 1);
  for (UnsignedInteger c = 0; c < halfSpaceCount; ++c)
  {
    const Collection<Scalar> & terms = description.halfSpaces[c];
    for (UnsignedInteger k = 0; k <= dimension; ++k)
      result.halfSpaces_(c, k) = terms[k];
  }
  result.activeHalfSpaces_ = description.activeHalfSpaces;
  return result;
}

/* Convert the polytope to a conforming simplicial mesh */
Mesh ConvexPolytope::toMesh() const
{
  return ConvexIntersection::TriangulatePolytope(*this);
}

/* Volume accessor */
Scalar ConvexPolytope::getVolume() const
{
  return toMesh().getVolume();
}

/* Virtual copy constructor */
ConvexPolytope * ConvexPolytope::clone() const
{
  return new ConvexPolytope(*this);
}

/* Dimension accessor */
UnsignedInteger ConvexPolytope::getDimension() const
{
  return dimension_;
}

/* Emptiness accessor */
Bool ConvexPolytope::isEmpty() const
{
  return vertices_.getSize() == 0;
}

/* Vertices accessor */
Sample ConvexPolytope::getVertices() const
{
  return vertices_;
}

/* Supporting half-spaces accessor */
Sample ConvexPolytope::getHalfSpaces() const
{
  return halfSpaces_;
}

/* Active half-spaces accessor */
Collection<Indices> ConvexPolytope::getActiveHalfSpaces() const
{
  return activeHalfSpaces_;
}

/* String converter */
String ConvexPolytope::__repr__() const
{
  OSS oss(true);
  oss << "class=" << ConvexPolytope::GetClassName()
      << " dimension=" << dimension_
      << " vertices=" << vertices_.getSize()
      << " halfSpaces=" << halfSpaces_.getSize();
  return oss;
}

/* String converter */
String ConvexPolytope::__str__(const String & ) const
{
  return __repr__();
}

/* Method save() stores the object through the StorageManager */
void ConvexPolytope::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  adv.saveAttribute("dimension_", dimension_);
  adv.saveAttribute("vertices_", vertices_);
  adv.saveAttribute("halfSpaces_", halfSpaces_);
  adv.saveAttribute("activeHalfSpaces_", activeHalfSpaces_);
}

/* Method load() reloads the object from the StorageManager */
void ConvexPolytope::load(Advocate & adv)
{
  PersistentObject::load(adv);
  UnsignedInteger dimension = 0;
  Sample vertices;
  Sample halfSpaces;
  PersistentCollection<Indices> activeHalfSpaces;
  adv.loadAttribute("dimension_", dimension);
  adv.loadAttribute("vertices_", vertices);
  adv.loadAttribute("halfSpaces_", halfSpaces);
  adv.loadAttribute("activeHalfSpaces_", activeHalfSpaces);
  if (dimension == std::numeric_limits<UnsignedInteger>::max())
    throw InvalidArgumentException(HERE) << "The dimension must be less than " << std::numeric_limits<UnsignedInteger>::max();
  if (vertices.getDimension() != dimension)
    throw InvalidArgumentException(HERE) << "The vertices have dimension " << vertices.getDimension() << " instead of " << dimension;
  if (halfSpaces.getDimension() != dimension + 1)
    throw InvalidArgumentException(HERE) << "The half-spaces have " << halfSpaces.getDimension() << " coefficients instead of " << dimension + 1;
  if (activeHalfSpaces.getSize() != vertices.getSize())
    throw InvalidArgumentException(HERE) << "The active half-space sets have size " << activeHalfSpaces.getSize() << " instead of " << vertices.getSize();
  dimension_ = dimension;
  vertices_ = vertices;
  halfSpaces_ = halfSpaces;
  activeHalfSpaces_ = activeHalfSpaces;
}

END_NAMESPACE_OPENTURNS
