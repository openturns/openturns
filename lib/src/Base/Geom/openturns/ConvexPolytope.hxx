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
#ifndef OPENTURNS_CONVEXPOLYTOPE_HXX
#define OPENTURNS_CONVEXPOLYTOPE_HXX

#include "openturns/PersistentObject.hxx"
#include "openturns/Sample.hxx"
#include "openturns/Indices.hxx"
#include "openturns/PersistentCollection.hxx"
#include "openturns/Interval.hxx"
#include "openturns/Mesh.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class ConvexPolytope
 *
 * Convex polytope described by its vertices and supporting half-spaces,
 * returned by the intersection of two full-dimensional convex meshes without
 * triangulating the result.
 */
class OT_API ConvexPolytope
  : public PersistentObject
{
  CLASSNAME
public:

  /** Default constructor: empty polytope of dimension 0 */
  ConvexPolytope();

  /** Constructor of an empty polytope of the given dimension */
  explicit ConvexPolytope(const UnsignedInteger dimension);

  /** Intersection of two full-dimensional convex meshes */
  static ConvexPolytope Intersect(const Mesh & first,
                                  const Mesh & second);

  /** Intersection of a bounded box with half-spaces.
      Row c of halfSpaces holds c_0, ..., c_{d-1}, c_d and defines
      c_0 x_0 + ... + c_{d-1} x_{d-1} + c_d >= 0. */
  static ConvexPolytope FromBox(const Interval & box,
                                const Sample & halfSpaces = Sample());

  /** Clip the polytope by additional half-spaces */
  ConvexPolytope clip(const Sample & halfSpaces) const;

  /** Convert the polytope to a conforming simplicial mesh */
  Mesh toMesh() const;

  /** Volume accessor */
  Scalar getVolume() const;

  /** Virtual copy constructor */
  ConvexPolytope * clone() const override;

  /** Dimension accessor */
  UnsignedInteger getDimension() const;

  /** Emptiness accessor */
  Bool isEmpty() const;

  /** Vertices accessor */
  Sample getVertices() const;

  /** Supporting half-spaces accessor.
      Row c holds the coefficients c_0, ..., c_{d-1}, c_d of the inequality
      c_0 x_0 + ... + c_{d-1} x_{d-1} + c_d >= 0. */
  Sample getHalfSpaces() const;

  /** Active half-spaces accessor.
      Entry v holds the sorted indices of the half-spaces active at vertex v. */
  Collection<Indices> getActiveHalfSpaces() const;

  /** String converter */
  String __repr__() const override;

  /** String converter */
  String __str__(const String & offset = "") const override;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

private:

  UnsignedInteger dimension_ = 0;
  Sample vertices_;
  Sample halfSpaces_;
  PersistentCollection<Indices> activeHalfSpaces_;

}; /* class ConvexPolytope */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_CONVEXPOLYTOPE_HXX */
