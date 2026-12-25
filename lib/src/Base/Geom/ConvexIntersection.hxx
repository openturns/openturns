//                                               -*- C++ -*-
/**
 *  @brief Internal convex mesh intersection kernel
 *
 *  This private header declares the kernel used by Mesh::intersect().  It
 *  covers full-dimensional convex meshes in arbitrary dimension, full- or
 *  lower-dimensional non-convex meshes in the same ambient space (including
 *  one full-dimensional operand intersected with one pure lower-dimensional
 *  embedded mesh), and keeps the kernel out of the public headers so that it
 *  can be reorganised while the arbitrary mesh intersection work progresses.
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
#ifndef OPENTURNS_CONVEXINTERSECTION_HXX
#define OPENTURNS_CONVEXINTERSECTION_HXX

#include "openturns/Collection.hxx"
#include "openturns/Indices.hxx"
#include "openturns/Interval.hxx"
#include "openturns/Mesh.hxx"
#include "openturns/Sample.hxx"

BEGIN_NAMESPACE_OPENTURNS

class ConvexPolytope;

namespace ConvexIntersection
{

/** Half-space description of a convex polytope.
 *
 *  The object stores the intersection vertices, the unique supporting
 *  half-spaces c_0 x_0 + ... + c_{d-1} x_{d-1} + c_d >= 0 (coplanar facet
 *  constraints are merged, first-mesh half-spaces followed by second-mesh
 *  half-spaces), and for each vertex the indices of the half-spaces active at
 *  that vertex.  An empty polytope has no vertices and no active sets.  This
 *  path avoids the combinatorial triangulation cost when a caller only needs
 *  the convex intersection as a polytope; Mesh::intersect() still returns a
 *  triangulated mesh.
 */
struct ConvexPolytope
{
  UnsignedInteger dimension = 0;
  Sample vertices;
  Collection<Collection<Scalar>> halfSpaces;
  Collection<Indices> activeHalfSpaces;
};

/** Intersection of two full-dimensional convex meshes, returned without
 *  triangulating the resulting convex polytope.
 *
 *  The convex flag of both meshes is assumed to be set.  A zero-volume
 *  intersection is returned as an empty polytope with the right dimension.
 */
ConvexPolytope IntersectPolytope(const Mesh & first,
                                 const Mesh & second);

/** Intersection of a bounded axis-aligned box with explicit half-spaces.
 *
 *  Benefits from the same double-first incremental clipping kernel and
 *  Boost-dependent exact-rational fallback as the mesh intersection.  The
 *  returned polytope has vertices, unique supporting half-spaces and active
 *  half-space indices; a zero-volume result is returned as an empty polytope
 *  of the box dimension.
 */
ConvexPolytope BoxPolytope(const Interval & box,
                           const Sample & halfSpaces);

/** Clip an existing convex polytope by explicit half-spaces. */
ConvexPolytope ClipPolytope(const OT::ConvexPolytope & polytope,
                            const Sample & halfSpaces);

/** Triangulate a convex polytope into a conforming simplicial mesh. */
Mesh TriangulatePolytope(const OT::ConvexPolytope & polytope);

/** Intersection of two full-dimensional convex meshes in arbitrary dimension.
 *
 *  The convex flag of both meshes is assumed to be set.  The routine computes
 *  the intersection of their convex hulls, triangulates the resulting convex
 *  polytope and returns a mesh with that triangulation.  A zero-volume
 *  intersection is returned as an empty convex mesh.
 */
Mesh Intersect(const Mesh & first,
               const Mesh & second);

/** Legacy triangle overlay used as the no-Boost fallback for deferred 2D
 *  full-dimensional mesh intersections.
 *
 *  Both meshes must be triangle meshes embedded in dimension 2.  The overlay
 *  clips each intersecting triangle pair as a convex polygon, welds the
 *  resulting crossings and returns a conforming triangulation, matching the
 *  2D behaviour available before the generic exact-fallback kernel.
 */
Mesh IntersectLegacy2D(const Mesh & first,
                       const Mesh & second);

/** Intersection of two meshes sharing the same ambient dimension.
 *
 *  Each operand is either full-dimensional or a pure lower-dimensional
 *  embedded mesh; when at least one operand is lower-dimensional, the other
 *  must be full-dimensional and the result is a pure lower-dimensional mesh
 *  with the intrinsic dimension of the lower-dimensional operand.  The
 *  inputs must be conforming face-to-face simplicial complexes.  Each simplex
 *  pair is intersected by the same double-first, exact-rational fallback
 *  kernel, and the resulting convex pieces are assembled into a conforming
 *  triangulation by canonical vertex identity and a globally ordered pulling
 *  triangulation.  Candidate pairs are independent; they may be evaluated in
 *  parallel, while assembly always follows candidate order so the output is
 *  independent of the thread count.  No proximity-based vertex welding is
 *  used.  The result is not flagged convex unless both inputs carry the
 *  convex flag (which the convex dispatch normally handles before calling
 *  this routine).
 */
Mesh IntersectGeneral(const Mesh & first,
                      const Mesh & second);

}

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_CONVEXINTERSECTION_HXX */
