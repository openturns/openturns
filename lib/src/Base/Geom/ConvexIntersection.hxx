//                                               -*- C++ -*-
/**
 *  @brief Internal convex mesh intersection kernel
 *
 *  This private header declares the kernel used by Mesh::intersect() when both
 *  meshes are full-dimensional convex meshes.  The kernel is kept out of the
 *  public headers so that it can be reorganised while the arbitrary mesh
 *  intersection work progresses.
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

#include "openturns/Mesh.hxx"

BEGIN_NAMESPACE_OPENTURNS

namespace ConvexIntersection
{

/** Intersection of two full-dimensional convex meshes in arbitrary dimension.
 *
 * The convex flag of both meshes is assumed to be set.  The routine computes
 * the intersection of their convex hulls, triangulates the resulting convex
 * polytope and returns a mesh with that triangulation.  A zero-volume
 * intersection is returned as an empty mesh.
 */
Mesh Intersect(const Mesh & first,
               const Mesh & second);

}

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_CONVEXINTERSECTION_HXX */
