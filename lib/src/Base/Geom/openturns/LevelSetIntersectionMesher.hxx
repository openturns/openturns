//                                               -*- C++ -*-
/**
 *  @brief Meshing algorithm for intersections of level sets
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
#ifndef OPENTURNS_LEVELSETINTERSECTIONMESHER_HXX
#define OPENTURNS_LEVELSETINTERSECTIONMESHER_HXX

#include "openturns/PersistentObject.hxx"
#include "openturns/LevelSet.hxx"
#include "openturns/Interval.hxx"
#include "openturns/Mesh.hxx"
#include "openturns/Field.hxx"
#include "openturns/OptimizationAlgorithm.hxx"
#include "openturns/AbdoRackwitz.hxx"

BEGIN_NAMESPACE_OPENTURNS

/**
 * @class LevelSetIntersectionMesher
 *
 * Mesh the intersection of a collection of level sets. Single level sets
 * delegate to LevelSetMesher for exact parity. Collections of two or more
 * level sets use active-set classification and, in dimensions 2 and 3, a
 * feature graph traced from pairwise zero-set intersections to recover sharp
 * corners, edges and triple points.
 */
class OT_API LevelSetIntersectionMesher
  : public PersistentObject
{
  CLASSNAME
public:

  /** Default constructor */
  LevelSetIntersectionMesher();

  /** Parameter constructor */
  explicit LevelSetIntersectionMesher(const Indices & discretization,
                                      const OptimizationAlgorithm & solver = AbdoRackwitz());

  /** Virtual constructor */
  LevelSetIntersectionMesher * clone() const override;

  /** Discretization accessors */
  void setDiscretization(const Indices & discretization);
  Indices getDiscretization() const;

  /** Optimization solver accessor */
  void setOptimizationAlgorithm(const OptimizationAlgorithm & solver);
  OptimizationAlgorithm getOptimizationAlgorithm() const;

  /** QEF sharp-edge recovery accessor */
  void setUseQEF(const Bool useQEF);
  Bool getUseQEF() const;

  /** Feature graph accessor */
  void setUseFeatureGraph(const Bool useFeatureGraph);
  Bool getUseFeatureGraph() const;

  /** String converter */
  String __repr__() const override;

  /** String converter */
  String __str__(const String & offset = "") const override;

  /** Build the mesh of the intersection of a collection of level sets */
  virtual Mesh build(const Collection<LevelSet> & collection,
                     const Bool project = true) const;
  virtual Mesh build(const Collection<LevelSet> & collection,
                     const Interval & boundingBox,
                     const Bool project = true) const;
  virtual Mesh build(const Collection<LevelSet> & collection,
                     const Field & field,
                     const Bool project = true) const;

  /** Method save() stores the object through the StorageManager */
  void save(Advocate & adv) const override;

  /** Method load() reloads the object from the StorageManager */
  void load(Advocate & adv) override;

private:

  /* Discretization in each dimension */
  Indices discretization_;

  /* Optimization solver used to project the vertices */
  OptimizationAlgorithm solver_;

  /* QEF sharp-edge recovery */
  Bool useQEF_ = true;

  /* Active-set feature graph tracing in dimensions 2 and 3 */
  Bool useFeatureGraph_ = true;

}; /* class LevelSetIntersectionMesher */

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_LEVELSETINTERSECTIONMESHER_HXX */
