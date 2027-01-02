%feature("docstring") OT::LevelSetIntersectionMesher
"Creation of a mesh from the intersection of a collection of level sets.

The meshed domain is the intersection of all the level sets in the collection.
A collection with a single level set delegates to
:class:`~openturns.LevelSetMesher`, so both classes produce the same mesh for
the same discretization, solver and QEF setting.

For collections of two or more level sets, the background vertices are labeled
by their active-set signature, i.e. the set of constraints they satisfy. In
dimensions 2 and 3, pairwise zero-set intersections of active constraints are
traced into a feature graph: isolated corners in 2D, curve segments and triple
points in 3D. Vertices near the feature graph are then projected onto the
exact feature. In higher dimensions the collection is meshed by the generic
path of :class:`~openturns.LevelSetMesher`, using its QEF placement when
``UseQEF`` is enabled.

Parameters
----------
discretization : sequence of int, optional
    Discretization of the level set bounding box.
solver : :class:`~openturns.OptimizationAlgorithm`, optional
    Optimization solver used to project the vertices onto the level set.
    It must be able to solve nearest point problems.
    Default is :class:`~openturns.AbdoRackwitz`.

Notes
-----
The following :class:`~openturns.ResourceMap` keys are used:

- ``LevelSetIntersectionMesher-UseQEF`` (``Bool``, default: ``True``): whether
  the QEF sharp-edge placement is enabled. The default is read at construction
  and can be changed per instance with :meth:`setUseQEF`.
- ``LevelSetIntersectionMesher-UseFeatureGraph`` (``Bool``, default: ``True``):
  whether the active-set feature graph is traced and snapped to in dimensions 2
  and 3. The default is read at construction and can be changed per instance
  with :meth:`setUseFeatureGraph`.
- ``LevelSetIntersectionMesher-FeatureTolerance`` (``Scalar``, default:
  ``1.0e-8``): relative residual tolerance used to accept traced feature points
  and segments.
- ``LevelSetIntersectionMesher-FeatureSnapFactor`` (``Scalar``, default:
  ``0.75``): maximum distance, as a fraction of the longest background mesh
  edge, for snapping a mesh vertex onto a traced feature. A non-positive value
  disables feature snapping.

Examples
--------
Create the mesh of the intersection of two disks:

>>> import openturns as ot
>>> disk1 = ot.SymbolicFunction(['x', 'y'], ['(x+0.5)^2+y^2'])
>>> disk2 = ot.SymbolicFunction(['x', 'y'], ['(x-0.5)^2+y^2'])
>>> levelSets = [
...     ot.LevelSet(disk1, ot.LessOrEqual(), 1.0),
...     ot.LevelSet(disk2, ot.LessOrEqual(), 1.0),
... ]
>>> mesher = ot.LevelSetIntersectionMesher([16] * 2)
>>> mesh = mesher.build(levelSets, ot.Interval([-1.6] * 2, [1.6] * 2))
"

/// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::build
"Build the mesh of the intersection of a collection of level sets.

**Available usages**:

    build(*collection, project*)

    build(*collection, boundingBox, project*)

    build(*collection, field, project*)

Parameters
----------
collection : sequence of :class:`~openturns.LevelSet`
    The level sets to be meshed, through their intersection. All level sets
    must share the same dimension, equal to the dimension of the
    discretization.
boundingBox : :class:`~openturns.Interval`
    The bounding box used to mesh the intersection. It is automatically
    computed as the intersection of the bounding boxes of the level sets if not
    provided.
field : :class:`~openturns.Field`
    The field used to mesh the intersection. Its values must have one column
    per level set; otherwise the functions are evaluated at the vertices of the
    field mesh.
project : bool
    Flag to tell if the vertices outside of the intersection of a simplex
    partially included into the intersection have to be projected onto the
    boundary. Default is *True*.

Returns
-------
mesh : :class:`~openturns.Mesh`
    The mesh built."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::getDiscretization
"Accessor to the discretization.

Returns
-------
discretization : :class:`~openturns.Indices`
    Discretization of the bounding box of the level sets."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::setDiscretization
"Accessor to the discretization.

Parameters
----------
discretization : sequence of int
    Discretization of the bounding box of the level sets."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::getOptimizationAlgorithm
"Accessor to the optimization solver.

Returns
-------
solver : :class:`~openturns.OptimizationAlgorithm`
    The optimization solver used to project vertices onto the level sets."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::setOptimizationAlgorithm
"Accessor to the optimization solver.

Parameters
----------
solver : :class:`~openturns.OptimizationAlgorithm`
    The optimization solver used to project vertices onto the level sets."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::getUseQEF
"Accessor to the QEF sharp-edge recovery flag.

Returns
-------
useQEF : bool
    Whether the QEF vertex placement is used on top of the projection."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::setUseQEF
"Accessor to the QEF sharp-edge recovery flag.

Parameters
----------
useQEF : bool
    Whether the QEF vertex placement is used on top of the projection."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::getUseFeatureGraph
"Accessor to the feature graph tracing flag.

Returns
-------
useFeatureGraph : bool
    Whether the active-set feature graph is traced and snapped to in
    dimensions 2 and 3."

// ---------------------------------------------------------------------

%feature("docstring") OT::LevelSetIntersectionMesher::setUseFeatureGraph
"Accessor to the feature graph tracing flag.

Parameters
----------
useFeatureGraph : bool
    Whether the active-set feature graph is traced and snapped to in
    dimensions 2 and 3."
