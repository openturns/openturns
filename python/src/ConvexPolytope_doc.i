%feature("docstring") OT::ConvexPolytope
R"RAW(Convex polytope resulting from the intersection of convex meshes.

.. warning::
    This class is experimental and likely to be modified in future releases.
    To use it, import the ``openturns.experimental`` submodule.

Available constructors:
    ConvexPolytope()

    ConvexPolytope(*dimension*)

Parameters
----------
dimension : int, optional
    Dimension of the empty polytope. Default is 0.

Notes
-----
This class gives access to the polytope resulting from the intersection of
two full-dimensional convex :class:`~openturns.Mesh` instances, without
triangulating it. It is obtained with :meth:`Intersect`.

The polytope is described by its vertices, the supporting half-spaces and the
active half-spaces at each vertex. A supporting half-space is stored as the
row :math:`(c_0, \dots, c_{d-1}, c_d)` of :meth:`getHalfSpaces` and defines
the inequality :math:`c_0 x_0 + \dots + c_{d-1} x_{d-1} + c_d \geq 0`.
Entry :math:`v` of :meth:`getActiveHalfSpaces` lists the indices of the
half-spaces which are active (tight) at vertex :math:`v`.

An empty intersection, including a zero-volume intersection, is represented
by an empty polytope with the dimension of the operands.

Examples
--------
>>> import openturns as ot
>>> import openturns.experimental as otexp
>>> first = ot.IntervalMesher([1] * 3).build(ot.Interval([0.0] * 3, [1.0] * 3))
>>> second = ot.IntervalMesher([1] * 3).build(ot.Interval([0.5] * 3, [1.5] * 3))
>>> polytope = otexp.ConvexPolytope.Intersect(first, second)
>>> polytope.getDimension()
3
>>> polytope.isEmpty()
False
>>> polytope.getVertices().getSize()
8
>>> polytope.getHalfSpaces().getSize()
12
>>> polytope.getActiveHalfSpaces().getSize()
8
)RAW"

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::Intersect
"Intersection of two full-dimensional convex meshes.

Parameters
----------
first : :class:`~openturns.Mesh`
    A full-dimensional convex mesh.
second : :class:`~openturns.Mesh`
    A full-dimensional convex mesh of the same dimension.

Returns
-------
polytope : :class:`~openturns.experimental.ConvexPolytope`
    The convex polytope describing the intersection of the two meshes.

Notes
-----
Both meshes must have the same dimension and be flagged as convex. An empty
mesh is also accepted and produces an empty polytope. The result is not
triangulated: use :meth:`~openturns.Mesh.intersect` to obtain a mesh.

A zero-volume intersection is returned as an empty polytope with the
dimension of the operands."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::getDimension
"Dimension accessor.

Returns
-------
dimension : int
    Ambient dimension of the polytope."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::isEmpty
"Emptiness accessor.

Returns
-------
isEmpty : bool
    Whether the polytope has no vertex, including zero-volume intersections."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::getVertices
"Vertices accessor.

Returns
-------
vertices : :class:`~openturns.Sample`
    Vertices of the polytope."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::getHalfSpaces
"Supporting half-spaces accessor.

Returns
-------
halfSpaces : :class:`~openturns.Sample`
    Coefficients of the supporting half-spaces. Each row
    :math:`(c_0, \dots, c_{d-1}, c_d)` defines the inequality
    :math:`c_0 x_0 + \dots + c_{d-1} x_{d-1} + c_d \geq 0`."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::getActiveHalfSpaces
"Active half-spaces accessor.

Returns
-------
activeHalfSpaces : sequence of :class:`~openturns.Indices`
    For each vertex, the sorted indices of the half-spaces active at that
    vertex."
