%feature("docstring") OT::ConvexPolytope
R"RAW(Convex polytope described by vertices and supporting half-spaces.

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
This class gives access to a convex polytope without triangulating it. It is
obtained either as the intersection of two full-dimensional convex
:class:`~openturns.Mesh` instances with :meth:`Intersect`, or by clipping a
bounded axis-aligned :class:`~openturns.Interval` box with explicit
half-spaces using :meth:`FromBox` and :meth:`clip`.

The polytope is described by its vertices, the supporting half-spaces and the
active half-spaces at each vertex. A supporting half-space is stored as the
row :math:`(c_0, \dots, c_{d-1}, c_d)` of :meth:`getHalfSpaces` and defines
the inequality :math:`c_0 x_0 + \dots + c_{d-1} x_{d-1} + c_d \geq 0`.
Entry :math:`v` of :meth:`getActiveHalfSpaces` lists the indices of the
half-spaces which are active (tight) at vertex :math:`v`.

An empty intersection, including a zero-volume intersection, is represented
by an empty polytope with the dimension of the operands or of the box.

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

%feature("docstring") OT::ConvexPolytope::FromBox
"Build the intersection of a bounded box with half-spaces.

Parameters
----------
box : :class:`~openturns.Interval`
    Bounded axis-aligned box of positive dimension.
halfSpaces : 2-d sequence of float, optional
    Half-spaces :math:`c_0 x_0 + \dots + c_{d-1} x_{d-1} + c_d \geq 0`,
    one per row of length :math:`d + 1`. Default is empty.

Returns
-------
polytope : :class:`~openturns.experimental.ConvexPolytope`
    Clipped polytope of the box dimension.

Raises
------
TypeError
    If the box has zero dimension, a half-space row has the wrong length, a
    coefficient is not finite, or a box bound is not finite.
RuntimeError
    If an ambiguous clipping requires the exact rational fallback and
    OpenTURNS was built without Boost.Multiprecision. The message carries the
    dimension and the number of added half-spaces.

Notes
-----
The supporting half-spaces of the result include the box bounds followed by
the supplied constraints. Proportional duplicates and coplanar constraints
are merged; redundant constraints are retained in the supporting list but
are not active. A zero-normal constraint is resolved as all-space when its
constant coefficient is nonnegative and as empty otherwise. A zero-volume
intersection, including a tangent plane, edge or point contact, is returned
as an empty polytope of the box dimension.

The clipping uses the same double-first incremental kernel and exact
rational fallback as :meth:`~openturns.Mesh.intersect`. It consumes no
function evaluations: it is pure geometry on the box and affine constraints."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::clip
"Clip the polytope by additional half-spaces.

Parameters
----------
halfSpaces : 2-d sequence of float
    Half-spaces :math:`c_0 x_0 + \dots + c_{d-1} x_{d-1} + c_d \geq 0`,
    one per row of length :math:`d + 1`.

Returns
-------
polytope : :class:`~openturns.experimental.ConvexPolytope`
    Clipped polytope of the same ambient dimension.

Raises
------
TypeError
    If a half-space row has the wrong length, a coefficient is not finite, or
    the polytope representation is inconsistent.
RuntimeError
    If an ambiguous clipping requires the exact rational fallback and
    OpenTURNS was built without Boost.Multiprecision. The message carries the
    dimension and the number of added half-spaces.

Notes
-----
The supporting half-spaces of the result include the existing half-spaces
followed by the new constraints, with proportional duplicates and coplanar
constraints merged consistently. Redundant constraints are retained but are
not active; a zero-normal constraint is resolved as all-space when its
constant coefficient is nonnegative and as empty otherwise. A zero-volume
result is returned as an empty polytope of the same ambient dimension. The
ordering of vertices and active half-spaces is deterministic."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::toMesh
"Convert the polytope to a conforming simplicial mesh.

Returns
-------
mesh : :class:`~openturns.Mesh`
    A conforming triangulation of the polytope, flagged as convex.

Raises
------
RuntimeError
    If an ambiguous triangulation requires the exact rational fallback and
    OpenTURNS was built without Boost.Multiprecision.

Notes
-----
An empty polytope returns an empty mesh of the ambient dimension. A
nonempty polytope is triangulated deterministically with positively oriented
simplices according to the OpenTURNS mesh convention, using the same
triangulation kernel as :meth:`~openturns.Mesh.intersect` for convex meshes.
The result can be passed directly to :meth:`~openturns.Mesh.getVolume` and
simplicial cubature."

// ---------------------------------------------------------------------------

%feature("docstring") OT::ConvexPolytope::getVolume
"Volume accessor.

Returns
-------
volume : float
    Measure of the polytope, zero when empty.

Notes
-----
This convenience accessor evaluates :meth:`toMesh` then
:meth:`~openturns.Mesh.getVolume`. For large dimension, prefer keeping the
untriangulated polytope and using :meth:`getVertices`,
:meth:`getHalfSpaces` and :meth:`getActiveHalfSpaces` directly."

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
