#! /usr/bin/env python

import collections
import math
import openturns as ot
import openturns.testing as ott


def embed(vertices, simplices):
    """Embed an intrinsic-dimension-q mesh in R^D with the padding convention.

    The simplices of a mesh of intrinsic dimension q embedded in an ambient
    space of dimension D store q+1 distinct leading vertex indices followed by
    trailing entries equal to the last distinct vertex index.
    """
    dimension = vertices.getDimension()
    padded = []
    for row in simplices:
        padded.append([row[min(j, len(row) - 1)] for j in range(dimension + 1)])
    return ot.Mesh(vertices, ot.IndicesCollection(padded))


def make_box(lower, upper, subdivisions=1):
    dimension = len(lower)
    return ot.IntervalMesher([subdivisions] * dimension).build(
        ot.Interval(lower, upper)
    )


def make_L_2d():
    grid = make_box([0.0, 0.0], [2.0, 2.0], 2)
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / 3.0
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / 3.0
        if not (centre_x > 1.0 and centre_y > 1.0):
            kept.append(index)
    mesh = grid.getSubMesh(kept)
    assert not mesh.isConvex()
    return mesh


def make_L_3d():
    grid = make_box([0.0, 0.0, 0.0], [2.0, 1.0, 1.0], 2)
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / 4.0
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / 4.0
        if not (centre_x > 1.0 and centre_y > 0.5):
            kept.append(index)
    mesh = grid.getSubMesh(kept)
    assert not mesh.isConvex()
    return mesh


def check_conforming(mesh, intrinsic_dimension):
    """Check the embedded-mesh convention and face-to-face conformity."""
    if mesh.getSimplicesNumber() == 0:
        return
    assert mesh.getIntrinsicDimension() == intrinsic_dimension
    vertices = [tuple(v) for v in mesh.getVertices()]
    assert len(set(vertices)) == len(vertices)
    faces = collections.Counter()
    for simplex in mesh.getSimplices():
        simplex = [int(v) for v in simplex]
        leading = simplex[: intrinsic_dimension + 1]
        assert len(set(leading)) == intrinsic_dimension + 1
        assert simplex[intrinsic_dimension + 1 :] == [leading[-1]] * (
            mesh.getDimension() - intrinsic_dimension
        )
        for omit in range(intrinsic_dimension + 1):
            face = tuple(sorted(leading[:omit] + leading[omit + 1 :]))
            faces[face] += 1
    for face, count in faces.items():
        assert count <= 2, (face, count)


# ---------------------------------------------------------------------------
# 3D volume intersected with an embedded surface
# ---------------------------------------------------------------------------
cube = make_box([0.0] * 3, [1.0] * 3)
square = embed(
    ot.Sample([[0.0, 0.0, 0.5], [1.0, 0.0, 0.5], [1.0, 1.0, 0.5], [0.0, 1.0, 0.5]]),
    [[0, 1, 2], [0, 2, 3]],
)
assert square.getIntrinsicDimension() == 2

result = cube.intersect(square)
assert result.getDimension() == 3
assert result.getIntrinsicDimension() == 2
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 2)
for vertex in result.getVertices():
    ott.assert_almost_equal(vertex[2], 0.5, 1e-12, 0.0)
# The intersection is symmetric in its arguments
swapped = square.intersect(cube)
assert swapped.getDimension() == 3
assert swapped.getIntrinsicDimension() == 2
ott.assert_almost_equal(swapped.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(swapped, 2)

# Partially overlapping surface
partial = embed(
    ot.Sample(
        [[0.5, 0.5, 0.5], [1.5, 0.5, 0.5], [1.5, 1.5, 0.5], [0.5, 1.5, 0.5]]
    ),
    [[0, 1, 2], [0, 2, 3]],
)
result = cube.intersect(partial)
assert result.getIntrinsicDimension() == 2
ott.assert_almost_equal(result.getVolume(), 0.25, 1e-12, 0.0)
check_conforming(result, 2)

# Surface lying exactly in an internal face plane of the box triangulation
# (the plane y = z): the shared contact must not be counted twice.
coincident = embed(
    ot.Sample([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 1.0], [0.0, 1.0, 1.0]]),
    [[0, 1, 2], [0, 2, 3]],
)
assert coincident.getIntrinsicDimension() == 2
result = cube.intersect(coincident)
assert result.getIntrinsicDimension() == 2
ott.assert_almost_equal(result.getVolume(), math.sqrt(2.0), 1e-12, 0.0)
check_conforming(result, 2)

# Surface tangent to a boundary facet: the contact is full-dimensional in the
# surface and must be kept.
tangent = embed(
    ot.Sample([[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 1.0, 1.0], [1.0, 0.0, 1.0]]),
    [[0, 1, 2], [0, 2, 3]],
)
result = cube.intersect(tangent)
assert result.getIntrinsicDimension() == 2
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 2)

# Surface touching the volume at a single edge: zero intrinsic measure, dropped.
tangent_vertex = embed(
    ot.Sample([[1.0, 1.0, 0.0], [2.0, 1.0, 0.0], [2.0, 2.0, 0.0]]),
    [[0, 1, 2]],
)
result = cube.intersect(tangent_vertex)
assert result.getDimension() == 3
assert result.getSimplicesNumber() == 0
assert result.getVolume() == 0.0

# ---------------------------------------------------------------------------
# 3D volume intersected with an embedded curve
# ---------------------------------------------------------------------------
segment = embed(ot.Sample([[-1.0, 0.5, 0.5], [2.0, 0.5, 0.5]]), [[0, 1]])
assert segment.getIntrinsicDimension() == 1
result = cube.intersect(segment)
assert result.getDimension() == 3
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 1)

result = segment.intersect(cube)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)

partial_segment = embed(ot.Sample([[0.25, 0.5, 0.5], [2.0, 0.5, 0.5]]), [[0, 1]])
result = cube.intersect(partial_segment)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 0.75, 1e-12, 0.0)
check_conforming(result, 1)

# Polyline: three segments crossing the box
vertices = ot.Sample(
    [[-1.0, 0.5, 0.5], [0.0, 0.5, 0.5], [1.0, 0.5, 0.5], [2.0, 0.5, 0.5]]
)
polyline = embed(vertices, [[0, 1], [1, 2], [2, 3]])
assert polyline.getIntrinsicDimension() == 1
result = cube.intersect(polyline)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 1)

# Segment along a main diagonal of the box triangulation: endpoints at a vertex,
# interior along shared mesh edges.
diagonal = embed(ot.Sample([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]]), [[0, 1]])
assert diagonal.getIntrinsicDimension() == 1
result = cube.intersect(diagonal)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), math.sqrt(3.0), 1e-12, 0.0)
check_conforming(result, 1)

# Disjoint segment
disjoint = embed(ot.Sample([[2.0, 0.5, 0.5], [3.0, 0.5, 0.5]]), [[0, 1]])
result = cube.intersect(disjoint)
assert result.getDimension() == 3
assert result.getSimplicesNumber() == 0
assert result.getVolume() == 0.0

# Segment touching the volume at a single point: zero measure, dropped.
tangent_segment = embed(ot.Sample([[1.0, 1.0, 0.0], [2.0, 1.0, 0.0]]), [[0, 1]])
result = cube.intersect(tangent_segment)
assert result.getSimplicesNumber() == 0
assert result.getVolume() == 0.0

# ---------------------------------------------------------------------------
# 2D volume intersected with an embedded segment through the
# dimension-agnostic kernel
# ---------------------------------------------------------------------------
square2d = make_box([0.0, 0.0], [1.0, 1.0])
segment2d = embed(ot.Sample([[-1.0, 0.5], [2.0, 0.5]]), [[0, 1]])
assert square2d.getIntrinsicDimension() == 2
assert segment2d.getIntrinsicDimension() == 1
result = square2d.intersect(segment2d)
assert result.getDimension() == 2
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 1)

diagonal2d = embed(ot.Sample([[-1.0, -1.0], [2.0, 2.0]]), [[0, 1]])
result = square2d.intersect(diagonal2d)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), math.sqrt(2.0), 1e-12, 0.0)
check_conforming(result, 1)

# ---------------------------------------------------------------------------
# Non-convex full-dimensional operand
# ---------------------------------------------------------------------------
L2d = make_L_2d()
crossing = embed(ot.Sample([[1.5, -0.5], [1.5, 1.5]]), [[0, 1]])
result = L2d.intersect(crossing)
assert result.getIntrinsicDimension() == 1
ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
check_conforming(result, 1)

L3d = make_L_3d()
plane = embed(
    ot.Sample(
        [[0.0, 0.0, 0.5], [2.0, 0.0, 0.5], [2.0, 1.0, 0.5], [0.0, 1.0, 0.5]]
    ),
    [[0, 1, 2], [0, 2, 3]],
)
result = L3d.intersect(plane)
assert result.getIntrinsicDimension() == 2
ott.assert_almost_equal(result.getVolume(), 1.5, 1e-12, 0.0)
check_conforming(result, 2)

# ---------------------------------------------------------------------------
# Exact-rational fallback: segment endpoints within 1e-10 of the box facets
# ---------------------------------------------------------------------------
near_boundary = embed(
    ot.Sample([[-1.0e-10, 0.5, 0.5], [1.0 + 1.0e-10, 0.5, 0.5]]), [[0, 1]]
)
if ot.PlatformInfo.HasFeature("boost"):
    result = cube.intersect(near_boundary)
    assert result.getIntrinsicDimension() == 1
    ott.assert_almost_equal(result.getVolume(), 1.0, 1e-12, 0.0)
    check_conforming(result, 1)
else:
    with ott.assert_raises(RuntimeError):
        cube.intersect(near_boundary)

# ---------------------------------------------------------------------------
# Uncertain scalar volume cache: the tiny full-dimensional simplex forces the
# embedded-simplex pair to skip the double path and use the exact fallback
# instead of indexing an empty cached constraint collection.
# ---------------------------------------------------------------------------
tiny_triangle = ot.Mesh(
    ot.Sample([[0.0, 0.0], [1.0e-10, 0.0], [0.0, 1.0e-10]]),
    ot.IndicesCollection([[0, 1, 2]]),
)
tiny_edge = embed(ot.Sample([[0.0, 0.0], [1.0e-10, 0.0]]), [[0, 1]])
if ot.PlatformInfo.HasFeature("boost"):
    tiny_result = tiny_triangle.intersect(tiny_edge)
    assert tiny_result.getIntrinsicDimension() == 1
    ott.assert_almost_equal(tiny_result.getVolume(), 1.0e-10, 1e-12, 1e-25)
    check_conforming(tiny_result, 1)
else:
    with ott.assert_raises(RuntimeError):
        tiny_triangle.intersect(tiny_edge)

# ---------------------------------------------------------------------------
# Deterministic output independent of the TBB thread count
# ---------------------------------------------------------------------------
fine_cube = make_box([0.0] * 3, [1.0] * 3, 4)
grid_vertices = []
vertex_index = {}


def grid_vertex(x, y):
    vertex_key = (x, y)
    if vertex_key not in vertex_index:
        vertex_index[vertex_key] = len(grid_vertices)
        grid_vertices.append([x, y, 0.5])
    return vertex_index[vertex_key]


grid_simplices = []
side = 4
for iy in range(side):
    for ix in range(side):
        x0 = ix / float(side)
        x1 = (ix + 1) / float(side)
        y0 = iy / float(side)
        y1 = (iy + 1) / float(side)
        v0 = grid_vertex(x0, y0)
        v1 = grid_vertex(x1, y0)
        v2 = grid_vertex(x1, y1)
        v3 = grid_vertex(x0, y1)
        grid_simplices.append([v0, v1, v2])
        grid_simplices.append([v0, v2, v3])
fine_surface = embed(ot.Sample(grid_vertices), grid_simplices)
assert fine_surface.getIntrinsicDimension() == 2

previous_threads = ot.TBB.GetThreadsNumber()
try:
    ot.TBB.SetThreadsNumber(1)
    assert ot.TBB.GetThreadsNumber() == 1
    serial = fine_cube.intersect(fine_surface)
    ott.assert_almost_equal(serial.getVolume(), 1.0, 1e-12, 0.0)
    ot.TBB.SetThreadsNumber(4)
    assert ot.TBB.GetThreadsNumber() == 4
    parallel = fine_cube.intersect(fine_surface)
    ott.assert_almost_equal(parallel.getVolume(), 1.0, 1e-12, 0.0)
finally:
    ot.TBB.SetThreadsNumber(previous_threads)
assert serial.getVertices() == parallel.getVertices()
assert serial.getSimplices() == parallel.getSimplices()
check_conforming(serial, 2)

# ---------------------------------------------------------------------------
# Rejected and deferred configurations
# ---------------------------------------------------------------------------
# Degenerate lower-dimensional simplex
collinear = embed(
    ot.Sample([[0.2, 0.5, 0.5], [0.5, 0.5, 0.5], [0.8, 0.5, 0.5]]), [[0, 1, 2]]
)
with ott.assert_raises(TypeError):
    cube.intersect(collinear)

# Two lower-dimensional operands: deferred
with ott.assert_raises(RuntimeError):
    square.intersect(segment)

# Zero-dimensional operand: deferred
point = embed(ot.Sample([[0.5, 0.5, 0.5]]), [[0]])
assert point.getIntrinsicDimension() == 0
with ott.assert_raises(RuntimeError):
    cube.intersect(point)

# Ambient dimensions must match
with ott.assert_raises(TypeError):
    cube.intersect(square2d)

# Embedded surface whose bounding box overlaps the volume but which is
# separated from every volume simplex by a facet half-space.
outside_triangle = embed(
    ot.Sample(
        [[0.9, 1.6, 0.5], [1.6, 0.9, 0.5], [1.6, 1.6, 0.5]]
    ),
    [[0, 1, 2]],
)
assert outside_triangle.getIntrinsicDimension() == 2
assert cube.getLowerBound()[0] <= outside_triangle.getUpperBound()[0]
assert outside_triangle.getLowerBound()[0] <= cube.getUpperBound()[0]
assert cube.getLowerBound()[1] <= outside_triangle.getUpperBound()[1]
assert outside_triangle.getLowerBound()[1] <= cube.getUpperBound()[1]
outside_intersection = cube.intersect(outside_triangle)
assert outside_intersection.getIntrinsicDimension() == 0
assert outside_intersection.getSimplicesNumber() == 0
assert outside_intersection.getVerticesNumber() == 0
