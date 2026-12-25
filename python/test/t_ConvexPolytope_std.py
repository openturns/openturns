import collections
import math
import os
import time

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott


def make_box(lower, upper, n=1):
    dimension = len(lower)
    return ot.IntervalMesher([n] * dimension).build(ot.Interval(lower, upper))


# 3D overlapping cubes: 8 vertices, 12 supporting half-spaces, 3 active
# half-spaces at each vertex.
first = make_box([0.0] * 3, [1.0] * 3)
second = make_box([0.5] * 3, [1.5] * 3)
polytope = otexp.ConvexPolytope.Intersect(first, second)
assert polytope.getDimension() == 3
assert not polytope.isEmpty()
vertices = polytope.getVertices()
half_spaces = polytope.getHalfSpaces()
active_sets = polytope.getActiveHalfSpaces()
assert vertices.getSize() == 8
assert half_spaces.getSize() == 12
assert len(active_sets) == 8
tolerance = 1e-12
for vertex_index in range(vertices.getSize()):
    vertex = vertices[vertex_index]
    for coordinate in vertex:
        assert abs(coordinate - 0.5) < tolerance or abs(coordinate - 1.0) < tolerance
    active = [int(index) for index in active_sets[vertex_index]]
    assert len(active) == 3
    assert active == sorted(active)
    for constraint_index in range(half_spaces.getSize()):
        terms = half_spaces[constraint_index]
        slack = terms[3]
        for k in range(3):
            slack += terms[k] * vertex[k]
        assert slack > -tolerance
        if constraint_index in active:
            assert abs(slack) < tolerance

# The symmetric intersection gives the same polytope, up to the ordering of
# the vertices and of the supporting half-spaces.
swapped = otexp.ConvexPolytope.Intersect(second, first)
assert sorted(tuple(v) for v in swapped.getVertices()) == sorted(
    tuple(v) for v in polytope.getVertices()
)
assert sorted(tuple(c) for c in swapped.getHalfSpaces()) == sorted(
    tuple(c) for c in polytope.getHalfSpaces()
)

# Disjoint cubes produce an empty polytope with the right dimension.
far = make_box([3.0] * 3, [4.0] * 3)
empty = otexp.ConvexPolytope.Intersect(first, far)
assert empty.getDimension() == 3
assert empty.isEmpty()
assert empty.getVertices().getSize() == 0
assert empty.getHalfSpaces().getSize() == 0
assert empty.getActiveHalfSpaces().getSize() == 0

# 2D overlapping squares.
square_a = make_box([0.0, 0.0], [1.0, 1.0])
square_b = make_box([0.5, 0.5], [1.5, 1.5])
square = otexp.ConvexPolytope.Intersect(square_a, square_b)
assert square.getDimension() == 2
assert square.getVertices().getSize() == 4
assert square.getHalfSpaces().getSize() == 8
assert square.getHalfSpaces().getDimension() == 3
assert len(square.getActiveHalfSpaces()) == 4
for active in square.getActiveHalfSpaces():
    assert len(active) == 2

# Zero-volume contacts are discarded before conversion: a shared endpoint in
# 1D, a shared face in 2D and a shared boundary face in 3D leave no volume.
touch1d_a = make_box([0.0], [1.0])
touch1d_b = make_box([1.0], [2.0])
touch1d = otexp.ConvexPolytope.Intersect(touch1d_a, touch1d_b)
assert touch1d.getDimension() == 1
assert touch1d.isEmpty()
assert touch1d.getVertices().getSize() == 0
assert touch1d.getHalfSpaces().getSize() == 0
assert touch1d.getActiveHalfSpaces().getSize() == 0

touch2d_b = make_box([1.0, 0.0], [2.0, 1.0])
touch2d = otexp.ConvexPolytope.Intersect(square_a, touch2d_b)
assert touch2d.getDimension() == 2
assert touch2d.isEmpty()
assert touch2d.getVertices().getSize() == 0
assert touch2d.getHalfSpaces().getSize() == 0
assert touch2d.getActiveHalfSpaces().getSize() == 0

touch3d_b = make_box([1.0, 0.0, 0.0], [2.0, 1.0, 1.0])
touch3d = otexp.ConvexPolytope.Intersect(first, touch3d_b)
assert touch3d.getDimension() == 3
assert touch3d.isEmpty()
assert touch3d.getVertices().getSize() == 0
assert touch3d.getHalfSpaces().getSize() == 0
assert touch3d.getActiveHalfSpaces().getSize() == 0

# Empty polytope constructors.
default_polytope = otexp.ConvexPolytope()
assert default_polytope.getDimension() == 0
assert default_polytope.isEmpty()
four_dimensional = otexp.ConvexPolytope(4)
assert four_dimensional.getDimension() == 4
assert four_dimensional.isEmpty()
assert not default_polytope.getVertices().getSize()

# Non-convex and lower-dimensional meshes are rejected, as are dimension
# mismatches.
non_convex = make_box([0.0] * 3, [1.0] * 3, 2)
non_convex.setIsConvex(False)
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.Intersect(non_convex, second)
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.Intersect(square_a, first)
surface = ot.BoundaryMesher().build(first)
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.Intersect(surface, second)

# Representation and persistence.
assert str(default_polytope) == (
    "class=ConvexPolytope dimension=0 vertices=0 halfSpaces=0"
)
assert "dimension=3 vertices=8 halfSpaces=12" in repr(polytope)
if ot.PlatformInfo.HasFeature("libxml2"):
    fileName = "convex_polytope_study.xml"
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(fileName))
    study.add("polytope", polytope)
    study.save()
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(fileName))
    study.load()
    loaded = otexp.ConvexPolytope()
    study.fillObject("polytope", loaded)
    assert loaded.getDimension() == polytope.getDimension()
    assert loaded.getVertices() == polytope.getVertices()
    assert loaded.getHalfSpaces() == polytope.getHalfSpaces()
    assert loaded.getActiveHalfSpaces() == polytope.getActiveHalfSpaces()
    os.remove(fileName)


# ---------------------------------------------------------------------------
# Half-space clipping and triangulation
# ---------------------------------------------------------------------------


def assert_points_match(actual, expected, tolerance=1.0e-12):
    actual_sorted = sorted(tuple(float(value) for value in point) for point in actual)
    expected_sorted = sorted(tuple(float(value) for value in point) for point in expected)
    assert len(actual_sorted) == len(expected_sorted)
    for point, reference in zip(actual_sorted, expected_sorted):
        for value, target in zip(point, reference):
            assert abs(value - target) <= tolerance


def assert_supporting_half_spaces(polytope, tolerance=1.0e-12):
    dimension = polytope.getDimension()
    vertices = polytope.getVertices()
    half_spaces = polytope.getHalfSpaces()
    active_sets = polytope.getActiveHalfSpaces()
    assert len(active_sets) == vertices.getSize()
    for vertex_index in range(vertices.getSize()):
        active = [int(index) for index in active_sets[vertex_index]]
        assert active == sorted(active)
        assert len(active) == len(set(active))
        assert len(active) >= dimension
        assert all(0 <= index < half_spaces.getSize() for index in active)
        vertex = vertices[vertex_index]
        for constraint_index in range(half_spaces.getSize()):
            row = half_spaces[constraint_index]
            slack = row[dimension]
            for k in range(dimension):
                slack += row[k] * vertex[k]
            assert slack >= -tolerance
            if constraint_index in active:
                assert abs(slack) <= tolerance


def assert_conforming_mesh(mesh, expected_dimension):
    assert mesh.getDimension() == expected_dimension
    assert mesh.isConvex()
    if mesh.getSimplicesNumber() == 0:
        assert mesh.getVerticesNumber() == 0
        return
    assert mesh.getIntrinsicDimension() == expected_dimension
    vertices = [
        tuple(float(mesh.getVertex(i)[k]) for k in range(expected_dimension))
        for i in range(mesh.getVerticesNumber())
    ]
    assert len(set(vertices)) == len(vertices)
    faces = collections.Counter()
    seen = set()
    for simplex in mesh.getSimplices():
        row = [int(index) for index in simplex]
        assert len(row) == expected_dimension + 1
        assert len(set(row)) == expected_dimension + 1
        assert all(0 <= index < len(vertices) for index in row)
        key = tuple(sorted(row))
        assert key not in seen
        seen.add(key)
        for omit in range(expected_dimension + 1):
            faces[tuple(sorted(row[:omit] + row[omit + 1 :]))] += 1
    assert all(count <= 2 for count in faces.values())
    reoriented = ot.Mesh(mesh.getVertices(), mesh.getSimplices())
    reoriented.fixOrientation()
    assert [[int(index) for index in simplex] for simplex in reoriented.getSimplices()] == [
        [int(index) for index in simplex] for simplex in mesh.getSimplices()
    ]


def assert_empty_polytope(polytope, dimension):
    assert polytope.getDimension() == dimension
    assert polytope.isEmpty()
    assert polytope.getVertices().getSize() == 0
    assert polytope.getHalfSpaces().getSize() == 0
    assert len(polytope.getActiveHalfSpaces()) == 0
    ott.assert_almost_equal(polytope.getVolume(), 0.0, 0.0, 0.0)
    mesh = polytope.toMesh()
    assert_conforming_mesh(mesh, dimension)
    assert mesh.getSimplicesNumber() == 0


# 2D: box itself, one clipping half-space, and an incremental clip.
box2 = ot.Interval([0.0, 0.0], [2.0, 3.0])
plain2 = otexp.ConvexPolytope.FromBox(box2)
assert plain2.getVertices().getSize() == 4
assert plain2.getHalfSpaces().getSize() == 4
assert [
    [int(index) for index in active] for active in plain2.getActiveHalfSpaces()
] == [[0, 2], [1, 2], [0, 3], [1, 3]]
assert_points_match(plain2.getVertices(), [[0, 0], [2, 0], [0, 3], [2, 3]])
ott.assert_almost_equal(plain2.getVolume(), 6.0, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(plain2)
assert_conforming_mesh(plain2.toMesh(), 2)
ott.assert_almost_equal(plain2.toMesh().getVolume(), 6.0, 1.0e-12, 1.0e-12)

cut_constraint = ot.Sample([[-1.0, -1.0, 4.0]])
cut2 = plain2.clip(cut_constraint)
assert cut2.getVertices().getSize() == 5
assert cut2.getHalfSpaces().getSize() == 5
assert_points_match(
    cut2.getVertices(), [[0, 0], [2, 0], [2, 2], [1, 3], [0, 3]]
)
ott.assert_almost_equal(cut2.getVolume(), 5.5, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(cut2)
assert_conforming_mesh(cut2.toMesh(), 2)
ott.assert_almost_equal(cut2.toMesh().getVolume(), 5.5, 1.0e-12, 1.0e-12)
for constraint_index in range(4):
    assert list(cut2.getHalfSpaces()[constraint_index]) == list(
        plain2.getHalfSpaces()[constraint_index]
    )
for value, expected in zip(cut2.getHalfSpaces()[4], [-1.0, -1.0, 4.0]):
    ott.assert_almost_equal(value, expected, 1.0e-12, 1.0e-12)

single_constraint2 = otexp.ConvexPolytope.FromBox(box2, cut_constraint)
assert_points_match(single_constraint2.getVertices(), cut2.getVertices())
ott.assert_almost_equal(single_constraint2.getVolume(), 5.5, 1.0e-12, 1.0e-12)

# Redundant, duplicate and proportional constraints are deterministic.
duplicate_constraints = ot.Sample(
    [
        [-1.0, -1.0, 4.0],
        [-2.0, -2.0, 8.0],
        [-1.0, -1.0, 4.0],
        [1.0, 0.0, 0.0],
    ]
)
with_duplicates = otexp.ConvexPolytope.FromBox(box2, duplicate_constraints)
assert with_duplicates.getVertices().getSize() == 5
assert with_duplicates.getHalfSpaces().getSize() == 5
assert_points_match(with_duplicates.getVertices(), cut2.getVertices())
ott.assert_almost_equal(with_duplicates.getVolume(), 5.5, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(with_duplicates)
repeated = otexp.ConvexPolytope.FromBox(box2, duplicate_constraints)
assert repeated.getVertices() == with_duplicates.getVertices()
assert repeated.getHalfSpaces() == with_duplicates.getHalfSpaces()
assert repeated.getActiveHalfSpaces() == with_duplicates.getActiveHalfSpaces()

redundant = otexp.ConvexPolytope.FromBox(box2, ot.Sample([[1.0, 0.0, 10.0]]))
assert redundant.getVertices().getSize() == 4
assert redundant.getHalfSpaces().getSize() == 5
ott.assert_almost_equal(redundant.getVolume(), 6.0, 1.0e-12, 1.0e-12)
assert all(4 not in [int(index) for index in active] for active in redundant.getActiveHalfSpaces())
assert_supporting_half_spaces(redundant)

# Zero-normal constraints resolve as all-space or empty.
for constant, expect_empty in ((1.0, False), (0.0, False), (-1.0, True)):
    zero_normal = otexp.ConvexPolytope.FromBox(
        box2, ot.Sample([[0.0, 0.0, constant]])
    )
    if expect_empty:
        assert_empty_polytope(zero_normal, 2)
    else:
        assert zero_normal.getVertices().getSize() == 4
        assert zero_normal.getHalfSpaces().getSize() == 4
        ott.assert_almost_equal(zero_normal.getVolume(), 6.0, 1.0e-12, 1.0e-12)
mixed_zero_normal = otexp.ConvexPolytope.FromBox(
    box2, ot.Sample([[0.0, 0.0, -1.0], [-1.0, -1.0, 4.0]])
)
assert_empty_polytope(mixed_zero_normal, 2)

# Zero-volume contacts (edge, point and disjoint) are empty without exception.
unit_square = ot.Interval([0.0, 0.0], [1.0, 1.0])
for contact in ([0.0, 1.0, -1.0], [1.0, 1.0, -2.0], [-1.0, 0.0, -0.5]):
    assert_empty_polytope(
        otexp.ConvexPolytope.FromBox(unit_square, ot.Sample([contact])), 2
    )
    assert_empty_polytope(otexp.ConvexPolytope.FromBox(unit_square).clip(ot.Sample([contact])), 2)
assert_empty_polytope(
    otexp.ConvexPolytope.FromBox(unit_square).clip(
        ot.Sample([[0.0, 1.0, -1.0], [1.0, 0.0, -1.0]])
    ),
    2,
)
unchanged_square = otexp.ConvexPolytope.FromBox(unit_square).clip(ot.Sample())
assert unchanged_square.getVertices().getSize() == 4
assert unchanged_square.getHalfSpaces().getSize() == 4
ott.assert_almost_equal(unchanged_square.getVolume(), 1.0, 1.0e-12, 1.0e-12)

# 3D: one half-space cutting a corner, and repeated clips.
box3 = ot.Interval([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
plain3 = otexp.ConvexPolytope.FromBox(box3)
assert plain3.getVertices().getSize() == 8
assert plain3.getHalfSpaces().getSize() == 6
ott.assert_almost_equal(plain3.getVolume(), 1.0, 1.0e-12, 1.0e-12)
cut3_constraint = ot.Sample([[-1.0, -1.0, -1.0, 2.0]])
cut3 = plain3.clip(cut3_constraint)
assert cut3.getVertices().getSize() == 7
assert cut3.getHalfSpaces().getSize() == 7
expected_corners = [
    [x, y, z]
    for x in (0.0, 1.0)
    for y in (0.0, 1.0)
    for z in (0.0, 1.0)
    if x + y + z <= 2.0
]
assert_points_match(cut3.getVertices(), expected_corners)
ott.assert_almost_equal(cut3.getVolume(), 5.0 / 6.0, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(cut3)
mesh3 = cut3.toMesh()
assert_conforming_mesh(mesh3, 3)
assert mesh3.getSimplicesNumber() > 0
ott.assert_almost_equal(mesh3.getVolume(), 5.0 / 6.0, 1.0e-12, 1.0e-12)
single_cut3 = otexp.ConvexPolytope.FromBox(box3, cut3_constraint)
assert_points_match(single_cut3.getVertices(), cut3.getVertices())
ott.assert_almost_equal(single_cut3.getVolume(), 5.0 / 6.0, 1.0e-12, 1.0e-12)
for contact in ([1.0, 0.0, 0.0, -1.0], [1.0, 1.0, 0.0, -2.0], [1.0, 1.0, 1.0, -3.0]):
    assert_empty_polytope(
        otexp.ConvexPolytope.FromBox(box3, ot.Sample([contact])), 3
    )

# 4D: simplex from one half-space, then an incremental clip by another plane.
box4 = ot.Interval([0.0] * 4, [1.0] * 4)
plain4 = otexp.ConvexPolytope.FromBox(box4)
assert plain4.getVertices().getSize() == 16
assert plain4.getHalfSpaces().getSize() == 8
ott.assert_almost_equal(plain4.getVolume(), 1.0, 1.0e-12, 1.0e-12)
assert_conforming_mesh(plain4.toMesh(), 4)
ott.assert_almost_equal(plain4.toMesh().getVolume(), 1.0, 1.0e-12, 1.0e-12)

simplex4 = plain4.clip(ot.Sample([[-1.0, -1.0, -1.0, -1.0, 1.0]]))
assert simplex4.getVertices().getSize() == 5
assert simplex4.getHalfSpaces().getSize() == 9
assert_points_match(
    simplex4.getVertices(),
    [[0.0, 0.0, 0.0, 0.0]]
    + [[1.0 if k == j else 0.0 for k in range(4)] for j in range(4)],
)
ott.assert_almost_equal(simplex4.getVolume(), 1.0 / 24.0, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(simplex4)
mesh4 = simplex4.toMesh()
assert_conforming_mesh(mesh4, 4)
ott.assert_almost_equal(mesh4.getVolume(), 1.0 / 24.0, 1.0e-12, 1.0e-12)

clipped4 = simplex4.clip(ot.Sample([[-1.0, 0.0, 0.0, 0.0, 0.5]]))
assert clipped4.getVertices().getSize() == 8
assert clipped4.getHalfSpaces().getSize() == 10
expected_clipped4 = [
    [0.0, 0.0, 0.0, 0.0],
    [0.0, 1.0, 0.0, 0.0],
    [0.0, 0.0, 1.0, 0.0],
    [0.0, 0.0, 0.0, 1.0],
    [0.5, 0.0, 0.0, 0.0],
    [0.5, 0.5, 0.0, 0.0],
    [0.5, 0.0, 0.5, 0.0],
    [0.5, 0.0, 0.0, 0.5],
]
assert_points_match(clipped4.getVertices(), expected_clipped4)
ott.assert_almost_equal(clipped4.getVolume(), 5.0 / 128.0, 1.0e-12, 1.0e-12)
assert_supporting_half_spaces(clipped4)
mesh_clipped4 = clipped4.toMesh()
assert_conforming_mesh(mesh_clipped4, 4)
ott.assert_almost_equal(
    mesh_clipped4.getVolume(), 5.0 / 128.0, 1.0e-12, 1.0e-12
)
for contact in ([1.0, 0.0, 0.0, 0.0, -1.0], [1.0, 1.0, 1.0, 1.0, -4.0]):
    assert_empty_polytope(
        otexp.ConvexPolytope.FromBox(box4, ot.Sample([contact])), 4
    )

# Invalid dimensions and non-finite coefficients are rejected.
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.FromBox(box2, ot.Sample([[1.0, 0.0]]))
with ott.assert_raises(TypeError):
    cut2.clip(ot.Sample([[1.0, 0.0]]))
for bad_value in (float("nan"), float("inf"), -float("inf")):
    with ott.assert_raises(TypeError):
        otexp.ConvexPolytope.FromBox(box2, ot.Sample([[bad_value, 1.0, 0.0]]))
    with ott.assert_raises(TypeError):
        cut2.clip(ot.Sample([[0.0, 1.0, bad_value]]))
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.FromBox(ot.Interval([], []))
with ott.assert_raises(TypeError):
    otexp.ConvexPolytope.FromBox(
        ot.Interval([-float("inf"), 0.0], [float("inf"), 1.0])
    )

# Exact-rational fallback: a narrow slice triggers an ambiguous double-precision
# slack.  With Boost the exact geometry is recovered; without Boost the explicit
# exception carries the dimension and the constraint count.
has_boost = ot.PlatformInfo.HasFeature("boost")
slice_width = 1.0e-9
for dimension in (2, 3, 4):
    box = ot.Interval([0.0] * dimension, [1.0] * dimension)
    slice_constraint = ot.Sample(
        [[1.0] + [0.0] * (dimension - 1) + [-(1.0 - slice_width)]]
    )
    # The slice width is the difference of the double-precision bounds, which
    # differs from slice_width by the rounding of 1 - 1e-9.
    expected_width = 1.0 + float(slice_constraint[0, dimension])
    if has_boost:
        for sliced in (
            otexp.ConvexPolytope.FromBox(box, slice_constraint),
            otexp.ConvexPolytope.FromBox(box).clip(slice_constraint),
        ):
            assert sliced.getVertices().getSize() == 2**dimension
            assert sliced.getHalfSpaces().getSize() == 2 * dimension + 1
            ott.assert_almost_equal(
                sliced.getVolume(), expected_width, 1.0e-12, 1.0e-25
            )
            assert_supporting_half_spaces(sliced, 1.0e-12)
            sliced_mesh = sliced.toMesh()
            assert_conforming_mesh(sliced_mesh, dimension)
            ott.assert_almost_equal(
                sliced_mesh.getVolume(), expected_width, 1.0e-12, 1.0e-25
            )
    else:
        for call in (
            lambda: otexp.ConvexPolytope.FromBox(box, slice_constraint),
            lambda: otexp.ConvexPolytope.FromBox(box).clip(slice_constraint),
        ):
            try:
                call()
            except RuntimeError as error:
                message = str(error)
                assert "Boost.Multiprecision" in message
                assert str(dimension) in message
                assert "half-space" in message
            else:
                raise AssertionError("Ambiguous clipping must raise without Boost")

# toMesh agrees with Mesh::intersect on the same pair of convex meshes.
for dimension in (2, 3, 4):
    first = make_box([0.0] * dimension, [1.0] * dimension)
    second = make_box([0.5] * dimension, [1.5] * dimension)
    intersection_polytope = otexp.ConvexPolytope.Intersect(first, second)
    polytope_mesh = intersection_polytope.toMesh()
    direct_mesh = first.intersect(second)
    assert_conforming_mesh(polytope_mesh, dimension)
    assert_conforming_mesh(direct_mesh, dimension)
    assert polytope_mesh.getVertices() == direct_mesh.getVertices()
    assert polytope_mesh.getSimplices() == direct_mesh.getSimplices()
    ott.assert_almost_equal(
        polytope_mesh.getVolume(), 0.5**dimension, 1.0e-12, 1.0e-12
    )
    ott.assert_almost_equal(
        intersection_polytope.getVolume(),
        polytope_mesh.getVolume(),
        1.0e-12,
        1.0e-12,
    )

# Deterministic output across repeated calls and thread counts.
determinism_constraints = ot.Sample(
    [[-1.0, -1.0, -1.0, 3.0], [1.0, 0.0, 0.0, -0.25]]
)
first_polytope = otexp.ConvexPolytope.FromBox(box3, determinism_constraints).clip(
    ot.Sample([[0.0, 1.0, 0.0, -0.25]])
)
second_polytope = otexp.ConvexPolytope.FromBox(box3, determinism_constraints).clip(
    ot.Sample([[0.0, 1.0, 0.0, -0.25]])
)
assert first_polytope.getVertices() == second_polytope.getVertices()
assert first_polytope.getHalfSpaces() == second_polytope.getHalfSpaces()
assert first_polytope.getActiveHalfSpaces() == second_polytope.getActiveHalfSpaces()
assert first_polytope.toMesh().getSimplices() == second_polytope.toMesh().getSimplices()

previous_threads = ot.TBB.GetThreadsNumber()
try:
    ot.TBB.SetThreadsNumber(1)
    serial_polytope = otexp.ConvexPolytope.FromBox(box3, determinism_constraints).clip(
        ot.Sample([[0.0, 1.0, 0.0, -0.25]])
    )
    serial_mesh = serial_polytope.toMesh()
    ot.TBB.SetThreadsNumber(4)
    parallel_polytope = otexp.ConvexPolytope.FromBox(box3, determinism_constraints).clip(
        ot.Sample([[0.0, 1.0, 0.0, -0.25]])
    )
    parallel_mesh = parallel_polytope.toMesh()
finally:
    ot.TBB.SetThreadsNumber(previous_threads)
assert serial_polytope.getVertices() == parallel_polytope.getVertices()
assert serial_polytope.getHalfSpaces() == parallel_polytope.getHalfSpaces()
assert serial_polytope.getActiveHalfSpaces() == parallel_polytope.getActiveHalfSpaces()
assert serial_mesh.getVertices() == parallel_mesh.getVertices()
assert serial_mesh.getSimplices() == parallel_mesh.getSimplices()

# Boundary-cell sizes: a 2D box with 2p half-spaces for growing p.  The
# fan family has all supplied half-spaces active at the origin and remains
# exact in double precision, so it runs in both build configurations.
for p in (2, 4, 8, 16, 32, 64):
    fan_constraints = ot.Sample(
        [[1.0, float(k + 1), 0.0] for k in range(2 * p)]
    )
    start = time.perf_counter()
    fan = otexp.ConvexPolytope.FromBox(unit_square, fan_constraints)
    elapsed = time.perf_counter() - start
    assert elapsed < 10.0
    assert fan.getVertices().getSize() == 4
    assert fan.getHalfSpaces().getSize() == 4 + 2 * p
    ott.assert_almost_equal(fan.getVolume(), 1.0, 1.0e-12, 1.0e-12)
    origin_active = [
        len(active)
        for vertex, active in zip(fan.getVertices(), fan.getActiveHalfSpaces())
        if list(vertex) == [0.0, 0.0]
    ]
    assert len(origin_active) == 1
    assert origin_active[0] == 2 + 2 * p
    assert_supporting_half_spaces(fan)

# With Boost, growing circumscribed 2p-gon polygons exercise active polygon
# edges in dimension two; their analytic area is 2p r^2 tan(pi / (2p)).
if has_boost:
    centered_box2 = ot.Interval([-1.0, -1.0], [1.0, 1.0])
    radius = 0.5
    for p in (2, 4, 8, 16, 32):
        count = 2 * p
        polygon_constraints = ot.Sample(
            [
                [
                    -math.cos(2.0 * math.pi * k / count),
                    -math.sin(2.0 * math.pi * k / count),
                    radius,
                ]
                for k in range(count)
            ]
        )
        start = time.perf_counter()
        polygon = otexp.ConvexPolytope.FromBox(centered_box2, polygon_constraints)
        elapsed = time.perf_counter() - start
        assert elapsed < 10.0
        assert polygon.getVertices().getSize() == count
        assert polygon.getHalfSpaces().getSize() == 4 + count
        expected_area = count * radius * radius * math.tan(math.pi / count)
        ott.assert_almost_equal(
            polygon.getVolume(), expected_area, 1.0e-12, 1.0e-12
        )
        assert_supporting_half_spaces(polygon)
        assert_conforming_mesh(polygon.toMesh(), 2)
