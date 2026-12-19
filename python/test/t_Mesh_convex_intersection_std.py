import math as m
import openturns as ot
import openturns.testing as ott


def make_box(lower, upper, n=1):
    dimension = len(lower)
    return ot.IntervalMesher([n] * dimension).build(ot.Interval(lower, upper))


# 1D convex intervals
interval_a = make_box([0.0], [1.0])
interval_b = make_box([0.5], [2.0])
interval_i = interval_a.intersect(interval_b)
assert interval_i.isConvex()
ott.assert_almost_equal(interval_i.getVolume(), 0.5, 1e-12, 1e-12)
assert interval_i.getSimplicesNumber() == 1
assert interval_i.getVerticesNumber() == 2
ott.assert_almost_equal(interval_i.getLowerBound()[0], 0.5, 1e-12, 1e-12)
ott.assert_almost_equal(interval_i.getUpperBound()[0], 1.0, 1e-12, 1e-12)

# 3D overlapping boxes
cube_a = make_box([0.0] * 3, [1.0] * 3)
cube_b = make_box([0.5] * 3, [1.5] * 3)
cube_i = cube_a.intersect(cube_b)
assert cube_i.isConvex()
ott.assert_almost_equal(cube_i.getVolume(), 0.125, 1e-12, 1e-12)
assert cube_i.getVerticesNumber() == 8
assert cube_i.getSimplicesNumber() == 6
for k in range(3):
    ott.assert_almost_equal(cube_i.getLowerBound()[k], 0.5, 1e-12, 1e-12)
    ott.assert_almost_equal(cube_i.getUpperBound()[k], 1.0, 1e-12, 1e-12)
cube_sym = cube_b.intersect(cube_a)
ott.assert_almost_equal(cube_sym.getVolume(), cube_i.getVolume(), 1e-12, 1e-12)

# 3D boxes with subdivided cells: the convex hull is still the whole box and
# coplanar boundary facets must not distort the result.
cube_grid_a = make_box([0.0] * 3, [1.0] * 3, 2)
cube_grid_b = make_box([0.5] * 3, [1.5] * 3, 2)
cube_grid_i = cube_grid_a.intersect(cube_grid_b)
ott.assert_almost_equal(cube_grid_i.getVolume(), 0.125, 1e-12, 1e-12)
assert cube_grid_i.getVerticesNumber() == 8
assert cube_grid_i.getSimplicesNumber() == 6
cube_self = cube_grid_a.intersect(cube_grid_a)
ott.assert_almost_equal(cube_self.getVolume(), 1.0, 1e-12, 1e-12)
assert cube_self.getVerticesNumber() == 8
assert cube_self.getSimplicesNumber() == 6

# 4D boxes
box4_a = make_box([0.0] * 4, [1.0] * 4)
box4_b = make_box([0.5] * 4, [1.5] * 4)
box4_i = box4_a.intersect(box4_b)
ott.assert_almost_equal(box4_i.getVolume(), 1.0 / 16.0, 1e-12, 1e-12)
assert box4_i.getVerticesNumber() == 16
assert box4_i.getSimplicesNumber() == 24

# 6D boxes
box6_a = make_box([0.0] * 6, [1.0] * 6)
box6_b = make_box([0.5] * 6, [1.5] * 6)
box6_i = box6_a.intersect(box6_b)
ott.assert_almost_equal(box6_i.getVolume(), 1.0 / 64.0, 1e-12, 1e-12)
assert box6_i.getVerticesNumber() == 64
assert box6_i.getSimplicesNumber() == 720

# 4D simplex self-intersection
simplex_vertices = [[0.0] * 4]
for k in range(4):
    point = [0.0] * 4
    point[k] = 1.0
    simplex_vertices.append(point)
simplex_mesh = ot.Mesh(simplex_vertices, [[0, 1, 2, 3, 4]])
simplex_mesh.setIsConvex(True)
simplex_self = simplex_mesh.intersect(simplex_mesh)
ott.assert_almost_equal(simplex_self.getVolume(), 1.0 / 24.0, 1e-12, 1e-12)
assert simplex_self.getVerticesNumber() == 5
assert simplex_self.getSimplicesNumber() == 1

# Truncated standard simplex in 3D: the part of conv(0, e1, e2, e3) inside
# [0, 1/2]^3 is the simplex minus three 1/48 corner caps.
tetra_vertices = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
tetra = ot.Mesh(tetra_vertices, [[0, 1, 2, 3]])
tetra.setIsConvex(True)
half_cube = make_box([0.0] * 3, [0.5] * 3)
truncated = tetra.intersect(half_cube)
ott.assert_almost_equal(truncated.getVolume(), 5.0 / 48.0, 1e-12, 1e-12)
assert truncated.getVerticesNumber() == 7
ott.assert_almost_equal(
    half_cube.intersect(tetra).getVolume(), 5.0 / 48.0, 1e-12, 1e-12
)

# The same construction in 4D and 6D: subtract the d disjoint caps
# x_i > 1/2 from a standard simplex of volume 1/d!, scaling each cap by 2^-d.
for d in (4, 6):
    divided_vertices = [[0.0] * d]
    for k in range(d):
        point = [0.0] * d
        point[k] = 1.0
        divided_vertices.append(point)
    divided_simplex = ot.Mesh(divided_vertices, [list(range(d + 1))])
    divided_simplex.setIsConvex(True)
    half_box = make_box([0.0] * d, [0.5] * d)
    divided_intersection = divided_simplex.intersect(half_box)
    expected = (1.0 - d * (0.5**d)) / float(m.factorial(d))
    ott.assert_almost_equal(
        divided_intersection.getVolume(), expected, 1e-12, 1e-12
    )

# Touching and disjoint boxes: zero-volume intersection returns an empty mesh
cube_c = make_box([1.0] * 3, [2.0] * 3)
cube_touch = cube_a.intersect(cube_c)
assert cube_touch.getSimplicesNumber() == 0
assert cube_touch.getVerticesNumber() == 0
ott.assert_almost_equal(cube_touch.getVolume(), 0.0, 1e-12, 1e-12)
cube_far = make_box([3.0] * 3, [4.0] * 3)
cube_disjoint = cube_a.intersect(cube_far)
assert cube_disjoint.getSimplicesNumber() == 0
assert cube_disjoint.getVerticesNumber() == 0

# Narrow slice: the facet of the second box lies inside the double-precision
# uncertainty band of vertices of the first box, forcing the exact fallback.
slice_a = make_box([0.0] * 3, [1.0] * 3)
slice_b = make_box([1.0 - 1.0e-9, 0.0, 0.0], [2.0, 1.0, 1.0])
slice_i = slice_a.intersect(slice_b)
ott.assert_almost_equal(slice_i.getVolume(), 1.0e-9, 1e-12, 1e-12)
ott.assert_almost_equal(slice_i.getLowerBound()[0], 1.0 - 1.0e-9, 1e-12, 1e-12)
ott.assert_almost_equal(slice_i.getUpperBound()[0], 1.0, 1e-12, 1e-12)

# Non-full-dimensional convex meshes and unflagged meshes are rejected
boundary = ot.BoundaryMesher().build(cube_a)
assert boundary.isConvex()
assert boundary.getIntrinsicDimension() == 2
try:
    boundary.intersect(boundary)
    raise AssertionError("expected RuntimeError")
except RuntimeError:
    pass

flagless = ot.Mesh(cube_a.getVertices(), cube_a.getSimplices())
assert not flagless.isConvex()
try:
    flagless.intersect(cube_a)
    raise AssertionError("expected RuntimeError")
except RuntimeError:
    pass
