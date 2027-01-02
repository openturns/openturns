import math as m
import random
from fractions import Fraction
import openturns as ot
import openturns.testing as ott

has_boost = ot.PlatformInfo.HasFeature("boost")


def intersect_or_deferred(first, second):
    """Run a higher-dimensional intersection, accepting the no-Boost deferral."""
    try:
        return first.intersect(second)
    except RuntimeError as error:
        if has_boost or "requires Boost.Multiprecision" not in str(error):
            raise
        return None


def make_box(lower, upper, n=1):
    dimension = len(lower)
    return ot.IntervalMesher([n] * dimension).build(ot.Interval(lower, upper))


def make_cross_polytope(dimension, center=0.0, scale=1.0):
    vertices = [[center] * dimension]
    for k in range(dimension):
        for sign in (1.0, -1.0):
            point = [center] * dimension
            point[k] += sign * scale
            vertices.append(point)
    simplices = []
    for mask in range(1 << dimension):
        simplex = [0]
        for k in range(dimension):
            simplex.append(1 + 2 * k + (0 if (mask >> k) & 1 else 1))
        simplices.append(simplex)
    mesh = ot.Mesh(vertices, simplices)
    mesh.setIsConvex(True)
    return mesh


def transform_mesh(mesh, matrix, offset):
    dimension = mesh.getDimension()
    vertices = []
    for vertex in mesh.getVertices():
        vertices.append([
            sum(matrix[i][j] * float(vertex[j]) for j in range(dimension)) + offset[i]
            for i in range(dimension)
        ])
    simplices = [[int(index) for index in simplex] for simplex in mesh.getSimplices()]
    transformed = ot.Mesh(vertices, simplices)
    transformed.setIsConvex(True)
    return transformed


def determinant(matrix):
    size = len(matrix)
    work = [[Fraction(value) for value in row] for row in matrix]
    result = Fraction(1)
    for k in range(size):
        pivot_row = None
        for i in range(k, size):
            if work[i][k] != 0:
                pivot_row = i
                break
        if pivot_row is None:
            return Fraction(0)
        if pivot_row != k:
            work[k], work[pivot_row] = work[pivot_row], work[k]
            result = -result
        pivot = work[k][k]
        result *= pivot
        for i in range(k + 1, size):
            factor = work[i][k] / pivot
            if factor != 0:
                for j in range(k, size):
                    work[i][j] -= factor * work[k][j]
    return result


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
# 1D convex fast path: endpoints copied verbatim, vertices ordered increasingly
assert interval_i.getVertex(0)[0] == 0.5
assert interval_i.getVertex(1)[0] == 1.0
assert [[int(v) for v in simplex] for simplex in interval_i.getSimplices()] == [[0, 1]]
# Touching intervals have a zero-length intersection: empty result
interval_touch = interval_a.intersect(make_box([1.0], [2.0]))
assert interval_touch.getSimplicesNumber() == 0
# Disjoint intervals give an empty result as well
assert interval_a.intersect(make_box([1.5], [2.5])).getSimplicesNumber() == 0
# Nested intervals: the inner one is returned verbatim
interval_nested = make_box([0.0], [3.0]).intersect(make_box([1.5], [2.0]))
ott.assert_almost_equal(interval_nested.getVolume(), 0.5, 1e-12, 1e-12)
assert interval_nested.getVertex(0)[0] == 1.5
assert interval_nested.getVertex(1)[0] == 2.0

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
if has_boost:
    slice_i = slice_a.intersect(slice_b)
    ott.assert_almost_equal(slice_i.getVolume(), 1.0e-9, 1e-12, 1e-12)
    ott.assert_almost_equal(slice_i.getLowerBound()[0], 1.0 - 1.0e-9, 1e-12, 1e-12)
    ott.assert_almost_equal(slice_i.getUpperBound()[0], 1.0, 1e-12, 1e-12)
else:
    with ott.assert_raises(RuntimeError):
        slice_a.intersect(slice_b)

# Small positive slack below the rounding-noise floor: a nonzero slack must not
# be mistaken for exact incidence, so this positive-area overlap requires the
# exact fallback as well.
slack_a = make_box([0.0, 0.0], [1.0, 1.0])
slack_width = 2.0**-48
slack_b = make_box([1.0 - slack_width, 0.0], [2.0, 1.0])
if has_boost:
    slack_i = slack_a.intersect(slack_b)
    assert slack_i.isConvex()
    ott.assert_almost_equal(slack_i.getVolume(), slack_width, 1e-12, 1e-25)
    ott.assert_almost_equal(slack_i.getLowerBound()[0], 1.0 - slack_width, 1e-12, 1e-25)
    ott.assert_almost_equal(slack_i.getUpperBound()[0], 1.0, 1e-12, 1e-25)
else:
    # Without Boost the deferred intersection falls back to the legacy 2D
    # triangle overlay, whose welding tolerance absorbs this sub-ulp overlap.
    slack_i = slack_a.intersect(slack_b)
    assert slack_i.isConvex()
    assert slack_i.getSimplicesNumber() == 0
    ott.assert_almost_equal(slack_i.getVolume(), 0.0, 1e-12, 1e-12)

# 2D slack below the scalar residual filtering tolerance but above the legacy
# welding tolerance: the floating-point clipping produces a small nonzero
# residual and defers to the exact path.  Without Boost the legacy 2D overlay
# is still supported and returns a positive-area overlap.
slack2d_width = 2.0**-32
slack2d_a = make_box([0.0, 0.0], [1.0, 1.0])
slack2d_b = make_box([1.0 - slack2d_width, 0.0], [2.0, 1.0])
slack2d_i = slack2d_a.intersect(slack2d_b)
assert slack2d_i.isConvex()
assert slack2d_i.getSimplicesNumber() > 0
ott.assert_almost_equal(slack2d_i.getVolume(), slack2d_width, 1e-4, 1e-16)
ott.assert_almost_equal(
    slack2d_i.getLowerBound()[0], 1.0 - slack2d_width, 1e-4, 1e-12
)
ott.assert_almost_equal(slack2d_i.getUpperBound()[0], 1.0, 1e-4, 1e-12)

# Non-full-dimensional meshes are still rejected
boundary = ot.BoundaryMesher().build(cube_a)
assert boundary.isConvex()
assert boundary.getIntrinsicDimension() == 2
try:
    boundary.intersect(boundary)
    raise AssertionError("expected RuntimeError")
except RuntimeError:
    pass

# Unflagged full-dimensional meshes now take the conforming general path
# instead of being rejected, and the result is not flagged convex.
flagless = ot.Mesh(cube_a.getVertices(), cube_a.getSimplices())
assert not flagless.isConvex()
flagless_i = flagless.intersect(cube_a)
assert not flagless_i.isConvex()
ott.assert_almost_equal(flagless_i.getVolume(), 1.0, 1e-12, 1e-12)

# Full-dimensional 2D meshes use the dimension-agnostic kernel and flag their
# result as convex when both operands are convex, including empty results.
box2_a = make_box([0.0, 0.0], [1.0, 1.0])
box2_b = make_box([0.5, 0.0], [1.5, 1.0])
box2_i = box2_a.intersect(box2_b)
assert box2_i.isConvex()
ott.assert_almost_equal(box2_i.getVolume(), 0.5, 1e-12, 1e-12)
box2_empty = box2_a.intersect(make_box([3.0, 3.0], [4.0, 4.0]))
assert box2_empty.isConvex()
assert box2_empty.getSimplicesNumber() == 0
assert box2_empty.getVerticesNumber() == 0
box2_raw = ot.Mesh(box2_b.getVertices(), box2_b.getSimplices())
assert not box2_raw.isConvex()
box2_mixed = box2_a.intersect(box2_raw)
assert not box2_mixed.isConvex()
ott.assert_almost_equal(box2_mixed.getVolume(), 0.5, 1e-12, 1e-12)

# Empty non-2D results are flagged as convex as well and an empty convex mesh
# can be intersected again without losing its dimension.
assert cube_touch.isConvex()
assert cube_disjoint.isConvex()
cube_touch_again = cube_touch.intersect(cube_a)
assert cube_touch_again.getDimension() == 3
assert cube_touch_again.getSimplicesNumber() == 0
assert cube_touch_again.getVerticesNumber() == 0
assert cube_touch_again.isConvex()

# Cross-polytopes have non-box supporting hyperplanes and an interior input
# vertex that must vanish from the extreme-vertex output.  The clipped
# cross-polytope by [-1/2, 1/2]^d removes d disjoint caps per orthant, giving
# the exact volume 2^d / d! * (1 - d * 2^-d).
for d in (3, 4, 5, 6):
    cross = make_cross_polytope(d)
    cross_volume = 2.0**d / float(m.factorial(d))
    ott.assert_almost_equal(cross.getVolume(), cross_volume, 1e-12, 1e-12)
    cross_self = cross.intersect(cross)
    assert cross_self.isConvex()
    ott.assert_almost_equal(cross_self.getVolume(), cross_volume, 1e-12, 1e-12)
    half_box = make_box([-0.5] * d, [0.5] * d)
    clipped_expected = cross_volume * (1.0 - d * 0.5**d)
    clipped = cross.intersect(half_box)
    assert clipped.isConvex()
    ott.assert_almost_equal(clipped.getVolume(), clipped_expected, 1e-12, 1e-12)
    reverse_clipped = intersect_or_deferred(half_box, cross)
    if reverse_clipped is None:
        continue
    assert reverse_clipped.isConvex()
    ott.assert_almost_equal(
        reverse_clipped.getVolume(), clipped_expected, 1e-12, 1e-12
    )

# Random rational affine transforms of overlapping boxes: all mesh
# coordinates stay exact dyadic rationals while the facet normals become
# general oblique directions.  The volume scales by |det(matrix)|.  Oblique
# facets defer to the exact rational fallback, unavailable without Boost.
rng = random.Random(20261220)
entries = [0.0, 0.5, -0.5, 1.0, -1.0, 2.0]
offsets = [-0.25, 0.0, 0.5]
for d in ((3, 4) if has_boost else ()):
    base_a = make_box([0.0] * d, [1.0] * d)
    base_b = make_box([0.5] * d, [1.5] * d)
    for _ in range(6):
        while True:
            matrix = [[rng.choice(entries) for _ in range(d)] for _ in range(d)]
            det = determinant(matrix)
            if det != 0:
                break
        offset = [rng.choice(offsets) for _ in range(d)]
        transformed_a = transform_mesh(base_a, matrix, offset)
        transformed_b = transform_mesh(base_b, matrix, offset)
        transformed_i = transformed_a.intersect(transformed_b)
        assert transformed_i.isConvex()
        expected_volume = abs(float(det)) * (0.5**d)
        ott.assert_almost_equal(
            transformed_i.getVolume(), expected_volume, 1e-10, 1e-12
        )

# Strongly anisotropic scales and an oblique narrow band: the exact fallback
# is exercised on non-axis-aligned constraints and ill-conditioned input.
scales = [2.0**10, 2.0**-10, 2.0**5, 2.0**-5]
scale_matrix = [[scales[i] if i == j else 0.0 for j in range(4)] for i in range(4)]
scaled_a = transform_mesh(make_box([0.0] * 4, [1.0] * 4), scale_matrix, [0.0] * 4)
scaled_b = transform_mesh(make_box([0.5] * 4, [1.5] * 4), scale_matrix, [0.0] * 4)

shear = [
    [1.0, 2.0, 0.0, 0.0],
    [0.0, 1.0, 3.0, 0.0],
    [0.0, 0.0, 1.0, 2.0],
    [0.0, 0.0, 0.0, 1.0],
]
shift = 1.0e-10
oblique_a = transform_mesh(make_box([0.0] * 4, [1.0] * 4), shear, [0.0] * 4)
oblique_b = transform_mesh(
    make_box([shift] * 4, [1.0 + shift] * 4), shear, [0.0] * 4
)

if has_boost:
    scaled_i = scaled_a.intersect(scaled_b)
    assert scaled_i.isConvex()
    ott.assert_almost_equal(scaled_i.getVolume(), 0.5**4, 1e-12, 1e-12)
    oblique_i = oblique_a.intersect(oblique_b)
    assert oblique_i.isConvex()
    ott.assert_almost_equal(oblique_i.getVolume(), (1.0 - shift) ** 4, 1e-10, 1e-12)
else:
    scaled_i = intersect_or_deferred(scaled_a, scaled_b)
    if scaled_i is not None:
        assert scaled_i.isConvex()
        ott.assert_almost_equal(scaled_i.getVolume(), 0.5**4, 1e-12, 1e-12)
    oblique_i = intersect_or_deferred(oblique_a, oblique_b)
    if oblique_i is not None:
        assert oblique_i.isConvex()
        ott.assert_almost_equal(oblique_i.getVolume(), (1.0 - shift) ** 4, 1e-10, 1e-12)

# High-dimensional narrow slices trigger the exact rational fallback.
for d in (3, 4, 5):
    epsilon = 1.0e-10
    slab_a = make_box([0.0] * d, [1.0] * d)
    slab_b = make_box([1.0 - epsilon] + [0.0] * (d - 1), [2.0] + [1.0] * (d - 1))
    if has_boost:
        slab_i = slab_a.intersect(slab_b)
        assert slab_i.isConvex()
        assert slab_i.getVerticesNumber() == 2**d
        expected_width = 1.0 - (1.0 - epsilon)
        ott.assert_almost_equal(
            slab_i.getVolume(), expected_width, 1e-12, 1e-25
        )
    else:
        slab_i = intersect_or_deferred(slab_a, slab_b)
        if slab_i is not None:
            assert slab_i.isConvex()
            ott.assert_almost_equal(slab_i.getVolume(), epsilon, 1e-12, 1e-25)

# A higher-dimensional intersection that is only a lower-dimensional face is
# zero-volume and returns an empty convex mesh.
face4_a = make_box([0.0] * 4, [1.0] * 4)
face4_b = make_box([1.0, 1.0, 0.0, 0.0], [2.0, 2.0, 1.0, 1.0])
face4_i = face4_a.intersect(face4_b)
assert face4_i.isConvex()
assert face4_i.getVerticesNumber() == 0
assert face4_i.getSimplicesNumber() == 0
ott.assert_almost_equal(face4_i.getVolume(), 0.0, 1e-12, 1e-12)

# Disjoint convex operands with overlapping bounding boxes: the separating
# axis lies on a rotated facet, not on a coordinate axis.  The convex kernel
# tests the facet half-spaces before clipping in every dimension.
angle = 0.25 * m.pi
rotation2 = [[m.cos(angle), -m.sin(angle)], [m.sin(angle), m.cos(angle)]]
for d in (2, 3, 4):
    rotation = [[1.0 if i == j else 0.0 for j in range(d)] for i in range(d)]
    rotation[0][0] = rotation2[0][0]
    rotation[0][1] = rotation2[0][1]
    rotation[1][0] = rotation2[1][0]
    rotation[1][1] = rotation2[1][1]
    # Rotating [0,1]^2 about the origin maps its center to (0, 1/sqrt(2)).
    offset = [1.5, 1.5 - m.sqrt(0.5)] + [0.0] * (d - 2)
    square_a = make_box([0.0] * d, [1.0] * d)
    square_b = transform_mesh(make_box([0.0] * d, [1.0] * d), rotation, offset)
    assert square_a.isConvex()
    assert square_b.isConvex()
    assert square_a.getLowerBound()[0] < square_b.getUpperBound()[0]
    assert square_b.getLowerBound()[0] < square_a.getUpperBound()[0]
    assert square_a.getLowerBound()[1] < square_b.getUpperBound()[1]
    assert square_b.getLowerBound()[1] < square_a.getUpperBound()[1]
    disjoint = square_a.intersect(square_b)
    assert disjoint.isConvex()
    assert disjoint.getSimplicesNumber() == 0
    assert disjoint.getVerticesNumber() == 0
    ott.assert_almost_equal(disjoint.getVolume(), 0.0, 1e-12, 1e-12)

# Overlapping rotated square: the separating-axis pre-test must not prune
# intersecting triangle pairs.  The intersection of [0,1]^2 with the 45-degree
# diamond centered at (0.5, 0.5) has area 2*sqrt(2) - 2.
offset_overlap = [0.5, 0.5 - m.sqrt(0.5)]
diamond = transform_mesh(
    make_box([0.0, 0.0], [1.0, 1.0], 2), rotation2, offset_overlap
)
square2 = make_box([0.0, 0.0], [1.0, 1.0], 2)
diamond_intersection = square2.intersect(diamond)
ott.assert_almost_equal(
    diamond_intersection.getVolume(), 2.0 * m.sqrt(2.0) - 2.0, 1e-12, 1e-12
)
