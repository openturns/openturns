import itertools
import math
import math as m
import openturns as ot
import openturns.testing as ott


def make_box(lower, upper, subdivisions=1):
    dimension = len(lower)
    return ot.IntervalMesher([subdivisions] * dimension).build(
        ot.Interval(lower, upper)
    )


def make_unflagged(mesh):
    unflagged = ot.Mesh(mesh.getVertices(), mesh.getSimplices())
    assert not unflagged.isConvex()
    return unflagged


def intersect_or_deferred(first, second):
    """Run an exact-fallback intersection, accepting the no-Boost deferral."""
    try:
        return first.intersect(second)
    except RuntimeError as error:
        if (ot.PlatformInfo.HasFeature("boost")
                or "requires Boost.Multiprecision" not in str(error)):
            raise
        return None


def make_L_2d():
    grid = ot.IntervalMesher([2, 2]).build(ot.Interval([0, 0], [2, 2]))
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / 3.0
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / 3.0
        if not (centre_x > 1.0 and centre_y > 1.0):
            kept.append(index)
    mesh = grid.getSubMesh(kept)
    assert not mesh.isConvex()
    return mesh


def make_L():
    grid = ot.IntervalMesher([2, 2, 1]).build(ot.Interval([0, 0, 0], [2, 1, 1]))
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / 4.0
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / 4.0
        if not (centre_x > 1.0 and centre_y > 0.5):
            kept.append(index)
    mesh = grid.getSubMesh(kept)
    assert not mesh.isConvex()
    return mesh


def make_L_four():
    grid = ot.IntervalMesher([2, 2, 1, 1]).build(
        ot.Interval([0, 0, 0, 0], [2, 2, 1, 1])
    )
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / 5.0
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / 5.0
        if not (centre_x > 1.0 and centre_y > 1.0):
            kept.append(index)
    return grid.getSubMesh(kept)


def shear_and_translate(mesh, matrix, offset):
    dimension = mesh.getDimension()
    vertices = []
    for vertex in mesh.getVertices():
        vertices.append([
            sum(matrix[i][j] * float(vertex[j]) for j in range(dimension))
            + offset[i]
            for i in range(dimension)
        ])
    simplices = [[int(index) for index in simplex] for simplex in mesh.getSimplices()]
    sheared = ot.Mesh(vertices, simplices)
    sheared.setIsConvex(mesh.isConvex())
    return sheared


def simplex_halfspaces(vertices):
    dimension = len(vertices[0])
    count = dimension + 1
    matrix = [
        [float(vertices[column][row]) for column in range(count)]
        for row in range(dimension)
    ]
    matrix.append([1.0] * count)
    augmented = [
        matrix[row] + [1.0 if row == column else 0.0 for column in range(count)]
        for row in range(count)
    ]
    for column in range(count):
        pivot = max(range(column, count), key=lambda row: abs(augmented[row][column]))
        if abs(augmented[pivot][column]) < 1.0e-12:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        inverse_pivot = 1.0 / augmented[column][column]
        augmented[column] = [value * inverse_pivot for value in augmented[column]]
        for row in range(count):
            if row != column and augmented[row][column] != 0.0:
                factor = augmented[row][column]
                augmented[row] = [
                    augmented[row][j] - factor * augmented[column][j]
                    for j in range(2 * count)
                ]
    inverse = [row[count:] for row in augmented]
    return [inverse[i][:dimension] + [inverse[i][dimension]] for i in range(count)]


def solve_dimension_two(matrix_rows, rhs):
    a00, a01 = matrix_rows[0]
    a10, a11 = matrix_rows[1]
    determinant = a00 * a11 - a01 * a10
    if abs(determinant) < 1.0e-12:
        return None
    return [
        (rhs[0] * a11 - a01 * rhs[1]) / determinant,
        (a00 * rhs[1] - rhs[0] * a10) / determinant,
    ]


def assert_conformal_two_dimensional(mesh):
    assert mesh.getDimension() == 2
    vertex_count = mesh.getVerticesNumber()
    vertices = [
        tuple(float(mesh.getVertex(i)[k]) for k in range(2))
        for i in range(vertex_count)
    ]
    simplices = [tuple(int(v) for v in simplex) for simplex in mesh.getSimplices()]
    seen_simplices = set()
    constraints = []
    boxes = []
    for simplex in simplices:
        assert len(simplex) == 3
        assert len(set(simplex)) == 3
        assert all(0 <= index < vertex_count for index in simplex)
        assert tuple(sorted(simplex)) not in seen_simplices
        seen_simplices.add(tuple(sorted(simplex)))
        points = [vertices[index] for index in simplex]
        halfspaces = simplex_halfspaces(points)
        assert halfspaces is not None
        constraints.append(halfspaces)
        boxes.append(
            (
                [min(point[k] for point in points) for k in range(2)],
                [max(point[k] for point in points) for k in range(2)],
            )
        )
    tolerance = 1.0e-7
    for first in range(len(simplices)):
        first_simplex = simplices[first]
        first_lower, first_upper = boxes[first]
        shared_first = set(first_simplex)
        for second in range(first + 1, len(simplices)):
            second_lower, second_upper = boxes[second]
            if any(
                first_upper[k] < second_lower[k] - 1.0e-9
                or second_upper[k] < first_lower[k] - 1.0e-9
                for k in range(2)
            ):
                continue
            shared = shared_first & set(simplices[second])
            rows = constraints[first] + constraints[second]
            intersection_points = []
            for plane_indices in itertools.combinations(range(len(rows)), 2):
                matrix_rows = [rows[plane][:2] for plane in plane_indices]
                rhs = [-rows[plane][2] for plane in plane_indices]
                point = solve_dimension_two(matrix_rows, rhs)
                if point is None:
                    continue
                feasible = True
                for row in rows:
                    value = sum(row[k] * point[k] for k in range(2)) + row[2]
                    scale = 1.0 + sum(abs(row[k]) * abs(point[k]) for k in range(2)) + abs(row[2])
                    if value < -tolerance * scale:
                        feasible = False
                        break
                if not feasible:
                    continue
                norm = math.sqrt(sum(value * value for value in point))
                if not any(
                    math.dist(point, previous) <= tolerance * (1.0 + norm)
                    for previous in intersection_points
                ):
                    intersection_points.append(point)
            expected = [vertices[index] for index in shared]
            for point in intersection_points:
                norm = math.sqrt(sum(value * value for value in point))
                assert any(
                    math.dist(point, vertex) <= tolerance * (1.0 + norm)
                    for vertex in expected
                ), (first, second, point, sorted(shared))
            for vertex in expected:
                norm = math.sqrt(sum(value * value for value in vertex))
                assert any(
                    math.dist(point, vertex) <= tolerance * (1.0 + norm)
                    for point in intersection_points
                ), (first, second, vertex, sorted(shared))


def solve_dimension_three(matrix_rows, rhs):
    augmented = [
        list(matrix_rows[row]) + [rhs[row]] for row in range(3)
    ]
    for column in range(3):
        pivot = max(range(column, 3), key=lambda row: abs(augmented[row][column]))
        if abs(augmented[pivot][column]) < 1.0e-11:
            return None
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        pivot_value = augmented[column][column]
        for row in range(column + 1, 3):
            factor = augmented[row][column] / pivot_value
            if factor != 0.0:
                for j in range(column, 4):
                    augmented[row][j] -= factor * augmented[column][j]
    solution = [0.0, 0.0, 0.0]
    for row in range(2, -1, -1):
        total = augmented[row][3] - sum(
            augmented[row][j] * solution[j] for j in range(row + 1, 3)
        )
        solution[row] = total / augmented[row][row]
    return solution


def assert_conformal_three_dimensional(mesh):
    assert mesh.getDimension() == 3
    vertex_count = mesh.getVerticesNumber()
    vertices = [
        tuple(float(mesh.getVertex(i)[k]) for k in range(3))
        for i in range(vertex_count)
    ]
    simplices = [tuple(int(v) for v in simplex) for simplex in mesh.getSimplices()]
    seen_simplices = set()
    constraints = []
    boxes = []
    for simplex in simplices:
        assert len(simplex) == 4
        assert len(set(simplex)) == 4
        assert all(0 <= index < vertex_count for index in simplex)
        assert tuple(sorted(simplex)) not in seen_simplices
        seen_simplices.add(tuple(sorted(simplex)))
        points = [vertices[index] for index in simplex]
        halfspaces = simplex_halfspaces(points)
        assert halfspaces is not None
        constraints.append(halfspaces)
        boxes.append(
            (
                [min(point[k] for point in points) for k in range(3)],
                [max(point[k] for point in points) for k in range(3)],
            )
        )
    tolerance = 1.0e-7
    for first in range(len(simplices)):
        first_simplex = simplices[first]
        first_lower, first_upper = boxes[first]
        shared_first = set(first_simplex)
        for second in range(first + 1, len(simplices)):
            second_lower, second_upper = boxes[second]
            if any(
                first_upper[k] < second_lower[k] - 1.0e-9
                or second_upper[k] < first_lower[k] - 1.0e-9
                for k in range(3)
            ):
                continue
            shared = shared_first & set(simplices[second])
            rows = constraints[first] + constraints[second]
            intersection_points = []
            for plane_indices in itertools.combinations(range(len(rows)), 3):
                matrix_rows = [rows[plane][:3] for plane in plane_indices]
                rhs = [-rows[plane][3] for plane in plane_indices]
                point = solve_dimension_three(matrix_rows, rhs)
                if point is None:
                    continue
                feasible = True
                for row in rows:
                    value = sum(row[k] * point[k] for k in range(3)) + row[3]
                    scale = 1.0 + sum(abs(row[k]) * abs(point[k]) for k in range(3)) + abs(row[3])
                    if value < -tolerance * scale:
                        feasible = False
                        break
                if not feasible:
                    continue
                norm = math.sqrt(sum(value * value for value in point))
                if not any(
                    math.dist(point, previous) <= tolerance * (1.0 + norm)
                    for previous in intersection_points
                ):
                    intersection_points.append(point)
            expected = [vertices[index] for index in shared]
            for point in intersection_points:
                norm = math.sqrt(sum(value * value for value in point))
                assert any(
                    math.dist(point, vertex) <= tolerance * (1.0 + norm)
                    for vertex in expected
                ), (first, second, point, sorted(shared))
            for vertex in expected:
                norm = math.sqrt(sum(value * value for value in vertex))
                assert any(
                    math.dist(point, vertex) <= tolerance * (1.0 + norm)
                    for point in intersection_points
                ), (first, second, vertex, sorted(shared))


# 1D disconnected non-convex union: two separate intersected pieces are
# preserved and the result is not flagged convex.
disconnected = ot.Mesh([[0.0], [1.0], [3.0], [4.0]], [[0, 1], [2, 3]])
segment = make_unflagged(ot.Mesh([[0.5], [3.5]], [[0, 1]]))
disconnected_intersection = disconnected.intersect(segment)
assert not disconnected_intersection.isConvex()
assert disconnected_intersection.getSimplicesNumber() == 2
assert disconnected_intersection.getVerticesNumber() == 4
ott.assert_almost_equal(
    disconnected_intersection.getVolume(), 1.0, 1e-12, 1e-12
)
disconnected_self = disconnected.intersect(disconnected)
assert not disconnected_self.isConvex()
ott.assert_almost_equal(disconnected_self.getVolume(), 2.0, 1e-12, 1e-12)

# 2D L-shaped non-convex mesh: the dimension-agnostic general path assembles
# a conforming triangulation, preserves the area, and handles self, reversed,
# empty and narrow-slice intersections.
L2_mesh = make_L_2d()
L2_self = L2_mesh.intersect(L2_mesh)
assert not L2_self.isConvex()
ott.assert_almost_equal(L2_self.getVolume(), 3.0, 1e-12, 1e-12)
assert_conformal_two_dimensional(L2_self)
box2 = make_box([0.5, 0.5], [1.5, 1.5])
L2_intersection = L2_mesh.intersect(box2)
assert not L2_intersection.isConvex()
ott.assert_almost_equal(L2_intersection.getVolume(), 0.75, 1e-12, 1e-12)
assert L2_intersection.getVerticesNumber() > 0
assert_conformal_two_dimensional(L2_intersection)
L2_reversed = box2.intersect(L2_mesh)
assert not L2_reversed.isConvex()
ott.assert_almost_equal(L2_reversed.getVolume(), 0.75, 1e-12, 1e-12)
assert_conformal_two_dimensional(L2_reversed)
far_box2 = make_box([3.0, 3.0], [4.0, 4.0])
L2_empty = L2_mesh.intersect(far_box2)
assert not L2_empty.isConvex()
assert L2_empty.getDimension() == 2
assert L2_empty.getSimplicesNumber() == 0
assert L2_empty.getVerticesNumber() == 0
ott.assert_almost_equal(L2_empty.getVolume(), 0.0, 1e-12, 1e-12)
epsilon = 1.0e-9
narrow_box2 = make_box([1.0 - epsilon, 0.0], [2.0, 2.0])
L2_narrow = L2_mesh.intersect(narrow_box2)
assert not L2_narrow.isConvex()
ott.assert_almost_equal(L2_narrow.getVolume(), 1.0 + 2.0 * epsilon, 1e-12, 1e-12)
# The narrow strip contains vertices separated by less than the floating-point
# conformity oracle tolerance; check well-formed indices and distinct vertices.
L2_narrow_vertex_count = L2_narrow.getVerticesNumber()
for simplex in L2_narrow.getSimplices():
    indices = [int(v) for v in simplex]
    assert len(set(indices)) == 3
    assert all(0 <= index < L2_narrow_vertex_count for index in indices)
shear_matrix2 = [[1.0, 1.0], [0.0, 1.0]]
offset2 = [0.25, -0.5]
sheared_L2 = shear_and_translate(L2_mesh, shear_matrix2, offset2)
sheared_box2 = shear_and_translate(box2, shear_matrix2, offset2)
sheared_L2_intersection = sheared_L2.intersect(sheared_box2)
assert not sheared_L2_intersection.isConvex()
ott.assert_almost_equal(
    sheared_L2_intersection.getVolume(), 0.75, 1e-12, 1e-12
)
assert_conformal_two_dimensional(sheared_L2_intersection)

# 3D L-shaped non-convex mesh: intersection with a box, self-intersection,
# conformality of the assembled triangulation, and empty disjoint result.
L_mesh = make_L()
L_self = L_mesh.intersect(L_mesh)
assert not L_self.isConvex()
ott.assert_almost_equal(L_self.getVolume(), 1.5, 1e-12, 1e-12)
assert_conformal_three_dimensional(L_self)
box = make_box([0.5, 0.0, 0.0], [1.5, 1.0, 1.0])
L_intersection = L_mesh.intersect(box)
assert not L_intersection.isConvex()
ott.assert_almost_equal(L_intersection.getVolume(), 0.75, 1e-12, 1e-12)
assert L_intersection.getVerticesNumber() > 0
assert_conformal_three_dimensional(L_intersection)
L_reversed = box.intersect(L_mesh)
assert not L_reversed.isConvex()
ott.assert_almost_equal(L_reversed.getVolume(), 0.75, 1e-12, 1e-12)
assert_conformal_three_dimensional(L_reversed)
far_box = make_box([3.0, 0.0, 0.0], [4.0, 1.0, 1.0])
L_empty = L_mesh.intersect(far_box)
assert not L_empty.isConvex()
assert L_empty.getDimension() == 3
assert L_empty.getSimplicesNumber() == 0
assert L_empty.getVerticesNumber() == 0
ott.assert_almost_equal(L_empty.getVolume(), 0.0, 1e-12, 1e-12)

# Lower-dimensional touching intersections (coplanar area, edge and point)
# are discarded before canonical-key assembly, including partially
# overlapping coplanar faces with different diagonals.
cube_first = make_unflagged(make_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0]))
touch_face = make_unflagged(
    make_box([0.25, 0.2, 1.0], [1.25, 1.2, 2.0])
)
face_touch = intersect_or_deferred(cube_first, touch_face)
if face_touch is not None:
    assert face_touch.getSimplicesNumber() == 0
    assert face_touch.getVerticesNumber() == 0
touch_edge = make_unflagged(
    make_box([1.0, 0.25, 1.0], [2.0, 1.25, 2.0])
)
edge_touch = intersect_or_deferred(cube_first, touch_edge)
if edge_touch is not None:
    assert edge_touch.getSimplicesNumber() == 0
    assert edge_touch.getVerticesNumber() == 0
touch_vertex = make_unflagged(
    make_box([1.0, 1.0, 1.25], [2.0, 2.0, 2.25])
)
vertex_touch = intersect_or_deferred(cube_first, touch_vertex)
if vertex_touch is not None:
    assert vertex_touch.getSimplicesNumber() == 0
    assert vertex_touch.getVerticesNumber() == 0

# Narrow slice on a non-convex mesh forces the exact fallback on an oblique
# and near-degenerate configuration.
epsilon = 1.0e-9
narrow_box = make_box([1.0 - epsilon, 0.0, 0.0], [2.0, 1.0, 1.0])
narrow_intersection = intersect_or_deferred(L_mesh, narrow_box)
if narrow_intersection is not None:
    assert not narrow_intersection.isConvex()
    ott.assert_almost_equal(
        narrow_intersection.getVolume(), 0.5 + epsilon, 1e-12, 1e-12
    )
    # The narrow layer legitimately contains very thin corner simplices; check
    # well-formed indices and positive distinct vertices rather than running the
    # floating-point conformity oracle at a scale below its conditioning.
    narrow_vertex_count = narrow_intersection.getVerticesNumber()
    narrow_simplices = narrow_intersection.getSimplices()
    for simplex in narrow_simplices:
        indices = [int(v) for v in simplex]
        assert len(set(indices)) == 4
        assert all(0 <= index < narrow_vertex_count for index in indices)

# An oblique rational shear exercises non-axis-aligned facets and shared
# quad facets whose pulling triangulation must agree across pieces.
shear_matrix = [[1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
offset = [0.25, -0.5, 0.125]
sheared_L = shear_and_translate(L_mesh, shear_matrix, offset)
sheared_box = shear_and_translate(box, shear_matrix, offset)
sheared_intersection = intersect_or_deferred(sheared_L, sheared_box)
if sheared_intersection is not None:
    assert not sheared_intersection.isConvex()
    ott.assert_almost_equal(
        sheared_intersection.getVolume(), 0.75, 1e-12, 1e-12
    )
    assert_conformal_three_dimensional(sheared_intersection)

# 4D non-convex L prism: arbitrary-dimension assembly and volume.
L_four = make_L_four()
box_four = make_box([0.5, 0.5, 0.2, 0.2], [1.5, 1.5, 0.8, 0.8])
intersection_four = intersect_or_deferred(L_four, box_four)
if intersection_four is not None:
    assert not intersection_four.isConvex()
    assert intersection_four.getDimension() == 4
    ott.assert_almost_equal(intersection_four.getVolume(), 0.27, 1e-12, 1e-12)

# ResourceMap controls: forcing the bounding-box-tree candidate path leaves
# the general intersection unchanged, since identity is exact canonical
# provenance.
grid_threshold = ot.ResourceMap.GetAsUnsignedInteger("Mesh-GridThreshold")
try:
    ot.ResourceMap.SetAsUnsignedInteger("Mesh-GridThreshold", 1000000)
    exhaustive_result = L_mesh.intersect(box)
    ot.ResourceMap.SetAsUnsignedInteger("Mesh-GridThreshold", 1)
    tree_result = L_mesh.intersect(box)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Mesh-GridThreshold", grid_threshold)
for result in (exhaustive_result, tree_result):
    assert not result.isConvex()
    ott.assert_almost_equal(result.getVolume(), 0.75, 1e-12, 1e-12)
    assert result.getVerticesNumber() == exhaustive_result.getVerticesNumber()
    assert result.getSimplicesNumber() == exhaustive_result.getSimplicesNumber()
assert_conformal_three_dimensional(tree_result)

# TBB parallel pair evaluation must produce the same deterministic conforming
# mesh as the sequential run, including vertex order and simplex order.


def mesh_signature(mesh):
    vertices = tuple(
        tuple(float(mesh.getVertex(i)[k]) for k in range(mesh.getDimension()))
        for i in range(mesh.getVerticesNumber())
    )
    simplices = tuple(
        tuple(int(index) for index in simplex) for simplex in mesh.getSimplices()
    )
    return vertices, simplices


previous_threads = ot.TBB.GetThreadsNumber()
try:
    ot.TBB.SetThreadsNumber(1)
    sequential_two = L2_mesh.intersect(box2)
    sequential_three = L_mesh.intersect(box)
    sequential_four = intersect_or_deferred(L_four, box_four)
    ot.TBB.SetThreadsNumber(4)
    parallel_two = L2_mesh.intersect(box2)
    parallel_three = L_mesh.intersect(box)
    parallel_four = intersect_or_deferred(L_four, box_four)
    assert ot.TBB.GetThreadsNumber() == 4
finally:
    ot.TBB.SetThreadsNumber(previous_threads)
assert mesh_signature(parallel_two) == mesh_signature(sequential_two)
assert mesh_signature(parallel_three) == mesh_signature(sequential_three)
if (sequential_four is not None) and (parallel_four is not None):
    assert mesh_signature(parallel_four) == mesh_signature(sequential_four)
assert_conformal_two_dimensional(parallel_two)
ott.assert_almost_equal(parallel_two.getVolume(), 0.75, 1e-12, 1e-12)
assert_conformal_three_dimensional(parallel_three)
ott.assert_almost_equal(parallel_three.getVolume(), 0.75, 1e-12, 1e-12)
if parallel_four is not None:
    ott.assert_almost_equal(parallel_four.getVolume(), 0.27, 1e-12, 1e-12)

# Two unflagged tetrahedra with overlapping bounding boxes whose facet normals
# do not separate them: the separating-axis pre-test must still detect the
# edge-edge axis and the intersection is empty.
tetrahedron_a = make_unflagged(
    ot.Mesh(
        ot.Sample([[-1.0, 0.0, -2.0], [0.0, -3.0, 2.0], [2.0, -1.0, 1.0], [3.0, -2.0, 1.0]]),
        [[0, 1, 2, 3]],
    )
)
tetrahedron_b = make_unflagged(
    ot.Mesh(
        ot.Sample([[-3.0, 3.0, 2.0], [-1.0, 3.0, 2.0], [1.0, 1.0, -2.0], [-2.0, -1.0, 3.0]]),
        [[0, 1, 2, 3]],
    )
)
for k in range(3):
    assert tetrahedron_a.getLowerBound()[k] <= tetrahedron_b.getUpperBound()[k]
    assert tetrahedron_b.getLowerBound()[k] <= tetrahedron_a.getUpperBound()[k]
edge_separated = tetrahedron_a.intersect(tetrahedron_b)
assert edge_separated.getSimplicesNumber() == 0
assert edge_separated.getVerticesNumber() == 0

# Two-dimensional triangle pairs through the dimension-agnostic kernel:
# rotated meshes exercise the separating-axis pre-test without changing the
# area.
rotation = [[m.cos(0.25 * m.pi), -m.sin(0.25 * m.pi)],
            [m.sin(0.25 * m.pi), m.cos(0.25 * m.pi)]]
rotated_square = shear_and_translate(
    make_box([0.0, 0.0], [1.0, 1.0], 2),
    rotation,
    [0.5, 0.5 - m.sqrt(0.5)],
)
square = make_box([0.0, 0.0], [1.0, 1.0], 2)
rotated_intersection = square.intersect(rotated_square)
ott.assert_almost_equal(
    rotated_intersection.getVolume(), 2.0 * m.sqrt(2.0) - 2.0, 1e-12, 1e-12
)
