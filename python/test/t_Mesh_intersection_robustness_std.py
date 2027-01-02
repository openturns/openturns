"""Robustness regression tests for Mesh.intersect.

Deterministic subset of the adversarial intersection benchmark cases.  Every
case has an analytic reference volume, and the result is additionally checked
for conformality, for commutativity of the volume and, on the general
face-to-face path, for determinism with respect to the number of TBB threads.
The meshes whose convexity is guaranteed by construction are flagged convex so
that they exercise the convex kernel; the unflagged variants exercise the
general path on the same geometry.
"""
import collections
import itertools
import math

import openturns as ot

# The worst relative volume error measured on this family is 2.8e-8 (the
# 1e-9 thick slice, where the absolute error is 2.8e-19).  The tolerance keeps
# a 30x margin on that measured value.
RELATIVE_TOLERANCE = 1.0e-6
# Commutativity is exact up to the floating point summation order of the
# volume; the worst measured difference is 5.6e-16.
SWAP_TOLERANCE = 1.0e-12


def make_mesh(vertices, simplices, convex=False):
    mesh = ot.Mesh(vertices, simplices)
    if convex:
        mesh.setIsConvex(True)
    return mesh


def make_kuhn_hypercube(dimension, origin=None, scale=1.0, convex=True):
    """Unit hypercube split into d! conforming simplices."""
    if origin is None:
        origin = [0.0] * dimension
    corners = list(itertools.product([0.0, 1.0], repeat=dimension))
    index = {corner: i for i, corner in enumerate(corners)}
    vertices = [
        [origin[k] + scale * corner[k] for k in range(dimension)]
        for corner in corners
    ]
    simplices = []
    for permutation in itertools.permutations(range(dimension)):
        current = [0.0] * dimension
        simplex = [index[tuple(current)]]
        for axis in permutation:
            current[axis] += 1.0
            simplex.append(index[tuple(current)])
        simplices.append(simplex)
    return make_mesh(vertices, simplices, convex)


def make_orthoplex(dimension, scale=0.75, convex=True):
    """Cross polytope split into 2**d simplices around its centre."""
    vertices = [[0.0] * dimension]
    for axis in range(dimension):
        for sign in (-1.0, 1.0):
            vertex = [0.0] * dimension
            vertex[axis] = sign * scale
            vertices.append(vertex)
    simplices = []
    for signs in itertools.product((0, 1), repeat=dimension):
        simplex = [0]
        for axis, sign in enumerate(signs):
            simplex.append(1 + 2 * axis + sign)
        simplices.append(simplex)
    return make_mesh(vertices, simplices, convex)


def rotate_plane(vertices, angle, center):
    cosine = math.cos(angle)
    sine = math.sin(angle)
    rotated = []
    for vertex in vertices:
        point = [float(value) for value in vertex]
        x = point[0] - center[0]
        y = point[1] - center[1]
        point[0] = center[0] + cosine * x - sine * y
        point[1] = center[1] + sine * x + cosine * y
        rotated.append(point)
    return rotated


def rotated_square_overlap(angle):
    """Exact overlap area of two unit squares sharing their centre."""
    angle = abs(angle) % (math.pi / 2.0)
    tangent = math.tan(angle / 2.0)
    return 1.0 - tangent * (1.0 - tangent) / (1.0 + tangent)


def make_box(lower, upper, discretization=None):
    if discretization is None:
        discretization = [1] * len(lower)
    mesh = ot.IntervalMesher(list(discretization)).build(ot.Interval(lower, upper))
    mesh.setIsConvex(True)
    return mesh


def make_sliver_simplex(dimension, height):
    """Regular unit simplex with its last coordinate scaled by height."""
    vertices = [[0.0] * dimension]
    for k in range(dimension):
        vertex = [0.0] * dimension
        vertex[k] = 1.0 if k < dimension - 1 else height
        vertices.append(vertex)
    return make_mesh(vertices, [list(range(dimension + 1))], convex=True)


def make_regular_polygon_fan(n=32, radius=1.0, convex=True):
    vertices = [[0.0, 0.0]]
    for k in range(n):
        angle = 2.0 * math.pi * k / n
        vertices.append([radius * math.cos(angle), radius * math.sin(angle)])
    simplices = [[0, 1 + k, 1 + (k + 1) % n] for k in range(n)]
    return make_mesh(vertices, simplices, convex)


def make_regular_pyramid_star(n=16, radius=1.0, convex=True):
    """Cone over a regular n-gon base at z=1 from the apex at the origin."""
    vertices = [[0.0, 0.0, 0.0]]
    for k in range(n):
        angle = 2.0 * math.pi * k / n
        vertices.append([radius * math.cos(angle), radius * math.sin(angle), 1.0])
    simplices = []
    for j in range(1, n - 1):
        simplices.append([0, 1, 1 + j, 1 + j + 1])
    return make_mesh(vertices, simplices, convex)


def make_L_mesh(dimension):
    """Non-convex L shaped union of a 2x2(x1) grid with one quadrant removed."""
    if dimension == 2:
        grid = make_box([0.0, 0.0], [2.0, 2.0], [2, 2])
        centroid_count = 3.0
        cut = (1.0, 1.0)
    else:
        grid = make_box([0.0, 0.0, 0.0], [2.0, 1.0, 1.0], [2, 2, 1])
        centroid_count = 4.0
        cut = (1.0, 0.5)
    kept = []
    for index, simplex in enumerate(grid.getSimplices()):
        centroid = [
            sum(grid.getVertex(int(vertex))[k] for vertex in simplex) / centroid_count
            for k in range(dimension)
        ]
        if not (centroid[0] > cut[0] and centroid[1] > cut[1]):
            kept.append(index)
    result = grid.getSubMesh(kept)
    result.setIsConvex(False)
    return result


def embed(vertices, simplices, dimension):
    """Embed a lower dimensional mesh in a higher dimensional space."""
    padded = [
        [row[min(k, len(row) - 1)] for k in range(dimension + 1)]
        for row in simplices
    ]
    return ot.Mesh(ot.Sample(vertices), ot.IndicesCollection(padded))


def assert_volume(actual, expected, label):
    error = abs(actual - expected)
    if expected == 0.0:
        assert error == 0.0, f"{label}: expected an empty intersection, got {actual}"
        return
    relative = error / expected
    assert relative <= RELATIVE_TOLERANCE, (
        f"{label}: volume {actual!r} differs from the analytic {expected!r} "
        f"(relative error {relative:.3e})")


def assert_conformal(mesh, label):
    """Check vertex uniqueness, embedding and manifold facet incidence."""
    if mesh.getSimplicesNumber() == 0:
        return
    dimension = mesh.getDimension()
    vertex_count = mesh.getVerticesNumber()
    vertices = [
        tuple(float(mesh.getVertex(i)[k]) for k in range(dimension))
        for i in range(vertex_count)
    ]
    assert len(set(vertices)) == vertex_count, f"{label}: duplicated output vertex"
    intrinsic = mesh.getIntrinsicDimension()
    faces = collections.Counter()
    seen = set()
    for simplex in mesh.getSimplices():
        row = [int(vertex) for vertex in simplex]
        leading = row[:intrinsic + 1]
        assert len(set(leading)) == intrinsic + 1, f"{label}: degenerate output simplex"
        assert row[intrinsic + 1:] == [leading[-1]] * (dimension - intrinsic), (
            f"{label}: output simplex is not correctly embedded")
        key = tuple(sorted(leading))
        assert key not in seen, f"{label}: duplicated output simplex"
        seen.add(key)
        for omit in range(intrinsic + 1):
            faces[tuple(sorted(leading[:omit] + leading[omit + 1:]))] += 1
    assert all(count <= 2 for count in faces.values()), (
        f"{label}: a facet is shared by more than two output simplices")


def mesh_signature(mesh):
    vertices = [
        [float(mesh.getVertex(i)[k]) for k in range(mesh.getDimension())]
        for i in range(mesh.getVerticesNumber())
    ]
    simplices = [[int(vertex) for vertex in simplex] for simplex in mesh.getSimplices()]
    return vertices, simplices


def build_cases():
    cases = []

    def add(label, first, second, expected):
        cases.append((label, first, second, expected))

    for dimension in (2, 3, 4):
        cube = make_kuhn_hypercube(dimension)
        add(f"identical_overlap_d{dimension}", cube,
            make_kuhn_hypercube(dimension), 1.0)

        for k in range(dimension):
            shift = [0.0 if index < k else 1.0 for index in range(dimension)]
            add(f"grazing_{k}_face_d{dimension}", cube,
                make_kuhn_hypercube(dimension, origin=shift), 0.0)

        for exponent in (6, 8, 10):
            angle = 10.0 ** (-exponent)
            cube_vertices = [[float(value) for value in vertex]
                             for vertex in cube.getVertices()]
            rotated = make_mesh(rotate_plane(cube_vertices, angle, [0.5] * dimension),
                                cube.getSimplices(), convex=True)
            add(f"micro_rotation_1e-{exponent}_d{dimension}", cube, rotated,
                rotated_square_overlap(angle))

        unit_simplex = make_sliver_simplex(dimension, height=1.0)
        sliver = make_sliver_simplex(dimension, height=1.0e-10)
        add(f"needle_sliver_d{dimension}", unit_simplex, sliver,
            1.0e-10 / math.factorial(dimension))

        thin_slice = make_box([1.0 - 1.0e-9] + [0.0] * (dimension - 1),
                              [2.0] + [1.0] * (dimension - 1))
        add(f"thin_slice_d{dimension}", make_kuhn_hypercube(dimension),
            thin_slice, 1.0e-9)

        centered = make_kuhn_hypercube(dimension, origin=[-0.5] * dimension)
        radius = 0.75
        expected = (2.0 ** dimension / math.factorial(dimension)) * (
            radius ** dimension - dimension * (radius - 0.5) ** dimension)
        add(f"orthoplex_vs_cube_d{dimension}", centered,
            make_orthoplex(dimension, scale=radius), expected)

    for dimension, count in ((2, 32), (3, 16)):
        if dimension == 2:
            star = make_regular_polygon_fan(count)
            unflagged = make_regular_polygon_fan(count, convex=False)
            cutting = make_box([0.0, -2.0], [2.0, 2.0])
            expected = 0.25 * count * math.sin(2.0 * math.pi / count)
        else:
            star = make_regular_pyramid_star(count)
            unflagged = make_regular_pyramid_star(count, convex=False)
            cutting = make_box([0.0, -2.0, -1.0], [2.0, 2.0, 2.0])
            expected = count * math.sin(2.0 * math.pi / count) / 12.0
        add(f"apex_star_slice_d{dimension}", star, cutting, expected)
        add(f"apex_star_slice_unflagged_d{dimension}", unflagged, cutting, expected)

    for dimension in (2, 3):
        if dimension == 2:
            cutting = make_box([0.5, 0.5], [1.5, 1.5])
            expected = 0.75
        else:
            cutting = make_box([0.5, 0.5, 0.0], [1.5, 1.5, 1.0])
            expected = 0.25
        add(f"nonconvex_L_d{dimension}", make_L_mesh(dimension), cutting, expected)

    cube = make_box([0.0, 0.0, 0.0], [1.0, 1.0, 1.0])
    surface = embed([[0.0, 0.0, 0.5], [1.0, 0.0, 0.5],
                     [1.0, 1.0, 0.5], [0.0, 1.0, 0.5]],
                    [[0, 1, 2], [0, 2, 3]], 3)
    add("mixed_dimension_surface", cube, surface, 1.0)
    segment = embed([[-1.0, 0.5, 0.5], [2.0, 0.5, 0.5]], [[0, 1]], 3)
    add("mixed_dimension_curve", cube, segment, 1.0)

    for dimension in (8, 10):
        add(f"highdim_simplex_self_d{dimension}",
            make_sliver_simplex(dimension, height=1.0),
            make_sliver_simplex(dimension, height=1.0),
            1.0 / math.factorial(dimension))

    return cases


def intersection_or_deferred(first, second):
    """Run an exact-fallback intersection, accepting the no-Boost deferral."""
    try:
        return first.intersect(second)
    except RuntimeError as error:
        if (ot.PlatformInfo.HasFeature("boost")
                or "requires Boost.Multiprecision" not in str(error)):
            raise
        return None


def check_cases():
    for label, first, second, expected in build_cases():
        result = intersection_or_deferred(first, second)
        if result is None:
            continue
        volume = result.getVolume() if result.getSimplicesNumber() else 0.0
        assert_volume(volume, expected, label)
        assert_conformal(result, label)

        swapped = intersection_or_deferred(second, first)
        if swapped is None:
            continue
        swapped_volume = swapped.getVolume() if swapped.getSimplicesNumber() else 0.0
        assert abs(swapped_volume - volume) <= SWAP_TOLERANCE, (
            f"{label}: the volume is not commutative ({volume!r} versus "
            f"{swapped_volume!r})")


def check_convex_flag_independence():
    """Flagging a convex-by-construction mesh must not change the result."""
    cube = make_kuhn_hypercube(2)
    unflagged_cube = make_kuhn_hypercube(2, convex=False)
    rotated_vertices = rotate_plane(
        [[float(vertex[0]), float(vertex[1])] for vertex in cube.getVertices()],
        0.5, [0.5, 0.5])
    rotated_flagged = make_mesh(rotated_vertices, cube.getSimplices(), convex=True)
    rotated_unflagged = make_mesh(rotated_vertices, cube.getSimplices(), convex=False)
    expected = rotated_square_overlap(0.5)
    flagged = cube.intersect(rotated_flagged).getVolume()
    unflagged = unflagged_cube.intersect(rotated_unflagged).getVolume()
    assert_volume(flagged, expected, "convex_flag_flagged")
    assert_volume(unflagged, expected, "convex_flag_unflagged")
    assert abs(flagged - unflagged) <= SWAP_TOLERANCE, (
        "the convex flag changed the intersection volume")


def check_thread_determinism():
    """The general path must be bitwise reproducible across thread counts."""
    for dimension in (2, 3):
        if dimension == 2:
            cutting = make_box([0.5, 0.5], [1.5, 1.5])
        else:
            cutting = make_box([0.5, 0.5, 0.0], [1.5, 1.5, 1.0])
        l_mesh = make_L_mesh(dimension)
        previous_threads = ot.TBB.GetThreadsNumber()
        try:
            ot.TBB.SetThreadsNumber(1)
            serial = l_mesh.intersect(cutting)
            ot.TBB.SetThreadsNumber(4)
            parallel = l_mesh.intersect(cutting)
        finally:
            ot.TBB.SetThreadsNumber(previous_threads)
        assert mesh_signature(serial) == mesh_signature(parallel), (
            f"the d{dimension} general intersection depends on the thread count")


if __name__ == "__main__":
    check_cases()
    check_convex_flag_independence()
    check_thread_determinism()
    print("OK")
