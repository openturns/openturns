import os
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
