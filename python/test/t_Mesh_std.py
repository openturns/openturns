#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott
import math as m
import os


ot.PlatformInfo.SetNumericalPrecision(6)
# 1D example
mesh1D = ot.Mesh()
print("Default 1D mesh=", mesh1D)
vertices = ot.Sample(0, 1)
vertices.add([0.5])
vertices.add([1.5])
vertices.add([2.1])
vertices.add([2.7])
simplicies = [[]] * 3
simplicies[0] = [0, 1]
simplicies[1] = [1, 2]
simplicies[2] = [2, 3]
mesh1D = ot.Mesh(vertices, simplicies)
mesh1Ddomain = ot.MeshDomain(mesh1D)
tree = ot.KDTree(vertices)
enclosingSimplex = ot.EnclosingSimplexAlgorithm(vertices, simplicies)
print("1D mesh=", mesh1D)
print("Is empty? ", mesh1D.isEmpty())
print("vertices=", mesh1D.getVertices())
print("simplices=", mesh1D.getSimplices())
print("volume=", "%.3f" % mesh1D.getVolume())
print("simplices volume=", mesh1D.computeSimplicesVolume())
p = [1.3]
print("is p=", p, " in mesh? ", p in mesh1Ddomain)
point = [1.8]
print("Nearest index(", point, ")=", tree.query(point))
simplex = enclosingSimplex.query(point)
found, coordinates = mesh1D.checkPointInSimplexWithCoordinates(point, simplex)
print(
    "Nearest index(",
    point,
    "), found=",
    found,
    "simplex=",
    int(simplex),
    "coordinates=",
    coordinates,
)
point = [-1.8]
simplex = enclosingSimplex.query(point)
found, coordinates = mesh1D.checkPointInSimplexWithCoordinates(point, simplex)
print(
    "Nearest index(",
    point,
    "), found=",
    found,
    "simplex=",
    int(simplex),
    "coordinates=",
    coordinates,
)
points = [[-0.25], [2.25]]
print("Nearest index(", points, ")=", tree.query(points))
print("P1 gram=\n", mesh1D.computeP1Gram())
# 2D case
vertices = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [1.5, 1.0], [2.0, 1.5], [0.5, 1.5]]
simplicies = [[0, 1, 2], [1, 2, 3], [2, 3, 4], [2, 4, 5], [0, 2, 5]]

mesh2D = ot.Mesh(vertices, simplicies)
tree = ot.KDTree(vertices)
print("2D mesh=", mesh2D)
print("volume=", "%.3f" % mesh2D.getVolume())
print("simplices volume=", mesh2D.computeSimplicesVolume())
point = [1.8] * 2
print("Nearest index(", point, ")=", tree.query(point))
points = [[-0.25] * 2, [2.25] * 2]
print("Nearest index(", points, ")=", tree.query(points))
print("P1 gram=\n", mesh2D.computeP1Gram())
# 3D case

vertices = ot.Sample(0, 3)

vertices.add([0.0, 0.0, 0.0])
vertices.add([0.0, 0.0, 1.0])
vertices.add([0.0, 1.0, 0.0])
vertices.add([0.0, 1.0, 1.0])
vertices.add([1.0, 0.0, 0.0])
vertices.add([1.0, 0.0, 1.0])
vertices.add([1.0, 1.0, 0.0])
vertices.add([1.0, 1.0, 1.0])

simplicies = [[]] * 6
simplicies[0] = [0, 1, 2, 4]
simplicies[1] = [3, 5, 6, 7]
simplicies[2] = [1, 2, 3, 6]
simplicies[3] = [1, 2, 4, 6]
simplicies[4] = [1, 3, 5, 6]
simplicies[5] = [1, 4, 5, 6]

mesh3D = ot.Mesh(vertices, simplicies)
tree = ot.KDTree(vertices)
print("3D mesh=", mesh3D)
print("volume=", "%.3f" % mesh3D.getVolume())
print("simplices volume=", mesh3D.computeSimplicesVolume())
point = [1.8] * 3
print("Nearest index(", point, ")=", tree.query(point))
points = [[-0.25] * 3, [2.25] * 3]
print("Nearest index(", points, ")=", tree.query(points))
print("P1 gram=\n", mesh3D.computeP1Gram())
rotation = ot.SquareMatrix(3)
rotation[0, 0] = m.cos(m.pi / 3.0)
rotation[0, 1] = m.sin(m.pi / 3.0)
rotation[1, 0] = -m.sin(m.pi / 3.0)
rotation[1, 1] = m.cos(m.pi / 3.0)
rotation[2, 2] = 1.0

# isregular bug
time_grid = ot.RegularGrid(0.0, 0.2, 40963)
mesh = ot.Mesh(time_grid)
print(mesh.isRegular())

# numerical limit testcase
m1 = ot.IntervalMesher([1] * 2).build(ot.Interval([0.0] * 2, [1.0] * 2))
simplex = 0
point = [0.8, 0.2]
found, coordinates = m1.checkPointInSimplexWithCoordinates(point, simplex)
assert found, "not inside"

# Fix https://github.com/openturns/openturns/issues/1547
# We force the checking
try:
    vertices = [[2.1], [2.8], [3.5], [4.2], [4.9], [5.6], [6.3], [7.0]]
    simplices = [[3, 4], [4, 5], [5, 6], [6, 7], [7, 8], [8, 9], [9, 10]]
    mesh = ot.Mesh(vertices, simplices, True)
    weights = mesh.computeWeights()
except Exception:
    print("ok")

# sub-mesh
n = 4
m2 = ot.IntervalMesher([n] * 2).build(ot.Interval([0.0] * 2, [1.0] * 2))
submesh = m2.getSubMesh([0, 2])
print(f"submesh={submesh}")
assert len(submesh.getSimplices()) == 2
assert sum(submesh.computeSimplicesVolume()) == 1 / 16, "wrong submesh"

vertices1 = [[0.0, 0.0], [2.0, 0.0], [0.0, 1.0]]
simplices1 = [[0, 1, 2]]
mesh1 = ot.Mesh(vertices1, simplices1)
mesh2 = ot.IntervalMesher([2] * 2).build(ot.Interval([-1.0] * 2, [1.0] * 2))
intersection = mesh1.intersect(mesh2)
# conforming output: shared vertices are identified by exact canonical
# provenance and emitted once, giving 4 vertices and 2 simplices.
# Compare the sorted vertex sets instead of the exact order.
ott.assert_almost_equal(intersection.getVolume(), 0.75)
assert intersection.getVerticesNumber() == 4, "shared vertices not merged"
assert intersection.getSimplicesNumber() == 2, "wrong simplices number"
ott.assert_almost_equal(
    sorted([list(v) for v in intersection.getVertices()]),
    sorted([[0, 1], [0, 0], [1, 0], [1, 0.5]]),
    1e-12,
    1e-12,
)
# disjoint boxes: empty intersection
meshFar = ot.Mesh([[10.0, 10.0], [11.0, 10.0], [10.0, 11.0]], [[0, 1, 2]])
interEmpty = mesh1.intersect(meshFar)
assert interEmpty.getSimplicesNumber() == 0, "expected empty intersection"
assert interEmpty.getVerticesNumber() == 0, "expected no vertices"

# Canonical provenance identifies overlay vertices exactly regardless of the
# coordinate magnitude: far from the origin, copies of the same crossing
# computed from different triangle pairs still map to one vertex. With a
# geometric-proximity weld relative to the mesh extent only (the former
# SpecFunc::Precision * range), this case kept 10 vertices instead of 8.
farVertices1 = [
    [1000000.0486993039, 999999.5140417002],
    [1000000.9394377695, 999999.5140417002],
    [1000000.9394377695, 1000001.2215834407],
    [1000000.0486993039, 1000001.2215834407],
]
farVertices2 = [
    [1000000.0795570296, 999999.5982353133],
    [1000001.8168244953, 999999.5982353133],
    [1000001.8168244953, 1000001.1004651152],
    [1000000.0795570296, 1000001.1004651152],
]
farMesh1 = ot.Mesh(farVertices1, [[0, 1, 2], [0, 2, 3]])
farMesh2 = ot.Mesh(farVertices2, [[0, 1, 2], [0, 2, 3]])
farIntersection = farMesh1.intersect(farMesh2)
assert (
    farIntersection.getVerticesNumber() == 8
), "shared vertices not merged far from the origin"
assert farIntersection.getSimplicesNumber() == 7, "wrong simplices number"
x0 = max(farVertices1[0][0], farVertices2[0][0])
x1 = min(farVertices1[1][0], farVertices2[1][0])
y0 = max(farVertices1[0][1], farVertices2[0][1])
y1 = min(farVertices1[2][1], farVertices2[2][1])
ott.assert_almost_equal(farIntersection.getVolume(), (x1 - x0) * (y1 - y0), 1e-9, 1e-9)

# Grid candidate path (above Mesh-GridThreshold pairs): same geometry as
# the dense product path, here [0, 1]^2 of volume 1.0
boxA = ot.IntervalMesher([8] * 2).build(ot.Interval([-1.0] * 2, [1.0] * 2))
boxB = ot.IntervalMesher([8] * 2).build(ot.Interval([0.0] * 2, [2.0] * 2))
assert (
    boxA.getSimplicesNumber() * boxB.getSimplicesNumber()
    > ot.ResourceMap.GetAsUnsignedInteger("Mesh-GridThreshold")
), ("test must take the grid path")
gridInter = boxA.intersect(boxB)
ott.assert_almost_equal(gridInter.getVolume(), 1.0, 1e-9, 1e-9)
gridThreshold = ot.ResourceMap.GetAsUnsignedInteger("Mesh-GridThreshold")
ot.ResourceMap.SetAsUnsignedInteger("Mesh-GridThreshold", 1000000)
denseInter = boxA.intersect(boxB)
ot.ResourceMap.SetAsUnsignedInteger("Mesh-GridThreshold", gridThreshold)
ott.assert_almost_equal(denseInter.getVolume(), gridInter.getVolume(), 1e-12, 1e-12)
assert (
    denseInter.getSimplicesNumber() == gridInter.getSimplicesNumber()
), "grid/dense simplex mismatch"

# Mesh inequality tests
assert m1 != m2, "different meshes"
assert not (m1 != m1), "same mesh"
assert not (ot.Mesh(m1) != m1), "copy vs original"

# Coverage for validity, degenerate simplices and import/export
mesh = ot.Mesh([[0.0], [1.0], [2.0]], [[0, 1], [1, 2]])
assert mesh.isValid()
assert not ot.Mesh([[0.0], [1.0]], [[0, 1, 2]]).isValid()
assert not ot.Mesh([[0.0], [1.0], [2.0]], [[0, 1]]).isValid()
m1d = ot.Mesh([[1.0], [1.0]], [[0, 1]])
assert m1d.checkPointInSimplexWithCoordinates([1.0], 0)[0]
mesh2d = ot.IntervalMesher([2, 2]).build(ot.Interval([-1.0] * 2, [1.0] * 2))
vtk_file = "test_mesh.vtk"
vtk_file2 = "test_mesh2.vtk"
mesh2d.exportToVTKFile(vtk_file)
mesh2d.exportToVTKFile(vtk_file2, mesh2d.getSimplices())
assert mesh2d.streamToVTKFormat() != ""
os.remove(vtk_file)
os.remove(vtk_file2)
with ott.assert_raises(Exception):
    ot.Mesh.ImportFromMSHFile("nonexistent.msh")
empty_msh = "empty.msh"
open(empty_msh, "w").close()
assert ot.Mesh.ImportFromMSHFile(empty_msh).isEmpty()
os.remove(empty_msh)
