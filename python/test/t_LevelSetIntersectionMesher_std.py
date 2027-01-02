#! /usr/bin/env python

import math as m
import os
import pickle

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

ot.ResourceMap.SetAsBool("LevelSetMesher-SolveEquation", True)

# Default constructor and ResourceMap defaults
defaultMesher = ot.LevelSetIntersectionMesher()
assert defaultMesher.getUseQEF()
assert defaultMesher.getUseFeatureGraph()
print("defaultMesher=", defaultMesher)

mesher = ot.LevelSetIntersectionMesher([8] * 2)
assert list(mesher.getDiscretization()) == [8, 8]
mesher.setUseQEF(False)
assert not mesher.getUseQEF()
mesher.setUseQEF(True)
assert mesher.getUseQEF()
mesher.setUseFeatureGraph(False)
assert not mesher.getUseFeatureGraph()
mesher.setUseFeatureGraph(True)
assert mesher.getUseFeatureGraph()
solver = ot.Cobyla()
mesher.setOptimizationAlgorithm(solver)
assert "Cobyla" in repr(mesher.getOptimizationAlgorithm())
mesher.setOptimizationAlgorithm(ot.AbdoRackwitz())
assert "AbdoRackwitz" in repr(mesher.getOptimizationAlgorithm())
print("mesher=", mesher)

# ResourceMap defaults are read at construction
ot.ResourceMap.SetAsBool("LevelSetIntersectionMesher-UseQEF", False)
ot.ResourceMap.SetAsBool("LevelSetIntersectionMesher-UseFeatureGraph", False)
resourceMesher = ot.LevelSetIntersectionMesher([4] * 2)
assert not resourceMesher.getUseQEF()
assert not resourceMesher.getUseFeatureGraph()
ot.ResourceMap.SetAsBool("LevelSetIntersectionMesher-UseQEF", True)
ot.ResourceMap.SetAsBool("LevelSetIntersectionMesher-UseFeatureGraph", True)

# Single level set parity with LevelSetMesher
disk = ot.SymbolicFunction(["x", "y"], ["(x-0.2)^2+y^2"])
diskLevelSet = ot.LevelSet(disk, ot.LessOrEqual(), 1.0)
diskBox = ot.Interval([-1.5] * 2, [1.5] * 2)
for qef in [False, True]:
    singleMesher = ot.LevelSetIntersectionMesher([12] * 2)
    singleMesher.setUseQEF(qef)
    referenceMesher = ot.LevelSetMesher([12] * 2)
    referenceMesher.setUseQEF(qef)
    singleMesh = singleMesher.build([diskLevelSet], diskBox)
    referenceMesh = referenceMesher.build(diskLevelSet, diskBox)
    assert singleMesh == referenceMesh, "single level set must delegate exactly"
    fieldMesh = ot.IntervalMesher([12] * 2).build(diskBox)
    values = disk(fieldMesh.getVertices())
    fieldSingle = singleMesher.build([diskLevelSet], ot.Field(fieldMesh, values))
    assert fieldSingle == referenceMesh, "single level set field must delegate exactly"

# 3D single level set parity
sphere = ot.SymbolicFunction(["x", "y", "z"], ["x^2+y^2+z^2"])
sphereLevelSet = ot.LevelSet(sphere, ot.LessOrEqual(), 1.0)
sphereBox = ot.Interval([-1.5] * 3, [1.5] * 3)
single3D = ot.LevelSetIntersectionMesher([6] * 3)
reference3D = ot.LevelSetMesher([6] * 3)
reference3D.setUseQEF(True)
assert single3D.build([sphereLevelSet], sphereBox) == reference3D.build(
    sphereLevelSet, sphereBox
)

# 2D lens of two disks: active-set feature points recover both tips
disk1 = ot.SymbolicFunction(["x", "y"], ["(x+0.5)^2+y^2"])
disk2 = ot.SymbolicFunction(["x", "y"], ["(x-0.5)^2+y^2"])
lens = [
    ot.LevelSet(disk1, ot.LessOrEqual(), 1.0),
    ot.LevelSet(disk2, ot.LessOrEqual(), 1.0),
]
lensBox = ot.Interval([-1.6] * 2, [1.6] * 2)
lensMesher = ot.LevelSetIntersectionMesher([16] * 2)
lensMesh = lensMesher.build(lens, lensBox)
assert lensMesh.isValid()
lensExact = 2.0 * m.pi / 3.0 - m.sqrt(3.0) / 2.0
ott.assert_almost_equal(lensMesh.getVolume(), lensExact, 1e-9, 3e-2)
for tip in ([0.0, m.sqrt(3.0) / 2.0], [0.0, -m.sqrt(3.0) / 2.0]):
    tipDistance = min((v - tip).norm() for v in lensMesh.getVertices())
    assert tipDistance < 1e-5, "2D lens tip must be recovered"

# Default bounding-box overload intersects the level-set bounds
boundedLens = []
for levelSet in lens:
    bounded = ot.LevelSet(
        levelSet.getFunction(), levelSet.getOperator(), levelSet.getLevel()
    )
    bounded.setLowerBound([-1.6] * 2)
    bounded.setUpperBound([1.6] * 2)
    boundedLens.append(bounded)
defaultBoundsMesh = lensMesher.build(boundedLens)
ott.assert_almost_equal(
    defaultBoundsMesh.getVertices(), lensMesh.getVertices(), 1e-9, 1e-9
)

# Field overload: stacked values and recomputed values
supportMesh = ot.IntervalMesher([16] * 2).build(lensBox)
supportVertices = supportMesh.getVertices()
values1 = disk1(supportVertices)
values2 = disk2(supportVertices)
stacked = ot.Sample(supportVertices.getSize(), 2)
for i in range(supportVertices.getSize()):
    stacked[i, 0] = values1[i, 0]
    stacked[i, 1] = values2[i, 0]
lensFieldMesh = lensMesher.build(lens, ot.Field(supportMesh, stacked))
ott.assert_almost_equal(
    lensFieldMesh.getVertices(), lensMesh.getVertices(), 1e-9, 1e-9
)
mismatchMesh = lensMesher.build(lens, ot.Field(supportMesh, values1))
ott.assert_almost_equal(
    mismatchMesh.getVertices(), lensMesh.getVertices(), 1e-9, 1e-9
)

# 2D box built from four half-spaces: feature graph recovers the exact corners
boxFunctions2D = [
    ot.SymbolicFunction(["x", "y"], ["x-0.5"]),
    ot.SymbolicFunction(["x", "y"], ["y-0.5"]),
    ot.SymbolicFunction(["x", "y"], ["-x-0.5"]),
    ot.SymbolicFunction(["x", "y"], ["-y-0.5"]),
]
boxLevelSets2D = [ot.LevelSet(f, ot.LessOrEqual(), 0.0) for f in boxFunctions2D]
boxBox2D = ot.Interval([-1.0] * 2, [1.0] * 2)
boxMesher2D = ot.LevelSetIntersectionMesher([6] * 2)
boxMesher2D.setUseQEF(False)
boxFeatureMesh = boxMesher2D.build(boxLevelSets2D, boxBox2D)
boxMesher2D.setUseFeatureGraph(False)
boxNoFeatureMesh = boxMesher2D.build(boxLevelSets2D, boxBox2D)
assert boxFeatureMesh.isValid()
ott.assert_almost_equal(boxFeatureMesh.getVolume(), 1.0, 1e-9, 1e-9)
assert boxFeatureMesh.getVolume() > boxNoFeatureMesh.getVolume() + 1e-2
for corner in ([0.5, 0.5], [0.5, -0.5], [-0.5, 0.5], [-0.5, -0.5]):
    cornerDistance = min((v - corner).norm() for v in boxFeatureMesh.getVertices())
    assert cornerDistance < 1e-6, "2D box corner must be recovered"

# 2D disk clipped by a half-space: both circle/line corners must be recovered
clipDisk = ot.SymbolicFunction(["x", "y"], ["x^2+y^2"])
clipLine = ot.SymbolicFunction(["x", "y"], ["y-0.5"])
clipLevelSets = [
    ot.LevelSet(clipDisk, ot.LessOrEqual(), 1.0),
    ot.LevelSet(clipLine, ot.LessOrEqual(), 0.0),
]
clipBox = ot.Interval([-1.5] * 2, [1.5] * 2)
clipCorners = [
    [m.sqrt(0.75), 0.5],
    [-m.sqrt(0.75), 0.5],
]
clipMesher = ot.LevelSetIntersectionMesher([12] * 2)
clipMesher.setUseQEF(False)
clipFeatureMesh = clipMesher.build(clipLevelSets, clipBox)
clipMesher.setUseFeatureGraph(False)
clipNoFeatureMesh = clipMesher.build(clipLevelSets, clipBox)
assert clipFeatureMesh.isValid()
clipFeatureDistance = max(
    min((v - corner).norm() for v in clipFeatureMesh.getVertices())
    for corner in clipCorners
)
clipNoFeatureDistance = max(
    min((v - corner).norm() for v in clipNoFeatureMesh.getVertices())
    for corner in clipCorners
)
assert clipFeatureDistance < 1e-5, "2D circle/line corners must be recovered"
assert clipFeatureDistance < clipNoFeatureDistance

# Nonsymmetric linear constraints: the Newton Jacobian is not symmetric, so the
# corner solve must use the true constraint Jacobian rather than its transpose.
nonsymFunctions = [
    ot.SymbolicFunction(["x", "y"], ["y-0.2"]),
    ot.SymbolicFunction(["x", "y"], ["0.1-x"]),
]
nonsymLevelSets = [ot.LevelSet(f, ot.LessOrEqual(), 0.0) for f in nonsymFunctions]
nonsymBox = ot.Interval([-1.0] * 2, [1.0] * 2)
nonsymMesher = ot.LevelSetIntersectionMesher([8] * 2)
nonsymMesher.setUseQEF(False)
nonsymMesh = nonsymMesher.build(nonsymLevelSets, nonsymBox)
assert nonsymMesh.isValid()
nonsymCornerDistance = min(
    (v - [0.1, 0.2]).norm() for v in nonsymMesh.getVertices()
)
assert nonsymCornerDistance < 1e-5, "nonsymmetric-gradient corner must be recovered"

# An anisotropic simplex whose only triangle is below the determinant
# degeneracy scale must still reject a feature snap that reverses its
# orientation (the area would grow from 500 to 50000).
sliverMesh = ot.Mesh([[0.0, 0.0], [1e8, 0.0], [5e7, 1e-5]], [[0, 1, 2]])
sliverFunctions = [
    ot.SymbolicFunction(["x", "y"], ["-1000*y - 2*x/1e8"]),
    ot.SymbolicFunction(["x", "y"], ["-1000*y + 2*x/1e8 - 2"]),
]
sliverLevelSets = [
    ot.LevelSet(f, ot.LessOrEqual(), 0.0) for f in sliverFunctions
]
sliverValues = ot.Sample(3, 2)
for i, vertex in enumerate(sliverMesh.getVertices()):
    for k, f in enumerate(sliverFunctions):
        sliverValues[i, k] = f(vertex)[0]
sliverField = ot.Field(sliverMesh, sliverValues)
sliverMesher = ot.LevelSetIntersectionMesher([1] * 2)
sliverResult = sliverMesher.build(sliverLevelSets, sliverField, True)
ott.assert_almost_equal(sliverResult.getVolume(), 500.0, 1e-12, 1e-12)
assert min(vertex[1] for vertex in sliverResult.getVertices()) >= 0.0

# A huge triangle with a finite determinant must still accept a valid feature
# snap: normalizing the edge matrix before evaluating the determinant avoids
# the intermediate overflow of the raw 2x2 products.
largeSlope = 1.01 + 1e-15
largeFeaturePoint = [1e155, largeSlope * 1e155]
largeMesh = ot.Mesh(
    [[0.0, 0.0], [1e155, 1e155], [1e155, 1.01e155]], [[0, 1, 2]]
)
largeFunctions = [
    ot.LinearFunction(
        largeFeaturePoint, [0.0], ot.Matrix([[-largeSlope, 1.0]])
    ),
    ot.LinearFunction(largeFeaturePoint, [0.0], ot.Matrix([[1.0, 0.0]])),
]
largeLevelSets = [
    ot.LevelSet(f, ot.LessOrEqual(), 0.0) for f in largeFunctions
]
largeValues = ot.Sample(3, 2)
for i, vertex in enumerate(largeMesh.getVertices()):
    for k, f in enumerate(largeFunctions):
        largeValues[i, k] = f(vertex)[0]
largeField = ot.Field(largeMesh, largeValues)
largeMesher = ot.LevelSetIntersectionMesher([1] * 2)
largeMesher.setUseQEF(False)
largeResult = largeMesher.build(largeLevelSets, largeField, True)
assert largeResult.isValid()
largeSnapDistance = min(
    (v - largeFeaturePoint).norm() for v in largeResult.getVertices()
)
assert largeSnapDistance < 1e138, "huge finite determinant must allow the snap"

# A curved feature on two zero sets must be validated through its projected
# midpoint on the intersection curve, not through the flat chord midpoint.
curvedTetrahedron = ot.Mesh(
    [[-1.0, 0.0, 0.0], [0.0, -1.0, 1.0], [0.0, 0.0, 1.0], [-1.0, -1.0, 1.0]],
    [[0, 1, 2, 3]],
)
curvedCylinder = ot.SymbolicFunction(["x", "y", "z"], ["x^2+y^2"])
curvedPlane = ot.SymbolicFunction(["x", "y", "z"], ["z"])
curvedLevelSets = [
    ot.LevelSet(curvedCylinder, ot.GreaterOrEqual(), 1.0),
    ot.LevelSet(curvedPlane, ot.LessOrEqual(), 0.5),
]
curvedValues = ot.Sample(4, 2)
for i, vertex in enumerate(curvedTetrahedron.getVertices()):
    curvedValues[i, 0] = curvedCylinder(vertex)[0]
    curvedValues[i, 1] = curvedPlane(vertex)[0]
curvedField = ot.Field(curvedTetrahedron, curvedValues)
curvedMesher = ot.LevelSetIntersectionMesher([1] * 3)
curvedMesh = curvedMesher.build(curvedLevelSets, curvedField, True)
curvedFeatureVertices = [
    vertex
    for vertex in curvedMesh.getVertices()
    if abs(vertex[2] - 0.5) < 1e-6
    and abs(vertex[0] ** 2 + vertex[1] ** 2 - 1.0) < 1e-6
]
assert curvedFeatureVertices, "curved feature chord midpoint must not reject the segment"

# A nonzero edge component that underflows during determinant normalization
# must reject the snap instead of bypassing the orientation check through a
# spurious zero determinant.
underflowScale = 1e-16
underflowWidth = 1e170
underflowHeight = 1e-155
underflowOffset = 1e-12
underflowMesh = ot.Mesh(
    [
        [0.0, 0.0],
        [underflowWidth, 2.0 * underflowHeight],
        [0.5 * underflowWidth, 1.5 * underflowHeight],
    ],
    [[0, 1, 2]],
)
underflowFirst = ot.LinearFunction(
    [0.0, 0.0],
    [underflowOffset],
    ot.Matrix(
        [
            [
                0.5 * underflowScale * underflowHeight,
                -0.5 * underflowScale * underflowWidth,
            ]
        ]
    ),
)
underflowSecond = ot.LinearFunction(
    [0.0, 0.0],
    [-0.5 * underflowScale * underflowWidth * underflowHeight + underflowOffset],
    ot.Matrix(
        [
            [
                1.5 * underflowScale * underflowHeight,
                -0.5 * underflowScale * underflowWidth,
            ]
        ]
    ),
)
underflowLevelSets = [
    ot.LevelSet(underflowFirst, ot.LessOrEqual(), 0.0),
    ot.LevelSet(underflowSecond, ot.LessOrEqual(), 0.0),
]
underflowValues = ot.Sample(3, 2)
for i, vertex in enumerate(underflowMesh.getVertices()):
    underflowValues[i, 0] = underflowFirst(vertex)[0]
    underflowValues[i, 1] = underflowSecond(vertex)[0]
underflowField = ot.Field(underflowMesh, underflowValues)
underflowMesher = ot.LevelSetIntersectionMesher([1] * 2)
underflowMesher.setUseQEF(False)
underflowResult = underflowMesher.build(
    underflowLevelSets, underflowField, True
)
underflowApex = [0.5 * underflowWidth, 1.5 * underflowHeight]
assert min(
    (vertex - underflowApex).norm() for vertex in underflowResult.getVertices()
) <= 1e-12 * underflowHeight, "underflowing determinant normalization must reject the snap"

# A long feature segment must project onto its interior without overflowing the
# squared edge length. A second tetrahedron carries the vertex near the segment
# and lets the outward snap satisfy the orientation guard.
longScale = 6e154
longOffset = 1e-3
longMesh = ot.Mesh(
    [
        [0.0, 1.0, 0.5],
        [0.0, -1.0, -0.5],
        [longScale, 1.0, -1.0],
        [longScale, -1.0, 1.0],
        [0.55 * longScale, -longOffset, -longOffset],
        [0.50 * longScale, -1.0, -1.0],
        [0.60 * longScale, -1.0, -2.0],
        [0.55 * longScale, -2.0, -1.0],
    ],
    [[0, 1, 2, 3], [4, 5, 6, 7]],
)
longY = ot.LinearFunction(
    [0.0, 0.0, 0.0], [0.0], ot.Matrix([[0.0, 1.0, 0.0]])
)
longZ = ot.LinearFunction(
    [0.0, 0.0, 0.0], [0.0], ot.Matrix([[0.0, 0.0, 1.0]])
)
longLevelSets = [
    ot.LevelSet(longY, ot.LessOrEqual(), 0.0),
    ot.LevelSet(longZ, ot.LessOrEqual(), 0.0),
]
longValues = ot.Sample(8, 2)
for i, vertex in enumerate(longMesh.getVertices()):
    longValues[i, 0] = longY(vertex)[0]
    longValues[i, 1] = longZ(vertex)[0]
longField = ot.Field(longMesh, longValues)
longMesher = ot.LevelSetIntersectionMesher([1] * 3)
longResult = longMesher.build(longLevelSets, longField, True)
longProjection = [0.55 * longScale, 0.0, 0.0]
longTransverseTolerance = 1e-6 * longOffset
longProjectedVertices = [
    vertex
    for vertex in longResult.getVertices()
    if abs(vertex[1]) <= longTransverseTolerance
    and abs(vertex[2]) <= longTransverseTolerance
]
assert any(
    abs(vertex[0] - longProjection[0]) <= 1e-6 * longScale
    for vertex in longProjectedVertices
), "long feature segment must project its interior vertex onto the line"

# A feature point outside the original bounding box, even within the Newton
# solver margin, must not be committed by point or segment snapping.
boxSlope = 0.001 / (1e8 + 0.001)
outsideFirst = ot.SymbolicFunction(
    ["x", "y"], [f"-y + {boxSlope!r}*(x-1e8)"]
)
outsideSecond = ot.SymbolicFunction(["x", "y"], ["y - 11*x - 0.01"])
outsideMesh = ot.Mesh([[0.0, 0.0], [1e8, 0.0], [0.0, 0.01]], [[0, 1, 2]])
outsideLevelSets = [
    ot.LevelSet(outsideFirst, ot.LessOrEqual(), 0.0),
    ot.LevelSet(outsideSecond, ot.LessOrEqual(), 0.0),
]
outsideValues = ot.Sample(3, 2)
for i, vertex in enumerate(outsideMesh.getVertices()):
    outsideValues[i, 0] = outsideFirst(vertex)[0]
    outsideValues[i, 1] = outsideSecond(vertex)[0]
outsideField = ot.Field(outsideMesh, outsideValues)
outsideMesher = ot.LevelSetIntersectionMesher([1] * 2)
outsideResult = outsideMesher.build(outsideLevelSets, outsideField, True)
outsideFeature = [-0.001, -0.001]
assert min(
    (vertex - outsideFeature).norm() for vertex in outsideResult.getVertices()
) > 1e-4, "feature point outside the original box must not be committed"
ott.assert_almost_equal(outsideResult.getVolume(), 5e5, 1e-9, 1e-6)

# An anisotropic box must use a rounding margin per coordinate axis: a feature
# point just outside the narrow axis but within the old norm-scaled margin must
# not be committed by feature snapping.
anisoWide = 1e10
anisoHeight = 1e-6
anisoOffset = 6e-5
anisoSlope = anisoOffset / anisoWide
anisoFirst = ot.LinearFunction(
    [0.0, -anisoOffset], [0.0], ot.Matrix([[-anisoSlope, 1.0]])
)
anisoSecond = ot.LinearFunction(
    [0.0, 0.0], [0.0], ot.Matrix([[-1.0, 0.0]])
)
anisoMesh = ot.Mesh(
    [[0.0, 0.0], [anisoWide, 0.0], [0.0, anisoHeight]], [[0, 1, 2]]
)
anisoLevelSets = [
    ot.LevelSet(anisoFirst, ot.GreaterOrEqual(), 0.0),
    ot.LevelSet(anisoSecond, ot.LessOrEqual(), 0.0),
]
anisoValues = ot.Sample(3, 2)
for i, vertex in enumerate(anisoMesh.getVertices()):
    anisoValues[i, 0] = anisoFirst(vertex)[0]
    anisoValues[i, 1] = anisoSecond(vertex)[0]
anisoField = ot.Field(anisoMesh, anisoValues)
anisoMesher = ot.LevelSetIntersectionMesher([1] * 2)
anisoResult = anisoMesher.build(anisoLevelSets, anisoField, True)
anisoFeature = [0.0, -anisoOffset]
assert min(
    (vertex - anisoFeature).norm() for vertex in anisoResult.getVertices()
) > 0.5 * anisoOffset, "feature point outside the narrow box axis must not be committed"
ott.assert_almost_equal(
    anisoResult.getVolume(), 0.5 * anisoWide * anisoHeight, 1e-9, 1e-9
)

# project=false must keep the delegate's linear placement and skip feature snapping
boxMesher2D.setUseFeatureGraph(True)
projectFalseMesh = boxMesher2D.build(boxLevelSets2D, boxBox2D, False)
projectTrueMesh = boxMesher2D.build(boxLevelSets2D, boxBox2D, True)
assert projectFalseMesh != projectTrueMesh, "project=false must skip feature snapping"
ott.assert_almost_equal(
    projectFalseMesh.getVolume(), boxNoFeatureMesh.getVolume(), 1e-12, 1e-12
)

# Snap factor zero disables feature snapping
ot.ResourceMap.SetAsScalar("LevelSetIntersectionMesher-FeatureSnapFactor", 0.0)
boxMesher2D.setUseFeatureGraph(True)
boxDisabledMesh = boxMesher2D.build(boxLevelSets2D, boxBox2D)
ott.assert_almost_equal(
    boxDisabledMesh.getVolume(), boxNoFeatureMesh.getVolume(), 1e-12, 1e-12
)
ot.ResourceMap.SetAsScalar("LevelSetIntersectionMesher-FeatureSnapFactor", 0.75)

# 3D lens of two spheres: exact intersection circle and triple-point tracing
sphere1 = ot.SymbolicFunction(
    ["x", "y", "z"], ["(x+0.5)^2+y^2+z^2"]
)
sphere2 = ot.SymbolicFunction(
    ["x", "y", "z"], ["(x-0.5)^2+y^2+z^2"]
)
lens3D = [
    ot.LevelSet(sphere1, ot.LessOrEqual(), 1.0),
    ot.LevelSet(sphere2, ot.LessOrEqual(), 1.0),
]
lensBox3D = ot.Interval([-1.5, -1.0, -1.0], [1.5, 1.0, 1.0])
lensMesher3D = ot.LevelSetIntersectionMesher([12] * 3)
lensMesh3D = lensMesher3D.build(lens3D, lensBox3D)
assert lensMesh3D.isValid()
lensExact3D = 5.0 * m.pi / 12.0
ott.assert_almost_equal(lensMesh3D.getVolume(), lensExact3D, 1e-9, 5e-2)
circleRadiusSquared = 0.75
circleVertices = 0
for vertex in lensMesh3D.getVertices():
    if abs(vertex[0]) < 1e-4 and abs(vertex[1] ** 2 + vertex[2] ** 2 - circleRadiusSquared) < 1e-6:
        circleVertices += 1
assert circleVertices > 0, "3D lens feature curve must carry exact vertices"

# 3D sphere clipped by a plane: the intersection circle is traced exactly
clipSphere = ot.SymbolicFunction(["x", "y", "z"], ["x^2+y^2+z^2"])
clipPlane = ot.SymbolicFunction(["x", "y", "z"], ["z-0.5"])
clipLevelSets3D = [
    ot.LevelSet(clipSphere, ot.LessOrEqual(), 1.0),
    ot.LevelSet(clipPlane, ot.LessOrEqual(), 0.0),
]
clipBox3D = ot.Interval([-1.3] * 3, [1.3] * 3)
clipMesher3D = ot.LevelSetIntersectionMesher([10] * 3)
clipMesher3D.setUseQEF(False)
clipFeatureMesh3D = clipMesher3D.build(clipLevelSets3D, clipBox3D)
clipMesher3D.setUseFeatureGraph(False)
clipNoFeatureMesh3D = clipMesher3D.build(clipLevelSets3D, clipBox3D)
assert clipFeatureMesh3D.isValid()
circleRadiusSquared = 0.75
clipFeatureCircleVertices = sum(
    1
    for v in clipFeatureMesh3D.getVertices()
    if abs(v[2] - 0.5) < 1e-5 and abs(v[0] ** 2 + v[1] ** 2 - circleRadiusSquared) < 1e-6
)
clipNoFeatureCircleVertices = sum(
    1
    for v in clipNoFeatureMesh3D.getVertices()
    if abs(v[2] - 0.5) < 1e-5 and abs(v[0] ** 2 + v[1] ** 2 - circleRadiusSquared) < 1e-6
)
assert clipFeatureCircleVertices > 0, "3D sphere/plane circle must be recovered"
assert clipFeatureCircleVertices > clipNoFeatureCircleVertices

# Nonsymmetric gradients on a 3D feature curve: the Gram projection must use
# the residual vector itself as right-hand side.  The cylinder/plane circle
# z=0.5, x^2+y^2=1 must carry feature vertices accurate to the projection
# tolerance, which the plain mesher does not produce.
curveCylinder = ot.SymbolicFunction(["x", "y", "z"], ["x^2+y^2-1"])
curvePlane = ot.SymbolicFunction(["x", "y", "z"], ["z-0.5"])
curveLevelSets = [
    ot.LevelSet(curveCylinder, ot.LessOrEqual(), 0.0),
    ot.LevelSet(curvePlane, ot.LessOrEqual(), 0.0),
]
curveBox = ot.Interval([-1.5, -1.5, 0.0], [1.5, 1.5, 1.0])
curveMesher = ot.LevelSetIntersectionMesher([10] * 3)
curveMesher.setUseQEF(False)
curveMesh = curveMesher.build(curveLevelSets, curveBox)
assert curveMesh.isValid()
curveMesher.setUseFeatureGraph(False)
curveNoFeatureMesh = curveMesher.build(curveLevelSets, curveBox)
curveFeatureVertices = [
    v
    for v in curveMesh.getVertices()
    if abs(v[2] - 0.5) < 1e-7
    and abs(m.sqrt(v[0] ** 2 + v[1] ** 2) - 1.0) < 1e-7
]
curveNoFeatureVertices = [
    v
    for v in curveNoFeatureMesh.getVertices()
    if abs(v[2] - 0.5) < 1e-7
    and abs(m.sqrt(v[0] ** 2 + v[1] ** 2) - 1.0) < 1e-7
]
assert len(curveFeatureVertices) > 0, "3D cylinder/plane feature curve must be traced"
assert len(curveFeatureVertices) > len(curveNoFeatureVertices)

# 3D box built from six half-spaces: feature graph recovers edges and corners
boxFunctions3D = [
    ot.SymbolicFunction(["x", "y", "z"], ["x-0.5"]),
    ot.SymbolicFunction(["x", "y", "z"], ["y-0.5"]),
    ot.SymbolicFunction(["x", "y", "z"], ["z-0.5"]),
    ot.SymbolicFunction(["x", "y", "z"], ["-x-0.5"]),
    ot.SymbolicFunction(["x", "y", "z"], ["-y-0.5"]),
    ot.SymbolicFunction(["x", "y", "z"], ["-z-0.5"]),
]
boxLevelSets3D = [ot.LevelSet(f, ot.LessOrEqual(), 0.0) for f in boxFunctions3D]
boxBox3D = ot.Interval([-1.0] * 3, [1.0] * 3)
boxMesher3D = ot.LevelSetIntersectionMesher([6] * 3)
boxMesher3D.setUseQEF(False)
boxFeatureMesh3D = boxMesher3D.build(boxLevelSets3D, boxBox3D)
boxMesher3D.setUseFeatureGraph(False)
boxNoFeatureMesh3D = boxMesher3D.build(boxLevelSets3D, boxBox3D)
assert boxFeatureMesh3D.isValid()
assert boxFeatureMesh3D.getVolume() > boxNoFeatureMesh3D.getVolume() + 1e-2
# The volume is pinned to the deterministic snapping tie-breaking rule so that
# symmetric configurations give the same mesh on every standard library.
ott.assert_almost_equal(boxFeatureMesh3D.getVolume(), 0.9718364197530864, 1e-9, 1e-6)
cornerDistance3D = min(
    (v - [0.5, 0.5, 0.5]).norm() for v in boxFeatureMesh3D.getVertices()
)
assert cornerDistance3D < 1e-6, "3D box corner must be recovered"

# Generic any-d path: collection intersection delegates to QEF core
ball4D = ot.SymbolicFunction(
    ["x0", "x1", "x2", "x3"], ["sqrt(x0^2+x1^2+x2^2+x3^2)"]
)
ball4DLevelSets = [
    ot.LevelSet(ball4D, ot.LessOrEqual(), 0.5),
    ot.LevelSet(ball4D, ot.LessOrEqual(), 0.5),
]
ball4DBox = ot.Interval([-0.5] * 4, [0.5] * 4)
genericMesher = ot.LevelSetIntersectionMesher([2] * 4)
genericMesh = genericMesher.build(ball4DLevelSets, ball4DBox)
referenceGeneric = ot.LevelSetMesher([2] * 4)
referenceGeneric.setUseQEF(True)
referenceGenericMesh = referenceGeneric.build(ball4DLevelSets, ball4DBox)
assert genericMesh == referenceGenericMesh, "generic any-d path must delegate"

# Empty intersection of disjoint bounding boxes
disjoint1 = ot.LevelSet(
    ot.SymbolicFunction(["x"], ["x"]), ot.LessOrEqual(), 0.0
)
disjoint1.setLowerBound([-1.0])
disjoint1.setUpperBound([-0.1])
disjoint2 = ot.LevelSet(
    ot.SymbolicFunction(["x"], ["x"]), ot.LessOrEqual(), 0.0
)
disjoint2.setLowerBound([0.1])
disjoint2.setUpperBound([1.0])
emptyMesh = ot.LevelSetIntersectionMesher([4]).build([disjoint1, disjoint2])
assert emptyMesh.getVerticesNumber() == 0

# Validation of collection, discretization, bounding box and field dimensions
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher([4] * 2).build([], lensBox)
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher([0, 4])
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher([4] * 2).setDiscretization([4, 0])
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher([4] * 3).build(lens, lensBox)
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher([4] * 2).build(
        lens, ot.Interval([-1.0] * 3, [1.0] * 3)
    )
with ott.assert_raises(Exception):
    badLevelSet = ot.LevelSet(
        ot.SymbolicFunction(["x", "y", "z"], ["x^2+y^2+z^2"]),
        ot.LessOrEqual(),
        1.0,
    )
    ot.LevelSetIntersectionMesher([4] * 2).build([lens[0], badLevelSet], lensBox)
with ott.assert_raises(Exception):
    mesh3D = ot.IntervalMesher([2] * 3).build(ot.Interval([-1.0] * 3, [1.0] * 3))
    ot.LevelSetIntersectionMesher([4] * 2).build(
        lens, ot.Field(mesh3D, ot.Sample(mesh3D.getVerticesNumber(), 2))
    )
with ott.assert_raises(Exception):
    ot.LevelSetIntersectionMesher().build(lens, lensBox)


# Feature tolerance is read at build time: a large tolerance accepts coarse
# feature points and changes the mesh, while the documented default is restored
defaultFeatureTolerance = ot.ResourceMap.GetAsScalar(
    "LevelSetIntersectionMesher-FeatureTolerance"
)
assert defaultFeatureTolerance == 1.0e-8
try:
    toleranceMesher = ot.LevelSetIntersectionMesher([16] * 2)
    defaultToleranceMesh = toleranceMesher.build(lens, lensBox)
    ot.ResourceMap.SetAsScalar("LevelSetIntersectionMesher-FeatureTolerance", 0.5)
    coarseToleranceMesh = toleranceMesher.build(lens, lensBox)
    assert coarseToleranceMesh.isValid()
    assert coarseToleranceMesh.getVolume() > defaultToleranceMesh.getVolume() + 1.0e-2
finally:
    ot.ResourceMap.SetAsScalar(
        "LevelSetIntersectionMesher-FeatureTolerance", defaultFeatureTolerance
    )

# The mesher reports its class and configuration, and its copy is independent
persistingMesher = ot.LevelSetIntersectionMesher([6, 5])
persistingMesher.setUseQEF(False)
persistingMesher.setUseFeatureGraph(False)
persistingMesher.setOptimizationAlgorithm(ot.Cobyla())
assert "class=LevelSetIntersectionMesher" in repr(persistingMesher)
assert "discretization=[6,5]" in repr(persistingMesher)
assert "class=LevelSetIntersectionMesher" in str(persistingMesher)
copiedMesher = ot.LevelSetIntersectionMesher(persistingMesher)
assert copiedMesher is not persistingMesher
assert repr(copiedMesher) == repr(persistingMesher)
copiedMesher.setUseQEF(True)
assert not persistingMesher.getUseQEF()

# The mesher round-trips through pickle
unpickledMesher = pickle.loads(pickle.dumps(persistingMesher))
assert repr(unpickledMesher) == repr(persistingMesher)
assert list(unpickledMesher.getDiscretization()) == [6, 5]
assert not unpickledMesher.getUseFeatureGraph()

# The mesher serializes its configuration and solver in a study
if HAVE_LIBXML2:
    filename = "t_LevelSetIntersectionMesher.xml"
    if os.path.exists(filename):
        os.remove(filename)
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(filename))
    study.add("mesher", persistingMesher)
    study.save()
    loadedStudy = ot.Study()
    loadedStudy.setStorageManager(ot.XMLStorageManager(filename))
    loadedStudy.load()
    loadedMesher = ot.LevelSetIntersectionMesher()
    loadedStudy.fillObject("mesher", loadedMesher)
    assert repr(loadedMesher) == repr(persistingMesher)
    assert list(loadedMesher.getDiscretization()) == [6, 5]
    assert not loadedMesher.getUseQEF()
    assert not loadedMesher.getUseFeatureGraph()
    assert "Cobyla" in repr(loadedMesher.getOptimizationAlgorithm())
    os.remove(filename)
