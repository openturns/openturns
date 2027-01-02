#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
mesher = ot.LevelSetMesher([25] * 2)
function = ot.SymbolicFunction(["x0", "x1"], ["10*(x0^3+x1)^2+x0^2"])
level = 0.5
domain = ot.LevelSet(function, ot.LessOrEqual(), level)
lower = [-0.75, -0.5]
upper = [0.75, 0.5]
mesh = mesher.build(domain, ot.Interval(lower, upper), False)
distribution = ot.UniformOverMesh(mesh)
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", oneSample[0], " last=", oneSample[size - 1])
print("mean=", oneSample.computeMean())
print("covariance=", oneSample.computeCovariance())

# Define a point
point = [0.1] * 2
print("Point= ", point)

# Show PDF and CDF of point
DDF = distribution.computeDDF(point)
print("ddf     =", DDF)
LPDF = distribution.computeLogPDF(point)
print("log pdf=%.5g" % LPDF)
PDF = distribution.computePDF(point)
print("pdf     =%.5g" % PDF)
CDF = distribution.computeCDF(point)
print(f"cdf={CDF:.3g}")

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipMoments()  # slow
validation.skipCorrelation()  # slow
validation.run()

# 1D mesh: segment sampling branch
distribution1d = ot.UniformOverMesh(ot.RegularGrid(0.0, 1.0, 5))
print("1D realization=", distribution1d.getRealization())
print("1D sample=", distribution1d.getSample(3))
print("1D pdf=%.5g" % distribution1d.computePDF([0.5]))

# 3D mesh: tetrahedron sampling branch
mesher3d = ot.IntervalMesher([2] * 3)
mesh3d = mesher3d.build(ot.Interval([-1.0] * 3, [1.0] * 3))
distribution3d = ot.UniformOverMesh(mesh3d)
print("3D realization=", distribution3d.getRealization())
print("3D sample=", distribution3d.getSample(3))
print("3D pdf=%.5g" % distribution3d.computePDF([0.0] * 3))

# Accessors
print("mesh=", distribution.getMesh().getVerticesNumber(), "vertices")
distribution.setIntegrationAlgorithm(ot.GaussLegendre([5] * 2))
print(
    "integrationAlgorithm=",
    distribution.getIntegrationAlgorithm().getClassName(),
)

# Probability edge cases
print(
    "proba(empty)=%.5g"
    % distribution.computeProbability(ot.Interval([10.0] * 2, [11.0] * 2))
)
print("proba(range)=%.5g" % distribution.computeProbability(distribution.getRange()))
with ott.assert_raises(TypeError):
    distribution.computeProbability(ot.Interval([0.0], [1.0]))

# Error cases
with ott.assert_raises(TypeError):
    distribution.setParameter([1.0])
with ott.assert_raises(TypeError):
    ot.UniformOverMesh(ot.Mesh())
vertices = ot.Sample([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]])
simplices = ot.IndicesCollection([[0, 1, 2]])
with ott.assert_raises(TypeError):
    ot.UniformOverMesh(ot.Mesh(vertices, simplices))

# --- UniformOverMesh: sampling keeps the description ---
mesher = ot.LevelSetMesher([9] * 2)
fn2 = ot.SymbolicFunction(["x0", "x1"], ["x0^2+x1^2-1"])
mesh2 = mesher.build(
    ot.LevelSet(fn2, ot.LessOrEqual(), 0.0),
    ot.Interval([-1.0, -1.0], [1.0, 1.0]),
    False,
)
uom = ot.UniformOverMesh(mesh2)
uom.setDescription(["a", "b"])
assert list(uom.getSample(5).getDescription()) == ["a", "b"]

# --- CDF and interval probabilities use the mesh intersection ---
segment1d = ot.UniformOverMesh(
    ot.IntervalMesher([1]).build(ot.Interval([0.0], [1.0]))
)
ott.assert_almost_equal(segment1d.computeCDF([0.0]), 0.0, 1e-12, 0.0)
ott.assert_almost_equal(segment1d.computeCDF([0.5]), 0.5, 1e-12, 0.0)
ott.assert_almost_equal(
    segment1d.computeProbability(ot.Interval([0.0], [0.0])),
    0.0,
    1e-12,
    0.0,
)


def make_L_mesh(dimension):
    subdivisions = [2, 2] + [1] * (dimension - 2)
    upper = [2.0, 2.0] + [1.0] * (dimension - 2)
    grid = ot.IntervalMesher(subdivisions).build(
        ot.Interval([0.0] * dimension, upper)
    )
    kept = []
    denominator = float(dimension + 1)
    for index, simplex in enumerate(grid.getSimplices()):
        centre_x = sum(grid.getVertex(int(v))[0] for v in simplex) / denominator
        centre_y = sum(grid.getVertex(int(v))[1] for v in simplex) / denominator
        if not (centre_x > 1.0 and centre_y > 1.0):
            kept.append(index)
    mesh = grid.getSubMesh(kept)
    assert not mesh.isConvex()
    return mesh


# The exact arbitrary-dimension intersection of non-convex meshes relies on
# Boost.Multiprecision; without it, dimensions 3 and 4 fall back to numerical
# integration of the PDF and cannot meet the mesh-exact tolerance below. The
# 2D legacy overlay remains exact without Boost.
has_boost = ot.PlatformInfo.HasFeature("boost")
for dimension in ([2, 3, 4] if has_boost else [2]):
    L_mesh = make_L_mesh(dimension)
    distribution_L = ot.UniformOverMesh(L_mesh)
    ott.assert_almost_equal(L_mesh.getVolume(), 3.0, 1e-12, 0.0)
    lower_point = [0.0] * dimension
    ott.assert_almost_equal(
        distribution_L.computeCDF(lower_point), 0.0, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        distribution_L.computeCDF([0.5] * dimension),
        0.5**dimension / 3.0,
        1e-12,
        0.0,
    )
    ott.assert_almost_equal(
        distribution_L.computeCDF([1.0] * dimension), 1.0 / 3.0, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        distribution_L.computeCDF([1.5] * dimension), 2.0 / 3.0, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        distribution_L.computeCDF([2.0] * dimension), 1.0, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        distribution_L.computeProbability(
            ot.Interval([0.0] * dimension, [1.0] * dimension)
        ),
        1.0 / 3.0,
        1e-12,
        0.0,
    )
    ott.assert_almost_equal(
        distribution_L.computeProbability(
            ot.Interval([0.5] * dimension, [1.5] * dimension)
        ),
        0.25 * 0.5 ** (dimension - 2),
        1e-12,
        0.0,
    )
    # A zero-volume box has probability zero and must not fail in the
    # intersection kernel.
    ott.assert_almost_equal(
        distribution_L.computeProbability(
            ot.Interval([0.0] * dimension, [1.0] * (dimension - 1) + [0.0])
        ),
        0.0,
        1e-12,
        0.0,
    )
    # A box inside the bounding box but in the missing notch of the L.
    notch_lower = [1.5, 1.5] + [0.2] * (dimension - 2)
    notch_upper = [1.8, 1.8] + [0.8] * (dimension - 2)
    ott.assert_almost_equal(
        distribution_L.computeProbability(ot.Interval(notch_lower, notch_upper)),
        0.0,
        1e-12,
        0.0,
    )
