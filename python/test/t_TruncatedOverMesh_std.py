#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
mesher = ot.LevelSetMesher([25] * 2)
function = ot.SymbolicFunction(["x0", "x1"], ["sin(x0) * sin(x1)"])
level = 0.2
domain = ot.LevelSet(function, ot.LessOrEqual(), level)
lower = [-5.0] * 2
upper = [5.0] * 2
mesh = mesher.build(domain, ot.Interval(lower, upper), False)
dist = ot.Normal([1.0] * 2, [2.0] * 2)
distribution = ot.TruncatedOverMesh(dist, mesh)

# Is this distribution elliptical ?
assert not distribution.isElliptical()

# Is this distribution continuous ?
assert distribution.isContinuous()
assert distribution.getDimension() == 2
assert distribution.getRange() == ot.Interval([-5.0] * 2, [5.0] * 2)

# Test for realization of distribution
oneRealization = distribution.getRealization()
assert oneRealization.getDimension() == 2
assert distribution.getRange().contains(oneRealization)
assert distribution.computePDF(oneRealization) > 0.0
mean = distribution.getMean()
ott.assert_almost_equal(
    mean, [0.840815131686012, 0.8422151352114294], 1e-10, 0.0
)

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
assert oneSample.getSize() == size
assert oneSample.getDimension() == 2
assert oneSample.computeCovariance().getDimension() == 2

# Define a point
point = [3.0] * 2

# Show PDF and CDF of point
ott.assert_almost_equal(
    distribution.computeDDF(point),
    [-0.011539245093571139, -0.011539245093571139],
    1e-10,
    0.0,
)
ott.assert_almost_equal(
    distribution.computeLogPDF(point), -3.768854255941228, 1e-10, 0.0
)
ott.assert_almost_equal(
    distribution.computePDF(point), 0.02307849018812074, 1e-10, 0.0
)
ott.assert_almost_equal(
    distribution.computeCDF(point), 0.6876836387959828, 1e-10, 0.0
)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
# validation.skipMoments()
validation.skipDependenceMeasures()  # slow
validation.skipConditional()  # slow
validation.skipTransformation()  # Rosenblatt over mesh, covered in 2nd run
# Monte Carlo size: standard errors stay well below the assert tolerances
validation.setMomentsSamplingSize(100000)
validation.run()
ot.ResourceMap.SetAsBool("TruncatedOverMesh-UseRejection", True)
validation = ott.DistributionValidation(distribution)
validation.skipDependenceMeasures()  # slow
validation.skipConditional()  # slow
validation.skipMoments()  # moments already proven above on same object
validation.skipCorrelation()  # same, avoids 100k low-acceptance rejection draws
validation.run()

# --- TruncatedOverMesh rejects disjoint meshes ---
with ott.assert_raises(Exception):
    mesh = ot.Mesh([[10.0], [11.0]], [[0, 1]])
    ot.TruncatedOverMesh(ot.Dirac(0.0), mesh)


# --- TruncatedOverMesh probabilities reuse the mesh intersection ---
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


for dimension in [2, 3]:
    L_mesh = make_L_mesh(dimension)
    wide_uniform = ot.JointDistribution([ot.Uniform(-1.0, 3.0)] * dimension)
    truncated = ot.TruncatedOverMesh(wide_uniform, L_mesh)
    reference = ot.UniformOverMesh(L_mesh)
    ott.assert_almost_equal(
        truncated.computeProbability(truncated.getRange()), 1.0, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        truncated.computeCDF(truncated.getRange().getUpperBound()),
        1.0,
        1e-12,
        0.0,
    )
    cases = [
        ([0.0] * dimension, 0.0),
        ([0.5] * dimension, 0.5**dimension / 3.0),
        ([1.0] * dimension, 1.0 / 3.0),
    ]
    for point, expected in cases:
        value = truncated.computeCDF(point)
        ott.assert_almost_equal(value, expected, 1e-12, 0.0)
        ott.assert_almost_equal(
            value, reference.computeCDF(point), 1e-12, 0.0
        )
    intervals = [
        (
            [0.0] * dimension,
            [1.0] * dimension,
            1.0 / 3.0,
        ),
        (
            [0.5] * dimension,
            [1.5] * dimension,
            0.25 * 0.5 ** (dimension - 2),
        ),
        (
            [0.0] * dimension,
            [1.0] * (dimension - 1) + [0.0],
            0.0,
        ),
        (
            [1.5, 1.5] + [0.2] * (dimension - 2),
            [1.8, 1.8] + [0.8] * (dimension - 2),
            0.0,
        ),
    ]
    for lower, upper, expected in intervals:
        interval = ot.Interval(lower, upper)
        value = truncated.computeProbability(interval)
        ott.assert_almost_equal(value, expected, 1e-12, 0.0)
        ott.assert_almost_equal(
            value, reference.computeProbability(interval), 1e-12, 0.0
        )
