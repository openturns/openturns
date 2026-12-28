#!/usr/bin/env python

import openturns as ot
import math as m

ot.TESTPREAMBLE()

ot.ResourceMap.SetAsBool("Distribution-MinimumVolumeLevelSetBySampling", True)
ot.ResourceMap.SetAsUnsignedInteger(
    "Distribution-MinimumVolumeLevelSetSamplingSize", 500
)
# Finer contour grids only affect the drawn graphs below (not printed nor
# asserted): use a coarser grid to speed up drawContour/drawContourAndSample
ot.ResourceMap.SetAsUnsignedInteger("Distribution-DefaultPointNumber", 50)

# 1-d test
dists = [ot.Normal(-1.0, 1.0), ot.Normal(2.0, 1.5)]
mixture = ot.Mixture(dists)

# 2-d test
dists = [
    ot.Normal([-1.0, 2.0], [1.0] * 2, ot.CorrelationMatrix(2)),
    ot.Normal([1.0, -2.0], [1.5] * 2, ot.CorrelationMatrix(2)),
]
mixture = ot.Mixture(dists)

# 3-d test
R1 = ot.CovarianceMatrix(3)
R1[2, 1] = -0.25
R2 = ot.CovarianceMatrix(3)
R2[1, 0] = 0.5
R2[2, 1] = -0.3
R2[0, 0] = 1.3
print(R2)
dists = [ot.Normal([1.0, -2.0, 3.0], R1), ot.Normal([-1.0, 2.0, -2.0], R2)]
mixture = ot.Mixture(dists, [2.0 / 3.0, 1.0 / 3.0])


sample = mixture.getSample(1000)
distribution = ot.KernelSmoothing().build(sample)
algo = ot.MinimumVolumeClassifier(distribution, [0.8])
threshold = algo.getThreshold()
print("threshold=", threshold)
assert m.fabs(threshold[0] - 0.0012555) < 1e-3, "wrong threshold"
cls_ref = [
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    1,
    0,
    1,
    1,
    0,
    1,
    1,
    1,
    1,
    1,
]
for i in range(35):
    x = sample[i]
    cls = algo.classify(x)
    pdf = mixture.computePDF(x)
    print(i, x, cls, pdf - threshold[0])
    assert cls == 1 - cls_ref[i], "wrong class"

graph1 = algo.drawSample(sample, [0])
graph2 = algo.drawSample(sample, [1])
graph3 = algo.drawSample(sample, [0, 1])
contour_alpha = [0.1, 0.5, 0.8]
graph4 = algo.drawContour(contour_alpha)
graph5 = algo.drawContourAndSample(contour_alpha, sample, [0, 1])

algo = ot.MinimumVolumeClassifier(distribution, [0.2, 0.5, 0.8])
threshold = algo.getThreshold()
print("threshold=", threshold)
for i in range(35):
    x = sample[i]
    cls = algo.classify(x)
    pdf = distribution.computePDF(x)
    print(i, x, cls, pdf)
graph6 = algo.drawContour(contour_alpha)
graph7 = algo.drawContourAndSample(contour_alpha, sample, [0, 1, 2, 3])


if 0:
    from openturns.viewer import View

    # View(graph3).show()
    # View(graph4).show()
    view = View(graph5)
    view.save("mvc.png")
    View(graph6).show()
    View(graph7).show()
    view.ShowAll()

# Check that grade is consistent with classify
algo = ot.MinimumVolumeClassifier(ot.Uniform(0.0, 1.0), [0.5])
assert algo.getNumberOfClasses() == 2
# finite log-density equal to the threshold: exterior class 1 is expected
z = ot.Point([0.5])
cls = algo.classify(z)
grades = [algo.grade(z, k) for k in range(algo.getNumberOfClasses())]
assert cls == 1, "wrong class"
assert grades[cls] == max(grades), "grade does not match the class"
assert grades[0] == ot.SpecFunc.LowestScalar, "wrong grade"
# zero-density point outside the support: all grades are -inf, so the
# maximum-grade rule is degenerate and classify returns the no-class index n_c
z = ot.Point([2.0])
cls = algo.classify(z)
grades = [algo.grade(z, k) for k in range(algo.getNumberOfClasses())]
assert cls == algo.getNumberOfClasses(), "wrong class"
assert list(algo.classify(ot.Sample([z]))) == [algo.getNumberOfClasses()]
assert all(g == ot.SpecFunc.LowestScalar for g in grades), "wrong grade"
# finite negative log-density
normal = ot.Normal()
algo = ot.MinimumVolumeClassifier(normal, [0.5])
z = ot.Point([0.0])
cls = algo.classify(z)
grades = [algo.grade(z, k) for k in range(algo.getNumberOfClasses())]
assert cls < algo.getNumberOfClasses(), "wrong class"
assert grades[cls] == max(grades), "grade does not match the class"
assert m.isfinite(grades[cls]) and grades[cls] < 0.0, "wrong grade"
assert all(
    grades[k] == ot.SpecFunc.LowestScalar
    for k in range(algo.getNumberOfClasses())
    if k != cls
), "wrong grade"
