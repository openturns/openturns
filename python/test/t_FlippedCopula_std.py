#! /usr/bin/env python

import copy
import math
import pickle

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()


def reflected_point(point, flips):
    result = list(point)
    for index in flips:
        result[index] = 1.0 - result[index]
    return ot.Point(result)


def reflected_interval(lower, upper, flips):
    lower = list(lower)
    upper = list(upper)
    for index in flips:
        lower[index], upper[index] = 1.0 - upper[index], 1.0 - lower[index]
    return ot.Interval(lower, upper)


def normal_reference(R, flips):
    dimension = R.getDimension()
    signs = [-1.0 if i in set(flips) else 1.0 for i in range(dimension)]
    Rref = ot.CorrelationMatrix(dimension)
    for i in range(dimension):
        for j in range(i):
            Rref[i, j] = signs[i] * signs[j] * R[i, j]
    return ot.NormalCopula(Rref)


# --- Construction and API validation ---
default = otexp.FlippedCopula()
assert default.getDimension() == 1
assert default.isCopula()
assert default.hasIndependentCopula()
assert list(default.getFlippedIndices()) == []
assert default.getClassName() == "FlippedCopula"
range_default = default.getRange()
ott.assert_almost_equal(range_default.getLowerBound(), [0.0], 0.0, 0.0)
ott.assert_almost_equal(range_default.getUpperBound(), [1.0], 0.0, 0.0)

R2 = ot.CorrelationMatrix(2)
R2[0, 1] = 0.4
base2 = ot.NormalCopula(R2)

empty = otexp.FlippedCopula(base2, [])
assert empty.getDimension() == 2
assert list(empty.getFlippedIndices()) == []

full_flip = otexp.FlippedCopula(base2, [1, 0])
assert list(full_flip.getFlippedIndices()) == [0, 1]
assert full_flip.getBaseCopula() == base2
assert full_flip.getClassName() == "FlippedCopula"
assert full_flip.getCopula().getImplementation().getClassName() == "FlippedCopula"

with ott.assert_raises(TypeError):
    otexp.FlippedCopula(ot.Normal(), [])
with ott.assert_raises(TypeError):
    otexp.FlippedCopula(base2, [2])
with ott.assert_raises(TypeError):
    otexp.FlippedCopula(base2, [0, 0])

copy_base = ot.FrankCopula(2.0)
flipped = otexp.FlippedCopula(copy_base, [1])
flipped.setBaseCopula(ot.ClaytonCopula(1.5))
assert (
    flipped.getBaseCopula().getImplementation().getClassName() == "ClaytonCopula"
)
assert list(flipped.getFlippedIndices()) == [1]
with ott.assert_raises(TypeError):
    flipped.setBaseCopula(ot.Normal())
with ott.assert_raises(TypeError):
    flipped.setBaseCopula(ot.NormalCopula(3))
flipped.setFlippedIndices([1, 0])
assert list(flipped.getFlippedIndices()) == [0, 1]
with ott.assert_raises(TypeError):
    flipped.setFlippedIndices([2])
with ott.assert_raises(TypeError):
    flipped.setFlippedIndices([0, 0])

# --- Copy, equality, persistence and printing ---
copula = otexp.FlippedCopula(ot.FrankCopula(2.0), [1, 0])
for other in [copy.copy(copula), copy.deepcopy(copula), pickle.loads(pickle.dumps(copula))]:
    assert other == copula
    assert other.getDimension() == 2
    assert other.getBaseCopula() == copula.getBaseCopula()
    assert list(other.getFlippedIndices()) == [0, 1]

assert copula != otexp.FlippedCopula(copula.getBaseCopula(), [0])
assert copula != otexp.FlippedCopula(ot.FrankCopula(1.5), [0, 1])
print("repr:", repr(copula))
print("str:", str(copula))
assert isinstance(copula._repr_html_(), str)

# --- Sampling and density ---
ot.RandomGenerator.SetSeed(12345)
base_realization = base2.getRealization()
ot.RandomGenerator.SetSeed(12345)
realization = full_flip.getRealization()
ott.assert_almost_equal(
    realization, reflected_point(base_realization, [0, 1]), 1e-12, 0.0
)

size = 17
ot.RandomGenerator.SetSeed(54321)
base_sample = base2.getSample(size)
ot.RandomGenerator.SetSeed(54321)
sample = full_flip.getSample(size)
assert sample.getSize() == size
assert sample.getDimension() == 2
assert list(sample.getDescription()) == list(full_flip.getDescription())
for k in range(size):
    expected = reflected_point(base_sample[k], [0, 1])
    ott.assert_almost_equal(sample[k], expected, 1e-12, 0.0)
    for value in sample[k]:
        assert 0.0 <= value <= 1.0
empty_flip = otexp.FlippedCopula(ot.FrankCopula(2.0), [1])
empty_sample = empty_flip.getSample(0)
assert empty_sample.getSize() == 0
assert empty_sample.getDimension() == 2
assert list(empty_sample.getDescription()) == list(empty_flip.getDescription())

u = ot.Point([0.25, 0.7])
ott.assert_almost_equal(full_flip.computePDF(u), base2.computePDF(reflected_point(u, [0, 1])), 1e-12, 0.0)
ott.assert_almost_equal(
    full_flip.computeLogPDF(u),
    base2.computeLogPDF(reflected_point(u, [0, 1])),
    1e-12,
    0.0,
)
positive_pdf = full_flip.computePDF(u)
if positive_pdf > 0.0:
    ott.assert_almost_equal(
        full_flip.computeLogPDF(u), math.log(positive_pdf), 1e-10, 1e-12
    )
ddf = full_flip.computeDDF(u)
base_ddf = base2.computeDDF(reflected_point(u, [0, 1]))
for index in range(2):
    base_ddf[index] = -base_ddf[index]
ott.assert_almost_equal(ddf, base_ddf, 1e-10, 1e-12)
step = 1e-6
for index in range(2):
    plus = ot.Point(u)
    minus = ot.Point(u)
    plus[index] += step
    minus[index] -= step
    fd = (full_flip.computePDF(plus) - full_flip.computePDF(minus)) / (2.0 * step)
    ott.assert_almost_equal(ddf[index], fd, 1e-4, 1e-5)

# --- CDF boundary and inclusion-exclusion ---
R3 = ot.CorrelationMatrix(3)
R3[0, 1] = 0.4
R3[0, 2] = 0.2
R3[1, 2] = 0.3
base3 = ot.NormalCopula(R3)
flips3 = [0, 2]
cop3 = otexp.FlippedCopula(base3, flips3)

point3 = ot.Point([0.25, 0.4, 0.7])
for index in range(3):
    zero_point = ot.Point(point3)
    zero_point[index] = 0.0
    assert cop3.computeCDF(zero_point) == 0.0
    negative_point = ot.Point(point3)
    negative_point[index] = -0.1
    assert cop3.computeCDF(negative_point) == 0.0

ott.assert_almost_equal(
    cop3.computeCDF([0.25, 1.2, 0.7]),
    cop3.computeCDF([0.25, 1.0, 0.7]),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cop3.computeCDF([0.25, 0.4, 1.0]),
    0.4 - base3.computeCDF([0.75, 0.4, 1.0]),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(
    cop3.computeCDF([0.25, 0.4, 1.3]),
    cop3.computeCDF([0.25, 0.4, 1.0]),
    1e-12,
    1e-12,
)
ott.assert_almost_equal(cop3.computeCDF([1.0, 1.0, 1.0]), 1.0, 0.0, 1e-12)
ott.assert_almost_equal(
    cop3.computeCDF([1.0 + 1e-12] * 3), 1.0, 0.0, 1e-12
)

for test_point in [ot.Point([0.2, 0.35, 0.6]), ot.Point([0.8, 0.55, 0.15])]:
    ott.assert_almost_equal(
        empty.computeCDF(test_point[:2]), base2.computeCDF(test_point[:2]), 1e-12, 0.0
    )
    box2 = ot.Interval([0.1, 0.2], [0.4, 0.5])
    ott.assert_almost_equal(
        empty.computeProbability(box2), base2.computeProbability(box2), 1e-12, 0.0
    )
    ott.assert_almost_equal(
        empty.computeSurvivalFunction(test_point[:2]),
        base2.computeSurvivalFunction(test_point[:2]),
        1e-10,
        1e-12,
    )
    ott.assert_almost_equal(
        empty.computePDF(test_point[:2]), base2.computePDF(test_point[:2]), 1e-12, 0.0
    )

u2, v2 = 0.3, 0.6
flip0 = otexp.FlippedCopula(base2, [0])
flip1 = otexp.FlippedCopula(base2, [1])
all_flip2 = otexp.FlippedCopula(base2, [0, 1])
ott.assert_almost_equal(
    flip0.computeCDF([u2, v2]),
    v2 - base2.computeCDF([1.0 - u2, v2]),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    flip1.computeCDF([u2, v2]),
    u2 - base2.computeCDF([u2, 1.0 - v2]),
    1e-12,
    0.0,
)
ott.assert_almost_equal(
    all_flip2.computeCDF([u2, v2]),
    u2 + v2 - 1.0 + base2.computeCDF([1.0 - u2, 1.0 - v2]),
    1e-12,
    0.0,
)

independent3 = ot.IndependentCopula(3)
for flips in ([], [0, 2], [0, 1, 2]):
    independent_flip = otexp.FlippedCopula(independent3, flips)
    for independent_point in [
        [0.2, 0.45, 0.7],
        [1.2, 0.5, 0.3],
        [0.5, 2.0, 0.3],
    ]:
        expected = 1.0
        for value in independent_point:
            expected *= min(value, 1.0)
        ott.assert_almost_equal(
            independent_flip.computeCDF(independent_point), expected, 1e-12, 0.0
        )

reference3 = normal_reference(R3, flips3)
for grid_point in [
    ot.Point([0.2, 0.35, 0.6]),
    ot.Point([0.8, 0.55, 0.15]),
    ot.Point([0.5, 0.5, 0.5]),
]:
    ott.assert_almost_equal(
        cop3.computePDF(grid_point), reference3.computePDF(grid_point), 1e-8, 1e-10
    )
    ott.assert_almost_equal(
        cop3.computeLogPDF(grid_point),
        reference3.computeLogPDF(grid_point),
        1e-8,
        1e-10,
    )
    ott.assert_almost_equal(
        cop3.computeCDF(grid_point), reference3.computeCDF(grid_point), 1e-6, 1e-8
    )
    ott.assert_almost_equal(
        cop3.computeSurvivalFunction(grid_point),
        reference3.computeSurvivalFunction(grid_point),
        1e-6,
        1e-8,
    )

for i in range(3):
    for j in range(3):
        ott.assert_almost_equal(
            cop3.getCovariance()[i, j],
            reference3.getCovariance()[i, j],
            1e-10,
            1e-12,
        )
        ott.assert_almost_equal(
            cop3.getCorrelation()[i, j],
            reference3.getCorrelation()[i, j],
            1e-10,
            1e-12,
        )
        ott.assert_almost_equal(
            cop3.getKendallTau()[i, j],
            reference3.getKendallTau()[i, j],
            1e-10,
            1e-12,
        )
        ott.assert_almost_equal(
            cop3.getSpearmanCorrelation()[i, j],
            reference3.getSpearmanCorrelation()[i, j],
            1e-10,
            1e-12,
        )
        ott.assert_almost_equal(
            cop3.getShapeMatrix()[i, j],
            reference3.getShapeMatrix()[i, j],
            1e-10,
            1e-12,
        )

# Cancellation regime: 4-D all-flipped Gaussian copula
all_flips4 = [0, 1, 2, 3]
R4 = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        R4[i, j] = 0.25
base4 = ot.NormalCopula(R4)
cop4 = otexp.FlippedCopula(base4, all_flips4)
reference4 = normal_reference(R4, all_flips4)
for test_point, tolerance in [
    ([0.3, 0.4, 0.6, 0.7], 1e-6),
    ([0.5, 0.5, 0.5, 0.5], 1e-6),
    ([0.9, 0.9, 0.9, 0.9], 1e-4),
]:
    ott.assert_almost_equal(
        cop4.computeCDF(test_point),
        reference4.computeCDF(test_point),
        tolerance,
        tolerance,
    )

# --- Probability and survival ---
box_inside = ot.Interval([0.1, 0.2, 0.15], [0.4, 0.7, 0.5])
box_inside_mapped = reflected_interval(
    [0.1, 0.2, 0.15], [0.4, 0.7, 0.5], flips3
)
ott.assert_almost_equal(
    cop3.computeProbability(box_inside),
    base3.computeProbability(box_inside_mapped),
    1e-10,
    1e-12,
)
ott.assert_almost_equal(
    cop3.computeProbability(box_inside),
    reference3.computeProbability(box_inside),
    1e-6,
    1e-8,
)

box_partial = ot.Interval([-0.2, 0.2, 0.15], [0.4, 1.2, 0.5])
box_partial_clipped = (
    [0.0, 0.2, 0.15],
    [0.4, 1.0, 0.5],
)
box_partial_mapped = reflected_interval(
    box_partial_clipped[0], box_partial_clipped[1], flips3
)
ott.assert_almost_equal(
    cop3.computeProbability(box_partial),
    base3.computeProbability(box_partial_mapped),
    1e-10,
    1e-12,
)
ott.assert_almost_equal(
    cop3.computeProbability(box_partial),
    reference3.computeProbability(box_partial),
    1e-6,
    1e-8,
)
ott.assert_almost_equal(
    cop3.computeProbability(ot.Interval([2.0, 2.0, 2.0], [3.0, 3.0, 3.0])),
    0.0,
    0.0,
    1e-12,
)
ott.assert_almost_equal(
    cop3.computeProbability(ot.Interval([-1.0, -1.0, -1.0], [0.0, 0.0, 0.0])),
    0.0,
    0.0,
    1e-12,
)

with ott.assert_raises(TypeError):
    cop3.computeProbability(ot.Interval([0.1, 0.2], [0.4, 0.5]))

total_probability = 0.0
for i0 in range(2):
    for i1 in range(2):
        for i2 in range(2):
            lower = [0.5 * i0, 0.5 * i1, 0.5 * i2]
            upper = [lower[0] + 0.5, lower[1] + 0.5, lower[2] + 0.5]
            total_probability += cop3.computeProbability(ot.Interval(lower, upper))
ott.assert_almost_equal(total_probability, 1.0, 1e-12, 1e-12)

for survival_point in [ot.Point([0.2, 0.3, 0.4]), ot.Point([0.7, 0.1, 0.8])]:
    survival = cop3.computeSurvivalFunction(survival_point)
    mapped_rectangle = ot.Interval(survival_point, [1.0, 1.0, 1.0])
    ott.assert_almost_equal(
        survival, cop3.computeProbability(mapped_rectangle), 1e-8, 1e-10
    )
    ott.assert_almost_equal(
        survival, reference3.computeSurvivalFunction(survival_point), 1e-6, 1e-8
    )
ott.assert_almost_equal(
    all_flip2.computeSurvivalFunction([0.25, 0.6]),
    base2.computeCDF([0.75, 0.4]),
    1e-12,
    0.0,
)
assert all_flip2.computeSurvivalFunction([1.0, 0.5]) == 0.0
assert cop3.computeSurvivalFunction([0.5, 1.1, 0.2]) == 0.0
assert all_flip2.computeSurvivalFunction([0.0, 0.0]) == 1.0
assert all_flip2.computeSurvivalFunction([-1.0, 0.0]) == 1.0
for complementary_point in [ot.Point([0.2, 0.3, 0.4]), ot.Point([0.7, 0.1, 0.8])]:
    ott.assert_almost_equal(
        cop3.computeComplementaryCDF(complementary_point),
        1.0 - cop3.computeCDF(complementary_point),
        1e-12,
        1e-12,
    )

# --- Marginals, parameters and dependence ---
marginal0 = cop3.getMarginal(0)
assert marginal0.getDimension() == 1
ott.assert_almost_equal(marginal0.computeCDF([0.37]), 0.37, 1e-12, 0.0)
ott.assert_almost_equal(marginal0.computePDF([0.37]), 1.0, 1e-12, 0.0)
assert 0.0 <= marginal0.getRealization()[0] <= 1.0

marginal_single = cop3.getMarginal([1])
assert marginal_single.getDimension() == 1
assert marginal_single.getImplementation().getClassName() == "IndependentCopula"
ott.assert_almost_equal(marginal_single.computeCDF([0.37]), 0.37, 1e-12, 0.0)

# Non-increasing order [2, 0] with original flips {0, 2}: both local coordinates flipped
sub_indices = [2, 0]
sub_marginal = cop3.getMarginal(sub_indices)
Rsub = ot.CorrelationMatrix(2)
Rsub[0, 1] = R3[2, 0]
ref_sub = normal_reference(Rsub, [0, 1])
base_sub = base3.getMarginal(sub_indices)
for marginal_point in [ot.Point([0.2, 0.5]), ot.Point([0.7, 0.3])]:
    ott.assert_almost_equal(
        sub_marginal.computePDF(marginal_point),
        ref_sub.computePDF(marginal_point),
        1e-10,
        1e-12,
    )
    ott.assert_almost_equal(
        sub_marginal.computeCDF(marginal_point),
        ref_sub.computeCDF(marginal_point),
        1e-8,
        1e-10,
    )
    ott.assert_almost_equal(
        sub_marginal.computePDF(marginal_point),
        base_sub.computePDF(reflected_point(marginal_point, [0, 1])),
        1e-10,
        1e-12,
    )

# Order [2, 1] with original flips {0, 2}: only local coordinate 0 flipped
sub_indices2 = [2, 1]
sub_marginal2 = cop3.getMarginal(sub_indices2)
Rsub2 = ot.CorrelationMatrix(2)
Rsub2[0, 1] = R3[2, 1]
ref_sub2 = normal_reference(Rsub2, [0])
for marginal_point in [ot.Point([0.2, 0.5]), ot.Point([0.7, 0.3])]:
    ott.assert_almost_equal(
        sub_marginal2.computePDF(marginal_point),
        ref_sub2.computePDF(marginal_point),
        1e-10,
        1e-12,
    )
    ott.assert_almost_equal(
        sub_marginal2.computeCDF(marginal_point),
        ref_sub2.computeCDF(marginal_point),
        1e-8,
        1e-10,
    )

identity_marginal = cop3.getMarginal([0, 1, 2])
assert identity_marginal == cop3
assert identity_marginal.getImplementation().getClassName() == "FlippedCopula"

permutation = [2, 0, 1]
permutation_marginal = cop3.getMarginal(permutation)
Rperm = ot.CorrelationMatrix(3)
for i in range(3):
    for j in range(i):
        Rperm[i, j] = R3[permutation[i], permutation[j]]
ref_perm = normal_reference(Rperm, [0, 1])
for marginal_point in [ot.Point([0.2, 0.5, 0.7]), ot.Point([0.7, 0.3, 0.1])]:
    ott.assert_almost_equal(
        permutation_marginal.computePDF(marginal_point),
        ref_perm.computePDF(marginal_point),
        1e-10,
        1e-12,
    )
    ott.assert_almost_equal(
        permutation_marginal.computeCDF(marginal_point),
        ref_perm.computeCDF(marginal_point),
        1e-8,
        1e-10,
    )

# Parameter forwarding
frank_base = ot.FrankCopula(2.0)
frank_flip = otexp.FlippedCopula(frank_base, [1])
ott.assert_almost_equal(frank_flip.getParameter(), [2.0], 0.0, 0.0)
assert list(frank_flip.getParameterDescription()) == ["theta"]
assert (
    len(frank_flip.getParametersCollection())
    == len(frank_base.getParametersCollection())
)
frank_flip.setParameter([1.5])
ott.assert_almost_equal(frank_flip.getParameter(), [1.5], 0.0, 0.0)
ott.assert_almost_equal(frank_flip.getBaseCopula().getParameter(), [1.5], 0.0, 0.0)
assert list(frank_flip.getFlippedIndices()) == [1]
with ott.assert_raises(TypeError):
    frank_flip.setParameter([1.0, 2.0])

# Description is preserved across parameter updates and persistence
described_flip = otexp.FlippedCopula(ot.FrankCopula(2.0), [1])
described_flip.setDescription(["first", "second"])
described_flip.setParameter([1.5])
assert list(described_flip.getDescription()) == ["first", "second"]
assert list(described_flip.getSample(3).getDescription()) == ["first", "second"]
with ott.assert_raises(TypeError):
    described_flip.setParameter([1.0, 2.0])
assert list(described_flip.getDescription()) == ["first", "second"]
described_reloaded = pickle.loads(pickle.dumps(described_flip))
assert list(described_reloaded.getDescription()) == ["first", "second"]
assert described_reloaded == described_flip

# Isoprobabilistic transformations compose the base transform with the reflection
iso_base = ot.FrankCopula(2.0)
iso_flip = otexp.FlippedCopula(iso_base, [1])
iso_point = ot.Point([0.2, 0.65])
iso_image = iso_flip.getIsoProbabilisticTransformation()(iso_point)
ott.assert_almost_equal(
    iso_image,
    iso_base.getIsoProbabilisticTransformation()(reflected_point(iso_point, [1])),
    1e-8,
    1e-10,
)
ott.assert_almost_equal(
    iso_flip.getInverseIsoProbabilisticTransformation()(iso_image),
    iso_point,
    1e-8,
    1e-10,
)
standard_point = ot.Point([-0.3, 0.8])
ott.assert_almost_equal(
    iso_flip.getInverseIsoProbabilisticTransformation()(standard_point),
    reflected_point(
        iso_base.getInverseIsoProbabilisticTransformation()(standard_point), [1]
    ),
    1e-8,
    1e-10,
)

clayton_base = ot.ClaytonCopula(2.0)
clayton_flip = otexp.FlippedCopula(clayton_base, [0])
assert list(clayton_flip.getParameterDescription()) == ["theta"]
clayton_flip.setParameter([0.5])
ott.assert_almost_equal(clayton_flip.getParameter(), [0.5], 0.0, 0.0)
assert list(clayton_flip.getFlippedIndices()) == [0]
with ott.assert_raises(TypeError):
    clayton_flip.setParameter([-2.0])

independent_flip = otexp.FlippedCopula(ot.IndependentCopula(2), [1])
assert list(independent_flip.getParameter()) == []
assert list(independent_flip.getParameterDescription()) == []
independent_flip.setParameter([])
assert list(independent_flip.getFlippedIndices()) == [1]
with ott.assert_raises(TypeError):
    independent_flip.setParameter([0.5])

for predicate_base in [
    ot.FrankCopula(2.0),
    ot.NormalCopula(R3),
    ot.IndependentCopula(2),
    ot.MarshallOlkinCopula(0.5, 0.5),
]:
    predicate_copula = otexp.FlippedCopula(predicate_base, [0])
    assert predicate_copula.hasIndependentCopula() == predicate_base.hasIndependentCopula()
    assert predicate_copula.hasEllipticalCopula() == predicate_base.hasEllipticalCopula()
    assert predicate_copula.isContinuous() == predicate_base.isContinuous()
    assert predicate_copula.isDiscrete() == predicate_base.isDiscrete()
    assert predicate_copula.isIntegral() == predicate_base.isIntegral()
    assert predicate_copula.isElliptical() == predicate_base.isElliptical()

singular_base = ot.MarshallOlkinCopula(0.5, 0.5)
singular_flip = otexp.FlippedCopula(singular_base, [0])
assert not singular_base.isContinuous()
assert not singular_flip.isContinuous()
ott.assert_almost_equal(singular_flip.computeCDF([1.2, 0.4]), 0.4, 1e-12, 1e-12)
ott.assert_almost_equal(
    singular_flip.computeCDF([0.8, 0.4]),
    0.4 - singular_base.computeCDF([0.2, 0.4]),
    1e-12,
    1e-12,
)

for entropy_base in [ot.FrankCopula(2.0), ot.IndependentCopula(2)]:
    entropy_flip = otexp.FlippedCopula(entropy_base, [0])
    ott.assert_almost_equal(
        entropy_flip.computeEntropy(),
        entropy_base.computeEntropy(),
        1e-10,
        1e-12,
    )

quantile_copula = otexp.FlippedCopula(base2, [0])
quantile = ot.Point(quantile_copula.computeQuantile(0.9))
ott.assert_almost_equal(quantile_copula.computeCDF(quantile), 0.9, 1e-5, 1e-6)
inverse_survival = ot.Point(quantile_copula.computeInverseSurvivalFunction(0.9))
ott.assert_almost_equal(
    quantile_copula.computeSurvivalFunction(inverse_survival),
    0.9,
    1e-5,
    1e-6,
)

conditional_point = 0.4
conditioning_values = [0.25, 0.6]
ott.assert_almost_equal(
    cop3.computeConditionalPDF(conditional_point, conditioning_values),
    reference3.computeConditionalPDF(conditional_point, conditioning_values),
    1e-6,
    1e-8,
)
ott.assert_almost_equal(
    cop3.computeConditionalCDF(conditional_point, conditioning_values),
    reference3.computeConditionalCDF(conditional_point, conditioning_values),
    1e-6,
    1e-8,
)
conditional_quantile = cop3.computeConditionalQuantile(0.6, conditioning_values)
ott.assert_almost_equal(
    cop3.computeConditionalCDF(conditional_quantile, conditioning_values),
    0.6,
    1e-5,
    1e-6,
)
ott.assert_almost_equal(
    conditional_quantile,
    reference3.computeConditionalQuantile(0.6, conditioning_values),
    1e-5,
    1e-6,
)
conditional_pdf_function = ot.PythonFunction(
    1,
    1,
    lambda x: [cop3.computeConditionalPDF(x[0], conditioning_values)],
)
conditional_integral = ot.GaussLegendre([41]).integrate(
    conditional_pdf_function, ot.Interval([0.0], [1.0])
)[0]
ott.assert_almost_equal(conditional_integral, 1.0, 1e-4, 1e-5)

sequential_point = ot.Point([0.3, 0.55, 0.7])
ott.assert_almost_equal(
    cop3.computeSequentialConditionalPDF(sequential_point),
    reference3.computeSequentialConditionalPDF(sequential_point),
    1e-5,
    1e-7,
)
sequential_cdf = cop3.computeSequentialConditionalCDF(sequential_point)
ott.assert_almost_equal(
    sequential_cdf,
    reference3.computeSequentialConditionalCDF(sequential_point),
    1e-5,
    1e-7,
)
ott.assert_almost_equal(
    cop3.computeSequentialConditionalQuantile(sequential_cdf),
    sequential_point,
    1e-4,
    1e-5,
)

ott.assert_almost_equal(cop3.getMean(), [0.5] * 3, 1e-12, 1e-12)
ott.assert_almost_equal(
    cop3.getStandardDeviation(),
    [1.0 / math.sqrt(12.0)] * 3,
    1e-12,
    1e-12,
)

# --- Special-case paths ---
# Independent base: survival is the product of marginal survivals
for flips in ([], [0, 2], [0, 1, 2]):
    independent_survival_copula = otexp.FlippedCopula(independent3, flips)
    for independent_point in ([0.2, 0.45, 0.7], [-0.5, 0.2, 1.0]):
        expected_survival = 1.0
        for value in independent_point:
            if value <= 0.0:
                continue
            if value >= 1.0:
                expected_survival = 0.0
                break
            expected_survival *= 1.0 - value
        ott.assert_almost_equal(
            independent_survival_copula.computeSurvivalFunction(independent_point),
            expected_survival,
            1e-12,
            0.0,
        )

# Non-elliptical all-flipped copula: survival copula duality
frank_base2 = ot.FrankCopula(2.0)
frank_all_flip = otexp.FlippedCopula(frank_base2, [0, 1])
frank_flip0 = otexp.FlippedCopula(frank_base2, [0])
frank_flip1 = otexp.FlippedCopula(frank_base2, [1])
for special_point in ([0.25, 0.6], [0.8, 0.3]):
    ott.assert_almost_equal(
        frank_all_flip.computeCDF(special_point),
        frank_base2.computeSurvivalFunction(
            [1.0 - special_point[0], 1.0 - special_point[1]]
        ),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        frank_all_flip.computeSurvivalFunction(special_point),
        frank_base2.computeCDF([1.0 - special_point[0], 1.0 - special_point[1]]),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        frank_flip0.computeCDF(special_point),
        special_point[1]
        - frank_base2.computeCDF([1.0 - special_point[0], special_point[1]]),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        frank_flip1.computeCDF(special_point),
        special_point[0]
        - frank_base2.computeCDF([special_point[0], 1.0 - special_point[1]]),
        1e-12,
        1e-12,
    )

# Elliptical base: Student copula and normal block copula
student_nu = 4.0
student_base = ot.StudentCopula(student_nu, R2)
student_ref_R = ot.CorrelationMatrix(2)
student_ref_R[0, 1] = -R2[0, 1]
student_ref = ot.StudentCopula(student_nu, student_ref_R)
student_flip = otexp.FlippedCopula(student_base, [0])
for student_point in ([0.25, 0.6], [0.8, 0.3]):
    ott.assert_almost_equal(
        student_flip.computePDF(student_point),
        student_ref.computePDF(student_point),
        1e-10,
        1e-10,
    )
    ott.assert_almost_equal(
        student_flip.computeCDF(student_point),
        student_ref.computeCDF(student_point),
        1e-8,
        1e-10,
    )
    ott.assert_almost_equal(
        student_flip.computeSurvivalFunction(student_point),
        student_ref.computeSurvivalFunction(student_point),
        1e-8,
        1e-10,
    )
for i in range(2):
    for j in range(2):
        ott.assert_almost_equal(
            student_flip.getShapeMatrix()[i, j],
            student_ref.getShapeMatrix()[i, j],
            1e-12,
            1e-12,
        )

# Flipped Student copula reports the Student standard distribution and
# composes the base isoprobabilistic transformations with the reflection
assert student_flip.getStandardDistribution() == student_base.getStandardDistribution()
student_iso = student_flip.getIsoProbabilisticTransformation()
student_iso_inverse = student_flip.getInverseIsoProbabilisticTransformation()
student_point = ot.Point([0.25, 0.6])
student_image = student_iso(student_point)
ott.assert_almost_equal(
    student_image,
    student_base.getIsoProbabilisticTransformation()(
        reflected_point(student_point, [0])
    ),
    1e-8,
    1e-10,
)
ott.assert_almost_equal(
    student_iso_inverse(student_image), student_point, 1e-8, 1e-10
)
student_standard_point = ot.Point([-0.4, 0.7])
ott.assert_almost_equal(
    student_iso_inverse(student_standard_point),
    reflected_point(
        student_base.getInverseIsoProbabilisticTransformation()(
            student_standard_point
        ),
        [0],
    ),
    1e-8,
    1e-10,
)

# Low degrees of freedom must not require a covariance lookup
student_low_nu_base = ot.StudentCopula(1.5, R2)
student_low_nu_empty = otexp.FlippedCopula(student_low_nu_base, [])
student_low_nu_flip = otexp.FlippedCopula(student_low_nu_base, [0])
assert (
    student_low_nu_flip.getStandardDistribution()
    == student_low_nu_base.getStandardDistribution()
)
for low_nu_point in ([0.25, 0.6], [0.8, 0.3]):
    ott.assert_almost_equal(
        student_low_nu_empty.computeCDF(low_nu_point),
        student_low_nu_base.computeCDF(low_nu_point),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        student_low_nu_flip.computeCDF(low_nu_point),
        low_nu_point[1]
        - student_low_nu_base.computeCDF(
            [1.0 - low_nu_point[0], low_nu_point[1]]
        ),
        1e-8,
        1e-10,
    )

block_base = ot.BlockIndependentCopula([ot.NormalCopula(R2), ot.NormalCopula(1)])
block_flip = otexp.FlippedCopula(block_base, [0, 2])
block_ref_R = ot.CorrelationMatrix(3)
block_ref_R[0, 1] = -R2[0, 1]
block_ref = ot.NormalCopula(block_ref_R)
for block_point in ([0.25, 0.6, 0.4], [0.8, 0.3, 0.7]):
    ott.assert_almost_equal(
        block_flip.computeCDF(block_point),
        block_ref.computeCDF(block_point),
        1e-8,
        1e-10,
    )
    ott.assert_almost_equal(
        block_flip.computeSurvivalFunction(block_point),
        block_ref.computeSurvivalFunction(block_point),
        1e-8,
        1e-10,
    )

with ott.assert_raises(RuntimeError):
    otexp.FlippedCopula(frank_base2, [0]).getShapeMatrix()

# --- Global validation ---
validation = ott.DistributionValidation(otexp.FlippedCopula(ot.FrankCopula(2.0), [0]))
validation.run()
validation3 = ott.DistributionValidation(cop3)
validation3.run()
