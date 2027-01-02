#! /usr/bin/env python

import math
import os

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# A file-backed Study needs a libxml2-enabled build
HAVE_LIBXML2 = ot.PlatformInfo.HasFeature("libxml2")

OPTIMIZATION = otexp.PushForwardDistribution.OPTIMIZATION
SAMPLING = otexp.PushForwardDistribution.SAMPLING
USER = otexp.PushForwardDistribution.USER


# Affine push-forward f: R^2 -> R^3
input_dimension = 2
output_dimension = 3
center = ot.Point([0.0, 0.0])
constant = ot.Point([1.0, -2.0, 0.5])
linear = ot.Matrix(output_dimension, input_dimension)
linear[0, 0] = 1.0
linear[0, 1] = 2.0
linear[1, 0] = 3.0
linear[1, 1] = -1.0
linear[2, 0] = -0.5
linear[2, 1] = 4.0
function = ot.LinearFunction(center, constant, linear)
antecedent = ot.JointDistribution([ot.Uniform(-1.0, 1.0), ot.Uniform(0.0, 2.0)])
distribution = otexp.PushForwardDistribution(function, antecedent)
distribution.setDescription(["y0", "y1", "y2"])
assert distribution.getRangeMode() == OPTIMIZATION

# Full identity marginal returns an equivalent push-forward
full_marginal = distribution.getMarginal([0, 1, 2])
assert full_marginal == distribution
assert full_marginal.getImplementation().getClassName() == "PushForwardDistribution"
full_marginal = full_marginal.getImplementation()
assert full_marginal.getRangeMode() == OPTIMIZATION
assert list(full_marginal.getDescription()) == ["y0", "y1", "y2"]

# Scalar and reordered multi-index marginals
mean_point = antecedent.getMean()
mean_full = function(mean_point)
lower_x = antecedent.getRange().getLowerBound()
upper_x = antecedent.getRange().getUpperBound()
lower_full = list(constant)
upper_full = list(constant)
for i in range(output_dimension):
    for j in range(input_dimension):
        value_0 = linear[i, j] * (lower_x[j] - center[j])
        value_1 = linear[i, j] * (upper_x[j] - center[j])
        lower_full[i] += min(value_0, value_1)
        upper_full[i] += max(value_0, value_1)
full_range = distribution.getRange()
ott.assert_almost_equal(full_range.getLowerBound(), lower_full, 1e-6, 1e-8)
ott.assert_almost_equal(full_range.getUpperBound(), upper_full, 1e-6, 1e-8)

marginal_0 = distribution.getMarginal(0)
assert marginal_0.getDimension() == 1
assert marginal_0.getImplementation().getClassName() == "PushForwardDistribution"
marginal_0 = marginal_0.getImplementation()
assert marginal_0.getAntecedent() == antecedent
assert marginal_0.getRangeMode() == OPTIMIZATION
assert list(marginal_0.getDescription()) == ["y0"]
assert marginal_0.getRange() == full_range.getMarginal(0)
point = ot.Point([0.25, 1.5])
ott.assert_almost_equal(marginal_0.getFunction()(point), [function(point)[0]], 1e-12, 1e-12)
assert marginal_0.getFunction().getInputDimension() == input_dimension
assert marginal_0.getFunction().getOutputDimension() == 1
assert marginal_0.getFunction().isLinear()
assert marginal_0.getFunction().isLinearlyDependent(0)
assert marginal_0.getFunction().isLinearlyDependent(1)
with ott.assert_raises(Exception):
    marginal_0.getFunction().isLinearlyDependent(2)
ott.assert_almost_equal(marginal_0.getMean(), [mean_full[0]], 1e-12, 1e-12)
expected_var_0 = (linear[0, 0] ** 2 + linear[0, 1] ** 2) / 3.0
ott.assert_almost_equal(marginal_0.getCovariance()[0, 0], expected_var_0, 1e-12, 1e-12)
# Intrinsic affine map R^2 -> R^3: the full PDF solves the linear preimage
# system directly through the SVD of the constant Jacobian
squared_jacobian = sum(linear[i, 0] ** 2 for i in range(output_dimension)) * sum(
    linear[i, 1] ** 2 for i in range(output_dimension)
) - sum(linear[i, 0] * linear[i, 1] for i in range(output_dimension)) ** 2
ott.assert_almost_equal(
    distribution.computePDF(mean_full),
    0.25 / math.sqrt(squared_jacobian),
    1e-12,
    1e-12,
)
off_image_point = ot.Point(mean_full)
off_image_point[2] += 0.1
assert distribution.computePDF(off_image_point) == 0.0
outside_support_point = function(ot.Point([2.0, 1.0]))
assert distribution.computePDF(outside_support_point) == 0.0
# Y0 = 1 + X0 + 2 X1 with independent uniforms: trapezoidal sum density
ott.assert_almost_equal(marginal_0.computePDF([0.5]), 0.0625, 1e-8, 1e-8)
ott.assert_almost_equal(marginal_0.computePDF([1.0]), 0.125, 1e-8, 1e-8)
ott.assert_almost_equal(marginal_0.computePDF([3.0]), 0.25, 1e-8, 1e-8)
ott.assert_almost_equal(marginal_0.computePDF([5.0]), 0.125, 1e-8, 1e-8)
ott.assert_almost_equal(marginal_0.computePDF([7.0]), 0.0, 1e-12, 1e-12)

marginal_20 = distribution.getMarginal([2, 0])
assert marginal_20.getDimension() == 2
assert marginal_20.getImplementation().getClassName() == "PushForwardDistribution"
marginal_20 = marginal_20.getImplementation()
assert list(marginal_20.getDescription()) == ["y2", "y0"]
assert marginal_20.getRange() == full_range.getMarginal([2, 0])
ott.assert_almost_equal(
    marginal_20.getFunction()(point),
    [function(point)[2], function(point)[0]],
    1e-12,
    1e-12,
)
assert marginal_20.getFunction().isLinear()
ott.assert_almost_equal(
    marginal_20.getMean(), [mean_full[2], mean_full[0]], 1e-12, 1e-12
)
covariance_20 = marginal_20.getCovariance()
ott.assert_almost_equal(
    covariance_20[0, 0], (linear[2, 0] ** 2 + linear[2, 1] ** 2) / 3.0, 1e-12, 1e-12
)
ott.assert_almost_equal(
    covariance_20[1, 1], (linear[0, 0] ** 2 + linear[0, 1] ** 2) / 3.0, 1e-12, 1e-12
)
ott.assert_almost_equal(
    covariance_20[0, 1],
    (linear[2, 0] * linear[0, 0] + linear[2, 1] * linear[0, 1]) / 3.0,
    1e-12,
    1e-12,
)
# The restricted map is invertible on the two-dimensional antecedent
ott.assert_almost_equal(
    marginal_20.computePDF(marginal_20.getFunction()(mean_point)),
    1.0 / (4.0 * 5.0),
    1e-7,
    1e-8,
)

# A marginal of a marginal keeps the restriction
marginal_of_marginal = marginal_20.getMarginal(1)
assert marginal_of_marginal.getDimension() == 1
assert marginal_of_marginal.getImplementation().getClassName() == "PushForwardDistribution"
marginal_of_marginal = marginal_of_marginal.getImplementation()
assert list(marginal_of_marginal.getDescription()) == ["y0"]
ott.assert_almost_equal(
    marginal_of_marginal.getMean(), marginal_0.getMean(), 1e-12, 1e-12
)
ott.assert_almost_equal(
    marginal_of_marginal.computePDF([3.0]), marginal_0.computePDF([3.0]), 1e-8, 1e-8
)

# Invalid indices are rejected
with ott.assert_raises(Exception):
    distribution.getMarginal(ot.Indices())
with ott.assert_raises(Exception):
    distribution.getMarginal([])
with ott.assert_raises(Exception):
    distribution.getMarginal([0, 0])
with ott.assert_raises(Exception):
    distribution.getMarginal([0, 3])
with ott.assert_raises(Exception):
    distribution.getMarginal(3)

# Range modes are preserved and the numerical ranges are sliced
sampling_distribution = otexp.PushForwardDistribution(function, antecedent)
sampling_distribution.setRangeMode(SAMPLING)
sampling_marginal = sampling_distribution.getMarginal([1, 2]).getImplementation()
assert sampling_marginal.getRangeMode() == SAMPLING
assert sampling_marginal.getRange() == sampling_distribution.getRange().getMarginal([1, 2])
sampling_marginal.setRangeMode(OPTIMIZATION)
assert sampling_marginal.getRangeMode() == OPTIMIZATION
ott.assert_almost_equal(
    sampling_marginal.getRange().getLowerBound(),
    full_range.getMarginal([1, 2]).getLowerBound(),
    1e-6,
    1e-8,
)
ott.assert_almost_equal(
    sampling_marginal.getRange().getUpperBound(),
    full_range.getMarginal([1, 2]).getUpperBound(),
    1e-6,
    1e-8,
)

user_range = ot.Interval([-5.0, -4.0, -3.0], [5.0, 4.0, 3.0])
user_distribution = otexp.PushForwardDistribution(function, antecedent)
user_distribution.setRange(user_range)
assert user_distribution.getRangeMode() == USER
user_marginal = user_distribution.getMarginal([2, 0]).getImplementation()
assert user_marginal.getRangeMode() == USER
assert user_marginal.getRange() == user_range.getMarginal([2, 0])
# Switching the mode away and back restores the sliced user range
user_marginal.setRangeMode(SAMPLING)
assert user_marginal.getRangeMode() == SAMPLING
user_marginal.setRangeMode(USER)
assert user_marginal.getRangeMode() == USER
assert user_marginal.getRange() == user_range.getMarginal([2, 0])
# The user range remains available after switching the parent to optimization
user_distribution.setRangeMode(OPTIMIZATION)
user_marginal_0 = user_distribution.getMarginal(0).getImplementation()
assert user_marginal_0.getRangeMode() == OPTIMIZATION
assert user_marginal_0.getRange() == user_distribution.getRange().getMarginal(0)
user_marginal_0.setRangeMode(USER)
assert user_marginal_0.getRangeMode() == USER
assert user_marginal_0.getRange() == user_range.getMarginal(0)

# Non-linear push-forward marginalizes the restricted feature
square_function = ot.SymbolicFunction(["x"], ["x^2", "x"])
square_distribution = otexp.PushForwardDistribution(
    square_function, ot.Uniform(0.0, 1.0)
)
square_marginal = square_distribution.getMarginal(0)
assert square_marginal.getImplementation().getClassName() == "PushForwardDistribution"
square_marginal = square_marginal.getImplementation()
assert square_marginal.getDimension() == 1
assert not square_marginal.getFunction().isLinear()
ott.assert_almost_equal(square_marginal.getMean(), [1.0 / 3.0], 1e-6, 1e-8)
ott.assert_almost_equal(square_marginal.computePDF([0.25]), 1.0, 1e-5, 1e-6)
ott.assert_almost_equal(
    square_marginal.computePDF([0.5]), 1.0 / (2.0 * math.sqrt(0.5)), 1e-5, 1e-6
)

# LinearEvaluation marginal preserves the linear evaluation metadata
linear_evaluation = ot.LinearEvaluation(center, constant, linear)
linear_evaluation.setInputDescription(["a", "b"])
linear_evaluation.setOutputDescription(["u", "v", "w"])
linear_evaluation.setCheckOutput(False)
assert linear_evaluation.isLinear()
assert linear_evaluation.isLinearlyDependent(0)
with ott.assert_raises(Exception):
    linear_evaluation.isLinearlyDependent(2)
restricted_evaluation = linear_evaluation.getMarginal([2, 0])
assert restricted_evaluation.getImplementation().getClassName() == "LinearEvaluation"
assert restricted_evaluation.isLinear()
assert restricted_evaluation.getOutputDimension() == 2
assert list(restricted_evaluation.getInputDescription()) == ["a", "b"]
assert list(restricted_evaluation.getOutputDescription()) == ["w", "u"]
assert not restricted_evaluation.getCheckOutput()
ott.assert_almost_equal(
    restricted_evaluation(point),
    [linear_evaluation(point)[2], linear_evaluation(point)[0]],
    1e-12,
    1e-12,
)
assert linear_evaluation.getMarginal([0, 1, 2]) == linear_evaluation
assert linear_evaluation.getMarginal(1).getImplementation().getClassName() == "LinearEvaluation"
with ott.assert_raises(Exception):
    linear_evaluation.getMarginal([0, 0])
with ott.assert_raises(Exception):
    linear_evaluation.getMarginal([0, 3])

# MarginalEvaluation forwards linearity and compares its content
marginal_evaluation = ot.MarginalEvaluation(linear_evaluation, [2, 0])
assert marginal_evaluation.getClassName() == "MarginalEvaluation"
assert marginal_evaluation.isLinear()
assert marginal_evaluation.isLinearlyDependent(0)
assert marginal_evaluation.isLinearlyDependent(1)
with ott.assert_raises(Exception):
    marginal_evaluation.isLinearlyDependent(2)
assert marginal_evaluation == ot.MarginalEvaluation(linear_evaluation, [2, 0])
assert marginal_evaluation != ot.MarginalEvaluation(linear_evaluation, [0, 2])
other_linear_evaluation = ot.LinearEvaluation(
    center, [0.0, 0.0, 0.0], linear
)
assert marginal_evaluation != ot.MarginalEvaluation(other_linear_evaluation, [2, 0])
nonlinear_evaluation = ot.SymbolicFunction(
    ["x0", "x1"], ["x0^2", "x1^2"]
).getEvaluation().getImplementation()
nonlinear_marginal = ot.MarginalEvaluation(nonlinear_evaluation, [0])
assert not nonlinear_marginal.isLinear()
assert not nonlinear_marginal.isLinearlyDependent(0)
assert not nonlinear_marginal.isLinearlyDependent(1)

# Nataf-derived evaluations keep their parameter accessors through a partial
# marginal, and equality compares their linear state rather than being always
# true
gamma = ot.TriangularMatrix(2)
gamma[0, 0] = 0.5
gamma[1, 1] = 0.25
nataf = ot.NatafEllipticalDistributionEvaluation([1.0, -2.0], gamma)
nataf_marginal = nataf.getMarginal([1]).getImplementation()
assert nataf_marginal.getClassName() == "MarginalEvaluation"
ott.assert_almost_equal(nataf_marginal.getParameter(), [1.0, -2.0, 2.0, 4.0])
ott.assert_almost_equal(
    nataf.getMarginal(0).getImplementation().getParameter(),
    [1.0, -2.0, 2.0, 4.0],
)
identity_gamma = ot.TriangularMatrix(2)
identity_gamma[0, 0] = 1.0
identity_gamma[1, 1] = 1.0
first_nataf = ot.NatafEllipticalDistributionEvaluation([0.0, 0.0], identity_gamma)
second_nataf = ot.NatafEllipticalDistributionEvaluation([1.0, 0.0], identity_gamma)
assert first_nataf != second_nataf
assert first_nataf == ot.NatafEllipticalDistributionEvaluation([0.0, 0.0], identity_gamma)
first_marginal = ot.MarginalEvaluation(first_nataf, [0])
second_marginal = ot.MarginalEvaluation(second_nataf, [0])
assert first_marginal != second_marginal
ott.assert_almost_equal(first_marginal([0.0, 0.0]), [0.0], 1e-12, 1e-12)
ott.assert_almost_equal(second_marginal([0.0, 0.0]), [-1.0], 1e-12, 1e-12)
inverse_gamma = ot.TriangularMatrix(2)
inverse_gamma[0, 0] = 1.0
inverse_gamma[1, 1] = 1.0
first_inverse = ot.InverseNatafEllipticalDistributionEvaluation([0.0, 0.0], inverse_gamma)
second_inverse = ot.InverseNatafEllipticalDistributionEvaluation([1.0, 0.0], inverse_gamma)
assert first_inverse != second_inverse
assert first_inverse == ot.InverseNatafEllipticalDistributionEvaluation([0.0, 0.0], inverse_gamma)
inverse_marginal = first_inverse.getMarginal([0]).getImplementation()
assert inverse_marginal.getClassName() == "MarginalEvaluation"
ott.assert_almost_equal(inverse_marginal.getParameter(), [0.0, 0.0, 1.0, 1.0])

# A stale user range whose dimension no longer matches the function is not
# sliced into the marginals
stale = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["x"]), ot.Uniform(0.0, 1.0)
)
stale.setRange(ot.Interval([0.0], [1.0]))
stale.setRangeMode(OPTIMIZATION)
stale.setFunction(ot.SymbolicFunction(["x"], ["x", "2.0 * x"]))
stale_marginal = stale.getMarginal([1]).getImplementation()
assert stale_marginal.getDimension() == 1
ott.assert_almost_equal(
    stale_marginal.getRange().getLowerBound(),
    [0.0],
    1e-8,
    1e-10,
)
ott.assert_almost_equal(
    stale_marginal.getRange().getUpperBound(),
    [2.0],
    1e-6,
    1e-8,
)

# MarginalGradient and MarginalHessian compare content and serialize indices
base_function = ot.SymbolicFunction(
    ["x0", "x1"], ["x0 + x1", "x0 * x1", "x0 - x1"]
)
other_function = ot.SymbolicFunction(
    ["x0", "x1"], ["x0 - x1", "x0 + x1", "x0 + 2.0 * x1"]
)
marginal_gradient = ot.MarginalGradient(
    base_function.getGradient().getImplementation(), [2, 0]
)
assert marginal_gradient == ot.MarginalGradient(
    base_function.getGradient().getImplementation(), [2, 0]
)
assert marginal_gradient != ot.MarginalGradient(
    base_function.getGradient().getImplementation(), [0, 2]
)
assert marginal_gradient != ot.MarginalGradient(
    other_function.getGradient().getImplementation(), [2, 0]
)
marginal_hessian = ot.MarginalHessian(
    base_function.getHessian().getImplementation(), [1, 2]
)
assert marginal_hessian == ot.MarginalHessian(
    base_function.getHessian().getImplementation(), [1, 2]
)
assert marginal_hessian != ot.MarginalHessian(
    base_function.getHessian().getImplementation(), [2, 1]
)
assert marginal_hessian != ot.MarginalHessian(
    other_function.getHessian().getImplementation(), [1, 2]
)

if HAVE_LIBXML2:
    study_file = "t_PushForwardDistribution_marginal_eval.xml"
    if os.path.exists(study_file):
        os.remove(study_file)
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(study_file))
    study.add("evaluation", marginal_evaluation)
    study.add("gradient", marginal_gradient)
    study.add("hessian", marginal_hessian)
    study.save()
    loaded_evaluation = ot.MarginalEvaluation()
    loaded_gradient = ot.MarginalGradient()
    loaded_hessian = ot.MarginalHessian()
    loaded_study = ot.Study()
    loaded_study.setStorageManager(ot.XMLStorageManager(study_file))
    loaded_study.load()
    loaded_study.fillObject("evaluation", loaded_evaluation)
    loaded_study.fillObject("gradient", loaded_gradient)
    loaded_study.fillObject("hessian", loaded_hessian)
    os.remove(study_file)
    assert list(loaded_evaluation.getIndices()) == [2, 0]
    ott.assert_almost_equal(
        loaded_evaluation(point), marginal_evaluation(point), 1e-12, 1e-12
    )
    assert list(loaded_gradient.getIndices()) == [2, 0]
    ott.assert_almost_equal(
        loaded_gradient.gradient(point), marginal_gradient.gradient(point), 1e-12, 1e-12
    )
    ott.assert_almost_equal(
        loaded_hessian.hessian(point), marginal_hessian.hessian(point), 1e-12, 1e-12
    )
    assert loaded_evaluation == marginal_evaluation
    assert loaded_gradient == marginal_gradient
    assert loaded_hessian == marginal_hessian

# Push-forward marginals serialize their restricted function and settings
if HAVE_LIBXML2:
    study_file = "t_PushForwardDistribution_marginal.xml"
    if os.path.exists(study_file):
        os.remove(study_file)
    study = ot.Study()
    study.setStorageManager(ot.XMLStorageManager(study_file))
    study.add("marginal", marginal_20)
    study.add("userMarginal", user_marginal)
    study.save()
    loaded_marginal = otexp.PushForwardDistribution()
    loaded_user_marginal = otexp.PushForwardDistribution()
    loaded_study = ot.Study()
    loaded_study.setStorageManager(ot.XMLStorageManager(study_file))
    loaded_study.load()
    loaded_study.fillObject("marginal", loaded_marginal)
    loaded_study.fillObject("userMarginal", loaded_user_marginal)
    os.remove(study_file)
    assert loaded_marginal.getDimension() == 2
    assert loaded_marginal.getClassName() == "PushForwardDistribution"
    assert list(loaded_marginal.getDescription()) == ["y2", "y0"]
    assert loaded_marginal.getAntecedent() == antecedent
    assert loaded_marginal.getRangeMode() == OPTIMIZATION
    assert loaded_marginal.getRange() == marginal_20.getRange()
    assert loaded_marginal.getFunction().isLinear()
    ott.assert_almost_equal(
        loaded_marginal.getFunction()(point),
        marginal_20.getFunction()(point),
        1e-12,
        1e-12,
    )
    ott.assert_almost_equal(
        loaded_marginal.computePDF(marginal_20.getFunction()(mean_point)),
        marginal_20.computePDF(marginal_20.getFunction()(mean_point)),
        1e-7,
        1e-8,
    )
    assert loaded_user_marginal.getRangeMode() == USER
    assert loaded_user_marginal.getRange() == user_range.getMarginal([2, 0])
    loaded_user_marginal.setRangeMode(OPTIMIZATION)
    assert loaded_user_marginal.getRangeMode() == OPTIMIZATION
