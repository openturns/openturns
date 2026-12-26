#! /usr/bin/env python

import math

import openturns as ot
import openturns.experimental as otexp
import openturns.testing as ott

ot.TESTPREAMBLE()

# Instantiate one distribution object
f = ot.SymbolicFunction(["x"], ["2.0 * x"])
antecedent = ot.Normal(0.0, 1.0)
distribution = otexp.PushForwardDistribution(f, antecedent)
print("Distribution ", repr(distribution))
print("Distribution ", distribution)

# Is this distribution elliptical ?
print("Elliptical = ", distribution.isElliptical())

# Is this distribution continuous ?
print("Continuous = ", distribution.isContinuous())

# Dimension of the distribution
print("Dimension = ", distribution.getDimension())
assert distribution.getDimension() == 1

# Test for realization of distribution
oneRealization = distribution.getRealization()
print("oneRealization=", oneRealization)
assert oneRealization.getDimension() == 1

# Test for sampling
size = 10000
oneSample = distribution.getSample(size)
print("oneSample first=", oneSample[0], " last=", oneSample[size - 1])

# The distribution of Y = 2X with X ~ Normal(0, 1) is Normal(0, 2)
reference = ot.Normal(0.0, 2.0)

# Compare the PDF against the closed form expression
for point in [-3.0, -1.0, 0.0, 1.0, 3.0]:
    pdf = distribution.computePDF([point])
    print(f"pdf(({point},))={pdf:.12g}")
    ott.assert_almost_equal(pdf, reference.computePDF([point]), 1e-4, 0.0)

# Log PDF consistency with PDF
x = 1.2
logpdf = distribution.computeLogPDF([x])
print(f"log pdf({x})= {logpdf:.12g}")
ott.assert_almost_equal(logpdf, math.log(distribution.computePDF([x])), 1e-4, 0.0)

# Range: the default optimization mode clips the unbounded antecedent support
# to a finite search box and flags both bounds as not proven finite
rangeValue = distribution.getRange()
print("range=", rangeValue)
assert rangeValue.getDimension() == 1
assert list(rangeValue.getFiniteLowerBound()) == [0]
assert list(rangeValue.getFiniteUpperBound()) == [0]
assert rangeValue.contains([0.0])
assert rangeValue.contains([50.0])
assert math.isfinite(rangeValue.getLowerBound()[0])
assert math.isfinite(rangeValue.getUpperBound()[0])

# Affine moments are analytical, not Monte-Carlo estimates: for Y = 2 X
# with X ~ Normal(0, 1), the mean is 0 and the standard deviation is 2
mean = distribution.getMean()
print("mean=", mean)
ott.assert_almost_equal(mean, reference.getMean(), 1e-14, 1e-14)
standardDeviation = distribution.getStandardDeviation()
print("standard deviation=", standardDeviation)
ott.assert_almost_equal(
    standardDeviation, reference.getStandardDeviation(), 1e-14, 1e-14
)

# Goodness of fit of a sample against the reference distribution
fittingResult = ot.FittingTest.Kolmogorov(oneSample, reference)
print("Kolmogorov p-value= %.12g" % fittingResult.getPValue())
assert fittingResult.getPValue() > 0.05

# Parameters delegation to the antecedent
parameters = distribution.getParametersCollection()
print("parameters=", parameters)
assert parameters.getSize() == 1
assert parameters[0].getDimension() == 2
assert (
    distribution.getParameterDescription()
    == ot.Normal(0.0, 1.0).getParameterDescription()
)
ott.assert_almost_equal(distribution.getParameter(), [0.0, 1.0], 1e-12, 0.0)
# Setting a parameter of the antecedent changes the pushed-forward distribution:
# X ~ N(0, 4) pushed through f(x) = 2x gives Y ~ N(0, 16)
distribution.setParameter([0.0, 2.0])
assert distribution.getAntecedent() == ot.Normal(0.0, 2.0)
ott.assert_almost_equal(
    distribution.computePDF([0.0]), 1.0 / (4.0 * math.sqrt(2.0 * math.pi)), 1e-4, 0.0
)
distribution.setParametersCollection(parameters)
assert distribution.getAntecedent() == ot.Normal(0.0, 1.0)

# Identity function: the distribution is the same as the antecedent
fIdentity = ot.SymbolicFunction(["x"], ["x"])
identityDistribution = otexp.PushForwardDistribution(fIdentity, ot.Normal(0.0, 1.0))
ott.assert_almost_equal(
    identityDistribution.computePDF([0.5]), ot.Normal(0.0, 1.0).computePDF([0.5])
)

# Non-injective function: Y = X^2 with X ~ Normal(0, 1).
# The preimage of y > 0 is +/-sqrt(y), so that
# pdf(y) = phi(sqrt(y)) / sqrt(y)
squareFunction = ot.SymbolicFunction(["x"], ["x^2"])
squareDistribution = otexp.PushForwardDistribution(squareFunction, ot.Normal(0.0, 1.0))
for y, value in [
    (1.0, 0.24197072451914337),
    (0.25, 0.7041306535285990),
    (4.0, 0.02699548325659403),
]:
    pdf = squareDistribution.computePDF([y])
    print(f"square pdf({y})={pdf:.12g}")
    ott.assert_almost_equal(pdf, value, 1e-4, 0.0)
# Points outside the image have a zero density
ott.assert_almost_equal(squareDistribution.computePDF([-1.0]), 0.0, 0.0, 1e-12)
# Y = X^2 with X ~ Normal(0, 1) has mean 1 and variance E[X^4] - 1 = 2.
# The moments are deterministic quadrature, not Monte-Carlo estimates
ott.assert_almost_equal(squareDistribution.getMean(), [1.0], 1e-8, 1e-12)
ott.assert_almost_equal(
    squareDistribution.getCovariance(), ot.CovarianceMatrix(1, [2.0]), 1e-8, 1e-12
)

# Non-injective function on a finite support: Y = X^2 with
# X ~ Uniform(-1, 1), so that pdf(y) = 1 / (2 sqrt(y))
boundedSquareDistribution = otexp.PushForwardDistribution(
    squareFunction, ot.Uniform(-1.0, 1.0)
)
ott.assert_almost_equal(boundedSquareDistribution.computePDF([0.25]), 1.0, 1e-4, 0.0)
ott.assert_almost_equal(boundedSquareDistribution.computePDF([-0.5]), 0.0, 0.0, 1e-12)

# Non-injective oscillating function: Y = sin(X) with X ~ Uniform(0, 2 pi).
# The preimages of 0.5 are pi/6 and 5 pi/6, both with |cos| = sqrt(3)/2,
# so that pdf(0.5) = 2 / (pi sqrt(3))
sineFunction = ot.SymbolicFunction(["x"], ["sin(x)"])
sineDistribution = otexp.PushForwardDistribution(
    sineFunction, ot.Uniform(0.0, 2.0 * math.pi)
)
sinePdf = 2.0 / (math.pi * math.sqrt(3.0))
ott.assert_almost_equal(sineDistribution.computePDF([0.5]), sinePdf, 1e-4, 0.0)
ott.assert_almost_equal(sineDistribution.computePDF([-0.5]), sinePdf, 1e-4, 0.0)
ott.assert_almost_equal(sineDistribution.computePDF([1.5]), 0.0, 0.0, 1e-12)

# Square case in dimension 2: Y = (X0^2, X1^2) with X ~ Normal(2).
# The preimages of (1, 1) are (+/-1, +/-1), each with |det(J)| = 4,
# so that pdf(1, 1) = phi(1)^2
square2Function = ot.SymbolicFunction(["x0", "x1"], ["x0^2", "x1^2"])
square2Distribution = otexp.PushForwardDistribution(square2Function, ot.Normal(2))
ott.assert_almost_equal(
    square2Distribution.computePDF([1.0, 1.0]),
    ot.Normal(0.0, 1.0).computePDF([1.0]) ** 2,
    1e-4,
    0.0,
)
ott.assert_almost_equal(square2Distribution.computePDF([-1.0, 1.0]), 0.0, 0.0, 1e-6)

# Bounded support: Y = 2X with X ~ Uniform(-1, 1) is Uniform(-2, 2)
uniformDistribution = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x"], ["2.0 * x"]), ot.Uniform(-1.0, 1.0)
)
ott.assert_almost_equal(uniformDistribution.computePDF([0.5]), 0.25, 1e-4, 0.0)
# Points outside the support have a zero density
ott.assert_almost_equal(uniformDistribution.computePDF([3.0]), 0.0, 0.0, 1e-12)
ott.assert_almost_equal(uniformDistribution.computePDF([-3.0]), 0.0, 0.0, 1e-12)

# Affine square map: the constant Jacobian is solved directly by a full SVD.
# The non-zero center and shift check that the preimage uses f(mean), not the
# raw linear term.
affineSquareMatrix = ot.Matrix([[2.0, 1.0], [1.0, 3.0]])
affineSquareFunction = ot.LinearFunction(
    ot.Point([1.0, -1.0]), ot.Point([0.5, -0.25]), affineSquareMatrix
)
affineSquareAntecedent = ot.JointDistribution(
    [ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)]
)
affineSquareDistribution = otexp.PushForwardDistribution(
    affineSquareFunction, affineSquareAntecedent
)
affinePreimage = ot.Point([0.2, -0.4])
ott.assert_almost_equal(
    affineSquareDistribution.computePDF(affineSquareFunction(affinePreimage)),
    affineSquareAntecedent.computePDF(affinePreimage) / 5.0,
    1e-12,
    1e-12,
)
assert (
    affineSquareDistribution.computePDF(affineSquareFunction(ot.Point([2.0, 0.0])))
    == 0.0
)

# Affine intrinsic map R^2 -> R^3: the overdetermined preimage system is solved
# by the same SVD, the residual rejects points outside the image, and the
# product of singular values gives sqrt(det(J^T J))
affineIntrinsicMatrix = ot.Matrix(3, 2)
affineIntrinsicMatrix[0, 0] = 1.0
affineIntrinsicMatrix[0, 1] = 2.0
affineIntrinsicMatrix[1, 0] = 3.0
affineIntrinsicMatrix[1, 1] = -1.0
affineIntrinsicMatrix[2, 0] = -0.5
affineIntrinsicMatrix[2, 1] = 4.0
affineIntrinsicFunction = ot.LinearFunction(
    ot.Point(2), ot.Point([1.0, -2.0, 0.5]), affineIntrinsicMatrix
)
affineIntrinsicAntecedent = ot.JointDistribution(
    [ot.Uniform(-1.0, 1.0), ot.Uniform(0.0, 2.0)]
)
affineIntrinsicDistribution = otexp.PushForwardDistribution(
    affineIntrinsicFunction, affineIntrinsicAntecedent
)
affineIntrinsicPreimage = ot.Point([0.2, 1.3])
affineIntrinsicPoint = affineIntrinsicFunction(affineIntrinsicPreimage)
expectedIntrinsicPDF = affineIntrinsicAntecedent.computePDF(
    affineIntrinsicPreimage
) / math.sqrt(206.25)
ott.assert_almost_equal(
    affineIntrinsicDistribution.computePDF(affineIntrinsicPoint),
    expectedIntrinsicPDF,
    1e-12,
    1e-12,
)
affineOffImagePoint = ot.Point(affineIntrinsicPoint)
affineOffImagePoint[2] += 0.1
assert affineIntrinsicDistribution.computePDF(affineOffImagePoint) == 0.0
assert (
    affineIntrinsicDistribution.computePDF(
        affineIntrinsicFunction(ot.Point([2.0, 1.0]))
    )
    == 0.0
)

# Rank deficient affine square map: the image is a line, the density is
# singular where the fibre meets the support and zero elsewhere
singularSquareMatrix = ot.Matrix([[1.0, 1.0], [0.0, 0.0]])
singularSquareFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), singularSquareMatrix
)
singularSquareDistribution = otexp.PushForwardDistribution(
    singularSquareFunction,
    ot.JointDistribution([ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)]),
)
assert singularSquareDistribution.computePDF([0.5, 0.0]) == math.inf
assert singularSquareDistribution.computePDF([0.5, 1.0]) == 0.0
assert singularSquareDistribution.computePDF([3.0, 0.0]) == 0.0

# Rank deficient affine intrinsic map R^2 -> R^3
singularIntrinsicMatrix = ot.Matrix(3, 2)
singularIntrinsicMatrix[0, 0] = 1.0
singularIntrinsicMatrix[1, 0] = 1.0
singularIntrinsicFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(3), singularIntrinsicMatrix
)
singularIntrinsicDistribution = otexp.PushForwardDistribution(
    singularIntrinsicFunction,
    ot.JointDistribution([ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)]),
)
assert singularIntrinsicDistribution.computePDF([0.5, 0.5, 0.0]) == math.inf
assert singularIntrinsicDistribution.computePDF([0.5, 0.5, 0.1]) == 0.0
assert singularIntrinsicDistribution.computePDF([2.0, 2.0, 0.0]) == 0.0

# The rank detection equilibrates the Jacobian coordinates so a nonzero
# coordinate scaling is not mistaken for an exact rank deficiency
unitSquareAntecedent = ot.JointDistribution(
    [ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)]
)
# LinearFunction carries an exact Jacobian: SymbolicFunction finite
# differences would round both 1e-20 entries down to zero.
scaledSquareMatrix = ot.Matrix([[1.0, 0.0], [0.0, 1e-20]])
scaledSquareFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), scaledSquareMatrix
)
scaledSquareDistribution = otexp.PushForwardDistribution(
    scaledSquareFunction, unitSquareAntecedent
)
ott.assert_almost_equal(
    scaledSquareDistribution.computePDF([0.0, 0.0]), 2.5e19, 1e-10, 0.0
)
scaledCoupledSquareMatrix = ot.Matrix([[1.0, 0.0], [1.0, 1e-20]])
scaledCoupledSquareFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), scaledCoupledSquareMatrix
)
scaledCoupledSquareDistribution = otexp.PushForwardDistribution(
    scaledCoupledSquareFunction, unitSquareAntecedent
)
ott.assert_almost_equal(
    scaledCoupledSquareDistribution.computePDF([0.0, 0.0]), 2.5e19, 1e-10, 0.0
)
scaledCoAreaMatrix = ot.Matrix(2, 3)
scaledCoAreaMatrix[0, 0] = 1.0
scaledCoAreaMatrix[1, 1] = 1e-20
scaledCoAreaFunction = ot.LinearFunction(
    ot.Point(3), ot.Point(2), scaledCoAreaMatrix
)
scaledCoAreaDistribution = otexp.PushForwardDistribution(
    scaledCoAreaFunction,
    ot.JointDistribution(
        [ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0, 1.0)]
    ),
)
ott.assert_almost_equal(
    scaledCoAreaDistribution.computePDF([0.0, 0.0]), 2.5e19, 1e-8, 0.0
)

# Coordinate scales whose row product overflows Scalar while the compensated
# determinant 2e306 remains finite must still yield the finite density
extremeMatrix = ot.Matrix([[1.0e160, 1.0e160], [1.0e146, -1.0e146]])
extremeFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), extremeMatrix
)
extremeDistribution = otexp.PushForwardDistribution(
    extremeFunction, unitSquareAntecedent
)
ott.assert_almost_equal(
    extremeDistribution.computePDF([0.0, 0.0]), 1.25e-307, 1e-10, 0.0
)

# Rank deficient map whose fibre crosses a gap between two mixture components
# carries no antecedent mass there, while a fibre crossing a component does
mixtureX = ot.Mixture([ot.Uniform(-2.0, -1.0), ot.Uniform(1.0, 2.0)])
mixtureAntecedent = ot.JointDistribution([mixtureX, ot.Uniform(0.0, 1.0)])
projectionMatrix = ot.Matrix(2, 2)
projectionMatrix[0, 0] = 1.0
projectionFunction = ot.LinearFunction(ot.Point(2), ot.Point(2), projectionMatrix)
mixtureProjection = otexp.PushForwardDistribution(
    projectionFunction, mixtureAntecedent
)
assert mixtureProjection.computePDF([0.0, 0.0]) == 0.0
assert mixtureProjection.computePDF([1.5, 0.0]) == math.inf

# A truncated mixture keeps its internal gap inside the truncated range
truncatedMixtureX = ot.TruncatedDistribution(mixtureX, ot.Interval([-2.0], [2.0]))
truncatedMixtureAntecedent = ot.JointDistribution(
    [truncatedMixtureX, ot.Uniform(-1.0, 1.0)]
)
truncatedMixtureProjection = otexp.PushForwardDistribution(
    projectionFunction, truncatedMixtureAntecedent
)
assert truncatedMixtureProjection.computePDF([0.0, 0.0]) == 0.0
assert truncatedMixtureProjection.computePDF([1.5, 0.0]) == math.inf

# Rank deficient intrinsic map on a three dimensional antecedent: the fibre is
# a two dimensional plane, and a hole along it also gives a zero density
mixtureAntecedent3 = ot.JointDistribution(
    [mixtureX, ot.Uniform(0.0, 1.0), ot.Uniform(0.0, 1.0)]
)
mixtureIntrinsicMatrix = ot.Matrix(2, 3)
mixtureIntrinsicMatrix[0, 0] = 1.0
mixtureIntrinsicFunction = ot.LinearFunction(
    ot.Point(3), ot.Point(2), mixtureIntrinsicMatrix
)
mixtureIntrinsic = otexp.PushForwardDistribution(
    mixtureIntrinsicFunction, mixtureAntecedent3
)
assert mixtureIntrinsic.computePDF([0.0, 0.0]) == 0.0
assert mixtureIntrinsic.computePDF([1.5, 0.0]) == math.inf

# A zero-height histogram bin belongs to the range but carries no density: a
# fibre lying entirely in that bin must not be reported as singular
histogramAntecedent = ot.JointDistribution(
    [ot.Histogram(0.0, [1.0, 1.0, 1.0], [1.0, 0.0, 1.0]), ot.Uniform(0.0, 1.0)]
)
histogramFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), ot.Matrix([[1.0, 0.0], [1.0, 0.0]])
)
histogramDistribution = otexp.PushForwardDistribution(
    histogramFunction, histogramAntecedent
)
assert histogramDistribution.computePDF([1.5, 1.5]) == 0.0
assert histogramDistribution.computePDF([0.5, 0.5]) == math.inf

# Accumulating bin widths from zero keeps a positive-width support interval
# when the origin is large enough that adding unit widths rounds back to it
largeHistogram = ot.Histogram(1.0e16, [1.0] * 10, [1.0] * 10)
largeHistogramAntecedent = ot.JointDistribution([largeHistogram, ot.Uniform(0.0, 1.0)])
largeHistogramFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), ot.Matrix([[0.0, 1.0], [0.0, 1.0]])
)
largeHistogramDistribution = otexp.PushForwardDistribution(
    largeHistogramFunction, largeHistogramAntecedent
)
assert largeHistogramDistribution.computePDF([0.5, 0.5]) == math.inf

# Boundary-only fibre contact carries no mass: the fibre lies on the shared
# vertex of two uniform squares, where the PDF is positive but the fibre length
# inside either support is zero
boundaryMixture = ot.Mixture(
    [
        ot.JointDistribution([ot.Uniform(-1.0, 0.0), ot.Uniform(-1.0, 0.0)]),
        ot.JointDistribution([ot.Uniform(0.0, 1.0), ot.Uniform(0.0, 1.0)]),
    ]
)
boundaryFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), ot.Matrix([[1.0, 1.0], [0.0, 0.0]])
)
boundaryDistribution = otexp.PushForwardDistribution(
    boundaryFunction, boundaryMixture
)
assert boundaryDistribution.computePDF([0.0, 0.0]) == 0.0
assert boundaryDistribution.computePDF([0.5, 0.0]) == math.inf

# Narrow interior mixture component with vanishing densities at the support
# breakpoints: the fibre carries mass even though fixed quadrature nodes miss it
narrowMixture = ot.Mixture(
    [
        ot.Triangular(-1000.0, -999.5, -999.0),
        ot.Uniform(0.3, 0.31),
        ot.Triangular(999.0, 999.5, 1000.0),
    ]
)
narrowFunction = ot.LinearFunction(
    ot.Point(3), ot.Point(2), ot.Matrix([[1.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
)
narrowAntecedent = ot.JointDistribution(
    [ot.Uniform(-1.0, 1.0), narrowMixture, ot.Uniform(-1.0, 1.0)]
)
narrowDistribution = otexp.PushForwardDistribution(
    narrowFunction, narrowAntecedent
)
assert narrowDistribution.computePDF([0.5, 0.0]) == math.inf
assert narrowDistribution.computePDF([1.5, 0.0]) == 0.0

# Huge support ranges must not scale the strict-slack test of a constant
# coordinate: the coordinate is strictly inside its uniform support
wideUniformFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), ot.Matrix([[1.0, 0.0], [0.0, 0.0]])
)
wideUniform = otexp.PushForwardDistribution(
    wideUniformFunction,
    ot.JointDistribution([ot.Uniform(-1.0, 1.0), ot.Uniform(-1.0e12, 1.0e12)]),
)
assert wideUniform.computePDF([0.0, 0.0]) == math.inf

# Near-zero-normal constraint on a huge range also has positive slack
nearZeroNormalFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), ot.Matrix([[1.0, -1.0e-13], [1.0, -1.0e-13]])
)
nearZeroNormal = otexp.PushForwardDistribution(
    nearZeroNormalFunction,
    ot.JointDistribution([ot.Uniform(0.0, 1.0e13), ot.Uniform(-1.0, 1.0)]),
)
assert nearZeroNormal.computePDF([1.0e13 - 5.0, 1.0e13 - 5.0]) == math.inf

# The generic support box of a Dirichlet antecedent contains points outside
# the simplex: the fibre x0 + x1 = 1.5 carries no mass even though it meets the
# open range box, while x0 + x1 = 0.5 crosses the simplex
dirichletFunction = ot.LinearFunction(
    ot.Point(3), ot.Point(2), ot.Matrix([[1.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
)
dirichlet = otexp.PushForwardDistribution(
    dirichletFunction, ot.Dirichlet([1.0, 1.0, 1.0, 1.0])
)
assert dirichlet.computePDF([1.5, 0.0]) == 0.0
assert dirichlet.computePDF([0.5, 0.0]) == math.inf

# Rank zero affine map in dimension one
zeroAffineFunction = ot.LinearFunction(
    ot.Point(1), ot.Point(1), ot.Matrix(1, 1, [0.0])
)
zeroAffineDistribution = otexp.PushForwardDistribution(
    zeroAffineFunction, ot.Uniform(-1.0, 1.0)
)
assert zeroAffineDistribution.computePDF([0.0]) == math.inf
assert zeroAffineDistribution.computePDF([1.0]) == 0.0

# Rank zero affine map on a mixture with components far from the origin: the
# initial quadrature nodes all fall in the gap, but the fibre still carries the
# whole mass through its support endpoints and breakpoints
farMixture = ot.Mixture([ot.Uniform(-1001.0, -1000.0), ot.Uniform(1000.0, 1001.0)])
farZeroFunction = ot.LinearFunction(
    ot.Point(1), ot.Point(1), ot.Matrix(1, 1, [0.0])
)
farZeroDistribution = otexp.PushForwardDistribution(farZeroFunction, farMixture)
assert farZeroDistribution.computePDF([0.0]) == math.inf
assert farZeroDistribution.computePDF([1.0]) == 0.0

# Rank zero affine map in two dimensions on a mixture: the fibre is the whole
# plane and positive-density witnesses are taken in the support box
farZeroSurfaceFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(1), ot.Matrix(1, 2)
)
farZeroSurfaceDistribution = otexp.PushForwardDistribution(
    farZeroSurfaceFunction,
    ot.JointDistribution([farMixture, ot.Uniform(0.0, 1.0)]),
)
assert farZeroSurfaceDistribution.computePDF([0.0]) == math.inf
assert farZeroSurfaceDistribution.computePDF([1.0]) == 0.0

# A singular fibre at x1 = 10 lies outside the quantile-clipped search box of a
# two dimensional normal antecedent, but the normal support is unbounded and
# the fibre carries positive density
normalProjectionMatrix = ot.Matrix(2, 2)
normalProjectionMatrix[0, 0] = 1.0
normalProjectionFunction = ot.LinearFunction(
    ot.Point(2), ot.Point(2), normalProjectionMatrix
)
normalProjection = otexp.PushForwardDistribution(
    normalProjectionFunction, ot.Normal(2)
)
assert normalProjection.computePDF([10.0, 0.0]) == math.inf
assert normalProjection.computePDF([10.0, 1.0]) == 0.0

# Accessors
fPrime = ot.SymbolicFunction(["x"], ["3.0 * x"])
distribution.setFunction(fPrime)
assert distribution.getFunction() == fPrime
distribution.setAntecedent(ot.Normal(0.0, 1.0))
assert distribution.getAntecedent() == ot.Normal(0.0, 1.0)

# Intrinsic case: p > n with f(x) = (x, x) and X ~ Normal(0, 1).
# The image is the diagonal of R^2 and the density with respect to the
# measure induced on it is f_X(y) / sqrt(2)
diagonalFunction = ot.SymbolicFunction(["x"], ["x", "x"])
diagonalDistribution = otexp.PushForwardDistribution(
    diagonalFunction, ot.Normal(0.0, 1.0)
)
print("Dimension = ", diagonalDistribution.getDimension())
assert diagonalDistribution.getDimension() == 2
print("diagonal pdf(0, 0)=", diagonalDistribution.computePDF([0.0, 0.0]))
ott.assert_almost_equal(
    diagonalDistribution.computePDF([0.0, 0.0]),
    ot.Normal(0.0, 1.0).computePDF([0.0]) / (2.0**0.5),
    1e-4,
    0.0,
)
print("diagonal pdf(1, 1)=", diagonalDistribution.computePDF([1.0, 1.0]))
ott.assert_almost_equal(
    diagonalDistribution.computePDF([1.0, 1.0]),
    ot.Normal(0.0, 1.0).computePDF([1.0]) / (2.0**0.5),
    1e-4,
    0.0,
)
# Points outside the image have a zero density
ott.assert_almost_equal(diagonalDistribution.computePDF([0.0, 1.0]), 0.0, 0.0, 1e-6)

# Default constructor and setters
defaultDistribution = otexp.PushForwardDistribution()
defaultDistribution.setFunction(ot.SymbolicFunction(["x"], ["2.0 * x"]))
defaultDistribution.setAntecedent(ot.Normal(0.0, 1.0))
ott.assert_almost_equal(
    defaultDistribution.computePDF([0.0]), ot.Normal(0.0, 2.0).computePDF([0.0])
)

# Solver accessors
leastSquaresSolver = ot.LeastSquaresEquationsSolver(1.0e-5, 1.0e-5, 1.0e-5, 100)
defaultDistribution.setSolver(leastSquaresSolver)
assert defaultDistribution.getSolver() == leastSquaresSolver
ott.assert_almost_equal(
    defaultDistribution.computePDF([0.0]), ot.Normal(0.0, 2.0).computePDF([0.0])
)

# The co-area case p < n: the fibre f(u) = point is a continuum and the
# density is the integral of the antecedent density along it, divided by the
# p-dimensional Jacobian, i.e. the product of the singular values of the
# p x n Jacobian matrix. The push-forward of the standard normal by the
# projection onto its first coordinates is exactly a normal marginal, which
# an independent distribution object provides as a reference
projection = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0", "x1"])
coArea = otexp.PushForwardDistribution(projection, ot.Normal(3))
marginal = ot.Normal(3).getMarginal([0, 1])
for y in [[0.0, 0.0], [1.0, -0.5], [-1.3, 0.7]]:
    pdf = coArea.computePDF(y)
    print(f"coArea pdf({y})={pdf:.12g}")
    ott.assert_almost_equal(pdf, ot.Normal(2).computePDF(y), 1e-13, 1e-16)
    ott.assert_almost_equal(pdf, marginal.computePDF(y), 1e-13, 1e-16)
ott.assert_almost_equal(coArea.getMean(), [0.0, 0.0], 1e-14, 1e-14)
ott.assert_almost_equal(coArea.getCovariance(), ot.CovarianceMatrix(2), 1e-14, 1e-14)
assert coArea.getDimension() == 2

# The same in dimension four, to exercise the kernel extraction on a wider
# Jacobian matrix
projection4 = ot.SymbolicFunction(["x0", "x1", "x2", "x3"], ["x0", "x1", "x2"])
coArea4 = otexp.PushForwardDistribution(projection4, ot.Normal(4))
ott.assert_almost_equal(
    coArea4.computePDF([0.4, -0.9, 1.2]),
    ot.Normal(3).computePDF([0.4, -0.9, 1.2]),
    1e-13,
    1e-16,
)

# A non orthogonal linear map: Y = A X is Normal(0, A A^T), so the reference
# does not rely on the co-area formula at all. The Jacobian is sqrt(det(A A^T))
# = sqrt(19), a factor the density is divided by
aMatrix = ot.Matrix([[1.0, 1.0, 0.0], [1.0, 2.0, 3.0]])
linear = ot.LinearFunction(ot.Point(3), ot.Point(2), aMatrix)
linearCoArea = otexp.PushForwardDistribution(linear, ot.Normal(3))
covariance = ot.CovarianceMatrix([[2.0, 3.0], [3.0, 14.0]])
linearReference = ot.Normal(ot.Point(2), covariance)
for y in [[0.0, 0.0], [0.8, -1.1]]:
    pdf = linearCoArea.computePDF(y)
    print(f"linearCoArea pdf({y})={pdf:.12g}")
    ott.assert_almost_equal(pdf, linearReference.computePDF(y), 1e-13, 1e-16)
ott.assert_almost_equal(linearCoArea.getMean(), linearReference.getMean(), 1e-14, 1e-14)
ott.assert_almost_equal(
    linearCoArea.getCovariance(), linearReference.getCovariance(), 1e-14, 1e-14
)

# A heavy tailed antecedent: the extension of the fibre beyond the search box
# stops as soon as the integrand is negligible there, so that the density is
# not diluted by integrating a long interval where the quadrature would miss
# the bulk of the mass
student = ot.Student(4.0)
studentCoArea = otexp.PushForwardDistribution(
    projection, ot.JointDistribution([student] * 3)
)
for y in [[0.0, 0.0], [1.0, -0.5]]:
    pdf = studentCoArea.computePDF(y)
    print(f"studentCoArea pdf({y})={pdf:.12g}")
    reference = student.computePDF(y[0]) * student.computePDF(y[1])
    ott.assert_almost_equal(pdf, reference, 1e-12, 1e-16)

# A bounded antecedent: the image of the box is uniform on the projected box,
# the density jumping at the bounds of its support
box = ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 3)
boxCoArea = otexp.PushForwardDistribution(projection, box)
for y in [[0.0, 0.0], [0.3, -0.4], [0.99, 0.99]]:
    ott.assert_almost_equal(boxCoArea.computePDF(y), 0.25, 1e-13, 1e-16)
# A point outside the image of the box has an empty fibre, hence a zero density
assert boxCoArea.computePDF([1.7, 0.0]) == 0.0
assert boxCoArea.computePDF([0.0, -1.5]) == 0.0

# Multidimensional fibres (n - p >= 2): the fibre is a polytope obtained by
# intersecting the affine fibre with the search box, and its nested interval
# description is built from the exact projections of the polytope. The
# reference densities below come from independent distribution objects, not
# from the co-area formula.

# d = 2 with a bounded support: Y = X0 + X1 + X2 with independent
# Uniform(-1, 1) components
uniformSumFunction = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0 + x1 + x2"])
uniformSumDistribution = otexp.PushForwardDistribution(
    uniformSumFunction, ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 3)
)
uniformSumReference = ot.LinearCombinationDistribution(
    [ot.Uniform(-1.0, 1.0)] * 3, [1.0, 1.0, 1.0]
)
for y in [0.0, 0.5, 1.0]:
    pdf = uniformSumDistribution.computePDF([y])
    print(f"uniformSum pdf({y})={pdf:.12g}")
    ott.assert_almost_equal(pdf, uniformSumReference.computePDF([y]), 1e-12, 1e-15)
# The fibre is empty outside the support of the sum
assert uniformSumDistribution.computePDF([4.0]) == 0.0

# d = 2 with a heavy tailed support: the projection of three independent
# Student(4) variables on their first coordinate is a Student(4) variable,
# whatever the two free coordinates
studentProjection = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0"])
# The default co-area error is needlessly tight here: 1e-10 keeps a validated
# 100x margin on the assertion below at a fraction of the cost
previousMaximumError = ot.ResourceMap.GetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CoAreaMaximumError", 1e-10)
studentProjectionDistribution = otexp.PushForwardDistribution(
    studentProjection, ot.JointDistribution([student] * 3)
)
pdf = studentProjectionDistribution.computePDF([2.0])
ot.ResourceMap.SetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError", previousMaximumError
)
print(f"studentProjection pdf(2)={pdf:.12g}")
ott.assert_almost_equal(pdf, student.computePDF([2.0]), 1e-6, 0.0)

# d = 2 with a rotated kernel: the sum of two independent Student(4)
# variables, the third coordinate being free
studentSumFunction = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0 + x1"])
# Same relaxation as above: validated 1000x margin on the assertion below
previousMaximumError = ot.ResourceMap.GetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CoAreaMaximumError", 1e-10)
studentSumDistribution = otexp.PushForwardDistribution(
    studentSumFunction, ot.JointDistribution([student] * 3)
)
studentSumReference = ot.LinearCombinationDistribution([student, student], [1.0, 1.0])
pdf = studentSumDistribution.computePDF([1.0])
ot.ResourceMap.SetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError", previousMaximumError
)
print(f"studentSum pdf(1)={pdf:.12g}")
ott.assert_almost_equal(pdf, studentSumReference.computePDF([1.0]), 1e-6, 0.0)

# d = 2 with a non axis aligned kernel: Y = X0 + 2 X1 + 3 X2 with independent
# standard normal components is Normal(0, sqrt(14))
weightedSum = ot.LinearFunction(
    ot.Point(3), ot.Point(1), ot.Matrix(1, 3, [1.0, 2.0, 3.0])
)
weightedSumDistribution = otexp.PushForwardDistribution(weightedSum, ot.Normal(3))
pdf = weightedSumDistribution.computePDF([0.5])
print(f"weightedSum pdf(0.5)={pdf:.12g}")
ott.assert_almost_equal(
    pdf, ot.Normal(0.0, math.sqrt(14.0)).computePDF([0.5]), 1e-10, 1e-15
)

# d = 2 with a two dimensional image and a non orthogonal Jacobian:
# Y = (X0 + X1, X1 + X2) with X ~ Normal(4) is Normal(0, A A^T)
linearMatrix = ot.Matrix(2, 4, [1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0])
linearFunction = ot.LinearFunction(ot.Point(4), ot.Point(2), linearMatrix)
linearDistribution = otexp.PushForwardDistribution(linearFunction, ot.Normal(4))
linearReference = ot.Normal(ot.Point(2), ot.CovarianceMatrix([[2.0, 1.0], [1.0, 2.0]]))
for y in [[0.0, 0.0], [0.5, -0.7]]:
    pdf = linearDistribution.computePDF(y)
    print(f"linear4 pdf({y})={pdf:.12g}")
    ott.assert_almost_equal(pdf, linearReference.computePDF(y), 1e-10, 1e-15)

# d = 3: the mean of four independent normal variables is Normal(0, 1/2)
meanFourFunction = ot.SymbolicFunction(
    ["x0", "x1", "x2", "x3"], ["0.25 * (x0 + x1 + x2 + x3)"]
)
meanFourDistribution = otexp.PushForwardDistribution(
    meanFourFunction, ot.JointDistribution([ot.Normal()] * 4)
)
pdf = meanFourDistribution.computePDF([0.5])
print(f"meanFour pdf(0.5)={pdf:.12g}")
ott.assert_almost_equal(pdf, ot.Normal(0.0, 0.5).computePDF([0.5]), 1e-10, 1e-15)

# d = 3 with a bounded support: the sum of four independent Uniform(-1, 1)
# variables. The kinks of the nested bounds limit the adaptive quadrature to
# about 1e-7, so the requested error is relaxed for this case to keep the
# test fast
uniformSumFourFunction = ot.SymbolicFunction(
    ["x0", "x1", "x2", "x3"], ["x0 + x1 + x2 + x3"]
)
uniformSumFourReference = ot.LinearCombinationDistribution(
    [ot.Uniform(-1.0, 1.0)] * 4, [1.0, 1.0, 1.0, 1.0]
)
previousMaximumError = ot.ResourceMap.GetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CoAreaMaximumError", 1.0e-6)
uniformSumFourDistribution = otexp.PushForwardDistribution(
    uniformSumFourFunction, ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 4)
)
pdf = uniformSumFourDistribution.computePDF([0.0])
ot.ResourceMap.SetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError", previousMaximumError
)
print(f"uniformSumFour pdf(0)={pdf:.12g}")
ott.assert_almost_equal(pdf, uniformSumFourReference.computePDF([0.0]), 1e-6, 0.0)

# The floor of the requested error keeps the cost reasonable for a fibre of
# dimension three even when the default maximum error asks for much more
# accuracy than the nested rule can deliver across the kinks of its bounds
previousErrorFloor = ot.ResourceMap.GetAsScalar(
    "PushForwardDistribution-CoAreaErrorFloor"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CoAreaErrorFloor", 1.0e-4)
pdf = uniformSumFourDistribution.computePDF([0.0])
ot.ResourceMap.SetAsScalar(
    "PushForwardDistribution-CoAreaErrorFloor", previousErrorFloor
)
print(f"uniformSumFour floored pdf(0)={pdf:.12g}")
ott.assert_almost_equal(pdf, uniformSumFourReference.computePDF([0.0]), 1e-3, 0.0)

# d = 4: the mean of five independent normal variables, with the requested
# error relaxed to keep the test fast. The smooth integrand converges far
# below the request (validated 5e-9 vs the 1e-6 assertion below), so 1e-1
# only trims useless subdivisions.
meanFiveFunction = ot.LinearFunction(
    ot.Point(5), ot.Point(1), ot.Matrix(1, 5, [0.2] * 5)
)
previousMaximumError = ot.ResourceMap.GetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError"
)
ot.ResourceMap.SetAsScalar("PushForwardDistribution-CoAreaMaximumError", 1e-1)
meanFiveDistribution = otexp.PushForwardDistribution(
    meanFiveFunction, ot.JointDistribution([ot.Normal()] * 5)
)
pdf = meanFiveDistribution.computePDF([0.5])
ot.ResourceMap.SetAsScalar(
    "PushForwardDistribution-CoAreaMaximumError", previousMaximumError
)
print(f"meanFive pdf(0.5)={pdf:.12g}")
ott.assert_almost_equal(
    pdf, ot.Normal(0.0, 1.0 / math.sqrt(5.0)).computePDF([0.5]), 1e-6, 0.0
)

# A degenerate map, whose image is a line of R^2: the density is singular on
# the image, and vanishes outside of it
degenerate = ot.SymbolicFunction(["x0", "x1", "x2"], ["x0", "0.0"])
degenerateCoArea = otexp.PushForwardDistribution(degenerate, ot.Normal(3))
assert degenerateCoArea.computePDF([0.5, 0.0]) == math.inf
assert degenerateCoArea.computePDF([0.5, 1.0]) == 0.0

# A rank-deficient affine map with a bounded antecedent: the algebraic image
# is a line, but a point on it may still have no preimage in the support
boundedDegenerate = otexp.PushForwardDistribution(
    degenerate, ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 3)
)
assert boundedDegenerate.computePDF([0.5, 0.0]) == math.inf
assert boundedDegenerate.computePDF([100.0, 0.0]) == 0.0

# The minimum-norm point of the fibre may lie outside the support while
# another point of the same fibre lies inside it
shiftedDegenerate = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1", "x2"], ["x0 + x1", "0.0"]),
    ot.JointDistribution(
        [ot.Uniform(0.0, 10.0), ot.Uniform(0.0, 1.0), ot.Uniform(0.0, 1.0)]
    ),
)
assert shiftedDegenerate.computePDF([10.5, 0.0]) == math.inf
assert shiftedDegenerate.computePDF([12.0, 0.0]) == 0.0

# Exception tests: methods that throw exceptions
with ott.assert_raises(TypeError):
    # the antecedent must be absolutely continuous
    otexp.PushForwardDistribution(f, ot.Bernoulli(0.5))
with ott.assert_raises(TypeError):
    # the function input dimension must match the antecedent dimension
    otexp.PushForwardDistribution(ot.SymbolicFunction(["x"], ["x"]), ot.Normal(2))
# A nonlinear scalar map on R^2 has a one dimensional fibre: its density is
# supported by the triangulated level-set extraction, and the straight affine
# path is not used because isLinear() is false. Y = X0^2 with X ~ Normal(2) is
# the chi-square distribution with one degree of freedom
nonlinearCoArea = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1"], ["x0^2"]), ot.Normal(2)
)
assert nonlinearCoArea.getDimension() == 1
assert nonlinearCoArea.getSample(10).getSize() == 10
ott.assert_almost_equal(nonlinearCoArea.getMean(), [1.0], 1e-8, 1e-12)
ott.assert_almost_equal(
    nonlinearCoArea.getCovariance(), ot.CovarianceMatrix(1, [2.0]), 1e-8, 1e-12
)
for level in [0.7, 1.0]:
    expected = ot.Normal().computePDF([math.sqrt(level)]) / math.sqrt(level)
    pdf = nonlinearCoArea.computePDF([level])
    print(f"nonlinearCoArea pdf({level})={pdf:.12g}")
    ott.assert_almost_equal(pdf, expected, 2e-3, 0.0)
ott.assert_almost_equal(
    math.exp(nonlinearCoArea.computeLogPDF([1.0])),
    ot.Normal().computePDF([1.0]),
    1e-6,
    0.0,
)

# A function without an analytical gradient exercises the P1 fallback used by
# the nonlinear co-area factor
pythonNonlinear = otexp.PushForwardDistribution(
    ot.PythonFunction(2, 1, lambda x: [x[0] ** 2]), ot.Normal(2)
)
ott.assert_almost_equal(
    pythonNonlinear.computePDF([1.0]), ot.Normal().computePDF([1.0]), 1e-3, 0.0
)

# Y = X0^2 + X1^2 with X ~ Normal(2) is the exponential distribution of
# rate 1/2: its density is 0.5 * exp(-y / 2) for y > 0
radialCoArea = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1"], ["x0^2 + x1^2"]), ot.Normal(2)
)
for level in [0.5, 1.0, 2.0]:
    expected = 0.5 * math.exp(-0.5 * level)
    pdf = radialCoArea.computePDF([level])
    print(f"radialCoArea pdf({level})={pdf:.12g}")
    ott.assert_almost_equal(pdf, expected, 2e-3, 0.0)

# The continuation key refines the closed fibre of the previous map. The
# mesh result remains the fallback when the key is disabled.
continuationKey = "PushForwardDistribution-NonlinearCoAreaContinuation"
levels = [0.5, 1.0, 2.0]
ot.ResourceMap.SetAsBool(continuationKey, False)
radialMeshPDF = [radialCoArea.computePDF([level]) for level in levels]
ot.ResourceMap.SetAsBool(continuationKey, True)
for level, meshPDF in zip(levels, radialMeshPDF):
    expected = 0.5 * math.exp(-0.5 * level)
    continuationPDF = radialCoArea.computePDF([level])
    print(f"radialCoArea continuation pdf({level})={continuationPDF:.12g}")
    ott.assert_almost_equal(continuationPDF, expected, 1e-4, 0.0)
    assert abs(continuationPDF - expected) < abs(meshPDF - expected)

# An open scalar fibre exercises the two directions of the continuation: the
# two branches of Y = X1^2 are horizontal lines, each one contributes
# phi(1) / 2 because the co-area factor is 2 * |x1| = 2, so the total is phi(1).
openCoArea = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1"], ["x1^2"]), ot.Normal(2)
)
ot.ResourceMap.SetAsBool(continuationKey, False)
openMeshPDF = openCoArea.computePDF([1.0])
ot.ResourceMap.SetAsBool(continuationKey, True)
openContinuationPDF = openCoArea.computePDF([1.0])
expected = ot.Normal().computePDF([1.0])
print(f"openCoArea continuation pdf(1.0)={openContinuationPDF:.12g}")
ott.assert_almost_equal(openContinuationPDF, expected, 1e-6, 0.0)
assert abs(openContinuationPDF - expected) < abs(openMeshPDF - expected)

# The product map X0 * X1 has two hyperbolic components whose mesh seeds lie
# exactly on the boundary of the search box, and one traced direction points
# outward. Before the boundary check, every halving attempt produced a point
# outside the box, the fixed attempt budget was exhausted before reaching the
# minimum step, and the continuation silently fell back to the O(h^2) mesh
# rule with a few 1e-3 relative error. ProductDistribution supplies the
# reference density K0(|z|) / pi away from the singular level zero.
productCoArea = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1"], ["x0 * x1"]), ot.Normal(2)
)
productReference = ot.ProductDistribution(ot.Normal(), ot.Normal())
for level in [-1.0, -0.5, 0.5, 1.0]:
    expected = productReference.computePDF([level])
    pdf = productCoArea.computePDF([level])
    print(f"productCoArea pdf({level})={pdf:.12g}")
    ott.assert_almost_equal(pdf, expected, 1e-6, 0.0)

# A scalar nonlinear map on R^3 has a two dimensional fibre: the level set is
# extracted from a tetrahedralisation of the search box, and the density is
# integrated over the resulting triangulated surface. Y = X0^2 + X1^2 + X2^2
# with X ~ Normal(3) is the chi-square distribution with three degrees of
# freedom. A discretization of 40 keeps a validated 3x margin on the loose
# 2e-2 assertion below at half the extraction cost.
surfaceDiscretizationKey = (
    "PushForwardDistribution-NonlinearCoAreaSurfaceDiscretization"
)
previousSurfaceDiscretization = ot.ResourceMap.GetAsUnsignedInteger(
    surfaceDiscretizationKey
)
ot.ResourceMap.SetAsUnsignedInteger(surfaceDiscretizationKey, 40)
surfaceCoArea = otexp.PushForwardDistribution(
    ot.SymbolicFunction(["x0", "x1", "x2"], ["x0^2 + x1^2 + x2^2"]),
    ot.Normal(3),
)
assert surfaceCoArea.getDimension() == 1
chiSquare3 = ot.ChiSquare(3)
for level in [0.5, 1.0, 2.0]:
    expected = chiSquare3.computePDF([level])
    pdf = surfaceCoArea.computePDF([level])
    print(f"surfaceCoArea pdf({level})={pdf:.12g}")
    ott.assert_almost_equal(pdf, expected, 2e-2, 0.0)
ot.ResourceMap.SetAsUnsignedInteger(
    surfaceDiscretizationKey, previousSurfaceDiscretization
)
# A negative level is outside the image of the sum of squares: its fibre is
# empty and the density is zero.
assert surfaceCoArea.computePDF([-1.0]) == 0.0
# Its deterministic moments are checked in
# t_PushForwardDistribution_surface_moments.py: the input-space quadrature is
# too expensive to share this test under coverage instrumentation.
# The nonlinear surface and curve densities are checked in
# t_PushForwardDistribution_std2.py to keep each coverage test short.

# Coverage for comparison and parallel accessors
f_eq = ot.SymbolicFunction(["x"], ["2.0 * x"])
pf_ref = otexp.PushForwardDistribution(f_eq, ot.Normal())
pf_same = otexp.PushForwardDistribution(f_eq, ot.Normal())
pf_other = otexp.PushForwardDistribution(f_eq, ot.Uniform())
assert pf_ref == pf_same
assert pf_ref != pf_other
# The distribution is not parallel: the antecedent distribution is not parallel,
# so the push-forward cannot be evaluated in parallel even with a parallel function
assert not pf_ref.isParallel()
ott.assert_almost_equal(pf_ref.computeCDF([0.0]), 0.5, 1e-3, 1e-6)
