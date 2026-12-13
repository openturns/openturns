#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


def cleanScalar(inScalar):
    if abs(inScalar) < 1.0e-10:
        inScalar = 0.0
    return inScalar


def cleanPoint(inPoint):
    dim = inPoint.getDimension()
    for i in range(dim):
        if abs(inPoint[i]) < 1.0e-10:
            inPoint[i] = 0.0
    return inPoint


ot.PlatformInfo.SetNumericalPrecision(5)
# Instantiate one distribution object
for dim in range(1, 5):
    meanPoint = [0.0] * dim
    sigma = [1.0 + i for i in range(dim)]
    R = ot.CorrelationMatrix(dim)
    for i in range(1, dim):
        R[i, i - 1] = 0.5

    distribution = ot.Normal(meanPoint, sigma, R)

    distribution.setName("A normal distribution")
    description = ["Marginal " + str(1 + i) for i in range(dim)]
    distribution.setDescription(description)

    print("Parameters collection=", repr(distribution.getParametersCollection()))
    print("Standard representative=", distribution.getStandardRepresentative())

    print("Distribution ", repr(distribution))
    print("Distribution ", distribution)
    print("Covariance ", repr(distribution.getCovariance()))

    # Is this distribution elliptical ?
    print("Elliptical = ", distribution.isElliptical())

    # Is this distribution continuous ?
    print("Continuous = ", distribution.isContinuous())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", repr(oneRealization))

    # Define a point
    point = ot.Point(distribution.getDimension(), 0.5)
    print("Point= ", repr(point))

    # Show PDF and CDF of point
    eps = 1e-5

    # derivative of PDF with respect to its arguments
    DDF = distribution.computeDDF(point)
    print("ddf     =", repr(cleanPoint(DDF)))

    # PDF value
    LPDF = distribution.computeLogPDF(point)
    print("log pdf=%.6f" % LPDF)
    PDF = distribution.computePDF(point)
    print("pdf     =%.6f" % PDF)

    CF = distribution.computeCharacteristicFunction(point)
    print("characteristic function=%.6f+%.6fi" % (CF.real, CF.imag))
    LCF = distribution.computeLogCharacteristicFunction(point)
    print("log characteristic function=%.6f+%.6fi" % (LCF.real, LCF.imag))
    CDF = distribution.computeCDF(point)
    print("cdf=%.6f" % CDF)
    CCDF = distribution.computeComplementaryCDF(point)
    print("ccdf=%.6f" % CCDF)
    PDFgr = distribution.computePDFGradient(point)
    print("pdf gradient     =", repr(cleanPoint(PDFgr)))

    # quantile
    if dim < 4:
        quantile = distribution.computeQuantile(0.95)
        print("quantile=", repr(quantile))
        print("cdf(quantile)=%.6f" % distribution.computeCDF(quantile))
        # Get 95% survival function
        inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
        print("InverseSurvival=", repr(inverseSurvival))
        print(
            "Survival(inverseSurvival)=%.6f"
            % distribution.computeSurvivalFunction(inverseSurvival)
        )
    print("entropy=%.6f" % distribution.computeEntropy())
    # Confidence regions
    if distribution.getDimension() <= 2:
        (
            interval,
            threshold,
        ) = distribution.computeMinimumVolumeIntervalWithMarginalProbability(0.95)
        print("Minimum volume interval=", interval)
        print("threshold=", ot.Point(1, threshold))
        levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
        print("Minimum volume level set=", levelSet)
        print("beta=", ot.Point(1, beta))
        (
            interval,
            beta,
        ) = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(0.95)
        print("Bilateral confidence interval=", interval)
        print("beta=", ot.Point(1, beta))
        (
            interval,
            beta,
        ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
            0.95, False
        )
        print("Unilateral confidence interval (lower tail)=", interval)
        print("beta=", ot.Point(1, beta))
        (
            interval,
            beta,
        ) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(
            0.95, True
        )
        print("Unilateral confidence interval (upper tail)=", interval)
        print("beta=", ot.Point(1, beta))

    mean = distribution.getMean()
    print("mean=", repr(mean))
    standardDeviation = distribution.getStandardDeviation()
    print("standard deviation=", repr(standardDeviation))
    skewness = distribution.getSkewness()
    print("skewness=", repr(skewness))
    kurtosis = distribution.getKurtosis()
    print("kurtosis=", repr(kurtosis))
    roughness = distribution.getRoughness()
    print("roughness=%.6f" % roughness)
    covariance = distribution.getCovariance()
    print("covariance=", repr(covariance))
    parameters = distribution.getParametersCollection()
    print("parameters=", repr(parameters))

    # Specific to this distribution
    beta = point.normSquare()
    densityGenerator = distribution.computeDensityGenerator(beta)
    print("density generator=%.6f" % densityGenerator)

    print(
        "pdf via density generator=%.6f"
        % ot.EllipticalDistribution.computePDF(distribution, point)
    )
    densityGeneratorDerivative = distribution.computeDensityGeneratorDerivative(beta)
    print("density generator derivative     =%.6f" % densityGeneratorDerivative)
    print(
        "density generator derivative (FD)=%.6f"
        % cleanScalar(
            (
                distribution.computeDensityGenerator(beta + eps)
                - distribution.computeDensityGenerator(beta - eps)
            )
            / (2.0 * eps)
        )
    )
    densityGeneratorSecondDerivative = (
        distribution.computeDensityGeneratorSecondDerivative(beta)
    )
    print(
        "density generator second derivative     =%.6f"
        % densityGeneratorSecondDerivative
    )
    print(
        "density generator second derivative (FD)=%.6f"
        % cleanScalar(
            (
                distribution.computeDensityGeneratorDerivative(beta + eps)
                - distribution.computeDensityGeneratorDerivative(beta - eps)
            )
            / (2.0 * eps)
        )
    )

    # Compute the radial CDF
    radius = 2.0
    print(
        "Radial CDF(%.6f" % radius,
        ")=%.6f" % distribution.computeRadialDistributionCDF(radius),
    )

    x = 0.6
    y = [0.2] * (dim - 1)
    print("conditional PDF=%.6f" % distribution.computeConditionalPDF(x, y))
    print("conditional CDF=%.6f" % distribution.computeConditionalCDF(x, y))
    print("conditional quantile=%.6f" % distribution.computeConditionalQuantile(x, y))
    pt = ot.Point([i + 1.5 for i in range(dim)])
    print(
        "sequential conditional PDF=",
        distribution.computeSequentialConditionalPDF(point),
    )
    resCDF = distribution.computeSequentialConditionalCDF(pt)
    print("sequential conditional CDF(", pt, ")=", resCDF)
    print(
        "sequential conditional quantile(",
        resCDF,
        ")=",
        distribution.computeSequentialConditionalQuantile(resCDF),
    )

    # Extract the marginals
    for i in range(dim):
        margin = distribution.getMarginal(i)
        print("margin=", repr(margin))
        print("margin PDF=%.6f" % margin.computePDF([0.5]))
        print("margin CDF=%.6f" % margin.computeCDF([0.5]))
        print("margin quantile=", repr(margin.computeQuantile(0.95)))
        print("margin realization=", repr(margin.getRealization()))
    if dim >= 2:
        # Extract a 2-D marginal
        indices = [1, 0]
        print("indices=", repr(indices))
        margins = distribution.getMarginal(indices)
        print("margins=", repr(margins))
        print("margins PDF=%.6f" % margins.computePDF([0.5] * 2))
        print("margins CDF=%.6f" % margins.computeCDF([0.5] * 2))
        quantile = margins.computeQuantile(0.95)
        print("margins quantile=", repr(quantile))
        print("margins CDF(qantile)=%.6f" % margins.computeCDF(quantile))
        print("margins realization=", repr(margins.getRealization()))

    chol = distribution.getCholesky()
    invChol = distribution.getInverseCholesky()
    print("chol=", repr(chol))
    print("chol*t(chol)=", repr((chol * chol.transpose())))
    ott.assert_almost_equal((chol * invChol), ot.IdentityMatrix(dim))

    ot.Log.Show(ot.Log.TRACE)
    validation = ott.DistributionValidation(distribution)
    if dim > 2:
        validation.skipMoments()  # slow
        validation.skipCorrelation()  # slow
    # NOTE: do not reduce the validation sampling sizes here: dims 2+
    # print random realizations drawn from the RNG stream left by the
    # previous dims' validations, so any size change alters stdout
    validation.run()

# non-spd cov
dist = ot.Normal(
    [0] * 3, ot.CovarianceMatrix([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
)
sample = dist.getSample(10)

# computeProbability with infinite bounds in 1D
dist = ot.Normal()
ott.assert_almost_equal(
    dist.computeProbability(ot.Interval([-1.0], [0.0], [False], [True])), 0.5
)
ott.assert_almost_equal(
    dist.computeProbability(ot.Interval([0.0], [1.0], [True], [False])), 0.5
)
ott.assert_almost_equal(
    dist.computeProbability(ot.Interval([-1.0], [1.0], [False], [False])), 1.0
)

# rectangular probability algorithm (Genz vs Ridgway) in dimension 7
dim = 7
R = ot.CorrelationMatrix(dim)
for i in range(dim):
    for j in range(i):
        R[i, j] = 0.3
normal = ot.Normal([0.0] * dim, [1.0] * dim, R)
point = [0.0] * dim
assert ot.ResourceMap.GetAsString("Normal-RectangularProbabilityAlgorithm") == "Genz"
ot.Log.Show(ot.Log.NONE)
p_genz = normal.computeCDF(point)
p_box = normal.computeProbability(ot.Interval([-10.0] * dim, point))
ot.Log.Show(ot.Log.TRACE)
# the CDF at the mean is far from zero (the Genz fallback used wrong bounds and returned 0.0)
assert p_genz > 1e-3
# consistency with computeProbability over a large finite box
ott.assert_almost_equal(p_box, p_genz, 1e-2, 1e-3)
# switch to Ridgway with reduced size for speed
oldParticles = ot.ResourceMap.GetAsUnsignedInteger("Ridgway-DefaultParticleNumber")
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultParticleNumber", 500)
ot.ResourceMap.SetAsString("Normal-RectangularProbabilityAlgorithm", "Ridgway")
ot.RandomGenerator.SetSeed(0)
ot.Log.Show(ot.Log.NONE)
p_ridgway = normal.computeCDF(point)
ot.Log.Show(ot.Log.TRACE)
ott.assert_almost_equal(p_ridgway, p_genz, 1e-1, 5e-2)
ot.Log.Show(ot.Log.NONE)
p_ridgway_box = normal.computeProbability(ot.Interval([-10.0] * dim, point))
ot.Log.Show(ot.Log.TRACE)
ott.assert_almost_equal(p_ridgway_box, p_box, 1e-1, 5e-2)
ot.ResourceMap.SetAsString("Normal-RectangularProbabilityAlgorithm", "Genz")
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultParticleNumber", oldParticles)
# unknown algorithm raises at key-setting time
ot.Log.Show(ot.Log.NONE)
with ott.assert_raises(TypeError):
    ot.ResourceMap.SetAsString("Normal-RectangularProbabilityAlgorithm", "Unknown")
ot.Log.Show(ot.Log.TRACE)

# setParameter must refresh the independent copula flag, otherwise a correlated
# normal built from its parameters is still handled as independent
R = ot.CorrelationMatrix(2)
R[1, 0] = 0.5
correlated = ot.Normal([1.0, -2.0], [2.0, 0.5], R)
copy = ot.Normal(2)
copy.setParameter(correlated.getParameter())
assert not copy.hasIndependentCopula()
ott.assert_almost_equal(
    copy.computeCDF([0.5, -1.0]), correlated.computeCDF([0.5, -1.0])
)
ott.assert_almost_equal(copy.getCovariance(), correlated.getCovariance())

# A zero standard deviation is a Dirac factor: the correlated interval
# probability must marginalize it out instead of using a zero-width interval
R = ot.CorrelationMatrix(3)
R[1, 0] = 0.5
R[2, 1] = 0.3
degenerate = ot.Normal([0.0, 0.0, 0.0], [1.0, 2.0, 0.0], R)
assert not degenerate.hasIndependentCopula()
R2 = ot.CorrelationMatrix(2)
R2[1, 0] = 0.5
reference = ot.Normal([0.0, 0.0], [1.0, 2.0], R2)
ott.assert_almost_equal(
    degenerate.computeProbability(ot.Interval([-1.0, -2.0, -0.1], [1.0, 2.0, 0.1])),
    reference.computeProbability(ot.Interval([-1.0, -2.0], [1.0, 2.0])),
    1.0e-14,
)
# An interval excluding the Dirac location has zero probability
ott.assert_almost_equal(
    degenerate.computeProbability(ot.Interval([-1.0, -2.0, 0.1], [1.0, 2.0, 0.2])),
    0.0,
)
# setParametersCollection/setParameter must refresh Normal-specific state on
# dimension change (logNormalizationFactor_, independent copula flag),
# otherwise densities match a stale dimension
R2d = ot.CorrelationMatrix(2)
R2d[1, 0] = 0.5
ref2d = ot.Normal([1.0, -2.0], [2.0, 0.5], R2d)
x2d = [0.5, -1.0]
grown = ot.Normal(1)
grown.setParametersCollection(ref2d.getParametersCollection())
assert grown.getDimension() == 2
assert not grown.hasIndependentCopula()
ott.assert_almost_equal(grown.computePDF(x2d), ref2d.computePDF(x2d))
ott.assert_almost_equal(grown.getCovariance(), ref2d.getCovariance())
grown2 = ot.Normal(1)
grown2.setParameter(ref2d.getParameter())
assert grown2.getDimension() == 2
assert not grown2.hasIndependentCopula()
ott.assert_almost_equal(grown2.computePDF(x2d), ref2d.computePDF(x2d))
ott.assert_almost_equal(grown2.getCovariance(), ref2d.getCovariance())
# shrinking 2d -> 1d must resize the cached Cholesky factor, otherwise the
# object reports dimension 1 while getInverseCholesky() solves against a 2x2
ref1d = ot.Normal(0.5, 1.5)
shrunk = ot.Normal([1.0, -2.0], [2.0, 0.5], R2d)
shrunk.setParameter(ref1d.getParameter())
assert shrunk.getDimension() == 1
assert shrunk.getCholesky().getDimension() == 1
ott.assert_almost_equal(shrunk.computePDF(0.7), ref1d.computePDF(0.7))
ott.assert_almost_equal(
    shrunk.getIsoProbabilisticTransformation()([0.7]),
    ref1d.getIsoProbabilisticTransformation()([0.7]),
)
shrunk2 = ot.Normal([1.0, -2.0], [2.0, 0.5], R2d)
shrunk2.setParametersCollection(ref1d.getParametersCollection())
assert shrunk2.getDimension() == 1
assert shrunk2.getCholesky().getDimension() == 1
ott.assert_almost_equal(shrunk2.computePDF(0.7), ref1d.computePDF(0.7))
# malformed collections must raise instead of reading out of bounds
with ott.assert_raises(Exception):
    ot.Normal(1).setParametersCollection(ot.PointCollection(3))
with ott.assert_raises(Exception):
    ot.Normal(1).setParametersCollection(
        ot.PointCollection([ot.Point([1.0]), ot.Point([1.0, 2.0]), ot.Point([0.0])])
    )
with ott.assert_raises(Exception):
    ot.Normal(1).setParametersCollection(ot.PointCollection(2, ot.Point(2)))

# ---------------------------------------------------------------------
# CDF and rectangular probability in dimension 4 with an ill-conditioned
# correlation matrix (#3475). The matrix is the one of the issue:
# R[1, 0] = 1 - eps, R[2, 0] = R[2, 1] = 0.5, R[3, 2] = 0.3, so
# conditioning on (X2, X3) leaves the bivariate normal law of (X0, X1)
# with an explicit conditional mean and correlation. The reference values
# below are that two-dimensional integral, evaluated with
# scipy.integrate.quad at 1e-14 and cross-checked against
# scipy.stats.multivariate_normal at 1e-11.


def issue_correlation(eps):
    R = ot.CorrelationMatrix(4)
    R[1, 0] = 1.0 - eps
    R[2, 0] = 0.5
    R[2, 1] = 0.5
    R[3, 2] = 0.3
    return R


issue_point = [-0.3, -0.3, -0.2, -0.1]
issue_box = ot.Interval([-1.0, -1.2, -0.5, -0.6], [0.5, 0.3, 0.8, 0.4])

# exactly singular matrix: coordinates 0 and 1 are equal almost surely, the
# exact reduction gives the reference to rounding, whereas the tensor rule
# returned 1.5e4 for the CDF and 0 for the rectangular probability
singular = ot.Normal([0.0] * 4, [1.0] * 4, issue_correlation(0.0))
ott.assert_almost_equal(
    singular.computeCDF(issue_point), 0.12956245353117987, 1e-12, 0.0
)
ott.assert_almost_equal(
    singular.computeProbability(issue_box), 0.092480852980374312, 1e-12, 0.0
)

# perfectly negatively correlated coordinates: Z0 = -Z1 almost surely, so the
# event merges into -x1 <= Z0 <= x0. References from the same reduction with
# (Z0, Z2) correlation 0.5, computed with mpmath at 30 digits
R = ot.CorrelationMatrix(3)
R[1, 0] = -1.0
R[2, 0] = 0.5
R[2, 1] = -0.5
negative = ot.Normal([0.0] * 3, [1.0] * 3, R)
ott.assert_almost_equal(
    negative.computeCDF([0.3, 0.4, 0.1]), 0.15212296859916553, 1e-12, 0.0
)
ott.assert_almost_equal(
    negative.computeProbability(
        ot.Interval([0.0, -1.0, -0.5], [0.6, 0.5, 0.2])
    ),
    0.066782374687013573,
    1e-12,
    0.0,
)

# well-conditioned one-factor matrix: the smallest eigenvalue is 0.43, above
# Normal-QuadratureMinimumEigenvalue, so the tensor rule is used. It integrates
# the box restricted to six marginal standard deviations, so the rectangular
# probability, which lies inside that support, is exact to rounding, whereas
# the one-sided CDF pays the 6e-9 tail truncation. References from the
# one-factor reduction, validated against mpmath at 30 digits
factor = [0.8, 0.7, 0.6, 0.5]
R = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        R[i, j] = factor[i] * factor[j]
well = ot.Normal([0.0] * 4, [1.0] * 4, R)
well_point = [-0.5, -0.3, 0.1, 0.2]
ott.assert_almost_equal(
    well.computeCDF(well_point), 0.13177338275514802, 1e-7, 0.0
)
ott.assert_almost_equal(
    well.computeProbability(issue_box), 0.066263487055298262, 1e-11, 0.0
)

# eps = 1e-6: the smallest eigenvalue is 1e-6, below the threshold, so the
# tensor rule is rejected. The conditioned quadrature answers instead of the
# estimator: the CDF is now 1.8e-9 in absolute value from the reference, 1.4e-8
# in relative value (the six standard deviation truncation shared with the
# tensor rule), instead of the 1.2e-5 of the estimator. The rectangular
# probability, for which the estimator returns a non-finite value and the
# tensor-quadrature fallback of #3480 then answers 0.0099665 instead of the
# 0.0924809 of the exactly singular limit, is now that limit to 3e-17. The
# reference of the CDF is the one of the earlier tests, confirmed here by an
# independent conditioning of the pair (X0, X1) at 1e-11
ill = ot.Normal([0.0] * 4, [1.0] * 4, issue_correlation(1e-6))
ott.assert_almost_equal(
    ill.computeCDF(issue_point), 0.12950318089728569, 0.0, 1e-8
)
ott.assert_almost_equal(
    ill.computeProbability(issue_box), 0.09248085298037434, 1e-12, 0.0
)

# the dimension limit of the conditioned quadrature is a ResourceMap key: set
# below the dimension of the matrix, it routes the call back to the estimator,
# whose empty sample is an error, whereas the conditioned quadrature succeeds
previous_conditioned = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-ConditionedQuadratureMaximumDimension"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Normal-ConditionedQuadratureMaximumDimension", 3)
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    with ott.assert_raises(TypeError):
        ill.computeCDF(issue_point)
finally:
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", previous_conditioned
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# the dimension limit above the default is exercised in
# t_Normal_conditioned_std.py: a dimension 5 call costs 0.7 s, which does not
# fit in the budget of this test file

# Nested boxes of the near-singular regime keep their nesting under the
# conditioned quadrature, which is deterministic: the three probabilities of
# half-width 1, 0.99 and 0.98 decrease by 4.9e-3 at each step. The reference of
# the largest one is not pinned here: the assertion is the ordering, and the
# value on the eps = 1e-6 box above is the one which is compared to a reference
R = ot.CorrelationMatrix(4)
for i in range(4):
    for j in range(i):
        R[i, j] = 0.9999
nested = ot.Normal([0.0] * 4, [1.0] * 4, R)
nested_probabilities = [
    nested.computeProbability(ot.Interval([-half] * 4, [half] * 4))
    for half in (1.0, 0.99, 0.98)
]
assert nested_probabilities[0] > nested_probabilities[1] > nested_probabilities[2]
assert nested_probabilities[0] - nested_probabilities[1] > 1e-6

# the threshold is a ResourceMap key: raising it above the smallest eigenvalue
# of the same well-conditioned matrix rejects the tensor rule. In dimension 4
# the conditioned quadrature answers instead of the estimator, so the dimension
# limit of that kernel is set below the dimension of the matrix to reach the
# estimator, which stays within 1e-5 of the reference, asserted here with a
# 1e-3 margin
previous = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalue")
previous_conditioned = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-ConditionedQuadratureMaximumDimension"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", 0.9)
ot.ResourceMap.SetAsUnsignedInteger("Normal-ConditionedQuadratureMaximumDimension", 3)
try:
    ott.assert_almost_equal(
        well.computeCDF(well_point), 0.13177338275514805, 1e-3, 0.0
    )
    # The estimator rejects an empty sample, the quadrature ignores the key: the
    # error is what proves that raising the threshold left the quadrature, which
    # the agreement of the value above cannot tell from a tighter one
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        well.computeCDF(well_point)
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", previous)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", previous_conditioned
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# dimension 6 has its own threshold key: with the dimension 4-5 key raised and
# the dimension 6 key at its default, the tensor rule must still be selected
# for a smallest eigenvalue of 0.43. Reference from the one-factor reduction,
# validated against mpmath at 30 digits. The rule is off by 4.6e-9, the tail
# budget of its six standard deviation support, against 6.4e-6 for the
# estimator on the same point
factor = [0.8, 0.7, 0.6, 0.5, 0.4, 0.3]
R = ot.CorrelationMatrix(6)
for i in range(6):
    for j in range(i):
        R[i, j] = factor[i] * factor[j]
well6 = ot.Normal([0.0] * 6, [1.0] * 6, R)
previous4 = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalue")
previous6 = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalueDimension6")
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", 0.9)
try:
    ott.assert_almost_equal(
        well6.computeCDF([-0.5, -0.3, 0.1, 0.2, -0.2, 0.4]),
        0.067146328930118085,
        1e-7,
        0.0,
    )
    # raising the dimension 6 key above the smallest eigenvalue selects the
    # estimator instead, without touching the dimension 4-5 key
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalueDimension6", 0.9)
    ott.assert_almost_equal(
        well6.computeCDF([-0.5, -0.3, 0.1, 0.2, -0.2, 0.4]),
        0.067146328930118085,
        1e-3,
        0.0,
    )
    # and the empty sample error proves that the call really took the estimator
    # route, which the loose agreement of the value alone does not settle
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        well6.computeCDF([-0.5, -0.3, 0.1, 0.2, -0.2, 0.4])
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", previous4)
    ot.ResourceMap.SetAsScalar(
        "Normal-QuadratureMinimumEigenvalueDimension6", previous6
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# A wide box of a well-conditioned dimension 6 standard Normal: over 15 standard
# deviations the fifteen-point tensor rule cannot resolve the marginal densities
# and returned 1.00198642 for the CDF and 1.00280166 for the rectangular
# probability, which must not exceed one. The box is wider than
# Normal-QuadratureMaximumWidth, so the estimator is selected. The references
# use the independence of the last four coordinates and a two-dimensional normal
# probability, computed with scipy.stats.multivariate_normal
R = ot.CorrelationMatrix(6)
R[1, 0] = 0.01
wide = ot.Normal([0.0] * 6, [1.0] * 6, R)
wide_cdf = wide.computeCDF([7.0] * 6)
wide_box = wide.computeProbability(ot.Interval([-7.0] * 6, [7.0] * 6))
assert wide_cdf <= 1.0
assert wide_box <= 1.0
ott.assert_almost_equal(wide_cdf, 0.99999999999232081, 1e-7, 0.0)
ott.assert_almost_equal(wide_box, 0.99999999998464162, 1e-7, 0.0)

# A large mean and an extreme scale are pathological for the raw quadrature: for
# a mean of 1e16, the 31 nodes of a two-unit interval round to eight distinct
# values only (the probability was 0.805656 instead of 0.830901), and for a
# standard deviation of 1e100 the raw weights overflow while the density
# normalization underflows (the probability was nan). The integration is now
# performed in the standardized coordinates of the standard representative
# N(0, R), where both the box and the integrand are bounded. The references use
# the block structure of the correlation matrix: the probability factorizes into
# a bivariate rectangular probability with rho = 0.2 and the square of a marginal
# one, integrated in one dimension with mpmath at 30 digits
Rho20 = ot.CorrelationMatrix(4)
Rho20[1, 0] = 0.2
shift = 1e16
shifted = ot.Normal([shift] * 4, [1.0] * 4, Rho20)
ott.assert_almost_equal(
    shifted.computeProbability(ot.Interval([shift - 2.0] * 4, [shift + 2.0] * 4)),
    0.83090107926361408589,
    1e-12,
    0.0,
)
# the CDF is a one-sided box, so it pays the 6e-9 tail truncation of the
# six standard deviation support, where the standardized probability above
# lies inside it
ott.assert_almost_equal(
    shifted.computeCDF([shift + 2.0] * 4), 0.91287196111317384922, 1e-7, 0.0
)
scaled = ot.Normal([0.0] * 4, [1e100] * 4, Rho20)
scaled_box = scaled.computeProbability(ot.Interval([-1e100] * 4, [1e100] * 4))
assert scaled_box == scaled_box
ott.assert_almost_equal(scaled_box, 0.21942903198756493405, 1e-12, 0.0)
ott.assert_almost_equal(
    scaled.computeCDF([1e100] * 4), 0.51019675632959205619, 1e-7, 0.0
)

# A large location and an exactly singular pair: the merged bound was mapped
# back to the raw scale, where the offset -0.5 of the second coordinate rounds
# away (1e16 - 0.5 is 1e16 in double precision), so the CDF returned 0.5
# instead of the probability of the merged bound. The reduced event is now
# evaluated on the standardized marginal, which keeps the bound. References:
# the marginal normal CDF at -0.5, and the difference of its values at 0.75 and
# 0.25, computed with mpmath at 40 digits
perfect = ot.CorrelationMatrix(2)
perfect[1, 0] = 1.0
shiftedPerfect = ot.Normal([1e16, 0.0], [1.0, 1.0], perfect)
ott.assert_almost_equal(
    shiftedPerfect.computeCDF([1e16, -0.5]), 0.30853753872598689636, 1e-12, 0.0
)
ott.assert_almost_equal(
    shiftedPerfect.computeProbability(
        ot.Interval([1e16 - 2.0, 0.25], [1e16 + 2.0, 0.75])
    ),
    0.17466632194020807643,
    1e-12,
    0.0,
)

# A box that lies entirely beyond the six standard deviations where the
# quadrature truncates its integration domain: the restriction is empty, so the
# rule returned zero instead of the tail probability. Such an event is left to
# the estimator. The references use the independence of the last two coordinates
# and a bivariate normal probability with rho = 0.2, integrated with mpmath at
# 40 digits
tail = ot.Normal([0.0] * 4, [1.0] * 4, Rho20)
ott.assert_almost_equal(
    tail.computeCDF([-6.1, 0.0, 0.0, 0.0]), 1.192070255519072e-10, 1e-6, 0.0
)
ott.assert_almost_equal(
    tail.computeProbability(
        ot.Interval([-6.2, -1.0, -1.0, -1.0], [-6.1, 1.0, 1.0, 1.0])
    ),
    4.579392790957036e-11,
    1e-6,
    0.0,
)

# A box which straddles the six standard deviations: its restriction is not
# empty, but the discarded slab carries a mass comparable to the event itself.
# The rule returned 1.19e-11 against 1.4346773580372109e-10, so the event is
# left to the estimator. The same holds for the CDF of a point just inside the
# support, whose mass is dominated by the tail beyond minus six: its clipped
# value is 1.39e-11 against 2.3480326801116701e-10. References from the
# independence of the last two coordinates and the two dimensional normal
# probability with rho = 0.2, integrated with mpmath at 40 digits
ott.assert_almost_equal(
    tail.computeProbability(
        ot.Interval([-6.2, -1.0, -1.0, -1.0], [-5.99, 1.0, 1.0, 1.0])
    ),
    1.4346773580372109e-10,
    1e-6,
    0.0,
)
ott.assert_almost_equal(
    tail.computeCDF([-5.99, 0.0, 0.0, 0.0]), 2.3480326801116701e-10, 1e-6, 0.0
)

# the width threshold is a ResourceMap key: setting it to zero routes even a
# narrow box to the estimator, which stays within 1e-3 of the reference, and the
# empty sample error proves that the estimator is the route taken
previous_width = ot.ResourceMap.GetAsScalar("Normal-QuadratureMaximumWidth")
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", 0.0)
try:
    ott.assert_almost_equal(
        well6.computeCDF([-0.5, -0.3, 0.1, 0.2, -0.2, 0.4]),
        0.067146328930118085,
        1e-3,
        0.0,
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        well6.computeCDF([-0.5, -0.3, 0.1, 0.2, -0.2, 0.4])
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", previous_width)
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# The two thresholds which select the tensor quadrature are ResourceMap values,
# and SetAsScalar accepts a NaN. A comparison with a NaN is false, so a NaN
# threshold accepted every matrix, or every box, in a guard written with the
# non-affirmative form. Both comparisons are now written so that a NaN rejects
# the quadrature, which the empty sample of the estimator identifies: it is an
# error, whereas the quadrature ignores the key. The conditioned quadrature is
# disabled for the eigenvalue case, as it also rejects a matrix whose threshold
# is NaN and would answer in place of the estimator
previous_eigenvalue = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalue")
previous_width = ot.ResourceMap.GetAsScalar("Normal-QuadratureMaximumWidth")
previous_conditioned = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-ConditionedQuadratureMaximumDimension"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", float("nan"))
    ot.ResourceMap.SetAsUnsignedInteger("Normal-ConditionedQuadratureMaximumDimension", 3)
    with ott.assert_raises(TypeError):
        well.computeCDF(well_point)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", previous_conditioned
    )
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", previous_eigenvalue)
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", float("nan"))
    with ott.assert_raises(TypeError):
        well.computeCDF(well_point)
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", previous_eigenvalue)
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", previous_width)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-ConditionedQuadratureMaximumDimension", previous_conditioned
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# The number of nodes of the rule is the power of its marginal count: a
# Normal-SmallDimension raised to 17 selected the rule and converted 15^17 to an
# UnsignedInteger, which overflows the type. The node budget keeps the rule off
# whatever the dimension limit, and the estimator, whose empty sample is an
# error, answers instead
previous_dimension = ot.ResourceMap.GetAsUnsignedInteger("Normal-SmallDimension")
previous_budget = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-QuadratureMaximumNodeNumber"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    R = ot.CorrelationMatrix(17)
    R[1, 0] = 0.2
    high = ot.Normal([0.0] * 17, [1.0] * 17, R)
    ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", 17)
    with ott.assert_raises(TypeError):
        high.computeCDF([0.0] * 17)
    # the budget is the ResourceMap key it claims to be: below the node count of
    # the dimension 4 rule, which is 31^4, the rule is not selected either
    ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", previous_dimension)
    ot.ResourceMap.SetAsUnsignedInteger("Normal-QuadratureMaximumNodeNumber", 1000)
    with ott.assert_raises(TypeError):
        well.computeCDF(well_point)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", previous_dimension)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-QuadratureMaximumNodeNumber", previous_budget
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# Normal-SmallDimension is a user key, and the node budget is a second one: a
# user who raises both entered a dimension where the guards of the rule were
# never measured. The rule is now selected only up to dimension 6, the largest
# dimension of the benchmark, so a raised key cannot enable it: the estimator is
# the route, and its empty sample is an error. The budget below admits the
# dimension 7 rule, 15^7 nodes, so that the cap is what rejects it
previous_dimension = ot.ResourceMap.GetAsUnsignedInteger("Normal-SmallDimension")
previous_budget = ot.ResourceMap.GetAsUnsignedInteger(
    "Normal-QuadratureMaximumNodeNumber"
)
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", 7)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-QuadratureMaximumNodeNumber", 1000000000
    )
    R = ot.CorrelationMatrix(7)
    R[1, 0] = 0.2
    above = ot.Normal([0.0] * 7, [1.0] * 7, R)
    with ott.assert_raises(TypeError):
        above.computeCDF([0.0] * 7)
    with ott.assert_raises(TypeError):
        above.computeProbability(ot.Interval([-1.0] * 7, [1.0] * 7))
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Normal-SmallDimension", previous_dimension)
    ot.ResourceMap.SetAsUnsignedInteger(
        "Normal-QuadratureMaximumNodeNumber", previous_budget
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# The tensor rule evaluates the density through the Cholesky factor of the
# correlation matrix, which exists only when that matrix is positive definite.
# The resource threshold is a tuning value which a user can lower below zero,
# where it no longer rejects a positive semi-definite matrix: the rule then
# reached the factorization and threw. Positive definiteness is now required
# independently of the threshold. The matrix below has eigenvalues
# [0, 1, 1, 1, 2], no exactly correlated pair, and describes
# (Z1, Z2, Z3, Z4, (Z1 + Z2 + Z3 + Z4) / 2).
previous_eigenvalue = ot.ResourceMap.GetAsScalar("Normal-QuadratureMinimumEigenvalue")
previous_size = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
try:
    R = ot.CorrelationMatrix(5)
    for i in range(4):
        R[i, 4] = 0.5
    semidefinite = ot.Normal([0.0] * 5, [1.0] * 5, R)
    semidefinite_box = ot.Interval([-2.0] * 5, [2.0] * 5)
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMinimumEigenvalue", -1.0)
    probability = semidefinite.computeProbability(semidefinite_box)
    assert 0.0 <= probability <= 1.0
    # independent reference: four standard normal coordinates, the fifth being
    # half their sum, with a fixed seed. numpy is not available on every build
    # platform, so the sample is scanned in plain Python.
    ot.RandomGenerator.SetSeed(1234)
    sample = ot.Normal(4).getSample(100000)
    inside = sum(
        1
        for row in sample
        if max(abs(value) for value in row) <= 2.0 and abs(sum(row)) <= 4.0
    )
    ott.assert_almost_equal(probability, inside / 100000.0, 5e-3, 0.0)
    # the estimator is the route: its empty sample is an error, whereas the rule
    # ignores that key
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        semidefinite.computeProbability(semidefinite_box)
finally:
    ot.ResourceMap.SetAsScalar(
        "Normal-QuadratureMinimumEigenvalue", previous_eigenvalue
    )
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# A deterministic rule is not a bound: at the limit of the width threshold the
# six-dimensional rule returned 1.0000136, which is not a probability. A value
# outside [0, 1] is now rejected and left to the estimator.
R = ot.CorrelationMatrix(6)
for i in range(6):
    for j in range(i):
        R[i, j] = 0.69
wide = ot.Normal([0.0] * 6, [1.0] * 6, R)
wide_box = ot.Interval([-4.5] * 6, [4.5] * 6)
probability = wide.computeProbability(wide_box)
assert 0.0 <= probability <= 1.0
assert probability > 0.9999
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
try:
    with ott.assert_raises(TypeError):
        wide.computeProbability(wide_box)
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# Same defect in the CDF: with a width threshold of 12 the six-dimensional rule
# returned 1.00028 for the CDF at seven standard deviations
previous_width = ot.ResourceMap.GetAsScalar("Normal-QuadratureMaximumWidth")
try:
    R = ot.CorrelationMatrix(6)
    R[1, 0] = 0.01
    nearly = ot.Normal([0.0] * 6, [1.0] * 6, R)
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", 12.0)
    cdf = nearly.computeCDF([7.0] * 6)
    assert 0.0 <= cdf <= 1.0
    assert cdf > 0.9999
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 0)
    with ott.assert_raises(TypeError):
        nearly.computeCDF([7.0] * 6)
finally:
    ot.ResourceMap.SetAsScalar("Normal-QuadratureMaximumWidth", previous_width)
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", previous_size)

# An intersection cannot carry more than any of its members: the rule returned
# 0.999996415 for the box [-4.44, 4.44]^6 of this six-dimensional equicorrelated
# matrix, whose marginal events carry 0.999992, and that value was accepted. A
# rule answer above the smallest marginal probability of the box is now left to
# the estimator. The reference comes from the one-factor representation
# Z_i = sqrt(r) F + sqrt(1 - r) E_i, integrated over F by the trapezoid rule on
# a range of eight standard deviations
R = ot.CorrelationMatrix(6)
for i in range(6):
    for j in range(i):
        R[i, j] = 0.69
correlated = ot.Normal([0.0] * 6, [1.0] * 6, R)
bound_box = ot.Interval([-4.46] * 6, [4.46] * 6)
# the marginal event of the box is an interval, not the half line (-inf, 4.46]
marginal = 2.0 * ot.Normal().computeCDF(4.46) - 1.0
probability = correlated.computeProbability(bound_box)
assert probability <= marginal


def equicorrelated_reference(half_width):
    root = math.sqrt(0.69)
    residual = math.sqrt(1.0 - 0.69)
    step = 0.004
    total = 0.0
    for k in range(4001):
        factor = -8.0 + k * step
        shifted_probability = ot.Normal().computeCDF(
            (half_width - root * factor) / residual
        ) - ot.Normal().computeCDF((-half_width - root * factor) / residual)
        density = math.exp(-0.5 * factor * factor) / math.sqrt(2.0 * math.pi)
        total += density * shifted_probability ** 6
    return total * step


# The rule and the estimator share the same box through the acceptance checks,
# and the two routes are not equally accurate: on the same matrix the rule
# returns 0.999996 for [-4.44, 4.44]^6, above the 0.999992 probability of the
# smallest marginal event of the box, so that box is left to the estimator,
# which errs by 3.7e-5 there, whereas the wider box [-4.46, 4.46]^6 is answered
# by the rule and errs by 1e-6. Two nested boxes can therefore be non monotone,
# here by 3.2e-5 in favour of the smaller one: monotonicity of the dispatch
# would require an error bound which neither algorithm has, so it is not
# asserted, and each route is checked against the independent reference at the
# accuracy it reaches
shrunk_box = ot.Interval([-4.44] * 6, [4.44] * 6)
shrunk_probability = correlated.computeProbability(shrunk_box)
ott.assert_almost_equal(
    shrunk_probability, equicorrelated_reference(4.44), 1e-4, 0.0
)
ott.assert_almost_equal(probability, equicorrelated_reference(4.46), 5e-5, 0.0)

# The fallback of a non-finite estimator value is not entered when the
# estimator returns a finite value: on this nearly singular matrix the CDF of
# [-6.5, 0, 0, 0] is 1.0e-11 and the far tail box below is finite, so the
# quadrature is never called. The gate which rejects an event entirely beyond
# the support where the density is not negligible is therefore defensive: it
# keeps the non-finite estimator value instead of replacing it by the zero mass
# of an empty clipped domain. It is exercised directly on NormalNDEffectiveBox
# by t_NormalNDQuadrature_std; a distribution-level reproduction of a non-finite
# estimator value on such an event was not found down to a correlation of
# 1 - 1.5e-16, so no assertion on a non-finite value is written here
R = ot.CorrelationMatrix(4)
R[1, 0] = 1.0 - 1e-6
ill_far = ot.Normal([0.0] * 4, [1.0] * 4, R)
assert not math.isnan(ill_far.computeCDF([-6.5, 0.0, 0.0, 0.0]))
assert not math.isnan(
    ill_far.computeProbability(
        ot.Interval([-6.5, -1.0, -1.0, -1.0], [-6.1, 1.0, 1.0, 1.0])
    )
)
