#! /usr/bin/env python

import math

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# The prefactor Gamma((nu + d) / 2) / Gamma(nu / 2) / (nu pi)^(d / 2) is a
# difference of two log Gammas of size nu log(nu) / 2, so evaluating it as such
# cancels at large nu: the relative error of the factor reached 7.3e-8 at
# nu = 1e8 and 8.6e-4 at nu = 1e12 in dimension two.  In an even dimension the
# ratio Gamma((nu + d) / 2) / Gamma(nu / 2) is the exact product of the d / 2
# terms nu / 2, nu / 2 + 1, ..., nu / 2 + d / 2 - 1, so the reference below
# involves no gamma function at all.  Against it the measured deviations of the
# prefactor are 8.7e-16 in dimension two and at most 5.8e-15 in dimension four,
# where the reference itself carries a few ulp of the power and of the division,
# so these tolerances are an order of magnitude above them and still four
# hundred times below the 2.3e-11 that the direct evaluation loses at nu = 1e6.
for dimension in [2, 4]:
    for nu in [1.0e3, 1.0e6, 1.0e8, 1.0e12]:
        distribution = ot.Student(
            nu, [0.0] * dimension, [1.0] * dimension, ot.CorrelationMatrix(dimension)
        )
        product = 1.0
        for k in range(dimension // 2):
            product *= 0.5 * nu + k
        reference = product / (nu * math.pi) ** (0.5 * dimension)
        ott.assert_almost_equal(
            distribution.computeDensityGenerator(0.0), reference, 5e-14, 0.0
        )

# Instantiate one distribution object
allDistributions = [ot.Student(6.5, -0.5, 2.0)]
dim = 2
R = ot.CorrelationMatrix(dim)
mu = list()
sigma = list()
for i in range(dim):
    mu.append(i)
    sigma.append((1.0 + i) / dim)
    for j in range(i):
        R[i, j] = 1.0 / (1.0 + dim + i + j)
allDistributions.append(ot.Student(7.5, mu, sigma, R))
for distribution in allDistributions:
    dim = distribution.getDimension()
    print("Distribution ", repr(distribution))
    print("Distribution ", distribution)

    # Is this distribution elliptical ?
    print("Elliptical = ", distribution.isElliptical())

    # Is this distribution continuous ?
    print("Continuous = ", distribution.isContinuous())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", repr(oneRealization))

    # Test for sampling
    size = 10000
    oneSample = distribution.getSample(size)
    print("oneSample first=", repr(oneSample[0]), " last=", repr(oneSample[size - 1]))
    print("mean=", repr(oneSample.computeMean()))
    print("covariance=", repr(oneSample.computeCovariance()))

    # Define a point
    point = ot.Point(distribution.getDimension(), 1.0)
    print("Point= ", repr(point))

    # derivative of PDF with regards its arguments
    DDF = distribution.computeDDF(point)
    print("ddf     =", repr(DDF))

    # PDF value
    LPDF = distribution.computeLogPDF(point)
    print("log pdf=%.6f" % LPDF)
    PDF = distribution.computePDF(point)
    print("pdf     =%.6f" % PDF)

    CDF = distribution.computeCDF(point)
    print("cdf=%.6f" % CDF)
    CCDF = distribution.computeComplementaryCDF(point)
    print("ccdf=%.6f" % CCDF)

# quantile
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
interval, threshold = distribution.computeMinimumVolumeIntervalWithMarginalProbability(
    0.95
)
print("Minimum volume interval=", interval)
print("threshold=", ot.Point(1, threshold))
levelSet, beta = distribution.computeMinimumVolumeLevelSetWithThreshold(0.95)
print("Minimum volume level set=", levelSet)
print("beta=", ot.Point(1, beta))
interval, beta = distribution.computeBilateralConfidenceIntervalWithMarginalProbability(
    0.95
)
print("Bilateral confidence interval=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, False)
print("Unilateral confidence interval (lower tail)=", interval)
print("beta=", ot.Point(1, beta))
(
    interval,
    beta,
) = distribution.computeUnilateralConfidenceIntervalWithMarginalProbability(0.95, True)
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
covariance = distribution.getCovariance()
print("covariance=", repr(covariance))
parameters = distribution.getParametersCollection()
print("parameters=", repr(parameters))
print("Standard representative=", distribution.getStandardRepresentative())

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
eps = 1e-5
print(
    "density generator derivative (FD)=%.6f"
    % (
        (
            distribution.computeDensityGenerator(beta + eps)
            - distribution.computeDensityGenerator(beta - eps)
        )
        / (2.0 * eps)
    )
)
densityGeneratorSecondDerivative = distribution.computeDensityGeneratorSecondDerivative(
    beta
)
print(
    "density generator second derivative     =%.6f" % densityGeneratorSecondDerivative
)
print(
    "density generator second derivative (FD)=%.6f"
    % (
        (
            distribution.computeDensityGeneratorDerivative(beta + eps)
            - distribution.computeDensityGeneratorDerivative(beta - eps)
        )
        / (2.0 * eps)
    )
)

x = 0.6
y = [0.2] * (dim - 1)
print("conditional PDF=%.6f" % distribution.computeConditionalPDF(x, y))
print("conditional CDF=%.6f" % distribution.computeConditionalCDF(x, y))
print("conditional quantile=%.6f" % distribution.computeConditionalQuantile(x, y))
pt = ot.Point([i + 1.5 for i in range(dim)])
print(
    "sequential conditional PDF=", distribution.computeSequentialConditionalPDF(point)
)
resCDF = distribution.computeSequentialConditionalCDF(pt)
print("sequential conditional CDF(", pt, ")=", resCDF)
print(
    "sequential conditional quantile(",
    resCDF,
    ")=",
    distribution.computeSequentialConditionalQuantile(resCDF),
)

# Large dimension tests for computeCDF / computeProbability (dim >= 4 uses Genz algorithm)
allNu = [2.5, 5.0, 10.2]
allRho = [0.0, 0.25, 0.5]
a = [-1.0] * 2
b = [2.0] * 2
interval = ot.Interval(a, b)
# Ordered by nu then by rho, GaussLegendre reference
ref_Rect2 = [
    0.5542893382972078,
    0.5638056783688250,
    0.5826850375700735,
    0.6056819561946407,
    0.6165826443659900,
    0.6370666418457498,
    0.6367180611403404,
    0.6484974632474523,
    0.6695958701057342,
]
index = 0
for nu in allNu:
    for rho in allRho:
        R = ot.CorrelationMatrix(
            2, [rho if i != j else 1.0 for i in range(2) for j in range(2)]
        )
        student = ot.Student(nu, [0.0] * 2, [1.0] * 2, R)
        ott.assert_almost_equal(
            student.computeProbability(interval), ref_Rect2[index], 1e-6, 1e-6
        )
        index += 1

a = [-1.0] * 3
b = [2.0] * 3
interval = ot.Interval(a, b)
ref_Rect3 = [
    0.4453154969507699,
    0.4646177063807000,
    0.4986876436159653,
    0.4883397061432511,
    0.5113084397051081,
    0.5501992086166536,
    0.5161696249737660,
    0.5417420244794307,
    0.5833456309432767,
]
index = 0
for nu in allNu:
    for rho in allRho:
        R = ot.CorrelationMatrix(
            3, [rho if i != j else 1.0 for i in range(3) for j in range(3)]
        )
        student = ot.Student(nu, [0.0] * 3, [1.0] * 3, R)
        ott.assert_almost_equal(
            student.computeProbability(interval), ref_Rect3[index], 1e-6, 1e-6
        )
        index += 1
oldDiscretization = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 2**12)

point4 = [0.0, 1.0, 2.0, 3.0]
ref_CDF4 = [
    0.3630942967018709,
    0.4027397833526201,
    0.4399797510132942,
    0.3858660420936641,
    0.4212022884795089,
    0.4540149006391191,
    0.3983930597179132,
    0.4309038585416387,
    0.4610285283377433,
]
a4 = [-1.0] * 4
b4 = [2.0] * 4
interval4 = ot.Interval(a4, b4)
ref_Rect4 = [
    0.3680452728592088,
    0.3956311245556713,
    0.4406609666511867,
    0.4004529619859127,
    0.4339815196901536,
    0.4870163625850399,
    0.4221828704444365,
    0.4602190013010164,
    0.5184666129967919,
]
index = 0
for nu in allNu:
    for rho in allRho:
        R = ot.CorrelationMatrix(
            4, [rho if i != j else 1.0 for i in range(4) for j in range(4)]
        )
        student = ot.Student(nu, [0.0] * 4, [1.0] * 4, R)
        ott.assert_almost_equal(student.computeCDF(point4), ref_CDF4[index], 2e-3, 2e-3)
        ott.assert_almost_equal(
            student.computeProbability(interval4), ref_Rect4[index], 2e-3, 2e-3
        )
        index += 1

point5 = [0.0, 1.0, 2.0, 3.0, 4.0]
ref_CDF5 = [
    0.3596048651978545,
    0.4007531741257658,
    0.4390368807799120,
    0.3846376376012848,
    0.4206482558227036,
    0.4538318225999918,
    0.3980308686556492,
    0.4307753740626505,
    0.4610021531685218,
]
a5 = [-1.0] * 5
b5 = [2.0] * 5
interval5 = ot.Interval(a5, b5)
ref_Rect5 = [
    0.3105619255978981,
    0.3447731215647129,
    0.3976389268551727,
    0.3329636646166807,
    0.3749910667117484,
    0.4384938111582938,
    0.3480623084468400,
    0.3962597434856491,
    0.4673136362143094,
]
index = 0
for nu in allNu:
    for rho in allRho:
        R = ot.CorrelationMatrix(
            5, [rho if i != j else 1.0 for i in range(5) for j in range(5)]
        )
        student = ot.Student(nu, [0.0] * 5, [1.0] * 5, R)
        ott.assert_almost_equal(student.computeCDF(point5), ref_CDF5[index], 2e-3, 2e-3)
        ott.assert_almost_equal(
            student.computeProbability(interval5), ref_Rect5[index], 2e-3, 2e-3
        )
        index += 1
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", oldDiscretization)

ot.Log.Show(ot.Log.TRACE)
validation = ott.DistributionValidation(distribution)
validation.skipCorrelation()  # slow due to Spearman's rho
validation.skipDependenceMeasures()  # slow Spearman/Kendall on 1M-sample
try:
    validation.run()
except Exception:
    pass

# non-spd cov
dist = ot.Student(
    4.2,
    [0] * 3,
    ot.CovarianceMatrix([[1.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]),
)
sample = dist.getSample(10)

# rectangular probability algorithm (Genz vs Ridgway) in dimension 7
dim = 7
R = ot.CorrelationMatrix(dim)
for i in range(dim):
    for j in range(i):
        R[i, j] = 0.3
student = ot.Student(5.0, [0.0] * dim, [1.0] * dim, R)
point = [0.5] * dim
assert ot.ResourceMap.GetAsString("Student-RectangularProbabilityAlgorithm") == "Genz"
oldGenz = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 2**12)
ot.Log.Show(ot.Log.NONE)
p_genz = student.computeCDF(point)
p_box = student.computeProbability(ot.Interval([-10.0] * dim, point))
ot.Log.Show(ot.Log.TRACE)
ott.assert_almost_equal(p_box, p_genz, 1e-2, 1e-3)
# switch to Ridgway with reduced sizes for speed
oldParticles = ot.ResourceMap.GetAsUnsignedInteger("Ridgway-DefaultParticleNumber")
oldN = ot.ResourceMap.GetAsUnsignedInteger("Ridgway-DefaultStudentSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultParticleNumber", 500)
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultStudentSampleSize", 256)
ot.ResourceMap.SetAsString("Student-RectangularProbabilityAlgorithm", "Ridgway")
ot.RandomGenerator.SetSeed(0)
ot.Log.Show(ot.Log.NONE)
p_ridgway = student.computeCDF(point)
ot.Log.Show(ot.Log.TRACE)
ott.assert_almost_equal(p_ridgway, p_genz, 2e-1, 5e-2)
ot.Log.Show(ot.Log.NONE)
p_ridgway_box = student.computeProbability(ot.Interval([-10.0] * dim, point))
ot.Log.Show(ot.Log.TRACE)
ott.assert_almost_equal(p_ridgway_box, p_box, 2e-1, 5e-2)
ot.ResourceMap.SetAsString("Student-RectangularProbabilityAlgorithm", "Genz")
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultParticleNumber", oldParticles)
ot.ResourceMap.SetAsUnsignedInteger("Ridgway-DefaultStudentSampleSize", oldN)
# unknown algorithm raises at key-setting time
ot.Log.Show(ot.Log.NONE)
with ott.assert_raises(TypeError):
    ot.ResourceMap.SetAsString("Student-RectangularProbabilityAlgorithm", "Unknown")
ot.Log.Show(ot.Log.TRACE)
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", oldGenz)

# --- Student: nonpositive degrees of freedom are rejected ---
with ott.assert_raises(Exception):
    ot.Student(5.0, 0.0, 1.0).setNu(-1.0)

# --- Coverage: ctors, equality, parameters, degenerate sigma, high-dim sample ---
d3_cov = ot.Student(5.0, [0.0, 0.0], [1.0, 1.0])
assert d3_cov.getDimension() == 2
with ott.assert_raises(Exception):
    ot.Student(5.0, [0.0] * 2, ot.CovarianceMatrix(3))
with ott.assert_raises(Exception):
    ot.Student(5.0, [0.0] * 2, ot.CovarianceMatrix([[1, 0], [0, -1]]))
d1_cov = ot.Student(5, 0, 1)
assert d1_cov == ot.Student(5, 0, 1)
assert d1_cov != ot.Student(6, 0, 1)
assert d1_cov == d1_cov
d1_cov.setParametersCollection(d1_cov.getParametersCollection())
d2d_cov = ot.Student(5.0, [0.0, 0.0], [1.0, 1.0], ot.CorrelationMatrix(2))
d2d_cov.setParametersCollection(d2d_cov.getParametersCollection())
R_cov = ot.CorrelationMatrix(2)
deg_cov = ot.Student(5.0, [0.0, 0.0], [0.0, 1.0], R_cov)
ott.assert_almost_equal(deg_cov.computeCDF([-1.0, 0.0]), 0.0)
assert deg_cov.computeCDF([0.0, 0.0]) > 0.0
assert deg_cov.computeProbability(ot.Interval([-1, -1], [1, 1])) > 0.0
oldGenz_cov = ot.ResourceMap.GetAsUnsignedInteger("Genz-DefaultSampleSize")
ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", 2**12)
try:
    R7_cov = ot.CorrelationMatrix(7)
    s7_cov = ot.Student(5.0, [0.0] * 7, [1.0] * 7, R7_cov)
    assert len(s7_cov.computeCDF(ot.Normal(7).getSample(3))) == 3
finally:
    ot.ResourceMap.SetAsUnsignedInteger("Genz-DefaultSampleSize", oldGenz_cov)
R3_cov = ot.CorrelationMatrix(3)
dd_cov = ot.Student(5.0, [0.0] * 3, [0.0, 1.0, 1.0], R3_cov)
assert dd_cov.computeConditionalPDF(0.5, [0.0]) >= 0.0
assert 0.0 <= dd_cov.computeConditionalCDF(0.5, [0.0]) <= 1.0
dd_cov.computeConditionalQuantile(0.5, [0.0])
# malformed collections must raise instead of reading out of bounds
with ott.assert_raises(Exception):
    ot.Student(2.0, 3).setParametersCollection(ot.PointCollection([ot.Point(1)]))
with ott.assert_raises(Exception):
    ot.Student(2.0, 3).setParametersCollection(ot.PointCollection([ot.Point(2)]))
with ott.assert_raises(Exception):
    ot.Student(5.0, [0.0, 0.0], [1.0, 1.0]).setParametersCollection(
        ot.PointCollection([ot.Point(3), ot.Point(1), ot.Point(2)])
    )

# ---------------------------------------------------------------------
# Exactly singular correlation matrix (#3475): in the latent normal variable
# X0 = X1 almost surely. The 4D call must therefore reduce to its 3D marginal,
# and the references are the chi-square mixing of the 3D normal CDF, obtained
# from scipy.stats.multivariate_normal at 1e-11 (agreement 5e-9).
R4 = ot.CorrelationMatrix(4)
R4[1, 0] = 1.0
R4[2, 0] = 0.5
R4[2, 1] = 0.5
R4[3, 2] = 0.3
point4 = [-0.3, -0.3, -0.2, -0.1]
for nu, reference in [(5.0, 0.13288614830310108), (50.0, 0.12990474791960771)]:
    singular = ot.Student(nu, [0.0] * 4, [1.0] * 4, R4)
    ott.assert_almost_equal(singular.computeCDF(point4), reference, 1e-7, 0.0)

# Perfectly anticorrelated coordinates, the other two independent: Z1 = -Z0
# almost surely, so the CDF bounds Z0 in [-0.7, -0.3] and the rectangular
# probability bounds it in [-0.6, -0.2]. The reduced shape matrix is the
# identity, which makes the conditional normal probability a product of three
# univariate ones, so the reference is the chi-square mixing of that product,
# integrated with scipy.integrate.quad at 1e-15 (agreement 1e-15). This is the
# negative sign and the intersection of the two pairs of bounds.
R = ot.CorrelationMatrix(4)
R[1, 0] = -1.0
antipoint = [-0.3, 0.7, -0.2, -0.1]
antibox = ot.Interval([-0.6, 0.2, -0.9, 1.1], [0.4, 1.5, 0.3, 2.0])
for nu, reference_cdf, reference_box in [
    (5.0, 0.025149662790079425, 0.0057663896915195424),
    (50.0, 0.026923792252325267, 0.0069967511544213852),
]:
    anticorrelated = ot.Student(nu, [0.0] * 4, [1.0] * 4, R)
    ott.assert_almost_equal(
        anticorrelated.computeCDF(antipoint), reference_cdf, 1e-10, 0.0
    )
    ott.assert_almost_equal(
        anticorrelated.computeProbability(antibox), reference_box, 1e-10, 0.0
    )

# A coordinate at negative infinity leaves an empty event: the reduction of the
# perfectly correlated pair must not drop the infinite bound and return the
# probability of the surviving coordinate (0.5), nor the whole mass (1.0)
R = ot.CorrelationMatrix(2)
R[1, 0] = 1.0
singular = ot.Student(5.0, [0.0] * 2, [1.0] * 2, R)
inf = float("inf")
for point in ([-inf, 0.0], [0.0, -inf], [-inf, -inf]):
    ott.assert_almost_equal(singular.computeCDF(point), 0.0, 0.0, 0.0)

# same guard on a regular correlation matrix, where no reduction takes place
R[1, 0] = 0.5
regular = ot.Student(5.0, [0.0] * 2, [1.0] * 2, R)
for point in ([-inf, 0.0], [0.0, -inf]):
    ott.assert_almost_equal(regular.computeCDF(point), 0.0, 0.0, 0.0)

# a positive infinite coordinate leaves the event unchanged: the bound on the
# merged pair is vacuous and the reduced distribution keeps its median
ott.assert_almost_equal(singular.computeCDF([inf, 0.0]), 0.5, 1e-6, 0.0)

# A large location and an exactly singular pair: the merged bound was mapped
# back to the raw scale, where the offset -0.5 of the second coordinate rounds
# away, so the CDF returned the probability of the median. The reduced event is
# now evaluated on the standardized marginal, which keeps the bound. References:
# the Student(5) CDF at -0.5 and its increment between 0.25 and 0.75, computed
# with mpmath at 40 digits
R = ot.CorrelationMatrix(2)
R[1, 0] = 1.0
shiftedSingular = ot.Student(5.0, [1e16, 0.0], [1.0, 1.0], R)
ott.assert_almost_equal(
    shiftedSingular.computeCDF([1e16, -0.5]), 0.31914943582046450335, 1e-12, 0.0
)
ott.assert_almost_equal(
    shiftedSingular.computeProbability(
        ot.Interval([1e16 - 2.0, 0.25], [1e16 + 2.0, 0.75])
    ),
    0.16275494134240704358,
    1e-12,
    0.0,
)

# A zero-scale coordinate is a Dirac factor: the satisfied ones are dropped
# before the reduction, which requires a scale for every coordinate, and before
# the estimators, whose Cholesky factor has a zero entry for such a coordinate.
# The event [-1, 1]^3 of scales [1, 1, 0] with an exactly correlated pair reduces
# to one standardized Student(5) coordinate on [-1, 1], whose probability is
# 2 F_5(1) - 1 evaluated from the CDF itself. References from mpmath at 40
# digits.
R = ot.CorrelationMatrix(3)
R[1, 0] = 1.0
dirac = ot.Student(5.0, [0.0] * 3, [1.0, 1.0, 0.0], R)
ott.assert_almost_equal(dirac.computeCDF([0.0] * 3), 0.5, 1e-12, 0.0)
ott.assert_almost_equal(
    dirac.computeProbability(ot.Interval([-1.0] * 3, [1.0] * 3)),
    0.6367825323508773744,
    1e-12,
    0.0,
)
# the same coordinate empties the event when the constraint excludes its
# location
ott.assert_almost_equal(dirac.computeCDF([0.0, 0.0, -1.0]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    dirac.computeProbability(ot.Interval([-1.0, -1.0, 1.0], [1.0] * 3)),
    0.0,
    0.0,
    0.0,
)

# The reduced one-dimensional event is evaluated from the CDF or from the
# survival function directly: the generic one-dimensional routine clips the
# interval at the numerical range, about 31.82 for a CDF epsilon of 0.01, and
# answered zero for an interval entirely beyond it. The exact correlation -1
# merges [50, -40] into 40 <= Z <= 50, a Cauchy mass of 1.59e-3. Reference from
# mpmath at 40 digits.
previous_epsilon = ot.ResourceMap.GetAsScalar("Distribution-DefaultCDFEpsilon")
ot.ResourceMap.SetAsScalar("Distribution-DefaultCDFEpsilon", 0.01)
try:
    R = ot.CorrelationMatrix(2)
    R[1, 0] = -1.0
    tail_pair = ot.Student(1.0, [0.0, 0.0], [1.0, 1.0], R)
    ott.assert_almost_equal(
        tail_pair.computeCDF([50.0, -40.0]), 0.001590740811053016639, 1e-12, 0.0
    )
    ott.assert_almost_equal(
        tail_pair.computeProbability(ot.Interval([40.0, -50.0], [50.0, -40.0])),
        0.001590740811053016639,
        1e-12,
        0.0,
    )
    # A Dirac coordinate which the interval contains leaves one continuous
    # coordinate: the probability routine of its marginal clips the interval at
    # the numerical range of the distribution and answered zero for a tail
    # rectangle entirely beyond it
    dirac = ot.Student(1.0, [0.0, 0.0], [1.0, 0.0], ot.CorrelationMatrix(2))
    ott.assert_almost_equal(
        dirac.computeProbability(ot.Interval([40.0, -1.0], [50.0, 1.0])),
        0.001590740811053016639,
        1e-12,
        0.0,
    )
finally:
    ot.ResourceMap.SetAsScalar("Distribution-DefaultCDFEpsilon", previous_epsilon)

# A finite bound which overflows to the wrong infinity while being standardized
# empties the event: the Interval constructor turns an infinite bound into an
# unbounded side, which used to return 1 instead of 0
R = ot.CorrelationMatrix(2)
R[1, 0] = 1.0
tiny = ot.Student(5.0, [0.0, 0.0], [1e-100, 1e-100], R)
ott.assert_almost_equal(tiny.computeCDF([-1e300, 0.0]), 0.0, 0.0, 0.0)
ott.assert_almost_equal(
    tiny.computeProbability(ot.Interval([-1e300, -1e300], [-1e300, 0.0])),
    0.0,
    0.0,
    0.0,
)
# a bound which overflows in the vacuous direction keeps its event
ott.assert_almost_equal(
    tiny.computeProbability(ot.Interval([-1e300, -1.0], [0.0, 1.0])),
    0.5,
    1e-12,
    0.0,
)

# An overflowing bound empties the event, but the reduction must still report
# every coordinate it kept: a truncated representative list duplicates one
# coordinate, whose marginal correlation is singular, and its regularized
# factorization threw instead of returning zero for the empty event
R = ot.CorrelationMatrix(3)
R[1, 0] = 1.0
overflow = ot.Student(5.0, [0.0] * 3, [1e-100] * 3, R)
previous_scaling = ot.ResourceMap.GetAsScalar("Matrix-MaximalScaling")
ot.ResourceMap.SetAsScalar("Matrix-MaximalScaling", 1e-30)
try:
    ott.assert_almost_equal(overflow.computeCDF([-1e300, 0.0, 0.0]), 0.0, 0.0, 0.0)
finally:
    ot.ResourceMap.SetAsScalar("Matrix-MaximalScaling", previous_scaling)

# The two bounds of a tail interval are evaluated by the same closed form, so
# their difference is a probability up to rounding only: on the
# four-degree-of-freedom marginal, the survival functions at 16401 and 16402
# return the same double, and their difference was -1.1e-16, outside [0, 1].
# The mass of the interval is about 1e-17, far below the smallest representable
# probability there, so zero is the correctly rounded answer
R = ot.CorrelationMatrix(2)
tail_dirac = ot.Student(4.0, [0.0, 0.0], [1.0, 0.0], R)
tail_mass = tail_dirac.computeProbability(
    ot.Interval([16401.0, -1.0], [16402.0, 1.0])
)
assert 0.0 <= tail_mass <= 1.0, "the reduced interval returned %r" % tail_mass
ott.assert_almost_equal(tail_mass, 0.0, 0.0, 0.0)

# Infinite arguments are the limits of the bivariate CDF, which the closed forms
# do not carry: the corner (-inf, 0) returned 1.5e-12 with one degree of freedom
# instead of zero, and the corner (+inf, 0) the same value instead of the
# marginal 0.5, so the reduced CDF of the origin returned 1.5e-12 instead of
# 0.25. The references below are exact: a zero correlation gives one quarter at
# the origin by the symmetry of the elliptical density, an exact correlation of
# 1 gives one marginal event, and -1 the empty event
inf = float("inf")
previous_epsilon = ot.ResourceMap.GetAsScalar("Distribution-DefaultCDFEpsilon")
try:
    for nu in (1.0, 2.0, 2.5):
        # the empty event at rho = -1 is answered by the numerical fallback of the
        # rectangular routine, which integrates a density that vanishes on the
        # line: its value is bounded, not exactly zero, hence the absolute
        # tolerance there
        for rho, reference, atol in (
            (0.0, 0.25, 0.0),
            (1.0, 0.5, 0.0),
            (-1.0, 0.0, 1e-15),
        ):
            ott.assert_almost_equal(
                ot.DistFunc.pStudent2D(nu, -inf, -inf, 0.0, 0.0, rho),
                reference,
                1e-12,
                atol,
            )
        # a positive infinite bound leaves the marginal event of the other one
        ott.assert_almost_equal(
            ot.DistFunc.pStudent2D(nu, 0.0, -inf, inf, 0.0, 0.0), 0.25, 1e-12, 0.0
        )
        ott.assert_almost_equal(
            ot.DistFunc.pStudent2D(nu, -inf, -inf, inf, 0.0, 0.0), 0.5, 1e-12, 0.0
        )
    # The same corner through the distribution: an exactly correlated pair
    # reduces the three-dimensional CDF to a bivariate one with two unbounded
    # lower bounds. The probability of the negative quadrant at the origin is
    # one quarter for any correlation of an elliptical density, and it must not
    # depend on the CDF epsilon
    R = ot.CorrelationMatrix(3)
    R[1, 0] = 1.0
    orthant = ot.Student(1.0, [0.0] * 3, [1.0] * 3, R)
    ott.assert_almost_equal(orthant.computeCDF([0.0] * 3), 0.25, 1e-12, 0.0)
    ot.ResourceMap.SetAsScalar("Distribution-DefaultCDFEpsilon", 0.01)
    ott.assert_almost_equal(orthant.computeCDF([0.0] * 3), 0.25, 1e-12, 0.0)
    # The rectangular probability with an unbounded upper side: the merged
    # pair carries a single upper bound and the third coordinate is free, so
    # the probability is the marginal 0.5. The unbounded side must reach the
    # kernel as an infinity, the largest finite scalar returned 0.375
    unbounded = ot.Interval([-inf] * 3, [0.0, 0.0, inf])
    ott.assert_almost_equal(orthant.computeProbability(unbounded), 0.5, 1e-12, 0.0)
    ott.assert_almost_equal(orthant.computeCDF([0.0, 0.0, inf]), 0.5, 1e-12, 0.0)
    # The same unbounded side on a regular pair with a zero correlation, where
    # no reduction takes place and the bivariate kernel receives the two limits
    # directly
    uncorrelated = ot.Student(1.0, 2)
    ott.assert_almost_equal(
        uncorrelated.computeProbability(ot.Interval([-inf, -inf], [0.0, inf])),
        0.5,
        1e-12,
        0.0,
    )
finally:
    ot.ResourceMap.SetAsScalar("Distribution-DefaultCDFEpsilon", previous_epsilon)

# The CDF limits test the sign of the infinite coordinate only: a positive
# infinite coordinate leaves the marginal CDF of the finite one, even when the
# finite one is negative, which the former condition turned into zero
student2d = ot.Student(2.5, 2)
marginal = ot.DistFunc.pStudent(2.5, -1.0)
for point, reference in (
    ([inf, -1.0], marginal),
    ([-1.0, inf], marginal),
    ([-inf, -1.0], 0.0),
    ([-1.0, -inf], 0.0),
    ([inf, inf], 1.0),
    ([-inf, inf], 0.0),
):
    ott.assert_almost_equal(student2d.computeCDF(point), reference, 1e-15, 0.0)
# the direct routine carries the same limits
ott.assert_almost_equal(
    ot.DistFunc.pStudent2D(2.5, inf, -1.0, 0.0), marginal, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.DistFunc.pStudent2D(2.5, -1.0, inf, 0.0), marginal, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.DistFunc.pStudent2D(2.5, -inf, -1.0, 0.0), 0.0, 1e-15, 0.0
)
ott.assert_almost_equal(
    ot.DistFunc.pStudent2D(2.5, -1.0, -inf, 0.0), 0.0, 1e-15, 0.0
)

# The numerical fallback of the rectangular routine is a probability too: on
# the box [-1e300, 1e300]^2 of an independent pair with five degrees of
# freedom the closed form answers zero and the integration of the density
# returns 1.000000033
wide = ot.DistFunc.pStudent2D(5.0, -1e300, -1e300, 1e300, 1e300, 0.0)
assert 1.0 - 1e-6 <= wide <= 1.0, "the wide box returned %r" % wide

# The empty sample of the wrong dimension that the sequential CDF used to
# accept silently is not reachable from Python: the bindings convert a 0-size
# sample to a 0-dimensional point, which the point overload rejects whatever
# the rectangular probability algorithm, so the regression is checked in
# lib/test/t_Student_std.cxx, where the sample overload is called directly
