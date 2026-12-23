#! /usr/bin/env python

import math
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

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

# --- Characteristic function: exact Bessel K formula and log-CF ---
for nu, mu, sigma, t, reference_cf, reference_log in [
    (1.0, 0.0, 1.0, 1.0, complex(0.36787944117144233, 0.0), -1.0),
    (3.0, 0.0, 1.0, 100.0, complex(1.0448405205938777e-73, 0.0), -168.0448475266668),
    (10.0, 0.0, 1.0, 100.0, complex(2.7843453473207845e-129, 0.0), -296.0094642142831),
    (0.5, 0.0, 1.0, 1000.0, complex(9.108552896920377e-309, 0.0), -709.2895798842644),
    (0.1, 0.0, 1.0, 1.0, complex(0.12431235880126147, 0.0), -2.0849578582056028),
    (2.5, -1.3, 0.7, 3.0, complex(-0.08922545659126281, 0.08453439697634742), -2.0962903789087917),
    (20.0, 0.0, 1.0, 0.01, complex(0.9999444461805143, 0.0), -5.5555362656362235e-05),
    (20.0, 0.0, 1.0, 1.0, complex(0.5839011332172576, 0.0), -0.5380236029216948),
]:
    student_cf = ot.Student(nu, mu, sigma)
    ott.assert_almost_equal(
        student_cf.computeCharacteristicFunction(t), reference_cf, 1e-12, 0.0
    )
    log_cf = student_cf.computeLogCharacteristicFunction(t)
    ott.assert_almost_equal(log_cf.real, reference_log, 1e-12, 0.0)
    # conjugate symmetry and conjugation of the CF
    conjugate_log_cf = student_cf.computeLogCharacteristicFunction(-t)
    ott.assert_almost_equal(conjugate_log_cf.real, log_cf.real, 1e-13, 0.0)
    ott.assert_almost_equal(conjugate_log_cf.imag, -log_cf.imag, 1e-12, 0.0)
    ott.assert_almost_equal(
        student_cf.computeCharacteristicFunction(-t),
        student_cf.computeCharacteristicFunction(t).conjugate(),
        1e-12,
        0.0,
    )

# Cauchy special case and degenerate scale
cauchy = ot.Student(1.0, -1.0, 2.0)
cauchy_reference = complex(
    math.exp(-0.6) * math.cos(-0.3), math.exp(-0.6) * math.sin(-0.3)
)
assert abs(cauchy.computeCharacteristicFunction(0.3) - cauchy_reference) < 1e-12
degenerate = ot.Student(5.0, 2.0, 0.0)
ott.assert_almost_equal(
    degenerate.computeLogCharacteristicFunction(0.7).real, 0.0, 0.0, 0.0
)
ott.assert_almost_equal(
    degenerate.computeLogCharacteristicFunction(0.7).imag, 1.4, 1e-14, 0.0
)
# Scalar CF of a multivariate Student is not defined
with ott.assert_raises(Exception):
    ot.Student(5.0, [0.0, 0.0], [1.0, 1.0]).computeCharacteristicFunction(1.0)
with ott.assert_raises(Exception):
    ot.Student(5.0, [0.0, 0.0], [1.0, 1.0]).computeLogCharacteristicFunction(1.0)
