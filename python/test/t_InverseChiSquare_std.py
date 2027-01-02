#! /usr/bin/env python

import cmath
import math as m
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

allDistributions = [ot.InverseChiSquare(10.5), ot.InverseChiSquare(15.0)]
for n in range(len(allDistributions)):
    distribution = allDistributions[n]
    print("Distribution ", distribution)

    # Is this distribution elliptical ?
    print("Elliptical = ", distribution.isElliptical())

    # Is this distribution continuous ?
    print("Continuous = ", distribution.isContinuous())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", oneRealization)

    # Define a point
    point = ot.Point(distribution.getDimension(), 2.0 / distribution.getNu())
    print("Point= ", point)

    # Show PDF and CDF of point
    DDF = distribution.computeDDF(point)
    print("ddf     =", DDF)
    LPDF = distribution.computeLogPDF(point)
    print("log pdf= %.12g" % LPDF)
    PDF = distribution.computePDF(point)
    print("pdf     =%.6g" % PDF)
    CDF = distribution.computeCDF(point)
    print("cdf= %.12g" % CDF)
    CCDF = distribution.computeComplementaryCDF(point)
    print("ccdf= %.12g" % CCDF)
    Survival = distribution.computeSurvivalFunction(point)
    print("survival= %.12g" % Survival)
    CF = distribution.computeCharacteristicFunction(point[0])
    LCF = distribution.computeLogCharacteristicFunction(point[0])
    ott.assert_almost_equal(cmath.exp(LCF), CF, 1e-12, 1e-300)
    assert abs(CF) <= 1.0 + 1e-12
    PDFgr = distribution.computePDFGradient(point)
    print("pdf gradient     =", PDFgr)
    CDFgr = distribution.computeCDFGradient(point)
    print("cdf gradient     =", CDFgr)
    quantile = distribution.computeQuantile(0.95)
    print("quantile=", quantile)
    print("cdf(quantile)= %.2f" % distribution.computeCDF(quantile))
    # Get 95% survival function
    inverseSurvival = ot.Point(distribution.computeInverseSurvivalFunction(0.95))
    print("InverseSurvival=", repr(inverseSurvival))
    print(
        "Survival(inverseSurvival)=%.6f"
        % distribution.computeSurvivalFunction(inverseSurvival)
    )
    print("entropy=%.6f" % distribution.computeEntropy())

    # Confidence regions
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
    print("mean=", mean)
    covariance = distribution.getCovariance()
    print("covariance=", covariance)
    correlation = distribution.getCorrelation()
    print("correlation=", correlation)
    spearman = distribution.getSpearmanCorrelation()
    print("spearman=", spearman)
    kendall = distribution.getKendallTau()
    print("kendall=", kendall)
    parameters = distribution.getParametersCollection()
    print("parameters=", parameters)
    print("Standard representative=", distribution.getStandardRepresentative())

    standardDeviation = distribution.getStandardDeviation()
    print("standard deviation=", standardDeviation)
    skewness = distribution.getSkewness()
    print("skewness=", skewness)
    kurtosis = distribution.getKurtosis()
    print("kurtosis=", kurtosis)

    # computeProba test with bound far away
    p = distribution.computeProbability(
        ot.Interval(-ot.SpecFunc.Infinity, ot.SpecFunc.Infinity)
    )
    ott.assert_almost_equal(p, 1.0)

    ot.Log.Show(ot.Log.TRACE)
    validation = ott.DistributionValidation(distribution)
    validation.skipMinimumVolumeLevelSet()  # level set over-covers heavy right tail
    validation.run()

# Roughness: analytic value Gamma(nu+1) / (2^nu * Gamma(nu/2)^2)
ott.assert_almost_equal(
    ot.InverseChiSquare(5.0).getRoughness(),
    m.exp(m.lgamma(6.0) - 5.0 * m.log(2.0) - 2.0 * m.lgamma(2.5)),
)

# InverseChiSquare(nu) is the InverseGamma(nu / 2, 1 / 2) law: exercise both
# the complex Bessel K branch and the large-shape series.
inverse_chi_square_log_cf_cases = [
    (10.5, 0.5, complex(0.9977415951547062, 0.05874014427026272),
     complex(-0.0005309341659635224, 0.05880522578759527)),
    (15.0, 0.5, complex(0.9991261630300123, 0.03844535671765376),
     complex(-0.0001344505232118219, 0.03846000685729645)),
    (10.5, 5.0, complex(0.8008161323305586, 0.5192911649685216),
     complex(-0.0466227708202629, 0.5752865267016739)),
    (15.0, 100.0, complex(0.1392749177396356, -0.07255000447717133),
     complex(-1.85126599645212, -0.4802370692261481)),
    (200.0, 0.01, complex(0.9999999987116058, 5.050505048291315e-05),
     complex(-1.301408227814265e-11, 5.050505050504147e-05)),
    (200.0, 0.1, complex(0.9999998711605883, 0.000505050482913149),
     complex(-1.301408227726215e-09, 0.0005050505050414704)),
]
for nu, x, cf_ref, log_cf_ref in inverse_chi_square_log_cf_cases:
    distribution = ot.InverseChiSquare(nu)
    cf = distribution.computeCharacteristicFunction(x)
    log_cf = distribution.computeLogCharacteristicFunction(x)
    ott.assert_almost_equal(cf, cf_ref, 1e-12, 1e-70)
    ott.assert_almost_equal(log_cf, log_cf_ref, 1e-11, 1e-12)
    ott.assert_almost_equal(cmath.exp(log_cf), cf, 1e-12, 1e-70)
    ott.assert_almost_equal(
        distribution.computeCharacteristicFunction(-x), cf.conjugate(), 1e-12, 1e-70
    )
    ott.assert_almost_equal(
        distribution.computeLogCharacteristicFunction(-x),
        log_cf.conjugate(),
        1e-12,
        1e-12,
    )
assert ot.InverseChiSquare(10.5).computeLogCharacteristicFunction(0.0) == 0.0
