#! /usr/bin/env python

import cmath
import math as m
import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

allDistributions = [ot.InverseGamma(5.5, 2.5), ot.InverseGamma(15.0, 2.5)]
for distribution in allDistributions:
    print("Distribution ", distribution)

    # Is this distribution elliptical ?
    print("Elliptical = ", distribution.isElliptical())

    # Is this distribution continuous ?
    print("Continuous = ", distribution.isContinuous())

    # Test for realization of distribution
    oneRealization = distribution.getRealization()
    print("oneRealization=", oneRealization)

    # Define a point
    point = ot.Point(
        distribution.getDimension(),
        2.0 / (distribution.getLambda() * distribution.getK()),
    )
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

    ot.Log.Show(ot.Log.TRACE)
    validation = ott.DistributionValidation(distribution)
    validation.skipMinimumVolumeLevelSet()  # level set over-covers heavy right tail
    validation.run()

# Roughness: analytic value lambda * Gamma(2k+1) / (2^(2k+1) * Gamma(k)^2)
ott.assert_almost_equal(
    ot.InverseGamma(2.0, 3.0).getRoughness(),
    3.0 * m.exp(m.lgamma(5.0) - 5.0 * m.log(2.0)),
)

# Subnormal x underflows the density to 0: DDF must stay 0, not nan
tinyIG = ot.InverseGamma(2.0, 1.0)
for x in [5e-324, 1e-320, 1e-310]:
    ott.assert_almost_equal(float(tinyIG.computePDF([x])), 0.0)
    ott.assert_almost_equal(tinyIG.computeDDF([x]), [0.0])

# Direct logarithmic characteristic function from the complex Bessel K
# evaluation, including the large-shape series path and the small-argument
# branch on both sides of zero.
inverse_gamma_log_cf_cases = [
    (2.0, 1.0, 0.5, complex(0.84156523861026, 0.3549534413309312),
     complex(-0.09062666596478558, 0.3991381580746505)),
    (5.5, 2.5, 1.0e-8, complex(1.0, 5.555555555555556e-09),
     complex(-4.409171075837742e-18, 5.555555555555556e-09)),
    (5.5, 2.5, 0.5, complex(0.951884028034729, 0.2699305252934525),
     complex(-0.01063955581191436, 0.2763207248177621)),
    (5.5, 2.5, 5.0, complex(-0.412650503701438, 0.4027318018145761),
     complex(-0.5505977976698883, 2.368358370404883)),
    (0.5, 1.0, 0.5, complex(0.1987661103464129, 0.3095598756531122),
     complex(-1.0, 1.0)),
    (20.0, 1.0, 0.01, complex(0.9999998538011741, 0.0005263157608072475),
     complex(-7.694675265329771e-09, 0.0005263157891560506)),
    (100.0, 1.0, 0.1, complex(0.9999994846423879, 0.001010100833002168),
     complex(-5.205632909837591e-09, 0.001010101010028732)),
    (100.0, 1.0, 100.0, complex(0.5290757623328227, 0.8424514207500838),
     complex(-0.005204210781343154, 1.010028765919043)),
    (2.0, 1.0, 10000.0, complex(-2.95451616044594e-59, 6.132093324783506e-59),
     complex(-133.9346069206196, 2.019787953913232)),
]
for k, lambda_, x, cf_ref, log_cf_ref in inverse_gamma_log_cf_cases:
    distribution = ot.InverseGamma(k, lambda_)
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
assert ot.InverseGamma(5.5, 2.5).computeLogCharacteristicFunction(0.0) == 0.0
