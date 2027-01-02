import openturns as ot
import openturns.testing as ott
from openturns.usecases.fire_satellite import FireSatelliteModel
import os
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

ot.TESTPREAMBLE()


def use_case_1(X, Y):
    """
    optim problem (scale)
    Dirac model
    """
    ot.ResourceMap.Reset()
    basis = ot.LinearBasisFactory(inputDimension).build()
    # Case of a misspecified covariance model
    covarianceModel = ot.DiracCovarianceModel(inputDimension)
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel, basis)
    assert algo.getOptimizeParameters()
    assert algo.getKeepCholeskyFactor()
    algo.setKeepCholeskyFactor(False)
    algo.run()
    cov_amplitude = [0.19575]
    trend_coefficients = [-0.1109, 1.0149]
    result = algo.getResult()
    ott.assert_almost_equal(
        result.getCovarianceModel().getAmplitude(), cov_amplitude, 1e-4, 1e-4
    )
    ott.assert_almost_equal(
        result.getTrendCoefficients(), trend_coefficients, 1e-4, 1e-4
    )


def use_case_2(X, Y):
    """
    No optim with Dirac model
    """
    ot.ResourceMap.Reset()
    basis = ot.LinearBasisFactory(inputDimension).build()
    # Case of a misspecified covariance model
    covarianceModel = ot.DiracCovarianceModel(inputDimension)
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel, basis)
    assert algo.getKeepCholeskyFactor()
    algo.setKeepCholeskyFactor(False)
    algo.setOptimizeParameters(False)
    algo.run()
    cov_amplitude = [1]
    trend_coefficients = [-0.1109, 1.01498]
    result = algo.getResult()
    ott.assert_almost_equal(
        result.getCovarianceModel().getAmplitude(), cov_amplitude, 1e-4, 1e-4
    )
    ott.assert_almost_equal(
        result.getTrendCoefficients(), trend_coefficients, 1e-4, 1e-4
    )


def use_case_3(X, Y):
    """
    full optim problem (scale)
    analytical variance estimate
    """
    ot.ResourceMap.Reset()
    basis = ot.LinearBasisFactory(inputDimension).build()
    # Case of a misspecified covariance model
    covarianceModel = ot.AbsoluteExponential(inputDimension)
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel, basis)
    assert algo.getOptimizeParameters()
    algo.setKeepCholeskyFactor(False)
    algo.run()
    cov_param = [0.0078, 0.19575]
    trend_coefficients = [-0.110943, 1.01498]
    result = algo.getResult()
    assert (
        algo.getOptimizationAlgorithm().getImplementation().getClassName() == "Cobyla"
    )
    print(result.getCovarianceModel().getParameter())
    ott.assert_almost_equal(
        result.getCovarianceModel().getParameter(), cov_param, 1e-4, 1e-4
    )
    print(result.getTrendCoefficients())
    ott.assert_almost_equal(
        result.getTrendCoefficients(), trend_coefficients, 1e-4, 1e-4
    )


def use_case_4(X, Y):
    """
    optim problem (scale)
    Biased variance estimate
    """
    ot.ResourceMap.Reset()
    ot.ResourceMap.SetAsBool("GeneralLinearModelAlgorithm-UnbiasedVariance", False)
    basis = ot.LinearBasisFactory(inputDimension).build()
    # Case of a misspecified covariance model
    covarianceModel = ot.AbsoluteExponential(inputDimension)
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel, basis)
    assert algo.getKeepCholeskyFactor()
    assert algo.getOptimizeParameters()
    algo.setKeepCholeskyFactor(False)
    algo.run()
    result = algo.getResult()
    assert (
        algo.getOptimizationAlgorithm().getImplementation().getClassName() == "Cobyla"
    )
    print(result.getCovarianceModel().getParameter())
    ott.assert_almost_equal(
        result.getCovarianceModel().getParameter(), [0.0078, 0.19575], 1e-4, 1e-4
    )
    print(result.getTrendCoefficients())
    ott.assert_almost_equal(
        result.getTrendCoefficients(), [-0.110943, 1.01498], 1e-4, 1e-4
    )


def use_case_5(X, Y):
    """
    full optim problem (scale, amplitude)
    """
    ot.ResourceMap.Reset()
    ot.ResourceMap.SetAsBool("GaussianProcessFitter-UnbiasedVariance", False)
    ot.ResourceMap.SetAsBool(
        "GaussianProcessFitter-UseAnalyticalAmplitudeEstimate", False
    )
    basis = ot.LinearBasisFactory(inputDimension).build()
    # Case of a misspecified covariance model
    covarianceModel = ot.AbsoluteExponential(inputDimension)

    algo = ot.GaussianProcessFitter(X, Y, covarianceModel, basis)
    assert algo.getKeepCholeskyFactor()
    assert algo.getOptimizeParameters()
    algo.setKeepCholeskyFactor(False)
    bounds = ot.Interval([1e-2] * 2, [100] * 2)
    algo.setOptimizationBounds(bounds)
    algo.run()
    result = algo.getResult()
    assert (
        algo.getOptimizationAlgorithm().getImplementation().getClassName() == "Cobyla"
    )
    print(result.getCovarianceModel().getParameter())
    cov_param = [8.499, 0.9998]
    ott.assert_almost_equal(
        result.getCovarianceModel().getParameter(), cov_param, 1e-3, 1e-3
    )
    print(result.getTrendCoefficients())
    trend_coefficients = [0.09867, 0.995]
    ott.assert_almost_equal(
        result.getTrendCoefficients(), trend_coefficients, 1e-4, 1e-4
    )


def use_case_6(X, Y):
    ot.RandomGenerator.SetSeed(0)
    ot.ResourceMap.Reset()
    ot.ResourceMap.SetAsBool(
        "GaussianProcessFitter-UseAnalyticalAmplitudeEstimate", False
    )
    covarianceModel = ot.AbsoluteExponential()
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel)
    assert algo.getKeepCholeskyFactor()
    algo.setKeepCholeskyFactor(False)
    assert algo.getOptimizeParameters()
    algo.run()
    result = algo.getResult()
    assert (
        algo.getOptimizationAlgorithm().getImplementation().getClassName() == "Cobyla"
    )
    print(result.getCovarianceModel().getParameter())
    cov_param = [2.55922, 1]
    ott.assert_almost_equal(
        result.getCovarianceModel().getParameter(), cov_param, 1e-4, 1e-4
    )
    ott.assert_almost_equal(result.getTrendCoefficients(), [])


def use_case_7(X, Y):
    ot.RandomGenerator.SetSeed(0)
    ot.ResourceMap.Reset()
    ot.ResourceMap.SetAsScalar(
        "GaussianProcessFitter-OptimizationLowerBoundScaleFactor", 0.0
    )
    covarianceModel = ot.AbsoluteExponential()
    with ott.assert_raises(TypeError):
        algo = ot.GaussianProcessFitter(X, Y, covarianceModel)
        algo.run()


def use_case_8(X, Y):
    ot.RandomGenerator.SetSeed(0)
    ot.ResourceMap.Reset()
    covarianceModel = ot.AbsoluteExponential()
    algo = ot.GaussianProcessFitter(X, Y, covarianceModel)
    algo.run()
    result = algo.getResult()
    scale0, amplitude0 = result.getCovarianceModel().getParameter()
    algo.setNoise([1.0] * len(X))
    algo.run()
    result = algo.getResult()
    scale1, amplitude1 = result.getCovarianceModel().getParameter()
    assert scale1 < scale0, "scale comparison"
    assert amplitude1 < amplitude0, "amplitude comparison"


def bugfix_optim_no_feasible():
    ot.RandomGenerator.SetSeed(0)
    ot.ResourceMap.Reset()

    m = FireSatelliteModel()
    model = m.model
    inputDistribution = m.distribution

    experiment = ot.LHSExperiment(inputDistribution, 10 * m.dim)
    inputTrainingSet = experiment.generate()
    outputTrainingSet = model(inputTrainingSet)
    linear_basis = ot.LinearBasisFactory(m.dim).build()
    basis = ot.Basis(
        [
            ot.AggregatedFunction([linear_basis.build(k)] * 3)
            for k in range(linear_basis.getSize())
        ]
    )

    myCov1 = ot.MaternModel([1.0] * m.dim, 2.5)
    myCov2 = ot.SquaredExponential([1.0] * m.dim)
    myCov3 = ot.MaternModel([1.0] * m.dim, 2.5)

    # optimal we should get after the optimization process
    optimal_cov_parameter = [
        7.874e06,
        1513,
        1413,
        43.96,
        5.509,
        4.625,
        5.159,
        0.6612,
        3.245,
        4.945,
        8.074,
        5.419,
    ]
    covarianceModel = ot.TensorizedCovarianceModel([myCov1, myCov2, myCov3])

    scaleOptimizationBounds = ot.Interval(
        [1.0e6, 1.0e3, 1.0e3, 1.0, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1],
        [2.0e7, 2.0e3, 2.0e3, 1e2, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0],
    )

    algo = ot.GaussianProcessFitter(
        inputTrainingSet, outputTrainingSet, covarianceModel, basis
    )
    algo.setOptimizationBounds(scaleOptimizationBounds)
    algo.setOptimizeParameters(True)
    algo.run()
    # Get result & residual
    result = algo.getResult()
    residual = result.getMetaModel()(inputTrainingSet) - outputTrainingSet
    # Define multivariate square function
    sqr_func = ot.SymbolicFunction(["x", "y", "z"], ["x*x", "y*y", "z*z"])
    # Squared residual
    squared_epsilon = sqr_func(residual).computeMean()
    ott.assert_almost_equal(
        result.getCovarianceModel().getParameter(), optimal_cov_parameter, 1e-1, 1e-3
    )
    ott.assert_almost_equal(squared_epsilon, [7.248e-06, 298.4, 0.9051], 5e-1, 1e-3)


def bugfix_starting_point_out_of_bounds():
    ot.RandomGenerator.SetSeed(0)
    ot.ResourceMap.Reset()

    size = 30
    x = ot.Sample([[i / (size - 1)] for i in range(size)])
    y = ot.SymbolicFunction(["x"], ["sin(6*x)"])(x)
    basis = ot.ConstantBasisFactory(1).build()

    def build(covarianceModel, startingSample=None):
        algo = ot.GaussianProcessFitter(x, y, covarianceModel, basis)
        if startingSample is not None:
            algo.setOptimizationAlgorithm(ot.MultiStart(ot.Cobyla(), startingSample))
        return algo

    def check_message(algo, expected):
        try:
            algo.run()
        except TypeError as exc:
            assert expected in str(exc), str(exc)
        else:
            raise AssertionError("expected an exception")

    key = "GaussianProcessFitter-OptimizationNormalization"

    def check_starting_sample(algo, expected):
        # the solver is stored as it ran, so its starting points can be normalized
        sample = algo.getOptimizationAlgorithm().getStartingSample()
        if ot.ResourceMap.GetAsBool(key):
            bounds = algo.getOptimizationBounds()
            sample *= bounds.getUpperBound() - bounds.getLowerBound()
            sample += bounds.getLowerBound()
        ott.assert_almost_equal(sample, ot.Sample(expected))

    for normalization in [True, False]:
        ot.ResourceMap.SetAsBool(key, normalization)

        # multi-start, the point is given in the original space
        startingSample = ot.Sample([[0.3], [5.0], [6.0]])
        algo = build(ot.SquaredExponential(1), startingSample)
        solver = algo.getOptimizationAlgorithm()
        message = "[5] of index 1 is outside the optimization bounds [0.001, 2]"
        check_message(algo, message)
        for point in [[float("nan")], [2.1], [1e-4]]:
            with ott.assert_raises(TypeError):
                build(ot.SquaredExponential(1), [[0.3], point]).run()

        # the algorithm is left unchanged, so it can run with larger bounds
        assert repr(algo.getOptimizationAlgorithm()) == repr(solver)
        algo.setOptimizationBounds(ot.Interval(1e-3, 10.0))
        algo.run()
        check_starting_sample(algo, startingSample)

        # the solver can run again
        solver = algo.getOptimizationAlgorithm()
        optimalPoint = solver.getResult().getOptimalPoint()
        solver.run()
        ott.assert_almost_equal(solver.getResult().getOptimalPoint(), optimalPoint)

        # the starting points are still the ones of the user for the next runs
        for value in [normalization, not normalization, normalization]:
            ot.ResourceMap.SetAsBool(key, value)
            algo.setOptimizationBounds(ot.Interval(0.2, 6.0))
            algo.run()
            check_starting_sample(algo, startingSample)
        algo.setOptimizationBounds(ot.Interval(1e-3, 5.5))
        check_message(algo, "[6] of index 2 is outside")
        algo.setOptimizationAlgorithm(ot.MultiStart(ot.Cobyla(), [[0.7]]))
        algo.run()
        check_starting_sample(algo, [[0.7]])

        # single start
        algo = build(ot.SquaredExponential([5.0], [1.0]))
        message = "[5] given by the covariance model parameters [scale_0] is outside the optimization bounds [0.001, 2]"
        check_message(algo, message)
        algo.getReducedLogLikelihoodFunction()([0.5])
        check_message(algo, message)
        algo.setOptimizationBounds(ot.Interval(1e-3, 10.0))
        algo.run()

        # the bounds are included
        build(ot.SquaredExponential(1), [[1e-3], [2.0]]).run()
        build(ot.SquaredExponential([2.0], [1.0])).run()

        # the covariance model is not a starting point with multi-start
        build(ot.SquaredExponential([5.0], [1.0]), [[0.3]]).run()

        # neither the default parameters nor the ones of a previous run are set by the user
        algo = build(ot.SquaredExponential(1))
        for lower in [1.5, 5.0]:
            algo.setOptimizationBounds(ot.Interval(lower, 2.0 * lower))
            algo.run()
        algo = build(ot.SquaredExponential([0.5], [1.0]))
        algo.run()
        algo.setOptimizationBounds(ot.Interval(0.5, 1.0))
        algo.run()

        # even if the estimate of the previous run is the starting point of the user
        algo = build(ot.SquaredExponential([0.5], [1.0]))
        solver = ot.Cobyla()
        solver.setMaximumCallsNumber(1)
        solver.setCheckStatus(False)
        algo.setOptimizationAlgorithm(solver)
        algo.run()
        ott.assert_almost_equal(algo.getResult().getCovarianceModel().getScale(), [0.5])
        algo.setOptimizationBounds(ot.Interval(1.0, 2.0))
        algo.run()
    ot.ResourceMap.Reset()

    # the default scale of these models can be changed, also when they are part of another model
    for model in [
        ot.AbsoluteExponential,
        ot.GeneralizedExponential,
        ot.MaternModel,
        ot.SquaredExponential,
    ]:
        ot.ResourceMap.SetAsScalar(model.__name__ + "-DefaultTheta", 5.0)
        build(model(1)).run()
        build(ot.ProductCovarianceModel([model(1)])).run()
        ot.ResourceMap.Reset()

    # the starting points set by the user are saved
    if ot.PlatformInfo.HasFeature("libxml2"):
        fileName = "fitter_starting_points.xml"
        algo = build(ot.SquaredExponential(1), [[0.3], [1.5]])
        algo.run()
        study = ot.Study(fileName)
        study.add("multi", algo)
        study.add("single", build(ot.SquaredExponential([5.0], [1.0])))
        study.save()
        study = ot.Study(fileName)
        study.load()
        algo = ot.GaussianProcessFitter()
        study.fillObject("multi", algo)
        algo.setOptimizationBounds(ot.Interval(1e-3, 1.0))
        check_message(algo, "[1.5] of index 1 is outside")
        algo = ot.GaussianProcessFitter()
        study.fillObject("single", algo)
        check_message(algo, "[5] given by the covariance model parameters")
        os.remove(fileName)

        with TemporaryDirectory() as directory:
            fileName = os.path.join(directory, "legacy_multistart.xml")
            bounds = ot.Interval(10.0, 20.0)
            algo = build(ot.AbsoluteExponential(1), [[12.5], [17.5]])
            algo.setOptimizationBounds(bounds)
            algo.run()
            ott.assert_almost_equal(
                algo.getOptimizationAlgorithm().getStartingSample(),
                ot.Sample([[0.25], [0.75]]),
            )
            # Reset the fitted study before saving it, leaving the solver's normalized sample.
            algo.setOptimizationBounds(bounds)
            study = ot.Study(fileName)
            study.add("multi", algo)
            study.save()

            # Legacy fitters stored the solver without either starting-point attribute.
            tree = ElementTree.parse(fileName)
            fitter = tree.find("./object[@class='GaussianProcessFitter']")
            del fitter.attrib["isUserStartingPoint_"]
            fitter.remove(fitter.find("./object[@member='startingSample_']"))
            tree.write(fileName, encoding="utf-8", xml_declaration=True)

            for lower, upper, center in [(10.0, 20.0, 15.0), (20.0, 40.0, 30.0)]:
                study = ot.Study(fileName)
                study.load()
                algo = ot.GaussianProcessFitter()
                study.fillObject("multi", algo)
                algo.setOptimizationBounds(ot.Interval(lower, upper))
                algo.run()
                check_starting_sample(algo, [[center], [center]])
                # A resaved legacy study still has no original-unit starting sample.
                study = ot.Study(fileName)
                study.add("multi", algo)
                study.save()

            algo.setOptimizationAlgorithm(ot.MultiStart(ot.Cobyla(), [[0.5]]))
            check_message(algo, "[0.5] of index 0 is outside")

    # default value of the other parameters
    xLevel = ot.Sample([[i % 3] for i in range(size)])
    covarianceModel = ot.LatentVariableModel(3, 1)
    ot.GaussianProcessFitter(xLevel, y, covarianceModel, basis).run()
    for value in [-1.0, float("nan")]:
        covarianceModel.setLatentVariables([1.0, value])
        with ott.assert_raises(TypeError):
            ot.GaussianProcessFitter(xLevel, y, covarianceModel, basis).run()
    bounds = ot.Interval([1e-3, 2.0], [2.0, 3.0])
    for nu, isDefault in [(1.5, True), (1.0, False)]:
        covarianceModel = ot.MaternModel([1.0], nu)
        covarianceModel.setActiveParameter([0, 2, 3])
        algo = ot.GaussianProcessFitter(x, y, covarianceModel, basis)
        algo.setOptimizationBounds(bounds)
        solver = algo.getOptimizationAlgorithm()
        solver.setMaximumCallsNumber(5)
        algo.setOptimizationAlgorithm(solver)
        if isDefault:
            algo.run()
        else:
            check_message(algo, "[1,1] given by the covariance model parameters")
    covarianceModel = ot.SquaredExponential([0.5], [1.0])
    covarianceModel.activateNuggetFactor(True)
    for nuggetFactor, isDefault in [(None, True), (1e-3, False)]:
        if nuggetFactor is not None:
            covarianceModel.setNuggetFactor(nuggetFactor)
        algo = ot.GaussianProcessFitter(x, y, covarianceModel, basis)
        algo.setOptimizationBounds(ot.Interval([1e-3, 1e-2], [2.0, 1.0]))
        if isDefault:
            algo.run()
        else:
            check_message(algo, "[0.5,0.001] given by the covariance model parameters")


def test_hmat_missing():
    # Without HMat support, HMAT backend must raise, not crash
    if ot.PlatformInfo.HasFeature("hmat"):
        return
    oldMethod = ot.ResourceMap.GetAsString("GaussianProcessFitter-LinearAlgebra")
    ot.ResourceMap.SetAsString("GaussianProcessFitter-LinearAlgebra", "HMAT")
    try:
        x = ot.Sample([[i / 9.0] for i in range(10)])
        y = ot.SymbolicFunction(["x"], ["sin(6*x)+x"])(x)
        with ott.assert_raises(Exception):
            algo = ot.GaussianProcessFitter(
                x, y, ot.MaternModel([1.0], 2.5), ot.ConstantBasisFactory(1).build()
            )
            algo.run()
    finally:
        ot.ResourceMap.SetAsString("GaussianProcessFitter-LinearAlgebra", oldMethod)


if __name__ == "__main__":

    ot.RandomGenerator.SetSeed(0)
    sampleSize = 40
    inputDimension = 1

    # Create the function to estimate
    model = ot.SymbolicFunction(["x0"], ["x0"])

    X = ot.Sample(sampleSize, inputDimension)
    for i in range(sampleSize):
        X[i, 0] = 3.0 + (8.0 * i) / sampleSize
    Y = model(X)

    # Add a small noise to data
    Y += (
        ot.GaussianProcess(ot.AbsoluteExponential([0.1], [0.2]), ot.Mesh(X))
        .getRealization()
        .getValues()
    )
    use_case_1(X, Y)
    use_case_2(X, Y)
    use_case_3(X, Y)
    use_case_4(X, Y)
    use_case_5(X, Y)
    use_case_6(X, Y)
    use_case_7(X, Y)
    use_case_8(X, Y)
    # fix https://github.com/openturns/openturns/issues/2953
    bugfix_optim_no_feasible()
    # fix https://github.com/openturns/openturns/issues/3527
    bugfix_starting_point_out_of_bounds()
    test_hmat_missing()
