"""Check selected Gibbs updates against the full finite covariance matrix."""

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()


def reference(covariance, mesh, sweeps, seed):
    """Path oracle using the full covariance, not blocks from the sampler."""
    ot.RandomGenerator.SetSeed(seed)
    n = covariance.getDimension()
    permutations = ot.KPermutationsDistribution(n, n).getSample(sweeps)
    x = [0.0] * n
    for permutation in permutations:
        for coordinate in permutation:
            j = int(coordinate)
            diagonal = covariance[j, j]
            random_normal = ot.DistFunc.rNormal()
            innovation = (diagonal**0.5 * random_normal - x[j]) / diagonal
            x = [value + covariance[i, j] * innovation for i, value in enumerate(x)]
    dimension = n // mesh.getVerticesNumber()
    return ot.Sample([x[i : i + dimension] for i in range(0, n, dimension)])


def covariance_fixture(dimension, size):
    """Unequal variances and nonsymmetric cross-location blocks, K = L L'."""
    n = dimension * size
    factor = [[0.0] * n for _ in range(n)]
    covariance = ot.CovarianceMatrix(n)
    for i in range(n):
        factor[i][i] = 0.6 + 0.14 * i
        for j in range(i):
            factor[i][j] = ((3 * i + 2 * j) % 7 - 3) * (0.04 + 0.003 * j)
    for i in range(n):
        for j in range(i + 1):
            covariance[i, j] = sum(factor[i][k] * factor[j][k] for k in range(j + 1))
    return covariance


def check(process, covariance, mesh, sweeps, seed, trend=None):
    ot.ResourceMap.SetAsUnsignedInteger("GaussianProcess-GibbsMaximumIteration", sweeps)
    process.setSamplingMethod(ot.GaussianProcess.GALLIGAOGIBBS)
    dimension = covariance.getDimension() // mesh.getVerticesNumber()
    ot.RandomGenerator.SetSeed(seed)
    result = process.getRealization().getValues()
    assert result.getDimension() == dimension
    assert result.getSize() == mesh.getVerticesNumber()
    expected = reference(covariance, mesh, sweeps, seed)
    if trend is not None:
        expected += trend(mesh.getVertices())
    ott.assert_almost_equal(result, expected, 2e-13, 3e-15)
    process.setSamplingMethod(ot.GaussianProcess.CHOLESKY)
    ot.RandomGenerator.SetSeed(seed)
    dense = process.getRealization().getValues()
    assert (
        max(
            abs(result[i, j] - dense[i, j])
            for i in range(mesh.getVerticesNumber())
            for j in range(dimension)
        )
        > 1e-4
    )


resource_key = "GaussianProcess-GibbsMaximumIteration"
original_sweeps = ot.ResourceMap.GetAsUnsignedInteger(resource_key)
try:
    for dimension in (2, 3):
        for size in (1, 3):
            mesh = ot.RegularGrid(0.0, 0.5, size)
            covariance = covariance_fixture(dimension, size)
            model = ot.UserDefinedCovarianceModel(mesh, covariance)
            for sweeps in (1, 3):
                for seed in (202, 411, 909):
                    check(
                        ot.GaussianProcess(model, mesh), covariance, mesh, sweeps, seed
                    )

    spatial_mesh = ot.RegularGrid(0.0, 0.5, 4)
    output_correlation = ot.CorrelationMatrix(2)
    output_correlation[1, 0] = -0.42
    exponential = ot.ExponentialModel([0.37], [0.71, 1.37], output_correlation)
    for seed in (624, 629, 638):
        check(
            ot.GaussianProcess(exponential, spatial_mesh),
            exponential.discretize(spatial_mesh),
            spatial_mesh,
            2,
            seed,
        )

    # Check that each output trend is added at the correct vertex, with a
    # nondefault nugget that changes only the corresponding covariance.
    exponential.setNuggetFactor(0.24)
    for trend in (
        ot.ConstantFunction(1, [2.0, -1.0]),
        ot.SymbolicFunction(["t"], ["2*t", "1-t^2"]),
    ):
        process = ot.GaussianProcess(
            ot.TrendTransform(trend, spatial_mesh), exponential, spatial_mesh
        )
        check(
            process, exponential.discretize(spatial_mesh), spatial_mesh, 2, 679, trend
        )

    # The scalar API has always supported this method. Check that its seeded
    # order agrees with the same mathematical oracle.
    scalar_model = ot.ExponentialModel([0.8], [1.3])
    for seed in (302, 335, 388):
        check(
            ot.GaussianProcess(scalar_model, spatial_mesh),
            scalar_model.discretize(spatial_mesh),
            spatial_mesh,
            2,
            seed,
        )
finally:
    ot.ResourceMap.SetAsUnsignedInteger(resource_key, original_sweeps)
