"""
Estimate a mixture of joint distributions
=========================================
"""

# %%
# The :class:`~openturns.experimental.MixtureFactory` estimates a mixture of
# joint distributions from a sample. Each component of the mixture is a joint
# distribution built from one univariate marginal per coordinate and one copula,
# so a component reads
#
# .. math::
#
#     f_k(\mathbf{x}) = c_k\bigl(u_{k,1}(x_1), \dots, u_{k,d}(x_d)\bigr)
#     \prod_{j=1}^{d} f_{k,j}(x_j)
#
# where :math:`f_{k,j}` is the density of the marginal of component :math:`k` at
# coordinate :math:`j` and :math:`c_k` the density of its copula. The mixture is
#
# .. math::
#
#     p(\mathbf{x}) = \sum_{k=1}^{K} \tau_k f_k(\mathbf{x}).
#
# The factory fits all the marginals of all the components in one family given
# by a marginal factory, all the copulas in one family given by a copula factory,
# and selects the number of components :math:`K`. It also selects how the copula
# parameters are shared among the components, which it calls the dependence
# structure:
#
# - ``INDEPENDENT``: every component has the independent copula, so the
#   components are products of their marginals;
# - ``COMMON``: the components share one copula parameter vector;
# - ``FREE``: every component has its own copula parameter vector.
#
# This example fits a sample drawn from a known mixture of three bivariate
# normal distributions, then the same sample with the wrong marginal and copula
# families, then a one dimensional sample, and reads the estimated weights,
# correlations and criteria. The four dimensional case has its own example.

# %%
import openturns as ot
import openturns.experimental as otexp
import matplotlib.pyplot as plt

# %%
# The observed sample
# -------------------
#
# The sample is drawn from a mixture of three bivariate normal distributions
# with different covariance structures: a strongly correlated one, a negatively
# correlated one and a moderately correlated one, with different scales.
#
# .. math::
#
#     p(\mathbf{x}) = 0.4 \, \cN(\mathbf{x}; (-2, -2), \mat{R}_1)
#     + 0.35 \, \cN(\mathbf{x}; (2, 0), \mat{R}_2)
#     + 0.25 \, \cN(\mathbf{x}; (0.5, 2.5), \mat{R}_3)

# %%
ot.RandomGenerator.SetSeed(12345)
trueAtoms = [
    ot.Normal([-2.0, -2.0], [1.0, 0.5], ot.CorrelationMatrix([[1.0, 0.8], [0.8, 1.0]])),
    ot.Normal([2.0, 0.0], [0.6, 1.2], ot.CorrelationMatrix([[1.0, -0.3], [-0.3, 1.0]])),
    ot.Normal([0.5, 2.5], [0.8, 0.8], ot.CorrelationMatrix([[1.0, 0.5], [0.5, 1.0]])),
]
trueMixture = ot.Mixture(trueAtoms, [0.4, 0.35, 0.25])
sample = trueMixture.getSample(1000)

# %%
# The optimization boxes
# ----------------------
#
# Every block of the maximization step is optimized on a box: the marginal
# family is fitted on ``marginalBounds`` and the copula family on
# ``copulaBounds``. The box of the normal family has one coordinate for the mean
# and one for the standard deviation, which must stay positive; the box of the
# bivariate normal copula has one coordinate, the correlation.

# %%
marginalBounds = ot.Interval([-6.0, 0.05], [6.0, 6.0])
copulaBounds = ot.Interval([-0.95], [0.95])

# %%
# A first fit, illustrated
# ------------------------
#
# The number of components is fixed to three here, and the dependence structure
# to ``FREE``, so that the fitted mixture can be compared with the true one
# component by component. The factory returns the mixture and a diagnostics
# object, which holds the criteria and the labels of the observations.

# %%
factory = otexp.MixtureFactory(ot.NormalFactory(), ot.NormalCopulaFactory(), [3])
factory.setModelTypes([otexp.MixtureFactory.FREE])
factory.setMarginalOptimizationBounds(marginalBounds)
factory.setCopulaOptimizationBounds(copulaBounds)
factory.setRandomSeed(0)
mixture, diagnostics = factory.buildAsMixture(sample)

# %%
print(f"estimated number of components: {len(mixture.getDistributionCollection())}")
print(f"estimated weights: {mixture.getWeights()}")
print(f"BIC: {diagnostics.getBIC():.6f}")
for index, atom in enumerate(mixture.getDistributionCollection()):
    print(f"component {index}: mean={atom.getMean()}, copula={atom.getCopula()}")

# %%
# The left panel below shows the marginal density of the first coordinate: the
# histogram of the sample, the marginal of each estimated component and the
# marginal of the mixture, which is their weighted sum. The right panel shows
# the sample coloured by the component with the largest responsibility, which is
# the label of the observation, and the estimated component means; the crosses
# are the true means. The two panels are drawn in the same block on purpose:
# the gallery captures the figure when the block ends, so a panel drawn in a
# later block would be missing from the image.

# %%
gridValues = [-6.0 + 0.05 * i for i in range(221)]
mixtureMarginal = mixture.getMarginal(0)
mixtureDensity = [mixtureMarginal.computePDF(x) for x in gridValues]
atomDensities = [
    [atom.getMarginal(0).computePDF(x) for x in gridValues]
    for atom in mixture.getDistributionCollection()
]

figure, (densityAxes, labelAxes) = plt.subplots(1, 2, figsize=(12.0, 4.0))
firstCoordinate = [point[0] for point in sample]
densityAxes.hist(firstCoordinate, bins=40, density=True, alpha=0.25, color="grey")
densityAxes.plot(gridValues, mixtureDensity, color="black", linewidth=2.0)
for index, density in enumerate(atomDensities):
    densityAxes.plot(gridValues, density, linestyle="--", label=f"component {index + 1}")
densityAxes.set_xlabel("x1")
densityAxes.set_ylabel("density")
densityAxes.set_title("Marginal density of the mixture")
densityAxes.legend()

colors = ["tab:blue", "tab:orange", "tab:green"]
labels = diagnostics.getLabels()
for index in range(len(mixture.getDistributionCollection())):
    points = [sample[i] for i in range(sample.getSize()) if labels[i] == index]
    labelAxes.scatter(
        [point[0] for point in points],
        [point[1] for point in points],
        s=6,
        color=colors[index % len(colors)],
        label=f"component {index + 1}",
    )
for index, atom in enumerate(mixture.getDistributionCollection()):
    mean = atom.getMean()
    labelAxes.plot(
        mean[0],
        mean[1],
        marker="o",
        linestyle="none",
        color=colors[index % len(colors)],
        markersize=9,
        markeredgecolor="black",
        label=f"mean {index + 1}",
    )
for index, atom in enumerate(trueAtoms):
    mean = atom.getMean()
    labelAxes.plot(
        mean[0],
        mean[1],
        marker="x",
        linestyle="none",
        color="black",
        markersize=10,
        label="true mean" if index == 0 else None,
    )
labelAxes.set_xlabel("x1")
labelAxes.set_ylabel("x2")
labelAxes.set_title("Observations by most probable component")
labelAxes.legend()
plt.show()

# %%
# The dependence structures
# -------------------------
#
# The same sample is now fitted with each of the three dependence structures,
# over the candidate numbers of components one to three. All the fits share the
# same families and the same boxes, so their criteria are comparable.

# %%
structures = [
    ("INDEPENDENT", otexp.MixtureFactory.INDEPENDENT),
    ("COMMON", otexp.MixtureFactory.COMMON),
    ("FREE", otexp.MixtureFactory.FREE),
]
fits = {}
for name, structure in structures:
    structureFactory = otexp.MixtureFactory(
        ot.NormalFactory(), ot.NormalCopulaFactory(), [1, 2, 3]
    )
    structureFactory.setModelTypes([structure])
    structureFactory.setMarginalOptimizationBounds(marginalBounds)
    structureFactory.setCopulaOptimizationBounds(copulaBounds)
    structureFactory.setRandomSeed(0)
    structureMixture, structureDiagnostics = structureFactory.buildAsMixture(sample)
    fits[name] = structureMixture
    print(
        f"{name:<12} K={len(structureMixture.getDistributionCollection())} "
        f"BIC={structureDiagnostics.getBIC():.6f} "
        f"ICL={structureDiagnostics.getICL():.6f}"
    )

# %%
# ``FREE`` has the smallest BIC, because the three components have different
# correlations and a shared or absent copula parameter cannot represent them.
# The estimated bivariate normal copulas of the ``FREE`` model are

# %%
for index, atom in enumerate(fits["FREE"].getDistributionCollection()):
    print(f"component {index}: {atom.getCopula()}")

# %%
# and they recover the true correlations :math:`0.8`, :math:`-0.3` and
# :math:`0.5`, in an order which the estimation does not control: the component
# labels are arbitrary, and the ``COMMON`` fit has a single correlation for
# every component.

# %%
# A misspecified marginal family
# ------------------------------
#
# The marginal and copula families are imposed by the user. The same sample is
# now fitted with triangular marginals and a Frank copula, which is a bivariate
# family: the components are no longer normal, and the comparison measures what
# the wrong family costs. A triangular distribution is parameterized by its
# lower bound, its mode and its upper bound, in that order; the box below keeps
# the ordering valid on every point it contains, with the bounds read from the
# sample.

# %%
lowestValue = min(sample.getMin())
largestValue = max(sample.getMax())
triangularBounds = ot.Interval(
    [lowestValue - 2.0, lowestValue, largestValue],
    [lowestValue, largestValue, largestValue + 2.0],
)
frankBounds = ot.Interval([-25.0], [25.0])

# %%
for name, structure in structures[1:]:
    frankFactory = otexp.MixtureFactory(
        ot.TriangularFactory(), ot.FrankCopulaFactory(), [2]
    )
    frankFactory.setModelTypes([structure])
    frankFactory.setMarginalOptimizationBounds(triangularBounds)
    frankFactory.setCopulaOptimizationBounds(frankBounds)
    # The triangular marginal has three parameters and the solver converges it
    # to its own tolerance in the default TIGHT mode, which costs most of the
    # run time of the example: FAST bounds the budget of every block instead
    frankFactory.setMStepMode(otexp.MixtureFactory.FAST)
    frankFactory.setRandomSeed(0)
    frankMixture, frankDiagnostics = frankFactory.buildAsMixture(sample)
    print(
        f"{name:<12} K={len(frankMixture.getDistributionCollection())} "
        f"BIC={frankDiagnostics.getBIC():.6f} "
        f"converged={frankDiagnostics.getConverged()}"
    )
    for atom in frankMixture.getDistributionCollection():
        print(f"   {atom.getCopula()}")

# %%
# The BIC is much larger than the one of the normal model: the triangular family
# cannot reproduce the shape of a normal sample, and no number of components
# compensates it. The copulas, on the other hand, still order the components by
# their dependence. The fit does not report convergence: its solver stops on the
# evaluation budget of a block, which the diagnostics expose, and the BIC of the
# two dependence structures still compares them on the same footing.

# %%
# A one dimensional mixture
# -------------------------
#
# A sample of dimension one is supported as well. The copula of dimension one is
# the identity, so there is no dependence to model: the components are
# univariate distributions of the marginal family and every candidate is
# optimized as the ``INDEPENDENT`` structure, whatever structure is requested.
# The two modes of a bimodal sample are estimated below with a model of two
# components, and the criteria are printed together with the entropy of the
# responsibilities and the completed log-likelihood of the selected model. The
# requested structure is ``COMMON``, which a bivariate sample would fit with one
# copula parameter shared by the components: a one dimensional fit does not call
# the copula family at all, which matters for a family such as
# ``NormalCopulaFactory`` that cannot build a copula of dimension one.
#
# The initialization is the stochastic one. The default small-EM initialization
# starts from random partitions of the sample, and a partition which is
# representative of the whole sample gives two identical components: the first
# E-step sends every observation to both with the same probability, and the
# iterations stay on that symmetric solution, where the two components describe
# the pooled sample instead of its two modes. The stochastic initialization
# draws the labels from the posterior, which breaks the symmetry at the first
# iteration.

# %%
ot.RandomGenerator.SetSeed(4321)
univariateSample = ot.Mixture(
    [ot.Normal(-1.5, 0.7), ot.Normal(1.5, 0.5)], [0.4, 0.6]
).getSample(400)
univariateFactory = otexp.MixtureFactory(
    ot.NormalFactory(), ot.NormalCopulaFactory(), [2]
)
univariateFactory.setModelTypes([otexp.MixtureFactory.COMMON])
univariateFactory.setInitialization(otexp.MixtureFactory.SEM_INIT)
univariateFactory.setNbTryInInit(3)
univariateFactory.setMaximumIterationsInInitSem(20)
univariateFactory.setMarginalOptimizationBounds(marginalBounds)
univariateFactory.setRandomSeed(0)
univariateMixture, univariateDiagnostics = univariateFactory.buildAsMixture(
    univariateSample
)
print(f"requested structure: {univariateDiagnostics.getModelType()}")
print(f"effective structure: {univariateDiagnostics.getEffectiveModelType()}")
print(f"estimated number of components: {len(univariateMixture.getDistributionCollection())}")
print(f"estimated weights: {univariateMixture.getWeights()}")
print(f"BIC: {univariateDiagnostics.getBIC():.6f}")
print(f"ICL: {univariateDiagnostics.getICL():.6f}")
print(f"entropy: {univariateDiagnostics.getEntropy():.6f}")
print(
    "completed log-likelihood: "
    f"{univariateDiagnostics.getCompletedLogLikelihood():.6f}"
)
print(f"log-likelihood: {univariateDiagnostics.getLogLikelihood():.6f}")

# %%
# Each of the two components recovers one of the modes of the sample. The
# reported structures show the difference between what was asked and what was
# fitted: the dependence structure is read back as requested, and as
# ``INDEPENDENT`` for the effective one. The ICL is the BIC plus twice the
# entropy divided by the sample size, and the completed log-likelihood is never
# larger than the observed one, since it is the likelihood of the observations
# assigned to their most probable component.

# %%
figureOneDimensional, oneDimensionalAxes = plt.subplots(figsize=(8.0, 4.0))
oneDimensionalAxes.hist(
    [point[0] for point in univariateSample],
    bins=40,
    density=True,
    alpha=0.25,
    color="grey",
)
oneDimensionalGrid = [
    univariateSample.getMin()[0] - 1.0 + 0.02 * i for i in range(301)
]
oneDimensionalAxes.plot(
    oneDimensionalGrid,
    [univariateMixture.computePDF([x]) for x in oneDimensionalGrid],
    color="black",
    linewidth=2.0,
    label="mixture",
)
for index, atom in enumerate(univariateMixture.getDistributionCollection()):
    oneDimensionalAxes.plot(
        oneDimensionalGrid,
        [atom.computePDF([x]) for x in oneDimensionalGrid],
        linestyle="--",
        label=f"component {index + 1}",
    )
oneDimensionalAxes.set_xlabel("x")
oneDimensionalAxes.set_ylabel("density")
oneDimensionalAxes.set_title("One dimensional mixture")
oneDimensionalAxes.legend()
plt.show()
