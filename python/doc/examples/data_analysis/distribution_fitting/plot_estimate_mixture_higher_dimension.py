"""
Estimate a mixture of joint distributions in higher dimension
=============================================================

"""

# %%
# The :class:`~openturns.experimental.MixtureFactory` fits the marginals and the
# copulas of a mixture of joint distributions in any dimension. This example goes
# to dimension four, where the dependence structure of a component is a matrix
# of six correlations, and compares the copula families on the same sample.
#
# The number of components is fixed to three, because the selection was the
# subject of the previous example and fixing it puts the copula families on an
# equal footing. The maximization step is set to ``FAST`` mode, which bounds the
# solver budget of every block instead of converging each block to its own
# tolerance: on a four dimensional mixture the default ``TIGHT`` mode spends
# minutes on the same model, and ``FAST`` keeps the run time of this example
# short. The price of ``FAST`` is a coarser estimate, which the end of the
# example illustrates.

# %%
import openturns as ot
import openturns.experimental as otexp
import matplotlib.pyplot as plt

# %%
# The sample
# ----------
#
# The three components have their own means, their own standard deviations and
# their own correlation matrices, with entries between :math:`-0.6` and
# :math:`0.8`.

# %%
ot.RandomGenerator.SetSeed(20240101)
correlation1 = ot.CorrelationMatrix(4)
correlation1[1, 0] = 0.8
correlation1[2, 0] = 0.5
correlation1[2, 1] = 0.4
correlation1[3, 0] = 0.3
correlation1[3, 1] = 0.2
correlation1[3, 2] = 0.6
correlation2 = ot.CorrelationMatrix(4)
correlation2[1, 0] = -0.6
correlation2[2, 0] = 0.2
correlation2[2, 1] = -0.3
correlation2[3, 0] = 0.1
correlation2[3, 1] = -0.5
correlation2[3, 2] = 0.35
correlation3 = ot.CorrelationMatrix(4)
correlation3[1, 0] = 0.4
correlation3[2, 0] = -0.45
correlation3[2, 1] = 0.25
correlation3[3, 0] = 0.55
correlation3[3, 1] = -0.2
correlation3[3, 2] = -0.35
fourDimensionalAtoms = [
    ot.Normal([-2.0, -1.0, 1.0, 2.0], [1.0, 0.7, 1.2, 0.6], correlation1),
    ot.Normal([2.0, 2.0, -1.0, -2.0], [0.8, 1.0, 0.6, 1.1], correlation2),
    ot.Normal([0.0, 0.5, 2.0, 0.0], [1.1, 0.9, 0.8, 0.9], correlation3),
]
fourDimensionalSample = ot.Mixture(
    fourDimensionalAtoms, [0.45, 0.3, 0.25]
).getSample(150)

# %%
# The comparison
# --------------
#
# The four marginals of a component belong to the normal family, with two
# parameters each, so the box of the marginal solver has two coordinates. The
# box of the copula solver has six coordinates for the normal copula, and seven
# for the Student copula, whose first coordinate is the tail parameter. The
# ``INDEPENDENT`` structure has no copula parameter, so the two copula families
# give it the same fit and it is fitted once.

# %%
marginalBounds = ot.Interval([-6.0, 0.05], [6.0, 6.0])
structures = [
    ("INDEPENDENT", otexp.MixtureFactory.INDEPENDENT, ot.NormalCopulaFactory(),
     ot.Interval([-0.95] * 6, [0.95] * 6)),
    ("COMMON", otexp.MixtureFactory.COMMON, ot.NormalCopulaFactory(),
     ot.Interval([-0.95] * 6, [0.95] * 6)),
    ("FREE", otexp.MixtureFactory.FREE, ot.NormalCopulaFactory(),
     ot.Interval([-0.95] * 6, [0.95] * 6)),
    ("COMMON", otexp.MixtureFactory.COMMON, ot.StudentCopulaFactory(),
     ot.Interval([2.5] + [-0.95] * 6, [100.0] + [0.95] * 6)),
    ("FREE", otexp.MixtureFactory.FREE, ot.StudentCopulaFactory(),
     ot.Interval([2.5] + [-0.95] * 6, [100.0] + [0.95] * 6)),
]
fourDimensionalFits = {}
fourDimensionalDiagnostics = {}
for name, structure, copulaFactory, copulaBox in structures:
    fourFactory = otexp.MixtureFactory(ot.NormalFactory(), copulaFactory, [3])
    fourFactory.setModelTypes([structure])
    fourFactory.setMarginalOptimizationBounds(marginalBounds)
    fourFactory.setCopulaOptimizationBounds(copulaBox)
    fourFactory.setMStepMode(otexp.MixtureFactory.FAST)
    fourFactory.setMaximumIterations([60])
    fourFactory.setEpsilons([1.0e-4])
    fourFactory.setRandomSeed(0)
    fourMixture, fourDiagnostics = fourFactory.buildAsMixture(
        fourDimensionalSample
    )
    family = "normal" if isinstance(copulaFactory, ot.NormalCopulaFactory) else "Student"
    fourDimensionalFits[(family, name)] = fourMixture
    fourDimensionalDiagnostics[(family, name)] = fourDiagnostics
    print(
        f"{family:<8} {name:<12} "
        f"K={len(fourMixture.getDistributionCollection())} "
        f"BIC={fourDiagnostics.getBIC():.6f}"
    )

# %%
# ``FREE`` is the best structure of both families: the three components have
# different correlation matrices, and neither a shared matrix nor the absence of
# dependence can represent them. On this normal sample the Student copula does
# not improve the BIC: its three extra parameters are not paid back, and the
# estimated tail parameters are spread over the box rather than identified,
# which is what a heavy tailed family does on data without heavy tails.

# %%
normalCommonBIC = fourDimensionalDiagnostics[("normal", "COMMON")].getBIC()
normalFreeBIC = fourDimensionalDiagnostics[("normal", "FREE")].getBIC()
studentCommonBIC = fourDimensionalDiagnostics[("Student", "COMMON")].getBIC()
studentFreeBIC = fourDimensionalDiagnostics[("Student", "FREE")].getBIC()
print(f"normal  COMMON - FREE: {normalCommonBIC - normalFreeBIC:.6f}")
print(f"Student COMMON - FREE: {studentCommonBIC - studentFreeBIC:.6f}")
for atom in fourDimensionalFits[("Student", "FREE")].getDistributionCollection():
    print(f"tail parameter: {atom.getCopula().getParameter()[0]:.2f}")

# %%
# The six correlations of a component are the weak point of a four dimensional
# fit with this budget: a handful of the largest entries are recovered within a
# few tenths, several others are off by more, and the smallest ones are
# indistinguishable from zero. A larger sample, or the ``TIGHT`` mode with a
# longer budget, sharpens them; the point of the example is the comparison of the
# structures, which the criteria settle. The correlations of the ``FREE`` model
# of the normal copula are printed below, and the component order is free, so
# the printed components match the sample components up to a permutation.

# %%
for atom in fourDimensionalFits[("normal", "FREE")].getDistributionCollection():
    print(atom.getCopula())

# %%
# The observations are coloured below by the component with the largest
# responsibility, in the plane of the first two coordinates, together with the
# estimated means and the true ones. In dimension four the components overlap
# heavily in any two dimensional projection, which is why the fit relies on the
# dependence structure rather than on the separation of the clusters.

# %%
figure, axes = plt.subplots(figsize=(6.0, 6.0))
labels = fourDimensionalDiagnostics[("normal", "FREE")].getLabels()
colors = ["tab:blue", "tab:orange", "tab:green"]
coordinates = fourDimensionalSample.getMarginal([0, 1])
for componentIndex in sorted({int(label) for label in labels}):
    componentSample = ot.Sample(
        [coordinates[i] for i in range(len(labels)) if labels[i] == componentIndex]
    )
    axes.plot(
        componentSample.getMarginal(0),
        componentSample.getMarginal(1),
        marker=".",
        linestyle="none",
        color=colors[componentIndex % len(colors)],
        label=f"component {componentIndex}",
    )
estimatedAtoms = fourDimensionalFits[("normal", "FREE")].getDistributionCollection()
for index, atom in enumerate(estimatedAtoms):
    mean = atom.getMean()
    axes.plot(
        mean[0],
        mean[1],
        marker="o",
        markersize=10,
        linestyle="none",
        color="black",
        label="estimated mean" if index == 0 else None,
    )
for atom in fourDimensionalAtoms:
    mean = atom.getMean()
    axes.plot(
        mean[0],
        mean[1],
        marker="x",
        markersize=10,
        linestyle="none",
        color="red",
        label="true mean" if atom is fourDimensionalAtoms[0] else None,
    )
axes.set_xlabel("x1")
axes.set_ylabel("x2")
axes.set_title("Observations by most probable component")
axes.legend()
plt.show()
