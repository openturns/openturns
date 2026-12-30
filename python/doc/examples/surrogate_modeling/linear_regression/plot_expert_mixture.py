"""
Mixture of experts
==================
"""

# %%
# This example shows how to build a metamodel from a dataset using an expert
# mixture model.
# The objective is to construct a polynomial approximation of a function
# :math:`\model` using :math:`n_c` local experts :math:`f_k`, for :math:`k=0, \ldots, n_c-1`,
# together with a classifier, here a :class:`~openturns.MixtureClassifier`, and
# a dataset :math:`(x_i, \model(x_i))_{1 \leq i \leq \sampleSize}`.
#
# The approximation :math:`\metaModel` of :math:`\model` is defined by:
#
# .. math::
#    :label: expertMixtMM
#
#    \metaModel(\vect{x}) = f_{k(\vect{x})}(\vect{x}),
#
# where :math:`k(\vect{x})` is the class assigned to :math:`\vect{x}` by the
# classifier, according to its supervised or non-supervised rule.
#
# Two situations are considered:
#
# - **Case 1**: the function to approximate is discontinuous;
# - **Case 2**: the function to approximate is continuous.
#
# In **Case 1**, where the model is discontinuous:
#
# - if the data :math:`(\vect{x}_i)_{1 \leq i \leq \sampleSize}` are clustered
#   around the discontinuity, the non-supervised mode yields an accurate
#   metamodel :math:`\metaModel`;
# - if the data :math:`(\vect{x}_i)_{1 \leq i \leq \sampleSize}` form a single
#   cluster, the discontinuity cannot be located. It is then necessary either
#   to increase the degree of the global polynomial or to use the supervised
#   mode, which takes the output values
#   :math:`(\model(\vect{x}_i))_{1 \leq i \leq \sampleSize}` into account in
#   order to identify the subdomains on which the model is continuous.
#
# In **Case 2**, where the model is continuous:
#
# - if the data :math:`(\vect{x}_i)_{1 \leq i \leq \sampleSize}` form a single
#   cluster, the non-supervised mode cannot separate them and a single global
#   polynomial metamodel is built on the whole dataset. Depending on the model,
#   a high degree may be required to obtain an accurate polynomial metamodel.
#   The supervised mode may help create several clusters;
# - if the data :math:`(\vect{x}_i)_{1 \leq i \leq \sampleSize}` are clustered,
#   the non-supervised mode yields an accurate metamodel based on low-degree
#   polynomial experts.

# %%
import openturns as ot
import openturns.viewer as otv
from math import sin, pi

ot.RandomGenerator.SetSeed(0)

# sphinx_gallery_thumbnail_number = 4


# %%
# Case 1: Approximating a discontinuous function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# We consider the model :math:`\model: [-\pi, \pi] \rightarrow [-2, 2]`
# defined by:
#
# .. math::
#
#    \model(x) & = \sin(x) - 1 \quad \text{if } x \in [-\pi, 0), \\
#              & = \sin(x) + 1 \quad \text{if } x \in [0, \pi].
#
# We show that, for a discontinuous function, the supervised mode can help
# separate the data into several clusters, which allows the use of low-degree
# local polynomial experts.


# %%
# First, we define the model :math:`\model`.
def discont_model(x):
    if x[0] < 0:
        return [sin(x[0]) - 1]
    else:
        return [sin(x[0]) + 1]


g = ot.PythonFunction(1, 1, discont_model)


# %%
# We assume that the data :math:`(x_i)_{1 \leq i \leq \sampleSize}` are
# clustered around the discontinuity, located at :math:`x = 0`. We generate
# the data from a mixture distribution whose components are two
# :class:`~openturns.Triangular` distributions centered on :math:`-\pi/2` and
# :math:`\pi/2`, with equal weights.
distObs = ot.Mixture([ot.Triangular(-pi, -pi / 2, 0), ot.Triangular(0, pi / 2, pi)])
n = 100
sampleX = distObs.getSample(n)
sampleY = g(sampleX)

# %%
# We define a distribution used to classify the data. In non-supervised mode,
# this distribution has the same dimension as the input of the model
# :math:`\model`. We use a :class:`~openturns.Mixture` distribution to classify
# the points. In practice, this mixture is estimated from the data. Here, we
# propose to use a mixture of two :class:`~openturns.Normal` distributions
# centered on :math:`-\pi/2` and :math:`\pi/2`, with standard deviation 0.6.
mixtDist = ot.Mixture([ot.Normal(-pi / 2, 0.6), ot.Normal(pi / 2, 0.6)])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# Since the classifier assigns the points to two classes (the mixture
# distribution has two components), two expert models are required.
#
# Here, we estimate them from the data
# :math:`(x_i)_{1 \leq i \leq \sampleSize}`.
# To this end, we first classify the data according to the mixture
# distribution of the classifier.
classes = mixtClassifier.classify(sampleX)

# %%
# Then we separate the observations according to their class and compute the
# associated output values.
sampleXclasse0 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 0])
sampleYclasse0 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 0])
sampleXclasse1 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 1])
sampleYclasse1 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 1])

# %%
# We now build two experts, one for each cluster, using a quadratic least
# squares optimization.
algoClasse0 = ot.QuadraticLeastSquares(sampleXclasse0, sampleYclasse0)
algoClasse0.run()
expertClasse0 = algoClasse0.getResult().getMetaModel()

algoClasse1 = ot.QuadraticLeastSquares(sampleXclasse1, sampleYclasse1)
algoClasse1.run()
expertClasse1 = algoClasse1.getResult().getMetaModel()

# %%
# We then create the expert mixture that defines the metamodel
# :math:`\metaModel` introduced in :eq:`expertMixtMM`.
expertMixtureMetaModel = ot.ExpertMixture([expertClasse0, expertClasse1], mixtClassifier, False)

# %%
# We can draw the metamodel :math:`\metaModel` together with the model
# :math:`\model`. The data are also plotted, with a color indicating the class
# assigned by the classifier. The metamodel built from two quadratic
# polynomials provides an accurate approximation.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloudClasse0 = ot.Cloud(sampleXclasse0, ot.Sample(sampleXclasse0.getSize(), [0.0]))
cloudClasse0.setColor('red')
cloudClasse1 = ot.Cloud(sampleXclasse1, ot.Sample(sampleXclasse1.getSize(), [0.0]))
cloudClasse1.setColor('blue')
graph.add(cloudClasse0)
graph.add(cloudClasse1)
graph.setLegends([r'$g$', r'$\hat{g}$', 'data class 0', 'data class 1'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)

# %%
# We now assume that the data form a single cluster, which makes it difficult
# to locate the discontinuity of the model, and that they are generated from a
# :class:`~openturns.Uniform` distribution on :math:`[-\pi, \pi]`.
distObs = ot.Uniform(-pi, pi)
n = 100
sampleX = distObs.getSample(n)
sampleY = g(sampleX)

# %%
# Estimating a :class:`~openturns.Mixture` distribution on these data would
# lead to a single component. We therefore build a
# :class:`~openturns.MixtureClassifier` based on a mixture with a single
# component, whose standard deviation is estimated from the data.
stdDev = sampleX.computeStandardDeviation()[0]
mixtDist = ot.Mixture([ot.Normal(0, stdDev)])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# Since the expert mixture cannot separate the data, only a single global
# polynomial metamodel can be built on the whole dataset. It is not useful to use an
# expert mixture. The following code
# therefore fits such a global model directly.
algo = ot.QuadraticLeastSquares(sampleX, sampleY)
algo.run()
expertMixtureMetaModel = algo.getResult().getMetaModel()

# %%
# The resulting metamodel is plotted below. Its quality is very low: indeed,
# approximating the function with a degree-2 polynomial over
# :math:`[-\pi, \pi]` is inadequate.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloud = ot.Cloud(sampleX, ot.Sample(n, [0.0]))
cloud.setColor('red')
graph.add(cloud)
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)


# %%
# To improve the global polynomial metamodel, we increase the degree of the
# polynomial approximation. We set the degree to 4 and use a
# :class:`~openturns.LeastSquaresExpansion`.
# The polynomial basis is the Legendre family, generated by
# :class:`~openturns.LegendreFactory`, which is orthonormal with respect to the
# Uniform distribution.
degree = 4
basisSize = degree + 1
basis = ot.OrthogonalProductPolynomialFactory([ot.LegendreFactory()])
lsqExp = ot.LeastSquaresExpansion(sampleX, sampleY, distObs, basis, basisSize)
lsqExp.run()
lsqExpModel = lsqExp.getResult().getMetaModel()


# %%
# We add this new approximation to the previous one. The polynomial
# approximation improves, but its accuracy remains insufficient.
graph.add(lsqExpModel.draw(-pi, pi, 1001))
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0', r'$\hat{g}$ (deg ' + str(degree) + ')'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)

# %%
# To improve the polynomial approximation, we can also separate the data using
# the output values :math:`(\model(x_i))_{1 \leq i \leq \sampleSize}`.
# To this end, we use the supervised mode of the expert mixture.
#
# The mixture distribution must first be modified so that it has dimension 2.
# Estimating a :class:`~openturns.Mixture` distribution on the data
# :math:`(x_i, \model(x_i))_{1 \leq i \leq \sampleSize}` would lead to
# identifying two bivariate components. Instead, we directly prescribe a mixture of two
# :class:`~openturns.Normal` distributions.
mixtDist = ot.Mixture([ot.Normal([-0.6, -1.5], [0.5, 0.3]), ot.Normal([0.6, 1.5], [0.5, 0.3])])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# We build the bivariate dataset and classify it according to the bivariate
# mixture distribution of the classifier.
sampleXY = ot.Sample(sampleX)
sampleXY.stack(sampleY)
classes = mixtClassifier.classify(sampleXY)


# %%
# Then we separate the observations according to their class and compute the
# associated output values.
sampleXclasse0 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 0])
sampleYclasse0 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 0])
sampleXclasse1 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 1])
sampleYclasse1 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 1])


# %%
# We build two local experts, one for each cluster, using a quadratic least
# squares optimization.
algoClasse0 = ot.QuadraticLeastSquares(sampleXclasse0, sampleYclasse0)
algoClasse0.run()
expertClasse0 = algoClasse0.getResult().getMetaModel()

algoClasse1 = ot.QuadraticLeastSquares(sampleXclasse1, sampleYclasse1)
algoClasse1.run()
expertClasse1 = algoClasse1.getResult().getMetaModel()


# %%
# We build the expert mixture in supervised mode.
expertMixtureMetaModel = ot.ExpertMixture([expertClasse0, expertClasse1], mixtClassifier, True)

# %%
# We draw the result: the supervised mode separates the data into two clusters,
# which allows us to build an accurate metamodel from two low-degree polynomial
# experts.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloudClasse0 = ot.Cloud(sampleXclasse0, ot.Sample(sampleXclasse0.getSize(), [0.0]))
cloudClasse0.setColor('red')
cloudClasse1 = ot.Cloud(sampleXclasse1, ot.Sample(sampleXclasse1.getSize(), [0.0]))
cloudClasse1.setColor('blue')
graph.add(cloudClasse0)
graph.add(cloudClasse1)
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0', 'data class 1'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (supervised mode)')
view = otv.View(graph)


# %%
# Case 2: Approximating a continuous function
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# We consider the model :math:`\model: [-\pi, \pi] \rightarrow [-1, 1]`
# defined by:
#
# .. math::
#
#    \model(x) = \sin(x).
#
# We show that, even for a continuous function, splitting the data into several
# clusters helps obtain an accurate metamodel. The supervised mode can help
# separate the data into several clusters.

# %%
# First, we define the model :math:`\model`.
g = ot.SymbolicFunction('x', 'sin(x)')

# %%
# We assume that the data :math:`(x_i)_{1 \leq i \leq \sampleSize}` form a
# single cluster and are generated from a :class:`~openturns.Uniform`
# distribution on :math:`[-\pi, \pi]`.
distObs = ot.Uniform(-pi, pi)
n = 100
sampleX = distObs.getSample(n)
sampleY = g(sampleX)

# %%
# Estimating a :class:`~openturns.Mixture` distribution on these data would
# lead to a single component. We therefore build a
# :class:`~openturns.MixtureClassifier` based on a mixture with a single
# component, whose standard deviation is estimated from the data.
stdDev = sampleX.computeStandardDeviation()[0]
mixtDist = ot.Mixture([ot.Normal(0, stdDev)])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# Since the expert mixture cannot separate the data, only a single global
# polynomial metamodel can be built on the whole dataset. The following code
# therefore fits such a global model directly.
algo = ot.QuadraticLeastSquares(sampleX, sampleY)
algo.run()
expertMixtureMetaModel = algo.getResult().getMetaModel()

# %%
# The resulting metamodel is plotted below. Its quality is again very low.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloud = ot.Cloud(sampleX, ot.Sample(n, [0.0]))
cloud.setColor('red')
graph.add(cloud)
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)

# %%
# To improve the global polynomial metamodel, we increase the degree of the
# polynomial approximation. We set the degree to 4 and use a
# :class:`~openturns.LeastSquaresExpansion`.
# The polynomial basis is the Legendre family, generated by
# :class:`~openturns.LegendreFactory`, which is orthonormal with respect to the
# Uniform distribution.
degree = 4
basisSize = degree + 1
basis = ot.OrthogonalProductPolynomialFactory([ot.LegendreFactory()])
lsqExp = ot.LeastSquaresExpansion(sampleX, sampleY, distObs, basis, basisSize)
lsqExp.run()
lsqExpModel = lsqExp.getResult().getMetaModel()

# %%
# We add this new approximation to the previous one. The polynomial
# approximation improves, but its accuracy remains insufficient.
graph.add(lsqExpModel.draw(-pi, pi, 1001))
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0', r'$\hat{g}$ (deg ' + str(degree) + ')'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)

# %%
# To improve the polynomial approximation, we can also separate the data using
# the output values :math:`(\model(x_i))_{1 \leq i \leq \sampleSize}`.
# To this end, we use the supervised mode of the expert mixture.
#
# The mixture distribution must first be modified so that it has dimension 2.
# Estimating a :class:`~openturns.Mixture` distribution on the data
# :math:`(x_i, \model(x_i))_{1 \leq i \leq \sampleSize}` would lead to
# identifying two bivariate components. Instead, we directly prescribe a mixture of two
# :class:`~openturns.Normal` distributions.
mixtDist = ot.Mixture([ot.Normal([-0.6, -1.5], [0.5, 0.3]), ot.Normal([0.6, 1.5], [0.5, 0.3])])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# We build the bivariate dataset and classify it according to the bivariate
# mixture distribution of the classifier.
sampleXY = ot.Sample(sampleX)
sampleXY.stack(sampleY)
classes = mixtClassifier.classify(sampleXY)

# %%
# Then we separate the observations according to their class and compute the
# associated output values.
sampleXclasse0 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 0])
sampleYclasse0 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 0])
sampleXclasse1 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 1])
sampleYclasse1 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 1])

# %%
# We build two local experts, one for each cluster, using a quadratic least
# squares optimization.
algoClasse0 = ot.QuadraticLeastSquares(sampleXclasse0, sampleYclasse0)
algoClasse0.run()
expertClasse0 = algoClasse0.getResult().getMetaModel()

algoClasse1 = ot.QuadraticLeastSquares(sampleXclasse1, sampleYclasse1)
algoClasse1.run()
expertClasse1 = algoClasse1.getResult().getMetaModel()


# %%
# We build the expert mixture in supervised mode.
expertMixtureMetaModel = ot.ExpertMixture([expertClasse0, expertClasse1], mixtClassifier, True)

# %%
# We draw the result: the supervised mode separates the data into two clusters,
# which allows us to build an accurate metamodel from two low-degree polynomial
# experts. Note the discontinuity of the approximation at :math:`x=0`, which arises from the
# use of two local experts estimated independently.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloudClasse0 = ot.Cloud(sampleXclasse0, ot.Sample(sampleXclasse0.getSize(), [0.0]))
cloudClasse0.setColor('red')
cloudClasse1 = ot.Cloud(sampleXclasse1, ot.Sample(sampleXclasse1.getSize(), [0.0]))
cloudClasse1.setColor('blue')
graph.add(cloudClasse0)
graph.add(cloudClasse1)
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0', 'data class 1'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (supervised mode)')
view = otv.View(graph)

# %%
# If the data :math:`(x_i)_{1 \leq i \leq \sampleSize}` are clustered, the
# non-supervised mode is sufficient to build an accurate polynomial metamodel
# with low-degree experts.
# We generate the data from a mixture distribution whose components are two
# :class:`~openturns.Triangular` distributions centered on :math:`-\pi/2` and
# :math:`\pi/2`, with equal weights.
distObs = ot.Mixture([ot.Triangular(-pi, -pi / 2, 0), ot.Triangular(0, pi / 2, pi)])
n = 100
sampleX = distObs.getSample(n)
sampleY = g(sampleX)

# %%
# We define a distribution used to classify the data.
mixtDist = ot.Mixture([ot.Normal(-pi / 2, 0.6), ot.Normal(pi / 2, 0.6)])
mixtClassifier = ot.MixtureClassifier(mixtDist)

# %%
# We estimate one local expert model per cluster using a quadratic least
# squares optimization.
# The data are first classified according to the mixture distribution of the
# classifier.
classes = mixtClassifier.classify(sampleX)

sampleXclasse0 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 0])
sampleYclasse0 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 0])
sampleXclasse1 = ot.Sample([sampleX[k] for k in range(n) if classes[k] == 1])
sampleYclasse1 = ot.Sample([sampleY[k] for k in range(n) if classes[k] == 1])

algoClasse0 = ot.QuadraticLeastSquares(sampleXclasse0, sampleYclasse0)
algoClasse0.run()
expertClasse0 = algoClasse0.getResult().getMetaModel()

algoClasse1 = ot.QuadraticLeastSquares(sampleXclasse1, sampleYclasse1)
algoClasse1.run()
expertClasse1 = algoClasse1.getResult().getMetaModel()


# %%
# We build the expert mixture in non-supervised mode.
expertMixtureMetaModel = ot.ExpertMixture([expertClasse0, expertClasse1], mixtClassifier, False)

# %%
# We draw the result: the non-supervised mode produces an accurate metamodel
# from two low-degree polynomial experts.
graph = g.draw(-pi, pi, 1001)
graph.add(ot.Function(expertMixtureMetaModel).draw(-pi, pi, 1001))
cloudClasse0 = ot.Cloud(sampleXclasse0, ot.Sample(sampleXclasse0.getSize(), [0.0]))
cloudClasse0.setColor('red')
cloudClasse1 = ot.Cloud(sampleXclasse1, ot.Sample(sampleXclasse1.getSize(), [0.0]))
cloudClasse1.setColor('blue')
graph.add(cloudClasse0)
graph.add(cloudClasse1)
graph.setLegends([r'$g$', r'$\hat{g}$ (deg 2)', 'data class 0', 'data class 1'])
graph.setLegendPosition('bottomright')
graph.setTitle('Expert mixture estimated from data (non-supervised mode)')
view = otv.View(graph)


# %%
# Display all figures.
otv.View.ShowAll()
