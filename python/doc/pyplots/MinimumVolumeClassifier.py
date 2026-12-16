import openturns as ot
import openturns.viewer as otv

# 2-d test
dists = [
    ot.Normal([-1.0, 2.0], [1.0] * 2, ot.CorrelationMatrix(2)),
    ot.Normal([1.0, -2.0], [1.5] * 2, ot.CorrelationMatrix(2)),
]
mixture = ot.Mixture(dists)

sample = mixture.getSample(20)
algo = ot.MinimumVolumeClassifier(mixture, [0.3, 0.5, 0.7, 0.9])
graph = algo.drawContourAndSample([0.3, 0.5, 0.7, 0.9], sample, [0, 1, 2, 3, 4])

otv.View(graph, contour_kw={"colors": ["black"]}, figure_kw={"figsize": (6.0, 6.0)})
