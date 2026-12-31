import openturns as ot
from matplotlib import pyplot as plt
import openturns.viewer as otv

distXgivenTheta = ot.Normal()
distMu = ot.Exponential(1.0, 0.0)
distSigma = ot.Uniform(1.0, 2.0)
distTheta = ot.JointDistribution([distMu, distSigma])
link_func = ot.SymbolicFunction(["mu", "sigma"], ["2*mu", "0.5*sigma"])

cpDist = ot.CompoundDistribution(distXgivenTheta, distTheta, link_func)

graph = cpDist.drawPDF()
graph.setXTitle("x")
graph.setYTitle("pdf")
graph.setTitle(
    r"Conditional Distribution: Normal( $2\mu, 0.5\sigma$), $\mu \sim \mathcal{E}(1, 0)$, $\sigma \sim \mathcal{U}(1,2)$"
)

fig = plt.figure(figsize=(8, 4))
axis = fig.add_subplot(111)
axis.set_xlim(auto=True)

otv.View(graph, figure=fig, axes=[axis], add_legend=False)
