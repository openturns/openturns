"""
Golden section search: locating the modes of a mixture
======================================================
"""

# %%
# In this example we are going to locate the modes of a mixture of univariate
# continuous distributions with the :class:`~openturns.GoldenSectionSearch`
# algorithm.
#
# This algorithm locates the extremum of a function from :math:`\Rset` to
# :math:`\Rset` on a bounded interval, without using its derivative and without
# requiring it to be unimodal on this interval: it only compares the values of
# the function at a few abscissas. Its natural use is thus the search of a
# local maximum on each cell of a partition of the range, which is the way the
# modes of a multimodal density are located.

# %%
import openturns as ot
import openturns.viewer as otv

# %%
# Define the mixture
# ------------------
# The three components have very different standard deviations, so that the
# density has three local maxima of different heights and widths.
distribution = ot.Mixture(
    [
        ot.Normal(0.0, 0.5),
        ot.Normal(3.0, 0.8),
        ot.Normal(5.0, 0.3),
    ],
    [0.3, 0.4, 0.3],
)
print(distribution)

# %%
# The density is wrapped into a function from :math:`\Rset` to :math:`\Rset`,
# the only kind of objective the algorithm supports.
pdf = ot.PythonFunction(1, 1, lambda x: [distribution.computePDF(x)])


# %%
# Locate the modes on a partition of the range
# --------------------------------------------
# The support of the mixture is the whole real line, so the search is restricted
# to the interval between two extreme quantiles. This interval is split into
# cells, and the density is maximized on each cell independently. As no
# unimodality is required, the search converges to the local maximum of a cell
# that contains one, and to the boundary shared with a neighbouring cell
# otherwise, where it starts from. Keeping the cells whose maximum is strictly
# greater than the maxima of the two neighbouring cells then gives the modes.
def find_modes(function, support, cell_number=200):
    lower_bound = support[0]
    upper_bound = support[1]
    step = (upper_bound - lower_bound) / cell_number
    candidates = []
    for index in range(cell_number):
        problem = ot.OptimizationProblem(function)
        problem.setMinimization(False)
        problem.setBounds(
            ot.Interval(
                [lower_bound + index * step], [lower_bound + (index + 1) * step]
            )
        )
        search = ot.GoldenSectionSearch(problem)
        search.run()
        result = search.getResult()
        candidates.append(
            (result.getOptimalPoint()[0], result.getOptimalValue()[0])
        )
    modes = ot.Sample(0, 1)
    for index, (abscissa, value) in enumerate(candidates):
        previous_value = candidates[index - 1][1] if index > 0 else float("-inf")
        next_value = (
            candidates[index + 1][1]
            if index + 1 < len(candidates)
            else float("-inf")
        )
        if value > previous_value and value > next_value:
            modes.add([abscissa])
    return modes


# %%
support = [
    distribution.computeQuantile(1.0e-6)[0],
    distribution.computeQuantile(1.0 - 1.0e-6)[0],
]
modes = find_modes(pdf, support)
print("Modes of the mixture:", modes)
print("Density at the modes:", distribution.computePDF(modes))

# %%
# The three modes are recovered, with the narrow component of the mixture
# giving the highest and narrowest peak.
graph = distribution.drawPDF()
cloud = ot.Cloud(modes, distribution.computePDF(modes))
cloud.setColor("red")
cloud.setPointStyle("fcircle")
cloud.setLegend("modes")
graph.add(cloud)
graph.setTitle("Modes of a mixture of three normal distributions")
graph.setXTitle("x")
graph.setYTitle("Probability density function")
graph.setLegendPosition("upper right")
view = otv.View(graph)

# %%
otv.View.ShowAll()
