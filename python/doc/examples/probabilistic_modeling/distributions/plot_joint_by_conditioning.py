"""
Compute exact distributions in the flooding model
=================================================
"""

# %%
# In this example, we are interested in computing the exact distribution of some
# variables defined in the :ref:`flooding model <use-case-flood-model>`. In
# particular, we show how to:
#
# - compute the distribution of :math:`H` using the arithmetic of distributions,
# - compute the distribution of :math:`(Q, H)` and :math:`(K_s, H)` using
#   conditioning,
# - extract the margin :math:`H` from either   :math:`(Q, H)` or :math:`(K_s, H)`.
#
# We only consider the input random variables :math:`(Q, K_s)` and the output
# random variable :math:`H` defined by:
#
# .. math::
#    H = \left(\frac{Q}{c K_s}\right)^{0.6}
#
# where :math:`c = B \sqrt{\alpha} \in \Rset^+` is a positive scalar.

# %%
import openturns as ot
import openturns.viewer as otv
from openturns.usecases import flood_model
from math import log

# sphinx_gallery_thumbnail_number = 2

# %%
# First, we import the model and the distributions of :math:`(Q, K_s)`
# from the :class:`~openturns.usecases.flood_model.FloodModel` class.
fm = flood_model.FloodModel()
dist_Q = fm.Q
dist_Ks = fm.Ks

# Define the parameters
L = 5000
B = 300
alpha_flood = (fm.trueZm - fm.trueZv) / L
c = B * alpha_flood**0.5

# %%
# Distribution of :math:`H` using the arithmetic of distributions
# ---------------------------------------------------------------
# The distribution of :math:`H` can be computed exactly using the arithmetic of
# distributions as follows:
dist_H = (0.6 * (dist_Q.log() - log(c) - dist_Ks.log())).exp()
g = dist_H.drawPDF()
g.setXTitle("H (m)")
g.setLegendPosition("")
g.setTitle(r"Distribution of $H$")
view = otv.View(g)

# %%
# Distribution of :math:`(Q,H)` using conditioning
# ------------------------------------------------
# The distribution of :math:`(Q, H)` can be computed exactly using the
# :class:`~openturns.JointByConditioningDistribution` class. Indeed, if
# :math:`X` follows a Normal distribution :math:`(\mu, \sigma)`, then
# :math:`\lambda X` follows a Normal distribution
# :math:`(\lambda \mu, \lambda \sigma)` for :math:`\lambda > 0`.
H_given_Q = ot.CompositeDistribution(
    ot.SymbolicFunction("t", "t^(-0.6)"),
    ot.TruncatedDistribution(ot.Normal(), 0.0, ot.TruncatedDistribution.LOWER),
)
link_Q = ot.SymbolicFunction(["q"], [f"30 * {c} / q", f"7.5 * {c} / q", "0"])
dist_QH = ot.JointByConditioningDistribution(H_given_Q, dist_Q, link_Q)

g = dist_QH.drawPDF([1e-5, 0.0], [5000, 7.0], [101] * 2)
contour = g.getDrawable(0).getImplementation()
contour.buildDefaultLevels(50)
contour.setColorMapNorm("rank")
contour.setIsFilled(True)
g.setDrawable(0, contour)
g.setTitle(r"Distribution of $(Q,H)$")
g.setXTitle(r"Q $(m^3.s^{-1})$")
g.setYTitle("H (m)")
view = otv.View(g)

# %%
# We draw the copula of :math:`(Q, H)`.
copula_QH = dist_QH.getCopula()
g = copula_QH.drawPDF([0.0, 0.0], [1.0, 1.0], [51] * 2)
contour = g.getDrawable(0).getImplementation()
contour.buildDefaultLevels(50)
contour.setColorMapNorm("rank")
contour.setIsFilled(True)
g.setDrawable(0, contour)
g.setTitle(r"Copula of $(Q,H)$")
g.setXTitle("rank (Q)")
g.setYTitle("rank(H)")
view = otv.View(g)

# %%
# Distribution of :math:`(K_s,H)` using conditioning
# --------------------------------------------------
# We do the same to get the distribution of :math:`(K_s, H)`. Indeed, if
# :math:`X` follows a Gumbel distribution :math:`(\beta, \gamma)`, then
# :math:`\lambda X` follows a Gumbel distribution
# :math:`(\lambda \beta, \lambda \gamma)` for :math:`\lambda > 0`.
H_given_Ks = ot.CompositeDistribution(
    ot.SymbolicFunction("t", "t^0.6"),
    ot.TruncatedDistribution(ot.Gumbel(), 0.0, ot.TruncatedDistribution.LOWER),
)
link_Ks = ot.SymbolicFunction(["k"], [f"558 / ({c} * k)", f"1013 / ({c} * k)", "0"])
dist_KsH = ot.JointByConditioningDistribution(H_given_Ks, dist_Ks, link_Ks)

g = dist_KsH.drawPDF([1e-5, 0.0], [60, 7.0], [101] * 2)
contour = g.getDrawable(0).getImplementation()
contour.buildDefaultLevels(50)
contour.setColorMapNorm("rank")
contour.setIsFilled(True)
g.setDrawable(0, contour)
g.setTitle(r"Distribution of $(K_s,H)$")
g.setXTitle(r"$K_s \quad(m^{1/3}.s^{-1})$")
g.setYTitle("H (m)")
view = otv.View(g)

# %%
# We draw the copula of :math:`(K_s, H)`.
copula_KsH = dist_KsH.getCopula()
g = copula_KsH.drawPDF([0.0, 0.0], [1.0, 1.0], [51] * 2)
contour = g.getDrawable(0).getImplementation()
contour.buildDefaultLevels(50)
contour.setColorMapNorm("rank")
contour.setIsFilled(True)
g.setDrawable(0, contour)
g.setTitle(r"Copula of $(K_s,H)$")
g.setXTitle(r"rank ($K_s$)")
g.setYTitle("rank(H)")
view = otv.View(g)

# %%
# Distribution of :math:`H` as margin of :math:`(Q, H)` or :math:`(K_s, H)`
# -------------------------------------------------------------------------
# We can extract the distribution of :math:`H` as the second marginal of either
# :math:`(Q, H)` or :math:`(K_s, H)`. We illustrate that the marginal extracted
# from :math:`(Q, H)` is less accurate than the marginal extracted from
# :math:`(K_s, H)`. This difference comes from the fact that
# :class:`~openturns.JointByConditioningDistribution` represents the
# distribution of the conditioned variable as a
# :class:`~openturns.CompoundDistribution`: the conditioning variable is
# discretized using a Gauss product quadrature whose number of nodes is given by
# the ``CompoundDistribution-MarginalIntegrationNodesNumber``
# :class:`~openturns.ResourceMap` key (48 by default). The integration over the
# wide range of :math:`Q` with only 48 nodes is not accurate enough, whereas
# the integration over the narrow range of :math:`K_s` gives a good precision.
dist_H_margQH = dist_QH.getMarginal(1)
dist_H_margKsH = dist_KsH.getMarginal(1)

g = dist_H_margQH.drawPDF()
draw = dist_H_margKsH.drawPDF().getDrawable(0)
draw.setLineStyle("dotted")
g.add(draw)
draw = ot.Cloud(dist_H.drawPDF().getDrawable(0).getData())
g.add(draw)
g.setTitle("Distribution of $H$")
g.setLegends(["marginal (Q,H)", "marginal (Ks,H)", "arithmetic distribution"])
g.setLegendPosition("topright")
view = otv.View(g)

# %%
# To improve the accuracy of the integration with respect to :math:`Q`, we
# increase the number of nodes of the Gauss product quadrature before creating
# the :class:`~openturns.JointByConditioningDistribution`:
ot.ResourceMap.SetAsUnsignedInteger(
    "CompoundDistribution-MarginalIntegrationNodesNumber", 256
)
dist_QH_corrected = ot.JointByConditioningDistribution(H_given_Q, dist_Q, link_Q)
dist_H_margQH_corrected = dist_QH_corrected.getMarginal(1)

# %%
# Note that the ``MarginalDistribution-*`` :class:`~openturns.ResourceMap` keys
# do not affect this computation: the marginal of a
# :class:`~openturns.JointByConditioningDistribution` is a
# :class:`~openturns.CompoundDistribution`, not a
# :class:`~openturns.MarginalDistribution`.

# %%
g = dist_H_margQH.drawPDF()
draw = dist_H_margQH_corrected.drawPDF().getDrawable(0)
draw.setLineStyle("dashed")
g.add(draw)
draw = dist_H_margKsH.drawPDF().getDrawable(0)
draw.setLineStyle("dotted")
g.add(draw)
draw = ot.Cloud(dist_H.drawPDF().getDrawable(0).getData())
g.add(draw)
g.setTitle("Distribution of $H$")
g.setLegends(
    [
        "marginal (Q,H)",
        "corrected marginal (Q,H)",
        "marginal (Ks,H)",
        "arithmetic distribution",
    ]
)
g.setLegendPosition("topright")
view = otv.View(g)

# %%
otv.View.ShowAll()
