#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

R = ot.CorrelationMatrix(2)
R[0, 1] = -0.99
d1 = ot.Normal([-1.0, 1.0], [1.0, 1.0], R)
R[0, 1] = 0.99
d2 = ot.Normal([1.0, 1.0], [1.0, 1.0], R)
distribution = ot.Mixture([d1, d2], [1.0] * 2)
classifier = ot.MixtureClassifier(distribution)
f1 = ot.SymbolicFunction(["x"], ["-x"])
f2 = ot.SymbolicFunction(["x"], ["x"])
experts = [f1, f2]
moe = ot.ExpertMixture(experts, classifier)
moeNMF = ot.Function(moe)

print("Mixture of experts=", moe)

# Evaluate the mixture of experts on some points
for i in range(2):
    p = [-0.3 + 0.8 * i / 4.0]
    print("moe   ( %.6g )=" % p[0], moe(p))
    print("moeNMF( %.6g )=" % p[0], moeNMF(p))
# and on a sample
x = [[-0.3], [0.1]]
print("x=", ot.Sample(x), "moeNMF(x)=", moeNMF(x))

# non-supervised mode (2d)
f1 = ot.SymbolicFunction(["x1", "x2"], ["-8"])
f2 = ot.SymbolicFunction(["x1", "x2"], ["8"])
experts = [f1, f2]
moe = ot.ExpertMixture(experts, classifier, False)
moeNMF = ot.Function(moe)

print("Mixture of experts=", moe)

# Evaluate the mixture of experts on some points
for i in range(2):
    p = (-1.0 + 2 * i, 1.0)
    print("moe   ( %.6g, %.6g )=" % p, moe(p))
    print("moeNMF( %.6g, %.6g )=" % p, moeNMF(p))
# and on a sample
x = [[-1.0, 1.0], [1.0, 1.0]]
print("x=", ot.Sample(x), "moeNMF(x)=", moeNMF(x))

# Points outside the classifier support have no grade and raise an exception
for supervised in [True, False]:
    if supervised:
        dist = ot.JointDistribution([ot.Uniform(0.0, 1.0)] * 2)
    else:
        dist = ot.Uniform(0.0, 1.0)
    classifier = ot.MixtureClassifier(ot.Mixture([dist]))
    expert = ot.SymbolicFunction(["x"], ["x"])
    moe = ot.ExpertMixture([expert], classifier, supervised)
    assert moe(ot.Point([0.5])) == ot.Point([0.5])
    with ott.assert_raises(TypeError):
        moe(ot.Point([2.0]))
    with ott.assert_raises(TypeError):
        moe(ot.Sample([[2.0]]))

# In supervised mode, a no-class candidate is skipped when another candidate is selected
box = ot.JointDistribution([ot.Uniform(-1.0, 1.0)] * 2)
classifier = ot.MixtureClassifier(ot.Mixture([box, box]))
experts = [ot.SymbolicFunction(["x"], ["2"]), ot.SymbolicFunction(["x"], ["0"])]
moe = ot.ExpertMixture(experts, classifier, True)
assert moe(ot.Point([0.0])) == ot.Point([0.0])
assert moe(ot.Sample([[0.0]])) == ot.Sample([[0.0]])
with ott.assert_raises(TypeError):
    moe(ot.Point([2.0]))
with ott.assert_raises(TypeError):
    moe(ot.Sample([[2.0]]))

# MinimumVolumeClassifier defines the positive-density domain of the expert mixture
mvc = ot.MinimumVolumeClassifier(ot.Triangular(0.0, 0.5, 1.0), [0.5])
experts = [ot.SymbolicFunction(["x"], ["0"]), ot.SymbolicFunction(["x"], ["1"])]
moe = ot.ExpertMixture(experts, mvc, False)
assert mvc.classify(ot.Point([0.1])) == 1
assert mvc.classify(ot.Point([2.0])) == mvc.getNumberOfClasses()
assert moe(ot.Point([0.1])) == ot.Point([1.0])
with ott.assert_raises(TypeError):
    moe(ot.Point([2.0]))
with ott.assert_raises(TypeError):
    moe(ot.Sample([[2.0]]))

# Setters enforce matching number of experts and classifier classes
single = ot.MixtureClassifier(ot.Mixture([ot.Uniform(0.0, 1.0)]))
with ott.assert_raises(TypeError):
    moe.setClassifier(single)
with ott.assert_raises(TypeError):
    moe.setExperts([ot.SymbolicFunction(["x"], ["x"])])
