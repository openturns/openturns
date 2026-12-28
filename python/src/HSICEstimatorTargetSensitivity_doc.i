// ---------------------------------------------------------------------

%feature("docstring") OT::HSICEstimatorTargetSensitivity
"Implement a HSIC estimator for target analysis.

Parameters
----------
covarianceModelCollection : list of :class:`~openturns.CovarianceModel`
    List of all covariance kernels. The :math:`d` first kernels are linked to the input 
    and the last one is for the output. Note that the last kernel is discretized on the
    *filtered* output :math:`w(Y)` rather than on :math:`Y`: it must therefore be
    adapted to the filtered output (for instance built from :math:`w(Y)`).

X : 2-d sequence of float
    The input sample used for the HSIC analysis of dimension :math:`d`.

Y : 2-d sequence of float
    The output sample used for the HSIC analysis of dimension 1.

estimatorType : :class:`~openturns.HSICStat`
    An estimator for internal computations.

filterFunction : :class:`~openturns.Function`
    A filter function used for the output.

See also
--------
HSICEstimatorConditionalSensitivity, HSICEstimatorGlobalSensitivity

Examples
--------
>>> import openturns as ot
>>> from math import pi
>>> ot.RandomGenerator.SetSeed(0)

Generate input and output samples.

>>> # 3d input distribution with an independent copula
>>> distX = ot.JointDistribution([ot.Uniform(-pi, pi)] * 3)
>>> X = distX.getSample(100) # get a sample
>>>
>>> # Apply the Ishigami model.
>>> inputs = ['X1', 'X2', 'X3']
>>> formula = ['sin(X1) + 5.0 * (sin(X2))^2 + 0.1 * X3^4 * sin(X1)']
>>> modelIshigami = ot.SymbolicFunction(inputs, formula)
>>> Y = modelIshigami(X) # Y = modelIshigami(X)

Define covariance kernels for the model inputs.
Put them in a list.

>>> covarianceModelCollection = []
>>> for i in range(3):
...     Xi = X.getMarginal(i)
...     Cov = ot.SquaredExponential(1)
...     Cov.setScale(Xi.computeStandardDeviation())
...     covarianceModelCollection.append(Cov)

Define a filter function to apply to the model output.

>>> filter = ot.IndicatorFunction(ot.Interval(5, float('inf')))

Append the list with the covariance kernel for the model output. The output
kernel is discretized on the *filtered* output, so it is built from it.

>>> filteredY = filter(Y)
>>> covarianceModelCollection.append(ot.SquaredExponential(filteredY.computeStandardDeviation()))

Choose the statistic that will be used to estimate the HSIC indices.

>>> estimatorType = ot.HSICUStat() # could be HSICVStat instead

Build and use the HSIC estimator for target sensitivity analysis.

>>> hsic = ot.HSICEstimatorTargetSensitivity(covarianceModelCollection, X, Y, estimatorType, filter)
>>> print(hsic.getR2HSICIndices())
[0.238014,0.00167123,0.000377241]"

// ---------------------------------------------------------------------

%feature("docstring") OT::HSICEstimatorTargetSensitivity::getFilterFunction
"Get the filter function used.

Returns
-------
filterFunction : :class:`~openturns.Function`
    The filter function used for the target estimator."

// ---------------------------------------------------------------------

%feature("docstring") OT::HSICEstimatorTargetSensitivity::setFilterFunction
"Set the filter function.

Parameters
----------
filterFunction : :class:`~openturns.Function`
    The filter function used for the target estimator."

// ---------------------------------------------------------------------

