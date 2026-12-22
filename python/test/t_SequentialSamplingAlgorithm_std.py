#! /usr/bin/env python

import openturns as ot
import openturns.testing as ott

ot.TESTPREAMBLE()

# the first input-only batch establishes the input dimension
algo = ot.SequentialSamplingAlgorithm()
algo.update(ot.Sample([[1.0, 2.0]]))
assert algo.getInputSample().getDimension() == 2
algo.update(ot.Sample([[3.0, 4.0], [5.0, 6.0]]))
assert algo.getInputSample().getSize() == 3
with ott.assert_raises(Exception):
    algo.update(ot.Sample([[1.0]]))

# input-only update is rejected once outputs exist
algo2 = ot.SequentialSamplingAlgorithm()
algo2.update(ot.Sample([[1.0, 2.0]]), ot.Sample([[3.0]]))
with ott.assert_raises(Exception):
    algo2.update(ot.Sample([[4.0, 5.0]]))
