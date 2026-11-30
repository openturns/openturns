// SWIG file NestedQuadrature.i

%{
#include "openturns/NestedQuadrature.hxx"
%}

%include NestedQuadrature_doc.i

%copyctor OT::NestedQuadrature;

%include openturns/NestedQuadrature.hxx

%pythoncode %{
def IteratedQuadrature(*args):
    """Deprecated"""
    openturns.common.Log.Warn('class IteratedQuadrature is deprecated in favor of NestedQuadrature')
    return openturns.algo.NestedQuadrature(*args)
%}
