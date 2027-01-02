// SWIG file Evaluation.i

%{
#include "openturns/Evaluation.hxx"
%}

%include Evaluation_doc.i

OTTypedInterfaceObjectHelper(Evaluation)

%copyctor OT::Evaluation;

%ignore OT::Evaluation::setDetachCallback;

%include openturns/Evaluation.hxx

#if SWIG_VERSION < 0x040200
// Fallback for SWIG<4.2: slot wrappers (__eq__, __ne__) turn Python
// exceptions raised during callback-state comparison into NotImplemented.
// Expose equality under a non-slot name (normal wrapper propagates) and
// alias it to the dunders in %pythoncode below.
namespace OT {
%extend Evaluation {
Bool _equal(const Evaluation & other)
{
  return *self == other;
}
}
}
%pythoncode %{
def _Evaluation_equal(self, other):
    if not isinstance(other, (Evaluation, EvaluationImplementation)):
        return NotImplemented
    return self._equal(other)


def _Evaluation_ne(self, other):
    result = _Evaluation_equal(self, other)
    if result is NotImplemented:
        return NotImplemented
    return not result


Evaluation.__eq__ = _Evaluation_equal
Evaluation.__ne__ = _Evaluation_ne
%}
#endif
