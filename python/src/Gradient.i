// SWIG file Gradient.i

%{
#include "openturns/Gradient.hxx"
%}

%include Gradient_doc.i

OTTypedInterfaceObjectHelper(Gradient)

%copyctor OT::Gradient;

%include openturns/Gradient.hxx

#if SWIG_VERSION < 0x040200
// Fallback for SWIG<4.2: slot wrappers (__eq__, __ne__) turn Python
// exceptions raised during callback-state comparison into NotImplemented.
// Expose equality under a non-slot name (normal wrapper propagates) and
// alias it to the dunders in %pythoncode below.
namespace OT {
%extend Gradient {
Bool _equal(const Gradient & other)
{
  return *self == other;
}
}
}
%pythoncode %{
def _Gradient_equal(self, other):
    if not isinstance(other, (Gradient, GradientImplementation)):
        return NotImplemented
    return self._equal(other)


def _Gradient_ne(self, other):
    result = _Gradient_equal(self, other)
    if result is NotImplemented:
        return NotImplemented
    return not result


Gradient.__eq__ = _Gradient_equal
Gradient.__ne__ = _Gradient_ne
%}
#endif
