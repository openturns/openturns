// SWIG file Hessian.i

%{
#include "openturns/Hessian.hxx"
%}

%include Hessian_doc.i

OTTypedInterfaceObjectHelper(Hessian)

%copyctor OT::Hessian;

%include openturns/Hessian.hxx

#if SWIG_VERSION < 0x040200
// Fallback for SWIG<4.2: slot wrappers (__eq__, __ne__) turn Python
// exceptions raised during callback-state comparison into NotImplemented.
// Expose equality under a non-slot name (normal wrapper propagates) and
// alias it to the dunders in %pythoncode below.
namespace OT {
%extend Hessian {
Bool _equal(const Hessian & other)
{
  return *self == other;
}
}
}
%pythoncode %{
def _Hessian_equal(self, other):
    if not isinstance(other, (Hessian, HessianImplementation)):
        return NotImplemented
    return self._equal(other)


def _Hessian_ne(self, other):
    result = _Hessian_equal(self, other)
    if result is NotImplemented:
        return NotImplemented
    return not result


Hessian.__eq__ = _Hessian_equal
Hessian.__ne__ = _Hessian_ne
%}
#endif
