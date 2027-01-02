// SWIG file MixtureFactory.i

// The C++ signature takes the diagnostics by reference, as an input/output
// argument. In Python the diagnostics are not passed: the numinputs=0 typemap
// hides that argument and the argout typemap appends it to the return value, so
// factory.buildAsMixture(sample) returns the pair (mixture, diagnostics).
// This is the idiom used by FittingTest and BoxCoxFactory.
%typemap(in, numinputs=0) OT::MixtureFactoryResult & diagnosticsOut ($*ltype temp) %{ temp = OT::MixtureFactoryResult(); $1 = &temp; %}
%typemap(argout) OT::MixtureFactoryResult & diagnosticsOut %{ $result = OT::AppendOutput($result, SWIG_NewPointerObj(new OT::MixtureFactoryResult(*$1), SWIG_TypeQuery("OT::MixtureFactoryResult *"),  SWIG_POINTER_OWN)); %}

%{
#include "openturns/MixtureFactory.hxx"
%}

%include MixtureFactory_doc.i

%copyctor OT::MixtureFactory;

%include openturns/MixtureFactory.hxx
