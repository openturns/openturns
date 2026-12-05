// SWIG file MixtureFactoryResult.i

%{
#include "openturns/MixtureFactoryResult.hxx"

namespace OT {
  template <>
  struct traitsPythonType<OT::MixtureFactoryResult>
  {
    typedef _PyObject_ Type;
  };

  template <>
  inline
  OT::MixtureFactoryResult
  convert<_PyObject_, OT::MixtureFactoryResult>(PyObject * pyObj)
  {
    void * ptr = 0;
    if (SWIG_IsOK(SWIG_ConvertPtr( pyObj, &ptr, SWIG_TypeQuery("OT::MixtureFactoryResult *"), SWIG_POINTER_NO_NULL))) {
      OT::MixtureFactoryResult * p_it = reinterpret_cast< OT::MixtureFactoryResult * >(ptr);
      return *p_it;
    }
    else {
      throw OT::InvalidArgumentException(HERE) << "Object passed as argument is not convertible to a MixtureFactoryResult";
    }
    return OT::MixtureFactoryResult();
  }
}
%}

%template(MixtureFactoryResultCollection) OT::Collection<OT::MixtureFactoryResult>;

// The candidate collection is filled by the estimation engine. Its setter takes
// a collection of a class which is not a typed interface object, so it has no
// Python sequence conversion; the setter stays in C++ and is hidden from Python.
// Same choice as ActiveLearningReliabilityResult::setSimulationResults.
%ignore OT::MixtureFactoryResult::setCandidates;

%include MixtureFactoryResult_doc.i

%copyctor OT::MixtureFactoryResult;

%include openturns/MixtureFactoryResult.hxx
