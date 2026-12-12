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

// A diagnostics object is an output: mutating it from Python can only produce
// an inconsistent result, so every setter is hidden. They stay in C++ for the
// estimation engine and for the Study and pickle round-trips, which serialise
// the object in C++ and never go through the Python methods.
%ignore OT::MixtureFactoryResult::setLogLikelihood;
%ignore OT::MixtureFactoryResult::setCompletedLogLikelihood;
%ignore OT::MixtureFactoryResult::setEntropy;
%ignore OT::MixtureFactoryResult::setBIC;
%ignore OT::MixtureFactoryResult::setICL;
%ignore OT::MixtureFactoryResult::setNEC;
%ignore OT::MixtureFactoryResult::setCriterion;
%ignore OT::MixtureFactoryResult::setModelType;
%ignore OT::MixtureFactoryResult::setEffectiveModelType;
%ignore OT::MixtureFactoryResult::setResponsibilities;
%ignore OT::MixtureFactoryResult::setLabels;
%ignore OT::MixtureFactoryResult::setAlgorithmChain;
%ignore OT::MixtureFactoryResult::setIterations;
%ignore OT::MixtureFactoryResult::setConverged;
%ignore OT::MixtureFactoryResult::setFeasible;
%ignore OT::MixtureFactoryResult::setDiagnostic;

%include MixtureFactoryResult_doc.i

%copyctor OT::MixtureFactoryResult;

%include openturns/MixtureFactoryResult.hxx
