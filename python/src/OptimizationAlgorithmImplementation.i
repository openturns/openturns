// SWIG file OptimizationAlgorithmImplementation.i

%{
#include "openturns/OptimizationAlgorithmImplementation.hxx"
#include "openturns/PythonWrappingFunctions.hxx"

static void OptimizationAlgorithmImplementation_ProgressCallback(OT::Scalar percent, void * data) {
  PyObject * pyObj = reinterpret_cast<PyObject *>(data);
  OT::ScopedPyObjectPointer point(OT::convert< OT::Scalar, OT::_PyFloat_ >(percent));
  OT::ScopedPyObjectPointer result(PyObject_CallFunctionObjArgs(pyObj, point.get(), NULL));
  if (result.isNull())
    OT::handleException();
}

static OT::Bool OptimizationAlgorithmImplementation_StopCallback(void * data) {
  PyObject * pyObj = reinterpret_cast<PyObject *>(data);
  OT::ScopedPyObjectPointer result(PyObject_CallFunctionObjArgs(pyObj, NULL));
  if (result.isNull())
    OT::handleException();
  return OT::checkAndConvert< OT::_PyLong_, OT::UnsignedInteger >(result.get());
}
%}

%include OptimizationAlgorithmImplementation_doc.i

%ignore OT::OptimizationAlgorithmImplementation::setProgressCallback(ProgressCallback callBack, void * data);
%ignore OT::OptimizationAlgorithmImplementation::setStopCallback(StopCallback callBack, void * data);
%ignore OT::OptimizationAlgorithmImplementation::getStopCallback;

%copyctor OT::OptimizationAlgorithmImplementation;
%include openturns/OptimizationAlgorithmImplementation.hxx


namespace OT{ %extend OptimizationAlgorithmImplementation {

void setProgressCallback(PyObject * callBack) {
  if (PyCallable_Check(callBack)) {
    // Keep the callable alive: the C++ side stores it as void* without ownership,
    // so a temporary would be garbage-collected before it is invoked
    Py_XINCREF(callBack);
    self->setProgressCallback(&OptimizationAlgorithmImplementation_ProgressCallback, callBack);
  }
  else {
    throw OT::InvalidArgumentException(HERE) << "Argument is not a callable object.";
  }
}

void setStopCallback(PyObject * callBack) {
  if (PyCallable_Check(callBack)) {
    Py_XINCREF(callBack);
    self->setStopCallback(&OptimizationAlgorithmImplementation_StopCallback, callBack);
  }
  else {
    throw OT::InvalidArgumentException(HERE) << "Argument is not a callable object.";
  }
}

} }
