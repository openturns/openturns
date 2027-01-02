//                                               -*- C++ -*-
/**
 * @brief This file provides functions to ease Python wrapping
 *
 *  Copyright 2005-2027 Airbus-EDF-IMACS-ONERA-Phimeca
 *
 *  This library is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU Lesser General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  This library is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Lesser General Public License for more details.
 *
 *  You should have received a copy of the GNU Lesser General Public License
 *  along with this library.  If not, see <http://www.gnu.org/licenses/>.
 *
 */

#ifndef OPENTURNS_PYTHONWRAPPINGFUNCTIONS_HXX
#define OPENTURNS_PYTHONWRAPPINGFUNCTIONS_HXX

#include <Python.h>
#include <csignal>
#include <cstring>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include "openturns/ComplexTensor.hxx"
#include "openturns/TriangularMatrix.hxx"
#include "openturns/SymmetricMatrix.hxx"
#include "openturns/SquareComplexMatrix.hxx"
#include "openturns/TriangularComplexMatrix.hxx"
#include "openturns/WhittleFactoryState.hxx"

BEGIN_NAMESPACE_OPENTURNS


/** Scoped PyObject pointer: automatically triggers garbage collection */
class ScopedPyObjectPointer
{
public:
  explicit ScopedPyObjectPointer(PyObject * pyObj = 0)
    : pyObj_(pyObj)
  {
  }

  ~ScopedPyObjectPointer()
  {
    Py_XDECREF(pyObj_);
  }

  ScopedPyObjectPointer & operator=(PyObject * pyObj)
  {
    Py_XDECREF(pyObj_);
    pyObj_ = pyObj;
    return *this;
  }

  ScopedPyObjectPointer(const ScopedPyObjectPointer&) = delete;
  ScopedPyObjectPointer& operator=(const ScopedPyObjectPointer&) = delete;

  PyObject & operator*() const
  {
    return *pyObj_;
  }

  PyObject * get() const
  {
    return pyObj_;
  }

  bool isNull() const
  {
    return !pyObj_;
  }

private:
  PyObject* pyObj_;
};

// some macros cannot be used in limited API mode; redirect to the stable abi symbols
#ifdef Py_LIMITED_API
// Py_LIMITED_API >= 0x03070000 is required for PySlice_Unpack
#define PySequence_ITEM PySequence_GetItem
#define PyList_GET_SIZE PyList_Size
#define PyTuple_GET_SIZE PyTuple_Size
#define PyList_GET_ITEM PyList_GetItem
#define PyTuple_GET_ITEM PyTuple_GetItem
#endif

inline
Py_ssize_t Sequence_Fast_GET_SIZE(PyObject *o)
{
#ifdef Py_LIMITED_API
  return PySequence_Length(o);
#else
  return PySequence_Fast_GET_SIZE(o);
#endif
}

inline
PyObject* Sequence_Fast_GET_ITEM(PyObject *o, Py_ssize_t i)
{
#ifdef Py_LIMITED_API
  return PySequence_GetItem(o, i); // new ref
#else
  return PySequence_Fast_GET_ITEM(o, i); // borrowed ref
#endif
}

inline
void Sequence_Fast_DECREF_ITEM(PyObject *o)
{
#ifdef Py_LIMITED_API
  Py_XDECREF(o);
#else
  (void)o;
#endif
}


void handleException();

/** These templates are just declared, not defined. Only specializations are. */
template <class CPP_Type>                    struct traitsPythonType;
template <class PYTHON_Type>                 static inline int          isAPython(PyObject * pyObj);
template <class PYTHON_Type>                 static inline const char * namePython();
template <class PYTHON_Type, class CPP_Type> static inline CPP_Type     convert(PyObject * pyObj);
template <class CPP_Type, class PYTHON_Type> static inline PyObject *   convert(CPP_Type);
template <class PYTHON_Type, class CPP_Type> static inline bool         canConvert(PyObject * pyObj);
template <class PYTHON_Type>                 static inline void         check(PyObject * pyObj);
template <class PYTHON_Type, class CPP_Type> static inline CPP_Type     checkAndConvert(PyObject * pyObj);
template <class T>                           static inline T *          buildObjectFromPySequence(PyObject * pyObj);



/** Specializations */


/* PyObject */
struct _PyObject_ {};

template <>
inline
int
isAPython<_PyObject_>(PyObject *)
{
  return 1;
}

template <>
inline
const char *
namePython<_PyObject_>()
{
  return "object";
}




/* PyBool */
struct _PyBool_ {};

template <>
inline
int
isAPython<_PyBool_>(PyObject * pyObj)
{
  return PyBool_Check(pyObj);
}

template <>
inline
const char *
namePython<_PyBool_>()
{
  return "bool";
}

template <>
struct traitsPythonType<Bool>
{
  typedef _PyBool_ Type;
};

template <>
inline
Bool
convert< _PyBool_, Bool >(PyObject * pyObj)
{
  return pyObj == Py_True;
}

template <>
inline
PyObject *
convert< Bool, _PyBool_ >(Bool inB)
{
  return PyBool_FromLong(inB ? 1 : 0);
}


/* PyInt */
struct _PyLong_ {};
using _PyInt_ = _PyLong_; // deprecated alias

template <>
inline
int
isAPython< _PyLong_ >(PyObject * pyObj)
{
  return PyLong_Check(pyObj);
}

template <>
inline
const char *
namePython< _PyLong_ >()
{
  return "integer";
}

// In C++11, it is no more possible to define a static member which is a const char*.
// We could use constexpr instead, if we are sure that compiler support is okay.
// As only numerical types are concerned, it is unlikely that new types are added,
// so let us use an array instead and initialize an index into this array.
static const char* const pyBuf_formats [] =
{
  "l",
  "d",
  "Zd"
};

template <>
struct traitsPythonType< UnsignedInteger >
{
  typedef _PyLong_ Type;
  static const int buf_itemsize = sizeof(UnsignedInteger);
  static const int buf_format_idx = 0; // "l"
};

template <>
inline
bool
canConvert< _PyLong_, UnsignedInteger >(PyObject *)
{
  return true;
}

template <>
inline
UnsignedInteger
convert< _PyLong_, UnsignedInteger >(PyObject * pyObj)
{
  return PyLong_AsUnsignedLong(pyObj);
}

template <>
inline
SignedInteger
convert< _PyLong_, SignedInteger >(PyObject * pyObj)
{
  return PyLong_AsLong(pyObj);
}

template <>
inline
PyObject *
convert< UnsignedInteger, _PyLong_ >(UnsignedInteger n)
{
  return PyLong_FromUnsignedLong(n);
}

/* NumPy int (or regular int) */
struct _NumPyInt_ {};

template <>
inline
const char *
namePython<_NumPyInt_>()
{
  return "integer";
}

template <>
inline
int
isAPython<_NumPyInt_>(PyObject * pyObj)
{
  return isAPython< _PyLong_ >(pyObj) || PyObject_HasAttrString(pyObj, "__int__");
}

template <>
inline
SignedInteger
convert< _NumPyInt_, SignedInteger >(PyObject * pyObj)
{
  if (isAPython<_PyLong_>(pyObj))
    return convert<_PyLong_, SignedInteger>(pyObj);
  ScopedPyObjectPointer intValue(PyObject_CallMethod(pyObj, "__int__", NULL));
  if (intValue.isNull())
    handleException();
  return convert<_PyLong_, SignedInteger>(intValue.get());
}

/* PyFloat */
struct _PyFloat_ {};

template <>
inline
int
isAPython< _PyFloat_ >(PyObject * pyObj)
{
  // check also against sequence protocol as numpy array complies to several protocols
  return PyNumber_Check(pyObj) && !PyComplex_Check(pyObj) && !PySequence_Check(pyObj);
}

template <>
inline
const char *
namePython<_PyFloat_>()
{
  return "double";
}

template <>
struct traitsPythonType< Scalar >
{
  typedef _PyFloat_ Type;
  static const int buf_itemsize = sizeof(Scalar);
  static const int buf_format_idx = 1; // "d"
};

template <>
inline
Scalar
convert< _PyFloat_, Scalar >(PyObject * pyObj)
{
  return PyFloat_AsDouble(pyObj);
}

template <>
inline
PyObject *
convert< Scalar, _PyFloat_ >(Scalar x)
{
  return PyFloat_FromDouble(x);
}


/* PyComplex */
struct _PyComplex_ {};

template <>
inline
int
isAPython<_PyComplex_>(PyObject * pyObj)
{
  return PyNumber_Check(pyObj);
}

template <>
inline
const char *
namePython<_PyComplex_>()
{
  return "complex";
}

template <>
struct traitsPythonType< Complex >
{
  typedef _PyComplex_ Type;
  static const int buf_itemsize = sizeof(Complex);
  static const int buf_format_idx = 2; // "Zd"
};

template <>
inline
Complex
convert< _PyComplex_, Complex >(PyObject * pyObj)
{
  return Complex(PyComplex_RealAsDouble(pyObj), PyComplex_ImagAsDouble(pyObj));
}

template <>
inline
PyObject *
convert< Complex, _PyComplex_ >(Complex x)
{
  return PyComplex_FromDoubles(x.real(), x.imag());
}


/* PyBytes */
struct _PyBytes_ {};

template <>
inline
int
isAPython< _PyBytes_ >(PyObject * pyObj)
{
  return PyBytes_Check(pyObj);
}

template <>
inline
const char *
namePython< _PyBytes_ >()
{
  return "bytes";
}

template <>
inline
String
convert< _PyBytes_, String >(PyObject * pyObj)
{
  return PyBytes_AsString(pyObj);
}

template <>
inline
PyObject *
convert< String, _PyBytes_ >(String s)
{
  return PyBytes_FromString(s.data());
}


/* PyUnicode */
struct _PyUnicode_ {};

template <>
inline
int
isAPython< _PyUnicode_ >(PyObject * pyObj)
{
  return PyUnicode_Check(pyObj);
}

template <>
inline
const char *
namePython< _PyUnicode_ >()
{
  return "unicode";
}

template <>
inline
String
convert< _PyUnicode_, String >(PyObject * pyObj)
{
#ifdef Py_LIMITED_API
  ScopedPyObjectPointer encodedBytes(PyUnicode_AsUTF8String(pyObj));
  return convert<_PyBytes_, String>(encodedBytes.get());
#else
  return PyUnicode_AsUTF8(pyObj);
#endif
}

template <>
inline
PyObject *
convert< String, _PyUnicode_ >(String s)
{
  return PyUnicode_FromString(s.data());
}


/* PyString */
struct _PyString_ {};

template <>
inline
int
isAPython< _PyString_ >(PyObject * pyObj)
{
  return PyUnicode_Check(pyObj);
}

template <>
inline
const char *
namePython<_PyString_>()
{
  return "string";
}

template <>
struct traitsPythonType< String >
{
  typedef _PyString_ Type;
};

template <>
inline
String
convert< _PyString_, String >(PyObject * pyObj)
{
  String result;
  result = convert< _PyUnicode_, String >(pyObj);
  return result;
}

template <>
inline
PyObject *
convert< String, _PyString_ >(String s)
{
  return convert<String, _PyUnicode_>(s);
}


/* PySequence */
struct _PySequence_ {};

template <>
inline
int
isAPython< _PySequence_ >(PyObject * pyObj)
{
  return PySequence_Check(pyObj);
}

template <>
inline
const char *
namePython<_PySequence_>()
{
  return "sequence object";
}



/* Buffer protocol PEP 3118 */
template <class CPP_Type, int ndim>
static inline
bool
isAPythonBufferOf(PyObject * pyObj)
{
  (void) pyObj;
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      bool result = (view.ndim == ndim &&
                     view.itemsize == traitsPythonType<CPP_Type>::buf_itemsize &&
                     view.format != NULL &&
                     strcmp(view.format, pyBuf_formats[traitsPythonType<CPP_Type>::buf_format_idx]) == 0);
      PyBuffer_Release(&view);
      return result;
    }
    else
    {
      // When PyObject_GetBuffer fails, it sets PyErr_BufferException,
      // thus PyErr_Clear must be called.
      PyErr_Clear();
    }
  }
#endif
  return false;
}

template <class PYTHON_Type>
static inline
int
isAPythonSequenceOf(PyObject * pyObj)
{
  int ok = isAPython<_PySequence_>(pyObj) && (! isAPython< _PyString_ >(pyObj));

  if (ok)
  {
    const UnsignedInteger size = PySequence_Size(pyObj);
    for(UnsignedInteger i = 0; ok && (i < size); ++i)
    {
      ScopedPyObjectPointer elt(PySequence_ITEM(pyObj, i));
      int elt_ok = elt.get() && isAPython<PYTHON_Type>(elt.get());
      ok *= elt_ok;
    }
  }

  return ok;
}


template <class PYTHON_Type>
static inline
void
check(PyObject * pyObj)
{
  if (!pyObj || !isAPython<PYTHON_Type>(pyObj))
    throw InvalidArgumentException(HERE) << "Object passed as argument is not a " << namePython<PYTHON_Type>();
}


template <class PYTHON_Type, class CPP_Type>
static inline
CPP_Type
checkAndConvert(PyObject * pyObj)
{
  check<PYTHON_Type>(pyObj);
  return convert< PYTHON_Type, CPP_Type >(pyObj);
}





template <class T>
static inline
bool
canConvertCollectionObjectFromPySequence(PyObject * pyObj)
{
  try
  {
    check<_PySequence_>(pyObj);
  }
  catch (const InvalidArgumentException &)
  {
    return false;
  }

  ScopedPyObjectPointer newPyObj(PySequence_Fast(pyObj, ""));

  const UnsignedInteger size = Sequence_Fast_GET_SIZE(newPyObj.get());
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    PyObject * elt = Sequence_Fast_GET_ITEM(newPyObj.get(), i);
    if (!canConvert< typename traitsPythonType< T >::Type, T >(elt))
    {
      Sequence_Fast_DECREF_ITEM(elt);
      return false;
    }
    Sequence_Fast_DECREF_ITEM(elt);
  }

  return true;
}




template <class T>
static inline
Collection<T> *
buildCollectionFromPySequence(PyObject * pyObj, int sz = 0)
{
  check<_PySequence_>(pyObj);
  ScopedPyObjectPointer newPyObj(PySequence_Fast(pyObj, ""));
  if (!newPyObj.get()) throw InvalidArgumentException(HERE) << "Not a sequence object";
  const UnsignedInteger size = Sequence_Fast_GET_SIZE(newPyObj.get());
  if ((sz != 0) && (sz != (int)size))
  {
    throw InvalidArgumentException(HERE) << "Sequence object has incorrect size " << size << ". Must be " << sz << ".";
  }
  Collection<T> * p_coll = new Collection< T >(size);

  for(UnsignedInteger i = 0; i < size; ++i)
  {
    PyObject * elt = Sequence_Fast_GET_ITEM(newPyObj.get(), i);
    try
    {
      (*p_coll)[i] = checkAndConvert< typename traitsPythonType< T >::Type, T >(elt);
      Sequence_Fast_DECREF_ITEM(elt);
    }
    catch (const Exception &)
    {
      delete p_coll;
      Sequence_Fast_DECREF_ITEM(elt);
      throw;
    }
  }

  return p_coll;
}






template <>
struct traitsPythonType< Point >
{
  typedef _PySequence_ Type;
};

template <>
inline
Point
convert< _PySequence_, Point >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 1 &&
          view.itemsize == traitsPythonType<Scalar>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Scalar>::buf_format_idx]) == 0)
      {
        // 1-d contiguous array, we can directly copy memory chunk
        const Scalar* data = static_cast<const Scalar*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        Point point(size);
        std::copy(data, data + size, const_cast<Scalar*>(point.data()));
        PyBuffer_Release(&view);
        return point;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  Pointer<Collection<Scalar> > ptr = buildCollectionFromPySequence<Scalar>(pyObj);
  return Point(*ptr);
}

template <>
inline
PyObject *
convert< Point, _PySequence_ >(Point inP)
{
  UnsignedInteger dimension = inP.getDimension();
  PyObject * point = PyTuple_New(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    PyTuple_SetItem(point, i, convert< Scalar, _PyFloat_ >(inP[i]));
  }
  return point;
}

template <>
inline
PyObject *
convert< Description, _PySequence_ >(Description inP)
{
  UnsignedInteger dimension = inP.getSize();
  PyObject * point = PyTuple_New(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    PyTuple_SetItem(point, i, convert< String, _PyString_ >(inP[i]));
  }
  return point;
}

template <>
struct traitsPythonType< Collection < Complex> >
{
  typedef _PySequence_ Type;
};


template <>
inline
Collection<Complex>
convert<_PySequence_, Collection<Complex> >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 1 &&
          view.itemsize == traitsPythonType<Complex>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Complex>::buf_format_idx]) == 0)
      {
        // 1-d contiguous array, we can directly copy memory chunk
        const Complex* data = static_cast<const Complex*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        Collection<Complex> result(size);
        std::copy(data, data + size, const_cast<Complex*>(result.data()));
        PyBuffer_Release(&view);
        return result;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  Pointer<Collection<Complex> > ptr = buildCollectionFromPySequence<Complex>(pyObj);
  return Collection<Complex>(*ptr);
}


/** InternalException that preserves the original Python exception type/value/traceback
    so the SWIG handler can reconstruct the original exception (e.g. a custom subclass). */
class PythonInternalException : public InternalException
{
public:
  PythonInternalException(PyObject * type, PyObject * value, PyObject * traceback)
    : InternalException(HERE)
    , type_(type)
    , value_(value)
    , traceback_(traceback)
  {
    Py_XINCREF(type_);
    Py_XINCREF(value_);
    Py_XINCREF(traceback_);
    String exceptionMessage;
    ScopedPyObjectPointer valueString(PyObject_Str(value_ ? value_ : Py_None));
    if (valueString.isNull())
      throw InternalException(HERE) << "cannot retrieve value";
    exceptionMessage = convert< _PyString_, String >(valueString.get());

    // traceback
    ScopedPyObjectPointer tracebackModule(PyImport_ImportModule("traceback"));
    if (tracebackModule.isNull())
      throw InternalException(HERE) << "cannot import traceback module";

    ScopedPyObjectPointer tbexcClass(PyObject_GetAttrString(tracebackModule.get(), "TracebackException"));
    if (tbexcClass.isNull())
      throw InternalException(HERE) << "cannot get TracebackException";

    ScopedPyObjectPointer tbexcInstance(PyObject_CallFunctionObjArgs(tbexcClass.get(),
                                        type_ ? type_ : Py_None,
                                        value_ ? value_  : Py_None,
                                        traceback_ ? traceback_ : Py_None,
                                        NULL));
    if (tbexcInstance.isNull())
      throw InternalException(HERE) << "cannot get traceback instance";

    ScopedPyObjectPointer formatMethod(PyObject_GetAttrString(tbexcInstance.get(), "format"));
    if (formatMethod.isNull())
      throw InternalException(HERE) << "cannot get format method";

    ScopedPyObjectPointer formatIterator(PyObject_CallObject(formatMethod.get(), NULL));
    if (formatIterator.isNull())
      throw InternalException(HERE) << "cannot call format";

    PyObject *line = nullptr;
    exceptionMessage += "\n";
    while ((line = PyIter_Next(formatIterator.get())))
    {
      exceptionMessage += convert< _PyString_, String >(line);
      Py_DECREF(line);
    }
    *this << exceptionMessage;
  }

  PythonInternalException(const PythonInternalException & other)
    : InternalException(other)
    , type_(other.type_)
    , value_(other.value_)
    , traceback_(other.traceback_)
  {
    PyGILState_STATE gstate = PyGILState_Ensure();
    Py_XINCREF(type_);
    Py_XINCREF(value_);
    Py_XINCREF(traceback_);
    PyGILState_Release(gstate);
  }

  ~PythonInternalException() noexcept
  {
    PyGILState_STATE gstate = PyGILState_Ensure();
    Py_XDECREF(type_);
    Py_XDECREF(value_);
    Py_XDECREF(traceback_);
    PyGILState_Release(gstate);
  }

  void restore() const
  {
    PyGILState_STATE gstate = PyGILState_Ensure();
#if PY_VERSION_HEX >= 0x030c0000
    if (traceback_ && value_)
      PyException_SetTraceback(value_, traceback_);
    PyErr_SetObject(type_ ? type_ : PyExc_Exception, value_ ? value_ : Py_None);
#else
    Py_XINCREF(type_);
    Py_XINCREF(value_);
    Py_XINCREF(traceback_);
    PyErr_Restore(type_ ? type_ : PyExc_Exception, value_ ? value_ : Py_None, traceback_);
    if (!type_) Py_INCREF(PyExc_Exception);
    if (!value_) Py_INCREF(Py_None);
#endif
    PyGILState_Release(gstate);
  }

private:
  PyObject * type_ = NULL;
  PyObject * value_ = NULL;
  PyObject * traceback_ = NULL;
};


inline
void handleException()
{
  if (!PyErr_Occurred())
    return;

  // retrieve error, clear indicator and throw
#if (PY_VERSION_HEX >= 0x030c0000) && (!defined(Py_LIMITED_API) || Py_LIMITED_API+0 >= 0x030c0000)
  ScopedPyObjectPointer exceptionGuard(PyErr_GetRaisedException());
  if (exceptionGuard.isNull())
    throw InternalException(HERE) << "handleException: cannot access exception";
  ScopedPyObjectPointer typeGuard(PyObject_Type(exceptionGuard.get()));
  ScopedPyObjectPointer tracebackGuard(PyException_GetTraceback(exceptionGuard.get()));
  throw PythonInternalException(typeGuard.get(), exceptionGuard.get(), tracebackGuard.get());
#else
  PyObject *type = NULL, *value = NULL, *traceback = NULL;
  PyErr_Fetch(&type, &value, &traceback); // new ref
  PyErr_NormalizeException(&type, &value, &traceback);
  ScopedPyObjectPointer typeGuard(type);
  ScopedPyObjectPointer valueGuard(value);
  ScopedPyObjectPointer tracebackGuard(traceback);
  throw PythonInternalException(type, value, traceback);
#endif
}



template <>
struct traitsPythonType< Sample >
{
  typedef _PySequence_ Type;
};

template <>
inline
Sample
convert< _PySequence_, Sample >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 2 &&
          view.itemsize == traitsPythonType<Scalar>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Scalar>::buf_format_idx]) == 0)
      {
        const Scalar* data = static_cast<const Scalar*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        const UnsignedInteger dimension = view.shape[1];
        Sample sample(size, dimension);
        if (PyBuffer_IsContiguous(&view, 'C'))
        {
          // 2-d contiguous array in C notation, we can directly copy memory chunk
          std::copy(data, data + size * dimension, const_cast<Scalar*>(sample.data()));
        }
        else
        {
          for (UnsignedInteger j = 0; j < dimension; ++j)
            for(UnsignedInteger i = 0; i < size; ++i, ++data)
              sample(i, j) = *data;
        }
        PyBuffer_Release(&view);
        return sample;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  // Fast path for objects exposing __array_interface__ (e.g. Sample)
  // Sample does not expose the buffer protocol, but exposes __array_interface__
  // so a Sample->Sample conversion would otherwise fall through to a slow
  // per-element __getitem__ loop
  if (PyObject_HasAttrString(pyObj, "__array_interface__"))
  {
    ScopedPyObjectPointer iface(PyObject_GetAttrString(pyObj, "__array_interface__"));
    if (iface.get() && PyDict_Check(iface.get()))
    {
      PyObject * arrayShapeObj = PyDict_GetItemString(iface.get(), "shape");
      PyObject * typestrObj = PyDict_GetItemString(iface.get(), "typestr");
      PyObject * dataObj = PyDict_GetItemString(iface.get(), "data");
      if (arrayShapeObj && typestrObj && dataObj
          && PyTuple_Check(arrayShapeObj) && PyTuple_Size(arrayShapeObj) == 2
          && PyTuple_Check(dataObj) && PyTuple_Size(dataObj) == 2)
      {
        const char * typestr = 0;
        ScopedPyObjectPointer typestrBytes;
        PyObject * typestrBytesObj = 0;
        if (PyUnicode_Check(typestrObj))
        {
          typestrBytes = PyUnicode_AsUTF8String(typestrObj);
          typestrBytesObj = typestrBytes.get();
        }
        else
          typestrBytesObj = typestrObj;
        if (typestrBytesObj && PyBytes_Check(typestrBytesObj))
          typestr = PyBytes_AsString(typestrBytesObj);
        // The coefficients are copied as raw bytes, so only a byte order matching
        // the host one can be memcpy-ed as is. A foreign byte order must go
        // through the element-wise conversion below.
        static const char hostByteOrder = (*(const char *)"\x01\x00" == 1) ? '<' : '>';
        const Bool typeOk = typestr && std::strlen(typestr) == 3 && typestr[1] == 'f' && typestr[2] == '8'
                            && (typestr[0] == '|' || typestr[0] == '=' || typestr[0] == hostByteOrder);
        if (typeOk)
        {
          PyObject * sizeObj = PyTuple_GetItem(arrayShapeObj, 0);
          PyObject * dimObj = PyTuple_GetItem(arrayShapeObj, 1);
          PyObject * addrObj = PyTuple_GetItem(dataObj, 0);
          if (sizeObj && dimObj && addrObj)
          {
            PyErr_Clear();
            const long sizeLong = PyLong_AsLong(sizeObj);
            const long dimLong = PyLong_AsLong(dimObj);
            void * addr = PyLong_AsVoidPtr(addrObj);
            if (!PyErr_Occurred() && sizeLong >= 0 && dimLong >= 0 && addr)
            {
              const UnsignedInteger arraySize = static_cast<UnsignedInteger>(sizeLong);
              const UnsignedInteger arrayDim = static_cast<UnsignedInteger>(dimLong);
              // Only a C-contiguous array can be copied as a single memory chunk.
              // A missing or None strides entry means C-contiguous, otherwise
              // strides must match (dim * sizeof(Scalar), sizeof(Scalar)).
              // Anything else (transpose, slice, Fortran order, ...) falls
              // through to the strided accesses below.
              Bool contiguous = true;
              PyObject * stridesObj = PyDict_GetItemString(iface.get(), "strides");
              if (stridesObj && stridesObj != Py_None)
              {
                contiguous = false;
                if (PyTuple_Check(stridesObj) && PyTuple_Size(stridesObj) == 2)
                {
                  PyErr_Clear();
                  const long stride0 = PyLong_AsLong(PyTuple_GetItem(stridesObj, 0));
                  const long stride1 = PyLong_AsLong(PyTuple_GetItem(stridesObj, 1));
                  if (!PyErr_Occurred()
                      && stride0 == static_cast<long>(arrayDim * sizeof(Scalar))
                      && stride1 == static_cast<long>(sizeof(Scalar)))
                    contiguous = true;
                }
                PyErr_Clear();
              }
              if (contiguous)
              {
                const Scalar * arrayData = static_cast<const Scalar *>(addr);
                Sample sample(arraySize, arrayDim);
                if (arraySize > 0 && arrayDim > 0)
                  std::copy(arrayData, arrayData + arraySize * arrayDim, const_cast<Scalar *>(sample.data()));
                return sample;
              }
            }
          }
        }
      }
    }
    PyErr_Clear();
  }
  // use the same conversion function for numpy array/matrix, knowing numpy matrix is not a sequence
  if (PyObject_HasAttrString(pyObj, "shape"))
  {
    ScopedPyObjectPointer shapeObj(PyObject_GetAttrString(pyObj, "shape"));
    if (!shapeObj.get()) throw;

    Indices shape(checkAndConvert< _PySequence_, Indices >(shapeObj.get()));
    if (shape.getSize() == 2)
    {
      UnsignedInteger size = shape[0];
      UnsignedInteger dimension = shape[1];
      ScopedPyObjectPointer askObj(PyTuple_New(2));
      ScopedPyObjectPointer methodObj(convert< String, _PyString_ >("__getitem__"));
      Sample sample(size, dimension);
      for (UnsignedInteger i = 0; i < size; ++ i)
      {
        PyTuple_SetItem(askObj.get(), 0, convert< UnsignedInteger, _PyLong_ >(i));
        for (UnsignedInteger j = 0; j < dimension; ++ j)
        {
          PyTuple_SetItem(askObj.get(), 1, convert< UnsignedInteger, _PyLong_ >(j));
          ScopedPyObjectPointer elt(PyObject_CallMethodObjArgs(pyObj, methodObj.get(), askObj.get(), NULL));
          if (elt.get())
          {
            sample(i, j) = checkAndConvert<_PyFloat_, Scalar>(elt.get());
          }
        }
      }
      return sample;
    }
    else if (shape.getSize() == 1)
      throw InvalidArgumentException(HERE) << "Invalid array dimension 1 is ambiguous, please set the dimension explicitly";
    else
      throw InvalidArgumentException(HERE) << "Invalid array dimension: " << shape.getSize() << " is greater than 2";
  }
  check<_PySequence_>(pyObj);
  ScopedPyObjectPointer newPyObj(PySequence_Fast(pyObj, ""));
  if (!newPyObj.get()) throw InvalidArgumentException(HERE) << "Not a sequence object";
  const UnsignedInteger size = Sequence_Fast_GET_SIZE(newPyObj.get());
  if (size == 0) return Sample();

  // Get dimension of first point
  PyObject * firstPoint = Sequence_Fast_GET_ITEM(newPyObj.get(), 0);
  if (!isAPython<_PySequence_>(firstPoint))
  {
    Sequence_Fast_DECREF_ITEM(firstPoint);
    throw InvalidArgumentException(HERE) << "Object passed as argument is not a sequence of sequences: element 0 is not a sequence object.";
  }
  ScopedPyObjectPointer newPyFirstObj(PySequence_Fast(firstPoint, ""));
  Sequence_Fast_DECREF_ITEM(firstPoint);
  const UnsignedInteger dimension = Sequence_Fast_GET_SIZE(newPyFirstObj.get());
  // Allocate result Sample
  Sample sample(size, dimension);
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    PyObject * pointObj = Sequence_Fast_GET_ITEM(newPyObj.get(), i);
    if (!isAPython<_PySequence_>(pointObj))
    {
      Sequence_Fast_DECREF_ITEM(pointObj);
      throw InvalidArgumentException(HERE) << "Object passed as argument is not a sequence of sequences: element " << i << " is not a sequence object";
    }
    ScopedPyObjectPointer newPyPointObj(PySequence_Fast(pointObj, ""));
    if (i > 0)
    {
      // Check that object is a sequence, and has the right size
      const UnsignedInteger subDim = static_cast<UnsignedInteger>(Sequence_Fast_GET_SIZE(newPyPointObj.get()));
      if (subDim != dimension)
        throw InvalidArgumentException(HERE) << "Inner sequences must have the same dimension";
    }
    Sequence_Fast_DECREF_ITEM(pointObj);
    for(UnsignedInteger j = 0; j < dimension; ++j)
    {
      PyObject * value = Sequence_Fast_GET_ITEM(newPyPointObj.get(), j);
      sample(i, j) = checkAndConvert<_PyFloat_, Scalar>(value);
      Sequence_Fast_DECREF_ITEM(value);
    }
  }
  return sample;
}


template <>
inline
PyObject *
convert< Sample, _PySequence_ >(Sample sample)
{
  const UnsignedInteger size = sample.getSize();
  PyObject * pyObj = PyTuple_New(size);
  for (UnsignedInteger i = 0; i < size; ++ i)
    PyTuple_SetItem(pyObj, i, convert< Point, _PySequence_ >(sample[i]));
  return pyObj;
}


template <>
struct traitsPythonType< Collection< UnsignedInteger > >
{
  typedef _PySequence_ Type;
};

template <>
inline
Collection< UnsignedInteger >
convert< _PySequence_, Collection<UnsignedInteger> >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 1 &&
          view.itemsize == traitsPythonType<UnsignedInteger>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<UnsignedInteger>::buf_format_idx]) == 0)
      {
        // 1-d contiguous array, we can directly copy memory chunk
        const UnsignedInteger* data = static_cast<const UnsignedInteger*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        Collection<UnsignedInteger> result(size);
        std::copy(data, data + size, const_cast<UnsignedInteger*>(result.data()));
        PyBuffer_Release(&view);
        return result;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  Pointer<Collection<UnsignedInteger> > ptr = buildCollectionFromPySequence<UnsignedInteger>(pyObj);
  return Collection<UnsignedInteger>(ptr->begin(), ptr->end());
}


template <>
struct traitsPythonType< Indices >
{
  typedef _PySequence_ Type;
};

template <>
inline
Indices
convert< _PySequence_, Indices >(PyObject * pyObj)
{
  Pointer<Collection<UnsignedInteger> > ptr = buildCollectionFromPySequence<UnsignedInteger>(pyObj);
  return Indices(ptr->begin(), ptr->end());
}

template <>
inline
PyObject *
convert< Indices, _PySequence_ >(Indices inP)
{
  UnsignedInteger dimension = inP.getSize();
  PyObject * point = PyTuple_New(dimension);
  for (UnsignedInteger i = 0; i < dimension; ++ i)
  {
    PyTuple_SetItem(point, i, convert< UnsignedInteger, _PyLong_ >(inP[i]));
  }
  return point;
}

template <>
struct traitsPythonType< IndicesCollection >
{
  typedef _PySequence_ Type;
};

template <>
inline
IndicesCollection
convert< _PySequence_, IndicesCollection >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 2 &&
          view.itemsize == traitsPythonType<UnsignedInteger>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<UnsignedInteger>::buf_format_idx]) == 0)
      {
        const UnsignedInteger* data = static_cast<const UnsignedInteger*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        const UnsignedInteger dimension = view.shape[1];
        IndicesCollection indices(size, dimension);
        if (PyBuffer_IsContiguous(&view, 'C'))
        {
          // 2-d contiguous array in C notation, we can directly copy memory chunk
          std::copy(data, data + size * dimension, indices.begin_at(0));
        }
        else
        {
          for (UnsignedInteger j = 0; j < dimension; ++j)
            for(UnsignedInteger i = 0; i < size; ++i, ++data)
              indices(i, j) = *data;
        }
        PyBuffer_Release(&view);
        return indices;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  // use the same conversion function for numpy array/matrix, knowing numpy matrix is not a sequence
  if (PyObject_HasAttrString(pyObj, "shape"))
  {
    ScopedPyObjectPointer shapeObj(PyObject_GetAttrString(pyObj, "shape"));
    if (shapeObj.get())
    {
      Indices shape(checkAndConvert< _PySequence_, Indices >(shapeObj.get()));
      if (shape.getSize() == 2)
      {
        UnsignedInteger size = shape[0];
        UnsignedInteger dimension = shape[1];
        ScopedPyObjectPointer askObj(PyTuple_New(2));
        ScopedPyObjectPointer methodObj(convert< String, _PyString_ >("__getitem__"));
        IndicesCollection indices(size, dimension);
        for (UnsignedInteger i = 0; i < size; ++ i)
        {
          PyTuple_SetItem(askObj.get(), 0, convert< UnsignedInteger, _PyLong_ >(i));
          for (UnsignedInteger j = 0; j < dimension; ++ j)
          {
            PyTuple_SetItem(askObj.get(), 1, convert< UnsignedInteger, _PyLong_ >(j));
            ScopedPyObjectPointer elt(PyObject_CallMethodObjArgs(pyObj, methodObj.get(), askObj.get(), NULL));
            if (elt.get())
              indices(i, j) = checkAndConvert<_NumPyInt_, SignedInteger>(elt.get());
          }
        }
        return indices;
      }
      else
        throw InvalidArgumentException(HERE) << "Invalid array dimension: " << shape.getSize();
    }
  }
  // This object is a sequence; unlike Matrix and Sample, dimension is not constant.
  check<_PySequence_>(pyObj);
  ScopedPyObjectPointer newPyObj(PySequence_Fast(pyObj, ""));
  if (!newPyObj.get()) throw InvalidArgumentException(HERE) << "Not a sequence object";
  const UnsignedInteger size = Sequence_Fast_GET_SIZE(newPyObj.get());
  if (size == 0) return IndicesCollection();
  // Allocate a Collection of Indices
  Collection<Indices> coll(size);
  for(UnsignedInteger i = 0; i < size; ++i)
  {
    PyObject * indicesObj = Sequence_Fast_GET_ITEM(newPyObj.get(), i);
    if (!isAPython<_PySequence_>(indicesObj))
    {
      Sequence_Fast_DECREF_ITEM(indicesObj);
      throw InvalidArgumentException(HERE) << "Object passed as argument is not a sequence of sequences: element " << i << " is not a sequence object";
    }
    ScopedPyObjectPointer newPyIndicesObj(PySequence_Fast(indicesObj, ""));
    Sequence_Fast_DECREF_ITEM(indicesObj);
    const UnsignedInteger dimension = Sequence_Fast_GET_SIZE(newPyIndicesObj.get());
    Indices newIndices(dimension);
    for(UnsignedInteger j = 0; j < dimension; ++j)
    {
      PyObject * value = Sequence_Fast_GET_ITEM(newPyIndicesObj.get(), j);
      newIndices[j] = checkAndConvert<_PyLong_, UnsignedInteger>(value);
      Sequence_Fast_DECREF_ITEM(value);
    }
    coll[i] = newIndices;
  }
  return IndicesCollection(coll);
}


template <>
struct traitsPythonType< Description >
{
  typedef _PySequence_ Type;
};

template <>
inline
Description
convert<_PySequence_, Description>(PyObject * pyObj)
{
  Pointer<Collection<String> > ptr = buildCollectionFromPySequence<String>(pyObj);
  return Description(*ptr);
}



template <>
struct traitsPythonType< Collection< Scalar > >
{
  typedef _PySequence_ Type;
};

template <>
inline
Collection<Scalar>
convert< _PySequence_, Collection<Scalar> >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 1 &&
          view.itemsize == traitsPythonType<Scalar>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Scalar>::buf_format_idx]) == 0)
      {
        // 1-d contiguous array, we can directly copy memory chunk
        const Scalar* data = static_cast<const Scalar*>(view.buf);
        const UnsignedInteger size = view.shape[0];
        Collection<Scalar> result(size);
        std::copy(data, data + size, const_cast<Scalar*>(result.data()));
        PyBuffer_Release(&view);
        return result;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  Pointer<Collection<Scalar> > ptr = buildCollectionFromPySequence<Scalar>(pyObj);
  return Collection<Scalar>(*ptr);
}



template <>
struct traitsPythonType< MatrixImplementation >
{
  typedef _PySequence_ Type;
};



template <>
inline
MatrixImplementation*
convert< _PySequence_, MatrixImplementation* >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = nullptr;
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 2 &&
          view.itemsize == traitsPythonType<Scalar>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Scalar>::buf_format_idx]) == 0)
      {
        const Scalar* data = static_cast<const Scalar*>(view.buf);
        const UnsignedInteger nbRows = view.shape[0];
        const UnsignedInteger nbColumns = view.shape[1];
        p_implementation = new MatrixImplementation(nbRows, nbColumns);
        if (PyBuffer_IsContiguous(&view, 'F'))
        {
          // 2-d contiguous array in Fortran notation, we can directly copy memory chunk
          std::copy(data, data + nbRows * nbColumns, const_cast<Scalar*>(p_implementation->data()));
        }
        else
        {
          for(UnsignedInteger i = 0; i < nbRows; ++i)
            for (UnsignedInteger j = 0; j < nbColumns; ++j, ++data)
              p_implementation->operator()(i, j) = *data;
        }
        PyBuffer_Release(&view);
        return p_implementation;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  // use the same conversion function for numpy array/matrix, knowing numpy matrix is not a sequence
  if (PyObject_HasAttrString(pyObj, "shape"))
  {
    ScopedPyObjectPointer shapeObj(PyObject_GetAttrString(pyObj, "shape"));
    if (shapeObj.get())
    {
      Indices shape(checkAndConvert< _PySequence_, Indices >(shapeObj.get()));
      if (shape.getSize() == 2)
      {
        UnsignedInteger nbRows = shape[0];
        UnsignedInteger nbColumns = shape[1];
        ScopedPyObjectPointer askObj(PyTuple_New(2));
        ScopedPyObjectPointer methodObj(convert< String, _PyString_ >("__getitem__"));
        p_implementation = new MatrixImplementation(nbRows, nbColumns);
        for (UnsignedInteger i = 0; i < nbRows; ++ i)
        {
          PyTuple_SetItem(askObj.get(), 0, convert< UnsignedInteger, _PyLong_ >(i));
          for (UnsignedInteger j = 0; j < nbColumns; ++ j)
          {
            PyTuple_SetItem(askObj.get(), 1, convert< UnsignedInteger, _PyLong_ >(j));
            ScopedPyObjectPointer elt(PyObject_CallMethodObjArgs(pyObj, methodObj.get(), askObj.get(), NULL));
            if (elt.get())
            {
              try
              {
                p_implementation->operator()(i, j) = checkAndConvert<_PyFloat_, Scalar>(elt.get());
              }
              catch (const InvalidArgumentException &)
              {
                delete p_implementation;
                throw;
              }
            }
            else
            {
              delete p_implementation;
              throw InvalidArgumentException(HERE) << "Call to __getitem__ failed";
            }
          }
        }
      }
      else
        throw InvalidArgumentException(HERE) << "Invalid array dimension: " << shape.getSize();
    }
  }
  else
  {
    // try to convert from a sequence of sequences
    Pointer< Collection< Point > > ptr = buildCollectionFromPySequence< Point >(pyObj);
    Sample sample(*ptr);
    UnsignedInteger nbRows = sample.getSize();
    UnsignedInteger nbColumns = sample.getDimension();
    p_implementation = new MatrixImplementation(nbRows, nbColumns);
    for (UnsignedInteger i = 0; i < nbRows; ++ i)
      for (UnsignedInteger j = 0; j < nbColumns; ++ j)
        p_implementation->operator()(i, j) = sample(i, j);
  }
  return p_implementation;
}



template <>
inline
Matrix
convert< _PySequence_, Matrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  return Matrix(p_implementation);
}



template <>
inline
SquareMatrix
convert< _PySequence_, SquareMatrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  if (p_implementation->getNbRows() != p_implementation->getNbColumns())
  {
    delete p_implementation;
    throw InvalidArgumentException(HERE) << "The matrix is not square";
  }
  return SquareMatrix(p_implementation);
}



template <>
inline
TriangularMatrix
convert< _PySequence_, TriangularMatrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  if (!(p_implementation->isTriangular(true) || p_implementation->isTriangular(false)))
    throw InvalidArgumentException(HERE) << "The matrix is not triangular";
  return TriangularMatrix(p_implementation, p_implementation->isTriangular(true));
}



template <>
inline
SymmetricMatrix
convert< _PySequence_, SymmetricMatrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  if (!p_implementation->isSymmetric())
    throw InvalidArgumentException(HERE) << "The matrix is not symmetric";
  return SymmetricMatrix(p_implementation);
}



template <>
inline
CovarianceMatrix
convert< _PySequence_, CovarianceMatrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  if (!p_implementation->isSymmetric())
    throw InvalidArgumentException(HERE) << "The matrix is not symmetric";
  // SPD check is too expensive
  return CovarianceMatrix(p_implementation);
}



template <>
inline
CorrelationMatrix
convert< _PySequence_, CorrelationMatrix >(PyObject * pyObj)
{
  MatrixImplementation *p_implementation = convert< _PySequence_, MatrixImplementation* >(pyObj);
  if (!p_implementation->isSymmetric())
    throw InvalidArgumentException(HERE) << "The matrix is not symmetric";
  // SPD check is too expensive
  if (!p_implementation->hasUnitRange())
    throw InvalidArgumentException(HERE) << "The matrix range is not (-1;1)";
  return CorrelationMatrix(p_implementation);
}



template <>
struct traitsPythonType< TensorImplementation >
{
  typedef _PySequence_ Type;
};



template <>
inline
TensorImplementation*
convert< _PySequence_, TensorImplementation* >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 3 &&
          view.itemsize == traitsPythonType<Scalar>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Scalar>::buf_format_idx]) == 0)
      {
        const Scalar* data = static_cast<const Scalar*>(view.buf);
        const UnsignedInteger nbRows = view.shape[0];
        const UnsignedInteger nbColumns = view.shape[1];
        const UnsignedInteger nbSheets = view.shape[2];
        TensorImplementation *p_implementation = new TensorImplementation(nbRows, nbColumns, nbSheets);
        if (PyBuffer_IsContiguous(&view, 'F'))
        {
          // 3-d contiguous array in Fortran notation, we can directly copy memory chunk
          std::copy(data, data + nbRows * nbColumns * nbSheets, const_cast<Scalar *>(p_implementation->data()));
        }
        else
        {
          for(UnsignedInteger i = 0; i < nbRows; ++i)
            for (UnsignedInteger j = 0; j < nbColumns; ++j)
              for (UnsignedInteger k = 0; k < nbSheets; ++k, ++data)
                p_implementation->operator()(i, j, k) = *data;
        }
        PyBuffer_Release(&view);
        return p_implementation;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  Pointer< Collection< Sample > > ptr = buildCollectionFromPySequence< Sample >(pyObj);
  UnsignedInteger nbRows = ptr->getSize();
  UnsignedInteger nbColumns = ptr->getSize() > 0 ? (*ptr)[0].getSize() : 0;
  UnsignedInteger nbSheets = ptr->getSize() > 0 ? (*ptr)[0].getDimension() : 0;
  TensorImplementation *p_implementation = new TensorImplementation(nbRows, nbColumns, nbSheets);
  for (UnsignedInteger i = 0; i < nbRows; ++ i)
    for (UnsignedInteger j = 0; j < nbColumns; ++ j)
      for (UnsignedInteger k = 0; k < nbSheets; ++ k)
        p_implementation->operator()(i, j, k) = (*ptr)[i](j, k);
  return p_implementation;
}



template <>
inline
Tensor
convert< _PySequence_, Tensor >(PyObject * pyObj)
{
  TensorImplementation *p_implementation = convert<_PySequence_, TensorImplementation*>(pyObj);
  return Tensor(p_implementation);
}



template <>
inline
SymmetricTensor
convert< _PySequence_, SymmetricTensor >(PyObject * pyObj)
{
  TensorImplementation *p_implementation = convert< _PySequence_, TensorImplementation* >(pyObj);
  if (!p_implementation->isSymmetric())
    throw InvalidArgumentException(HERE) << "The tensor is not symmetric";
  return SymmetricTensor(p_implementation);
}



template <>
struct traitsPythonType< ComplexMatrixImplementation* >
{
  typedef _PySequence_ Type;
};



template <>
inline
ComplexMatrixImplementation*
convert< _PySequence_, ComplexMatrixImplementation* >(PyObject * pyObj)
{
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 2 &&
          view.itemsize == traitsPythonType<Complex>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Complex>::buf_format_idx]) == 0)
      {
        const Complex* data = static_cast<const Complex*>(view.buf);
        const UnsignedInteger nbRows = view.shape[0];
        const UnsignedInteger nbColumns = view.shape[1];
        ComplexMatrixImplementation *p_implementation = new ComplexMatrixImplementation(nbRows, nbColumns);
        if (PyBuffer_IsContiguous(&view, 'F'))
        {
          // 2-d contiguous array in Fortran notation, we can directly copy memory chunk
          std::copy(data, data + nbRows * nbColumns, const_cast<Complex*>(p_implementation->data()));
        }
        else
        {
          for(UnsignedInteger i = 0; i < nbRows; ++i)
            for (UnsignedInteger j = 0; j < nbColumns; ++j, ++data)
              p_implementation->operator()(i, j) = *data;
        }
        PyBuffer_Release(&view);
        return p_implementation;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  // use the same conversion function for numpy array/matrix, knowing numpy matrix is not a sequence
  if (PyObject_HasAttrString(pyObj, "shape"))
  {
    ScopedPyObjectPointer shapeObj(PyObject_GetAttrString(pyObj, "shape"));
    if (shapeObj.get())
    {
      Indices shape(checkAndConvert< _PySequence_, Indices >(shapeObj.get()));
      if (shape.getSize() == 2)
      {
        UnsignedInteger nbRows = shape[0];
        UnsignedInteger nbColumns = shape[1];
        ScopedPyObjectPointer askObj(PyTuple_New(2));
        ScopedPyObjectPointer methodObj(convert< String, _PyString_ >("__getitem__"));
        ComplexMatrixImplementation *p_implementation = new ComplexMatrixImplementation(nbRows, nbColumns);
        for (UnsignedInteger i = 0; i < nbRows; ++ i)
        {
          PyTuple_SetItem(askObj.get(), 0, convert< UnsignedInteger, _PyLong_ >(i));
          for (UnsignedInteger j = 0; j < nbColumns; ++ j)
          {
            PyTuple_SetItem(askObj.get(), 1, convert< UnsignedInteger, _PyLong_ >(j));
            ScopedPyObjectPointer elt(PyObject_CallMethodObjArgs(pyObj, methodObj.get(), askObj.get(), NULL));
            if (elt.get())
            {
              try
              {
                p_implementation->operator()(i, j) = checkAndConvert<_PyComplex_, Complex>(elt.get());
              }
              catch (const InvalidArgumentException &)
              {
                delete p_implementation;
                throw;
              }
            }
          }
        }
        return p_implementation;
      }
      else
        throw InvalidArgumentException(HERE) << "Invalid array dimension: " << shape.getSize();
    }
  }

  // else try to convert from a sequence of sequences
  Pointer< Collection< Collection< Complex > > > ptr = buildCollectionFromPySequence< Collection< Complex > >(pyObj);
  UnsignedInteger nbRows = ptr->getSize();
  UnsignedInteger nbColumns = ptr->getSize() > 0 ? (*ptr)[0].getSize() : 0;
  ComplexMatrixImplementation *p_implementation = new ComplexMatrixImplementation(nbRows, nbColumns);
  for (UnsignedInteger i = 0; i < nbRows; ++ i)
    for (UnsignedInteger j = 0; j < nbColumns; ++ j)
      p_implementation->operator()(i, j) = (*ptr)[i][j];
  return p_implementation;
}



template <>
inline
ComplexMatrix
convert< _PySequence_, ComplexMatrix >(PyObject * pyObj)
{
  ComplexMatrixImplementation *p_implementation = convert< _PySequence_, ComplexMatrixImplementation* >(pyObj);
  return ComplexMatrix(p_implementation);
}



template <>
inline
SquareComplexMatrix
convert< _PySequence_, SquareComplexMatrix >(PyObject * pyObj)
{
  ComplexMatrixImplementation *p_implementation = convert< _PySequence_, ComplexMatrixImplementation* >(pyObj);
  if (p_implementation->getNbRows() != p_implementation->getNbColumns())
    throw InvalidArgumentException(HERE) << "The matrix is not square";
  return SquareComplexMatrix(p_implementation);
}



template <>
inline
TriangularComplexMatrix
convert< _PySequence_, TriangularComplexMatrix >(PyObject * pyObj)
{
  ComplexMatrixImplementation *p_implementation = convert< _PySequence_, ComplexMatrixImplementation* >(pyObj);
  Bool lower = p_implementation->isTriangular(true);
  if (!lower && !p_implementation->isTriangular(false))
    throw InvalidArgumentException(HERE) << "The matrix is not triangular";
  return TriangularComplexMatrix(p_implementation, lower);
}


template <>
struct traitsPythonType< HermitianMatrix >
{
  typedef _PySequence_ Type;
};

template <>
inline
HermitianMatrix
convert< _PySequence_, HermitianMatrix >(PyObject * pyObj)
{
  ComplexMatrixImplementation *p_implementation = convert< _PySequence_, ComplexMatrixImplementation* >(pyObj);
  if (!p_implementation->isHermitian())
    throw InvalidArgumentException(HERE) << "The matrix is not hermitian";
  return HermitianMatrix(p_implementation);
}

template <>
struct traitsPythonType< ComplexTensorImplementation >
{
  typedef _PySequence_ Type;
};



template <>
inline
ComplexTensorImplementation*
convert< _PySequence_, ComplexTensorImplementation* >(PyObject * pyObj)
{
  ComplexTensorImplementation *p_implementation = 0;
#if !defined(Py_LIMITED_API) || (Py_LIMITED_API >= 0x030b0000)
  // Check whether pyObj follows the buffer protocol
  if (PyObject_CheckBuffer(pyObj))
  {
    Py_buffer view;
    if (PyObject_GetBuffer(pyObj, &view, PyBUF_FORMAT | PyBUF_ND | PyBUF_ANY_CONTIGUOUS) >= 0)
    {
      if (view.ndim == 3 &&
          view.itemsize == traitsPythonType<Complex>::buf_itemsize &&
          view.format != NULL &&
          strcmp(view.format, pyBuf_formats[traitsPythonType<Complex>::buf_format_idx]) == 0)
      {
        const Complex* data = static_cast<const Complex*>(view.buf);
        const UnsignedInteger nbRows = view.shape[0];
        const UnsignedInteger nbColumns = view.shape[1];
        const UnsignedInteger nbSheets = view.shape[2];
        p_implementation = new ComplexTensorImplementation(nbRows, nbColumns, nbSheets);
        if (PyBuffer_IsContiguous(&view, 'F'))
        {
          // 3-d contiguous array in Fortran notation, we can directly copy memory chunk
          std::copy(data, data + nbRows * nbColumns * nbSheets, const_cast<Complex*>(p_implementation->data()));
        }
        else
        {
          for(UnsignedInteger i = 0; i < nbRows; ++i)
            for (UnsignedInteger j = 0; j < nbColumns; ++j)
              for (UnsignedInteger k = 0; k < nbSheets; ++k, ++data)
                p_implementation->operator()(i, j, k) = *data;
        }
        PyBuffer_Release(&view);
        return p_implementation;
      }
      PyBuffer_Release(&view);
    }
    else
      PyErr_Clear();
  }
#endif
  // use the same conversion function for numpy array/matrix, knowing numpy matrix is not a sequence
  if (PyObject_HasAttrString(pyObj, "shape"))
  {
    ScopedPyObjectPointer shapeObj(PyObject_GetAttrString(pyObj, "shape"));
    if (shapeObj.get())
    {
      Indices shape(checkAndConvert< _PySequence_, Indices >(shapeObj.get()));
      if (shape.getSize() == 3)
      {
        UnsignedInteger nbRows = shape[0];
        UnsignedInteger nbColumns = shape[1];
        UnsignedInteger nbSheets = shape[2];
        ScopedPyObjectPointer askObj(PyTuple_New(3));
        ScopedPyObjectPointer methodObj(convert< String, _PyString_ >("__getitem__"));
        p_implementation = new ComplexTensorImplementation(nbRows, nbColumns, nbSheets);
        for (UnsignedInteger i = 0; i < nbRows; ++ i)
        {
          PyTuple_SetItem(askObj.get(), 0, convert< UnsignedInteger, _PyLong_ >(i));
          for (UnsignedInteger j = 0; j < nbColumns; ++ j)
          {
            PyTuple_SetItem(askObj.get(), 1, convert< UnsignedInteger, _PyLong_ >(j));
            for (UnsignedInteger k = 0; k < nbSheets; ++ k)
            {
              PyTuple_SetItem(askObj.get(), 2, convert< UnsignedInteger, _PyLong_ >(k));
              ScopedPyObjectPointer elt(PyObject_CallMethodObjArgs(pyObj, methodObj.get(), askObj.get(), NULL));
              if (elt.get())
              {
                try
                {
                  p_implementation->operator()(i, j, k) = checkAndConvert<_PyComplex_, Complex>(elt.get());
                }
                catch (const InvalidArgumentException &)
                {
                  delete p_implementation;
                  throw;
                }
              }
            }
          }
        }
      }
      else
        throw InvalidArgumentException(HERE) << "Invalid array dimension: " << shape.getSize();
    }
  }
  else if (PyObject_HasAttrString(pyObj, "getNbSheets"))
  {
    // case of conversion from XTensor to YTensor
    ScopedPyObjectPointer colunmsObj(PyObject_CallMethod(pyObj, "getNbColumns", "()"));
    ScopedPyObjectPointer rowsObj(PyObject_CallMethod(pyObj, "getNbRows", "()"));
    ScopedPyObjectPointer sheetsObj(PyObject_CallMethod(pyObj, "getNbSheets", "()"));
    ScopedPyObjectPointer implObj(PyObject_CallMethod(pyObj, "getImplementation", "()"));
    Pointer< Collection< Complex > > ptr = buildCollectionFromPySequence< Complex >(implObj.get());
    UnsignedInteger nbColumns = checkAndConvert< _PyLong_, UnsignedInteger >(colunmsObj.get());
    UnsignedInteger nbRows = checkAndConvert< _PyLong_, UnsignedInteger >(rowsObj.get());
    UnsignedInteger nbSheets = checkAndConvert< _PyLong_, UnsignedInteger >(sheetsObj.get());
    p_implementation = new ComplexTensorImplementation(nbRows, nbColumns, nbSheets, *ptr);
  }
  return p_implementation;
}



template <>
inline
ComplexTensor
convert< _PySequence_, ComplexTensor >(PyObject * pyObj)
{
  ComplexTensorImplementation *p_implementation = convert<_PySequence_, ComplexTensorImplementation*>(pyObj);
  return ComplexTensor(p_implementation);
}

template <>
struct traitsPythonType< WhittleFactoryState >
{
  typedef _PySequence_ Type;
};

template <>
inline
WhittleFactoryState
convert< _PySequence_, WhittleFactoryState >(PyObject *)
{
  return WhittleFactoryState();
}


inline
void pickleSave(Advocate & adv, PyObject * pyObj, const String attributName = "pyInstance_")
{
  if (!pyObj)
    throw InternalException(HERE) << "pickleSave: pyObj is NULL";

  // try to use dill
  ScopedPyObjectPointer pickleModule(PyImport_ImportModule("dill"));
  if (pickleModule.isNull())
  {
    // fallback to pickle
    PyErr_Clear();
    pickleModule = PyImport_ImportModule("pickle");
  }
  if (pickleModule.isNull())
    handleException();

  ScopedPyObjectPointer dumpsMethod(PyObject_GetAttrString(pickleModule.get(), "dumps"));
  if (dumpsMethod.isNull())
    throw InternalException(HERE) << "pickleSave: cannot access dumps()";

  ScopedPyObjectPointer rawDump(PyObject_CallFunctionObjArgs(dumpsMethod.get(), pyObj, NULL));
  if (rawDump.isNull())
    handleException();

  ScopedPyObjectPointer base64Module(PyImport_ImportModule("base64"));
  if (base64Module.isNull())
    handleException();

  ScopedPyObjectPointer b64encodeMethod(PyObject_GetAttrString(base64Module.get(), "standard_b64encode"));
  if (b64encodeMethod.isNull())
    throw InternalException(HERE) << "pickleSave: cannot access standard_b64encode()";

  ScopedPyObjectPointer base64Dump(PyObject_CallFunctionObjArgs(b64encodeMethod.get(), rawDump.get(), NULL));
  if (base64Dump.isNull())
    handleException();

  // convert string into Indices to benefit from h5
  UnsignedInteger size = PyBytes_Size(base64Dump.get());
  char * content = PyBytes_AsString(base64Dump.get());
  if (!content)
    handleException();
  Indices pyInstanceIndices(size);
  for (UnsignedInteger j = 0; j < size; ++j)
    pyInstanceIndices[j] = content[j];

  adv.saveAttribute(attributName, pyInstanceIndices);
}


inline
void pickleLoad(Advocate & adv, PyObject * & pyObj, const String attributName = "pyInstance_")
{
  Indices pyInstanceIndices;
  adv.loadAttribute(attributName, pyInstanceIndices);

  // convert from indices to string
  const UnsignedInteger size = pyInstanceIndices.getSize();
  std::vector<char> content(size);
  for (UnsignedInteger j = 0; j < size; ++j)
    content[j] = pyInstanceIndices[j];

  ScopedPyObjectPointer base64Dump(PyBytes_FromStringAndSize(content.data(), size));
  if (base64Dump.isNull())
    throw InternalException(HERE) << "pickleLoad: cannot convert to bytes";

  ScopedPyObjectPointer base64Module(PyImport_ImportModule("base64"));
  if (base64Module.isNull())
    handleException();

  ScopedPyObjectPointer b64decodeMethod(PyObject_GetAttrString(base64Module.get(), "standard_b64decode"));
  if (b64decodeMethod.isNull())
    throw InternalException(HERE) << "pickleLoad: cannot access standard_b64encode()";

  ScopedPyObjectPointer rawDump(PyObject_CallFunctionObjArgs(b64decodeMethod.get(), base64Dump.get(), NULL));
  if (rawDump.isNull())
    handleException();

  // try to use dill
  ScopedPyObjectPointer pickleModule(PyImport_ImportModule("dill"));
  if (pickleModule.get() == NULL)
  {
    // fallback to pickle
    PyErr_Clear();
    pickleModule = PyImport_ImportModule("pickle");
  }
  if (pickleModule.isNull())
    handleException();

  ScopedPyObjectPointer loadsMethod(PyObject_GetAttrString(pickleModule.get(), "loads"));
  if (loadsMethod.isNull())
    throw InternalException(HERE) << "pickleLoad: cannot access loads()";

  Py_XDECREF(pyObj);
  pyObj = PyObject_CallFunctionObjArgs(loadsMethod.get(), rawDump.get(), NULL);
  if (!pyObj)
    handleException();
}



inline
void pythonClearComparisonError()
{
  if (PyErr_ExceptionMatches(PyExc_KeyboardInterrupt)
      || PyErr_ExceptionMatches(PyExc_SystemExit))
    handleException();
  PyErr_Clear();
}

// Exact built-in values whose equality is implemented in C and cannot invoke
// Python-level hooks.  Tuples are accepted when every element has the same
// property, which covers shapes without treating arbitrary tuples as safe.
inline
Bool pythonHasHookFreeEqualityDepth(PyObject * object, const UnsignedInteger depth)
{
  if ((object == Py_None)
      || PyFloat_CheckExact(object)
      || PyLong_CheckExact(object)
      || PyBool_Check(object)
      || PyUnicode_CheckExact(object)
      || PyBytes_CheckExact(object)
      || PyComplex_CheckExact(object))
    return true;
  if (!PyTuple_CheckExact(object) || (depth >= 32))
    return false;
  const Py_ssize_t elementCount = PyTuple_Size(object);
  if (elementCount < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  for (Py_ssize_t i = 0; i < elementCount; ++i)
  {
    PyObject * element = PyTuple_GetItem(object, i);
    if ((element == nullptr) || !pythonHasHookFreeEqualityDepth(element, depth + 1))
      return false;
  }
  return true;
}

inline
Bool pythonHasHookFreeEquality(PyObject * object)
{
  return pythonHasHookFreeEqualityDepth(object, 0);
}

// Exact built-in objects whose attribute probes cannot invoke Python hooks.
inline
Bool pythonAttributeProbeIsHookFree(PyObject * object)
{
  if (pythonHasHookFreeEquality(object)
      || PyList_CheckExact(object)
      || PyTuple_CheckExact(object)
      || PyDict_CheckExact(object)
      || PyAnySet_CheckExact(object)
      || PyCFunction_CheckExact(object))
    return true;
#ifndef Py_LIMITED_API
  if (PyFunction_Check(object)
      || PyCode_Check(object)
      || PyMethod_Check(object)
      || PyCell_Check(object))
    return true;
#endif
  return false;
}

// Exact built-in dictionaries whose keys all have hook-free hash and equality.
inline
Bool pythonDictKeysHookFree(PyObject * dictionary)
{
  if (!PyDict_CheckExact(dictionary))
    return false;
  Py_ssize_t position = 0;
  PyObject * key = nullptr;
  PyObject * value = nullptr;
  while (PyDict_Next(dictionary, &position, &key, &value))
  {
    if (!pythonHasHookFreeEquality(key))
      return false;
  }
  return true;
}

// Comparison-local cache of checked Python object pairs.  It owns references
// to both members of every cached pair so shared subgraphs are traversed once
// while addresses cannot be recycled during the comparison.
class PythonStateComparisonCache
{
public:
  PythonStateComparisonCache() = default;
  PythonStateComparisonCache(const PythonStateComparisonCache &) = delete;
  PythonStateComparisonCache & operator=(const PythonStateComparisonCache &) = delete;

  ~PythonStateComparisonCache()
  {
    for (const auto & checkedPair : checkedPairs_)
    {
      Py_XDECREF(checkedPair.first.first);
      Py_XDECREF(checkedPair.first.second);
    }
  }

  Bool attributeProbeIsHookFree(PyObject * object)
  {
    if (pythonAttributeProbeIsHookFree(object))
      return true;
#ifdef Py_LIMITED_API
    if (!limitedTypesLoaded_)
      loadLimitedTypes();
    const PyObject * objectType = reinterpret_cast<PyObject *>(Py_TYPE(object));
    return (limitedFunctionType_.get() && (objectType == limitedFunctionType_.get()))
        || (limitedCodeType_.get() && (objectType == limitedCodeType_.get()))
        || (limitedMethodType_.get() && (objectType == limitedMethodType_.get()))
        || (limitedCellType_.get() && (objectType == limitedCellType_.get()));
#else
    return false;
#endif
  }

  Bool hasNoInstanceAttributes(PyObject * object)
  {
    if (pythonHasHookFreeEquality(object)
        || PyList_CheckExact(object)
        || PyTuple_CheckExact(object)
        || PyDict_CheckExact(object)
        || PyAnySet_CheckExact(object)
        || PyCFunction_CheckExact(object))
      return true;
    return attributeProbeIsHookFree(object);
  }

  Bool enterComparison()
  {
    if (depth_ >= maximumDepth_) return false;
    ++depth_;
    return true;
  }

  void leaveComparison()
  {
    if (depth_ > 0) --depth_;
  }

  // Any Python equality hook may mutate callback state, invalidating completed
  // pair results cached before the hook ran while preserving active cycles.
  void invalidateCompleted()
  {
    ++generation_;
  }

  UnsignedInteger generation() const
  {
    return generation_;
  }

  Bool contains(PyObject * first, PyObject * second) const
  {
    const auto checkedPair = checkedPairs_.find(std::make_pair(first, second));
    if (checkedPair == checkedPairs_.end())
      return false;
    return checkedPair->second.active
           || (checkedPair->second.generation == generation_);
  }

  void begin(PyObject * first, PyObject * second)
  {
    const auto inserted = checkedPairs_.emplace(std::make_pair(first, second),
                                                PairState{true, generation_});
    if (inserted.second)
    {
      Py_INCREF(first);
      Py_INCREF(second);
    }
    else
    {
      inserted.first->second.active = true;
      inserted.first->second.generation = generation_;
    }
  }

  void end(PyObject * first, PyObject * second, const Bool equal)
  {
    const auto checkedPair = checkedPairs_.find(std::make_pair(first, second));
    if (checkedPair == checkedPairs_.end())
      return;
    if (!equal || (checkedPair->second.generation != generation_))
    {
      Py_DECREF(first);
      Py_DECREF(second);
      checkedPairs_.erase(checkedPair);
    }
    else
      checkedPair->second.active = false;
  }

private:
#ifdef Py_LIMITED_API
  void loadLimitedTypes()
  {
    limitedTypesLoaded_ = true;
    ScopedPyObjectPointer typesModule(PyImport_ImportModule("types"));
    if (typesModule.isNull())
    {
      pythonClearComparisonError();
      return;
    }
    limitedFunctionType_ = PyObject_GetAttrString(typesModule.get(), "FunctionType");
    limitedCodeType_ = PyObject_GetAttrString(typesModule.get(), "CodeType");
    limitedMethodType_ = PyObject_GetAttrString(typesModule.get(), "MethodType");
    limitedCellType_ = PyObject_GetAttrString(typesModule.get(), "CellType");
    if (limitedFunctionType_.isNull()
        || limitedCodeType_.isNull()
        || limitedMethodType_.isNull()
        || limitedCellType_.isNull())
      pythonClearComparisonError();
  }
#endif

  struct PairHash
  {
    std::size_t operator()(const std::pair<PyObject *, PyObject *> & pair) const noexcept
    {
      const std::size_t firstHash = std::hash<PyObject *>()(pair.first);
      const std::size_t secondHash = std::hash<PyObject *>()(pair.second);
      const std::size_t goldenRatio = 0x9e3779b9UL;
      return firstHash ^ (secondHash + goldenRatio + (firstHash << 6) + (firstHash >> 2));
    }
  };

  struct PairState
  {
    Bool active;
    UnsignedInteger generation;
  };

  // Acyclic nesting of callback state is bounded to keep the native recursion
  // stack safe; comparison reports inequality when the bound is reached.
  static constexpr UnsignedInteger maximumDepth_ = 2048;
  UnsignedInteger depth_ = 0;
  UnsignedInteger generation_ = 0;
  std::unordered_map<std::pair<PyObject *, PyObject *>, PairState, PairHash> checkedPairs_;
#ifdef Py_LIMITED_API
  Bool limitedTypesLoaded_ = false;
  ScopedPyObjectPointer limitedFunctionType_;
  ScopedPyObjectPointer limitedCodeType_;
  ScopedPyObjectPointer limitedMethodType_;
  ScopedPyObjectPointer limitedCellType_;
#endif
};

// Probe an attribute after invalidating completed comparisons when the object
// can run a user-defined __getattribute__ or descriptor hook.
inline
PyObject * pythonGetAttribute(PyObject * object,
                              const char * name,
                              PythonStateComparisonCache & comparisonCache)
{
  if (!comparisonCache.attributeProbeIsHookFree(object))
    comparisonCache.invalidateCompleted();
  return PyObject_GetAttrString(object, name);
}

inline
Bool pythonHasAttribute(PyObject * object,
                        const char * name,
                        PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer attribute(pythonGetAttribute(object, name, comparisonCache));
  if (!attribute.isNull())
    return true;
  if (PyErr_ExceptionMatches(PyExc_AttributeError))
  {
    PyErr_Clear();
    return false;
  }
  handleException();
  return false;
}

inline
void pythonInvalidateIfEqualityMayRunHooks(PyObject * first,
                                           PyObject * second,
                                           PythonStateComparisonCache & comparisonCache)
{
  if (!pythonHasHookFreeEquality(first) || !pythonHasHookFreeEquality(second))
    comparisonCache.invalidateCompleted();
}

// Cache of completed code-globals traversals for one function globals
// comparison. It is scoped to that traversal so later binding mutations in the
// same callback comparison are observed, while shared nested-code DAGs are
// still traversed once.
class PythonCodeGlobalsComparisonCache
{
public:
  PythonCodeGlobalsComparisonCache() = default;
  PythonCodeGlobalsComparisonCache(const PythonCodeGlobalsComparisonCache &) = delete;
  PythonCodeGlobalsComparisonCache & operator=(const PythonCodeGlobalsComparisonCache &) = delete;

  ~PythonCodeGlobalsComparisonCache()
  {
    for (const CodeGlobalsContext & context : checkedCodeGlobals_)
    {
      Py_XDECREF(context.code);
      Py_XDECREF(context.firstGlobals);
      Py_XDECREF(context.secondGlobals);
      Py_XDECREF(context.firstBuiltins);
      Py_XDECREF(context.secondBuiltins);
    }
  }

  Bool contains(PyObject * code,
                PyObject * firstGlobals,
                PyObject * firstBuiltins,
                PyObject * secondGlobals,
                PyObject * secondBuiltins) const
  {
    const CodeGlobalsContext context{code,
                                     firstGlobals,
                                     secondGlobals,
                                     firstBuiltins,
                                     secondBuiltins};
    return checkedCodeGlobals_.find(context) != checkedCodeGlobals_.end();
  }

  void add(PyObject * code,
           PyObject * firstGlobals,
           PyObject * firstBuiltins,
           PyObject * secondGlobals,
           PyObject * secondBuiltins)
  {
    const CodeGlobalsContext context{code,
                                     firstGlobals,
                                     secondGlobals,
                                     firstBuiltins,
                                     secondBuiltins};
    if (!checkedCodeGlobals_.insert(context).second)
      return;
    Py_XINCREF(code);
    Py_XINCREF(firstGlobals);
    Py_XINCREF(secondGlobals);
    Py_XINCREF(firstBuiltins);
    Py_XINCREF(secondBuiltins);
  }

private:
  struct CodeGlobalsContext
  {
    PyObject * code;
    PyObject * firstGlobals;
    PyObject * secondGlobals;
    PyObject * firstBuiltins;
    PyObject * secondBuiltins;

    Bool operator==(const CodeGlobalsContext & other) const noexcept
    {
      return (code == other.code)
          && (firstGlobals == other.firstGlobals)
          && (secondGlobals == other.secondGlobals)
          && (firstBuiltins == other.firstBuiltins)
          && (secondBuiltins == other.secondBuiltins);
    }
  };

  struct CodeGlobalsContextHash
  {
    std::size_t operator()(const CodeGlobalsContext & context) const noexcept
    {
      const std::size_t goldenRatio = 0x9e3779b9UL;
      std::size_t hashValue = std::hash<PyObject *>()(context.code);
      PyObject * contextParts[] = {context.firstGlobals,
                                   context.secondGlobals,
                                   context.firstBuiltins,
                                   context.secondBuiltins};
      for (PyObject * part : contextParts)
      {
        const std::size_t partHash = std::hash<PyObject *>()(part);
        hashValue ^= partHash + goldenRatio + (hashValue << 6) + (hashValue >> 2);
      }
      return hashValue;
    }
  };

  std::unordered_set<CodeGlobalsContext, CodeGlobalsContextHash> checkedCodeGlobals_;
};

class PythonStateComparisonDepthGuard
{
public:
  explicit PythonStateComparisonDepthGuard(PythonStateComparisonCache & comparisonCache)
    : comparisonCache_(comparisonCache)
    , entered_(comparisonCache_.enterComparison())
  {
  }

  ~PythonStateComparisonDepthGuard()
  {
    if (entered_)
      comparisonCache_.leaveComparison();
  }

  Bool entered() const
  {
    return entered_;
  }

private:
  PythonStateComparisonCache & comparisonCache_;
  Bool entered_;
};

// Compare Python type objects, accepting distinct class objects with the same
// module and qualified name (dill may recreate classes when unpickling).
inline
Bool pythonTypesEqual(PyObject * first,
                      PyObject * second,
                      PythonStateComparisonCache & comparisonCache)
{
  PyTypeObject * firstType = Py_TYPE(first);
  PyTypeObject * secondType = Py_TYPE(second);
  if (firstType == secondType)
    return true;
  ScopedPyObjectPointer firstModule(pythonGetAttribute(reinterpret_cast<PyObject *>(firstType), "__module__", comparisonCache));
  if (firstModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondModule(pythonGetAttribute(reinterpret_cast<PyObject *>(secondType), "__module__", comparisonCache));
  if (secondModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer firstName(pythonGetAttribute(reinterpret_cast<PyObject *>(firstType), "__qualname__", comparisonCache));
  if (firstName.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondName(pythonGetAttribute(reinterpret_cast<PyObject *>(secondType), "__qualname__", comparisonCache));
  if (secondName.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  pythonInvalidateIfEqualityMayRunHooks(firstModule.get(), secondModule.get(), comparisonCache);
  const int moduleComparison = PyObject_RichCompareBool(firstModule.get(), secondModule.get(), Py_EQ);
  if (moduleComparison < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  pythonInvalidateIfEqualityMayRunHooks(firstName.get(), secondName.get(), comparisonCache);
  const int nameComparison = PyObject_RichCompareBool(firstName.get(), secondName.get(), Py_EQ);
  if (nameComparison < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  return (moduleComparison == 1) && (nameComparison == 1);
}

inline
Bool pythonStateObjectsEqual(PyObject * first,
                             PyObject * second,
                             PythonStateComparisonCache & comparisonCache);

inline
Bool pythonStateAttributesEqual(PyObject * first,
                                PyObject * second,
                                const char * const * attributeNames,
                                const UnsignedInteger attributeCount,
                                PythonStateComparisonCache & comparisonCache)
{
  for (UnsignedInteger i = 0; i < attributeCount; ++i)
  {
    ScopedPyObjectPointer firstValue(pythonGetAttribute(first, attributeNames[i], comparisonCache));
    if (firstValue.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer secondValue(pythonGetAttribute(second, attributeNames[i], comparisonCache));
    if (secondValue.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!pythonStateObjectsEqual(firstValue.get(), secondValue.get(), comparisonCache))
      return false;
  }
  return true;
}

inline
Bool pythonUnicodeToString(PyObject * text, String & output)
{
#ifdef Py_LIMITED_API
  ScopedPyObjectPointer encodedBytes(PyUnicode_AsUTF8String(text));
  if (encodedBytes.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const char * rawText = PyBytes_AsString(encodedBytes.get());
  if (rawText == nullptr)
  {
    pythonClearComparisonError();
    return false;
  }
  output = rawText;
#else
  const char * rawText = PyUnicode_AsUTF8(text);
  if (rawText == nullptr)
  {
    pythonClearComparisonError();
    return false;
  }
  output = rawText;
#endif
  return true;
}

// Thread synchronization primitives carry no callback behavior.  Python
// versions before 3.12 store an RLock inside functools.cached_property, so
// comparing their observable state keeps identical cached-property descriptors
// equal while distinguishing meaningfully different lock states.
inline
Bool pythonIsThreadSynchronizationPrimitive(PyObject * value)
{
  ScopedPyObjectPointer threadModule(PyImport_ImportModule("_thread"));
  if (threadModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const char * const lockTypeNames[] = {"LockType", "RLock"};
  for (UnsignedInteger i = 0; i < 2; ++i)
  {
    ScopedPyObjectPointer lockType(PyObject_GetAttrString(threadModule.get(), lockTypeNames[i]));
    if (lockType.isNull())
    {
      pythonClearComparisonError();
      continue;
    }
    if (reinterpret_cast<PyObject *>(Py_TYPE(value)) == lockType.get())
      return true;
  }
  return false;
}

inline
Bool pythonThreadSynchronizationPrimitiveBooleanState(PyObject * primitive,
                                                      const char * methodName,
                                                      Bool & state)
{
  ScopedPyObjectPointer result(PyObject_CallMethod(primitive, const_cast<char *>(methodName), nullptr));
  if (result.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const int truth = PyObject_IsTrue(result.get());
  if (truth < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  state = (truth == 1);
  return true;
}

inline
Bool pythonThreadSynchronizationPrimitiveDepthState(PyObject * primitive,
                                                     UnsignedInteger & depth)
{
  ScopedPyObjectPointer result(PyObject_CallMethod(primitive, const_cast<char *>("_recursion_count"), nullptr));
  if (result.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const long rawDepth = PyLong_AsLong(result.get());
  if ((rawDepth == -1) && PyErr_Occurred())
  {
    pythonClearComparisonError();
    return false;
  }
  if (rawDepth < 0)
    return false;
  depth = static_cast<UnsignedInteger>(rawDepth);
  return true;
}

inline
Bool pythonThreadSynchronizationPrimitiveLocked(PyObject * primitive,
                                                Bool useLockedMethod,
                                                Bool & locked,
                                                PythonStateComparisonCache & comparisonCache)
{
  if (useLockedMethod)
    return pythonThreadSynchronizationPrimitiveBooleanState(primitive, "locked", locked);
  // Some RLock implementations have no global locked() method. An RLock held
  // by the calling thread is globally locked and reentrant acquisition would
  // not distinguish it from an unlocked one, so check ownership first.
  if (pythonHasAttribute(primitive, "_is_owned", comparisonCache))
  {
    Bool owned = false;
    if (!pythonThreadSynchronizationPrimitiveBooleanState(primitive, "_is_owned", owned))
      return false;
    if (owned)
    {
      locked = true;
      return true;
    }
  }
  // Probe a non-blocking acquisition and release it immediately: successful
  // acquisition proves the primitive was globally unlocked, failure proves it
  // is held by another thread. The observable state is unchanged on return.
  ScopedPyObjectPointer acquired(PyObject_CallMethod(primitive, const_cast<char *>("acquire"), "O", Py_False));
  if (acquired.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const int truth = PyObject_IsTrue(acquired.get());
  if (truth < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  locked = (truth != 1);
  if (!locked)
  {
    ScopedPyObjectPointer released(PyObject_CallMethod(primitive, const_cast<char *>("release"), nullptr));
    if (released.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
  }
  return true;
}

inline
Bool pythonThreadSynchronizationPrimitiveStateEqual(PyObject * first,
                                                    PyObject * second,
                                                    PythonStateComparisonCache & comparisonCache)
{
  // Compare the global lock state where available, so an unlocked primitive
  // and one held by another thread are never conflated. Ownership and
  // recursion depth are relative to the calling thread and refine the state
  // only once the primitives are known to be globally locked.
  const Bool firstHasLocked = pythonHasAttribute(first, "locked", comparisonCache);
  const Bool secondHasLocked = pythonHasAttribute(second, "locked", comparisonCache);
  if (firstHasLocked != secondHasLocked)
    return false;
  const Bool firstHasOwned = pythonHasAttribute(first, "_is_owned", comparisonCache);
  const Bool secondHasOwned = pythonHasAttribute(second, "_is_owned", comparisonCache);
  if (firstHasOwned != secondHasOwned)
    return false;
  const Bool firstHasDepth = pythonHasAttribute(first, "_recursion_count", comparisonCache);
  const Bool secondHasDepth = pythonHasAttribute(second, "_recursion_count", comparisonCache);
  if (firstHasDepth != secondHasDepth)
    return false;
  Bool firstLocked = false;
  Bool secondLocked = false;
  if (!pythonThreadSynchronizationPrimitiveLocked(first, firstHasLocked, firstLocked, comparisonCache)
      || !pythonThreadSynchronizationPrimitiveLocked(second, secondHasLocked, secondLocked, comparisonCache))
    return false;
  if (firstLocked != secondLocked)
    return false;
  if (!firstLocked)
    return true;
  // Both primitives are globally locked: a plain lock has no further
  // observable state, while an RLock owned by the current thread on both
  // sides can have its recursion depth compared.
  if (!firstHasOwned)
    return true;
  Bool firstOwned = false;
  Bool secondOwned = false;
  if (!pythonThreadSynchronizationPrimitiveBooleanState(first, "_is_owned", firstOwned)
      || !pythonThreadSynchronizationPrimitiveBooleanState(second, "_is_owned", secondOwned))
    return false;
  if (firstOwned != secondOwned)
    return false;
  // A lock held by another thread has no observable recursion depth from the
  // calling thread: both are locked with no difference visible here.
  if (!firstOwned)
    return true;
  if (firstHasDepth)
  {
    UnsignedInteger firstDepth = 0;
    UnsignedInteger secondDepth = 0;
    if (!pythonThreadSynchronizationPrimitiveDepthState(first, firstDepth)
        || !pythonThreadSynchronizationPrimitiveDepthState(second, secondDepth))
      return false;
    return firstDepth == secondDepth;
  }
  return true;
}

inline
Bool pythonIsGlobalOpcode(const String & opName)
{
  return (opName == "LOAD_GLOBAL")
      || (opName == "STORE_GLOBAL")
      || (opName == "DELETE_GLOBAL")
      || (opName == "LOAD_NAME")
      || (opName == "STORE_NAME")
      || (opName == "DELETE_NAME")
      || (opName == "LOAD_FROM_DICT_OR_GLOBALS");
}

// Resolve a global name from a function globals dictionary, falling back to
// its __builtins__ mapping.  Returns a new reference or nullptr when absent;
// lookupFailed distinguishes an absent name from a Python error.
inline
PyObject * pythonLookupBinding(PyObject * globals,
                                PyObject * retainedBuiltins,
                                PyObject * name,
                                Bool & lookupFailed,
                                PythonStateComparisonCache & comparisonCache)
{
  lookupFailed = false;
  if (!pythonDictKeysHookFree(globals))
    comparisonCache.invalidateCompleted();
  PyObject * value = PyDict_GetItemWithError(globals, name);
  if (value != nullptr)
  {
    Py_INCREF(value);
    return value;
  }
  if (PyErr_Occurred())
  {
    pythonClearComparisonError();
    lookupFailed = true;
    return nullptr;
  }
  PyObject * builtins = retainedBuiltins;
  ScopedPyObjectPointer builtinsKey;
  if (builtins == nullptr)
  {
    builtinsKey = PyUnicode_FromString("__builtins__");
    if (builtinsKey.isNull())
    {
      pythonClearComparisonError();
      lookupFailed = true;
      return nullptr;
    }
    if (!pythonDictKeysHookFree(globals))
      comparisonCache.invalidateCompleted();
    builtins = PyDict_GetItemWithError(globals, builtinsKey.get());
  }
  if (builtins == nullptr)
  {
    if (PyErr_Occurred())
    {
      pythonClearComparisonError();
      lookupFailed = true;
    }
    return nullptr;
  }
  PyObject * builtinsDict = nullptr;
  ScopedPyObjectPointer builtinsDictHolder;
  if (PyDict_Check(builtins))
    builtinsDict = builtins;
  else
  {
    builtinsDictHolder = pythonGetAttribute(builtins, "__dict__", comparisonCache);
    if (builtinsDictHolder.isNull() || !PyDict_Check(builtinsDictHolder.get()))
    {
      pythonClearComparisonError();
      lookupFailed = true;
      return nullptr;
    }
    builtinsDict = builtinsDictHolder.get();
  }
  if (!pythonDictKeysHookFree(builtinsDict))
    comparisonCache.invalidateCompleted();
  value = PyDict_GetItemWithError(builtinsDict, name);
  if (value != nullptr)
  {
    Py_INCREF(value);
    return value;
  }
  if (PyErr_Occurred())
  {
    pythonClearComparisonError();
    lookupFailed = true;
  }
  return nullptr;
}

// Builtins mapping used by a nested code object. A nested function materialized
// at call time takes the globals dictionary's current __builtins__ entry when
// present and otherwise inherits the enclosing function's retained mapping.
inline
Bool pythonNestedBuiltins(PyObject * globals,
                          PyObject * inheritedBuiltins,
                          ScopedPyObjectPointer & builtins,
                          Bool & hasBuiltins,
                          PythonStateComparisonCache & comparisonCache)
{
  hasBuiltins = false;
  if (PyDict_Check(globals))
  {
    ScopedPyObjectPointer builtinsKey(PyUnicode_FromString("__builtins__"));
    if (builtinsKey.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!pythonDictKeysHookFree(globals))
      comparisonCache.invalidateCompleted();
    PyObject * entry = PyDict_GetItemWithError(globals, builtinsKey.get());
    if (entry == nullptr)
    {
      if (PyErr_Occurred())
      {
        pythonClearComparisonError();
        return false;
      }
    }
    else
    {
      Py_INCREF(entry);
      builtins = entry;
      hasBuiltins = true;
      return true;
    }
  }
  if (inheritedBuiltins != nullptr)
  {
    Py_INCREF(inheritedBuiltins);
    builtins = inheritedBuiltins;
    hasBuiltins = true;
  }
  return true;
}

inline
Bool pythonCodeGlobalsEqual(PyObject * code,
                            PyObject * firstGlobals,
                            PyObject * firstBuiltins,
                            PyObject * secondGlobals,
                            PyObject * secondBuiltins,
                            PythonCodeGlobalsComparisonCache & codeGlobalsCache,
                            PythonStateComparisonCache & comparisonCache)
{
  if (codeGlobalsCache.contains(code,
                                firstGlobals,
                                firstBuiltins,
                                secondGlobals,
                                secondBuiltins))
    return true;
  PythonStateComparisonDepthGuard depthGuard(comparisonCache);
  if (!depthGuard.entered())
    return false;
  ScopedPyObjectPointer disModule(PyImport_ImportModule("dis"));
  if (disModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer getInstructions(PyObject_GetAttrString(disModule.get(), "get_instructions"));
  if (getInstructions.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  if (!comparisonCache.attributeProbeIsHookFree(code))
    comparisonCache.invalidateCompleted();
  ScopedPyObjectPointer instructions(PyObject_CallFunctionObjArgs(getInstructions.get(), code, nullptr));
  if (instructions.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer iterator(PyObject_GetIter(instructions.get()));
  if (iterator.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  while (true)
  {
    ScopedPyObjectPointer instruction(PyIter_Next(iterator.get()));
    if (instruction.isNull())
      break;
    ScopedPyObjectPointer opNameObject(PyObject_GetAttrString(instruction.get(), "opname"));
    if (opNameObject.isNull() || !PyUnicode_Check(opNameObject.get()))
    {
      pythonClearComparisonError();
      return false;
    }
    String opName;
    if (!pythonUnicodeToString(opNameObject.get(), opName))
      return false;
    if (!pythonIsGlobalOpcode(opName))
      continue;
    ScopedPyObjectPointer name(PyObject_GetAttrString(instruction.get(), "argval"));
    if (name.isNull() || !PyUnicode_Check(name.get()))
    {
      pythonClearComparisonError();
      return false;
    }
    Bool firstFailed = false;
    Bool secondFailed = false;
    ScopedPyObjectPointer firstValue(pythonLookupBinding(firstGlobals, firstBuiltins, name.get(), firstFailed, comparisonCache));
    ScopedPyObjectPointer secondValue(pythonLookupBinding(secondGlobals, secondBuiltins, name.get(), secondFailed, comparisonCache));
    if (firstFailed || secondFailed)
      return false;
    if (firstValue.isNull() != secondValue.isNull())
      return false;
    if (firstValue.get() && !pythonStateObjectsEqual(firstValue.get(), secondValue.get(), comparisonCache))
      return false;
  }
  if (PyErr_Occurred())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer constants(pythonGetAttribute(code, "co_consts", comparisonCache));
  if (constants.isNull() || !PyTuple_Check(constants.get()))
  {
    pythonClearComparisonError();
    return false;
  }
  const Py_ssize_t constantCount = PySequence_Size(constants.get());
  for (Py_ssize_t i = 0; i < constantCount; ++i)
  {
    ScopedPyObjectPointer constant(PySequence_GetItem(constants.get(), i));
    if (constant.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    const Bool isCode = pythonHasAttribute(constant.get(), "co_code", comparisonCache);
    if (isCode)
    {
      ScopedPyObjectPointer firstNestedBuiltins;
      ScopedPyObjectPointer secondNestedBuiltins;
      Bool firstHasNestedBuiltins = false;
      Bool secondHasNestedBuiltins = false;
      if (!pythonNestedBuiltins(firstGlobals,
                                firstBuiltins,
                                firstNestedBuiltins,
                                firstHasNestedBuiltins,
                                comparisonCache)
          || !pythonNestedBuiltins(secondGlobals,
                                   secondBuiltins,
                                   secondNestedBuiltins,
                                   secondHasNestedBuiltins,
                                   comparisonCache))
        return false;
      if (!pythonCodeGlobalsEqual(constant.get(),
                                  firstGlobals,
                                  firstHasNestedBuiltins ? firstNestedBuiltins.get() : nullptr,
                                  secondGlobals,
                                  secondHasNestedBuiltins ? secondNestedBuiltins.get() : nullptr,
                                  codeGlobalsCache,
                                  comparisonCache))
        return false;
    }
  }
  codeGlobalsCache.add(code,
                       firstGlobals,
                       firstBuiltins,
                       secondGlobals,
                       secondBuiltins);
  return true;
}

// Builtins mapping retained by a function at creation time. Python 3.10+
// exposes it as function.__builtins__; older versions and objects without the
// attribute fall back to the __builtins__ entry of their globals dictionary.
inline
Bool pythonFunctionRetainedBuiltins(PyObject * function,
                                    ScopedPyObjectPointer & builtins,
                                    Bool & hasBuiltins,
                                    PythonStateComparisonCache & comparisonCache)
{
  hasBuiltins = false;
  PyObject * value = pythonGetAttribute(function, "__builtins__", comparisonCache);
  if (value == nullptr)
  {
    if (PyErr_ExceptionMatches(PyExc_AttributeError))
    {
      PyErr_Clear();
      return true;
    }
    pythonClearComparisonError();
    return false;
  }
  builtins = value;
  hasBuiltins = true;
  return true;
}

inline
Bool pythonFunctionGlobalsEqual(PyObject * first,
                                PyObject * second,
                                PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer firstGlobals(pythonGetAttribute(first, "__globals__", comparisonCache));
  if (firstGlobals.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondGlobals(pythonGetAttribute(second, "__globals__", comparisonCache));
  if (secondGlobals.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer firstBuiltins;
  ScopedPyObjectPointer secondBuiltins;
  Bool firstHasBuiltins = false;
  Bool secondHasBuiltins = false;
  if (!pythonFunctionRetainedBuiltins(first, firstBuiltins, firstHasBuiltins, comparisonCache)
      || !pythonFunctionRetainedBuiltins(second, secondBuiltins, secondHasBuiltins, comparisonCache))
    return false;
  ScopedPyObjectPointer firstCode(pythonGetAttribute(first, "__code__", comparisonCache));
  if (firstCode.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondCode(pythonGetAttribute(second, "__code__", comparisonCache));
  if (secondCode.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  if (!PyDict_Check(firstGlobals.get()) || !PyDict_Check(secondGlobals.get()))
    return false;
  PythonCodeGlobalsComparisonCache codeGlobalsCache;
  return pythonCodeGlobalsEqual(firstCode.get(),
                                firstGlobals.get(),
                                firstHasBuiltins ? firstBuiltins.get() : nullptr,
                                secondGlobals.get(),
                                secondHasBuiltins ? secondBuiltins.get() : nullptr,
                                codeGlobalsCache,
                                comparisonCache);
}

inline
Bool pythonCompareSlot(PyObject * first,
                       PyObject * second,
                       PyObject * slotNameObject,
                       PyObject * ownerClass,
                       PythonStateComparisonCache & comparisonCache)
{
  if (!PyUnicode_Check(slotNameObject))
    return false;
  String attributeName;
  if (!pythonUnicodeToString(slotNameObject, attributeName))
    return false;
  if ((attributeName.size() > 2) && (attributeName[0] == '_') && (attributeName[1] == '_')
      && !((attributeName.size() > 4) && (attributeName[attributeName.size() - 2] == '_')
           && (attributeName[attributeName.size() - 1] == '_')))
  {
    ScopedPyObjectPointer classNameObject(pythonGetAttribute(ownerClass, "__name__", comparisonCache));
    if (classNameObject.get() && PyUnicode_Check(classNameObject.get()))
    {
      String className;
      if (pythonUnicodeToString(classNameObject.get(), className))
      {
        while (!className.empty() && (className[0] == '_'))
          className.erase(0, 1);
        if (!className.empty())
          attributeName = "_" + className + attributeName;
      }
    }
    if (PyErr_Occurred())
      pythonClearComparisonError();
  }
  if ((attributeName == "__dict__") || (attributeName == "__weakref__"))
    return true;
  ScopedPyObjectPointer firstValue(pythonGetAttribute(first, attributeName.c_str(), comparisonCache));
  Bool firstPresent = true;
  if (firstValue.isNull())
  {
    if (!PyErr_ExceptionMatches(PyExc_AttributeError))
    {
      pythonClearComparisonError();
      return false;
    }
    pythonClearComparisonError();
    firstPresent = false;
  }
  ScopedPyObjectPointer secondValue(pythonGetAttribute(second, attributeName.c_str(), comparisonCache));
  Bool secondPresent = true;
  if (secondValue.isNull())
  {
    if (!PyErr_ExceptionMatches(PyExc_AttributeError))
    {
      pythonClearComparisonError();
      return false;
    }
    pythonClearComparisonError();
    secondPresent = false;
  }
  if (firstPresent != secondPresent)
    return false;
  if (!firstPresent)
    return true;
  return pythonStateObjectsEqual(firstValue.get(), secondValue.get(), comparisonCache);
}

inline
Bool pythonSlotsEqual(PyObject * first,
                      PyObject * second,
                      Bool & compared,
                      PythonStateComparisonCache & comparisonCache)
{
  compared = false;
  ScopedPyObjectPointer mro(pythonGetAttribute(reinterpret_cast<PyObject *>(Py_TYPE(first)), "__mro__", comparisonCache));
  if (mro.isNull() || !PyTuple_Check(mro.get()))
  {
    pythonClearComparisonError();
    return true;
  }
  const Py_ssize_t classCount = PySequence_Size(mro.get());
  for (Py_ssize_t i = 0; i < classCount; ++i)
  {
    ScopedPyObjectPointer cls(PySequence_GetItem(mro.get(), i));
    if (cls.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer slots(pythonGetAttribute(cls.get(), "__slots__", comparisonCache));
    if (slots.isNull())
    {
      pythonClearComparisonError();
      continue;
    }
    if (PyUnicode_Check(slots.get()))
    {
      compared = true;
      if (!pythonCompareSlot(first, second, slots.get(), cls.get(), comparisonCache))
        return false;
    }
    else if (PyDict_Check(slots.get()))
    {
      compared = true;
      ScopedPyObjectPointer slotNames(PySequence_List(slots.get()));
      if (slotNames.isNull())
      {
        pythonClearComparisonError();
        return false;
      }
      const Py_ssize_t slotCount = PySequence_Size(slotNames.get());
      for (Py_ssize_t j = 0; j < slotCount; ++j)
      {
        ScopedPyObjectPointer slotName(PySequence_GetItem(slotNames.get(), j));
        if (slotName.isNull())
        {
          pythonClearComparisonError();
          return false;
        }
        if (!pythonCompareSlot(first, second, slotName.get(), cls.get(), comparisonCache))
          return false;
      }
    }
    else if (PyTuple_Check(slots.get()) || PyList_Check(slots.get()))
    {
      compared = true;
      const Py_ssize_t slotCount = PySequence_Size(slots.get());
      for (Py_ssize_t j = 0; j < slotCount; ++j)
      {
        ScopedPyObjectPointer slotName(PySequence_GetItem(slots.get(), j));
        if (slotName.isNull())
        {
          pythonClearComparisonError();
          return false;
        }
        if (!pythonCompareSlot(first, second, slotName.get(), cls.get(), comparisonCache))
          return false;
      }
    }
  }
  return true;
}

inline
Bool pythonTypeInfrastructureName(const String & name)
{
  return (name == "__module__")
      || (name == "__qualname__")
      || (name == "__doc__")
      || (name == "__dict__")
      || (name == "__weakref__")
      || (name == "__slots__")
      || (name == "__annotations__")
      || (name == "__firstlineno__")
      || (name == "__static_attributes__");
}

inline
Bool pythonMappingContainsKey(PyObject * mapping, PyObject * key)
{
  ScopedPyObjectPointer value(PyObject_GetItem(mapping, key));
  if (!value.isNull())
    return true;
  if (PyErr_ExceptionMatches(PyExc_KeyError))
  {
    PyErr_Clear();
    return false;
  }
  handleException();
  return false;
}

// Slot member descriptors only define instance layout; their values are
// compared through __slots__ on the instances themselves.
inline
Bool pythonIsSlotDescriptor(PyObject * value)
{
  ScopedPyObjectPointer typesModule(PyImport_ImportModule("types"));
  if (typesModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer memberType(PyObject_GetAttrString(typesModule.get(), "MemberDescriptorType"));
  if (memberType.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  return reinterpret_cast<PyObject *>(Py_TYPE(value)) == memberType.get();
}

// Compare a single behavior entry from two class dictionaries.  Method
// wrappers, properties, callable entries and descriptors are compared
// recursively; slot member descriptors and the __dict__/__weakref__
// descriptors only define layout and do not take part in the behavior
// comparison.
inline
Bool pythonTypeEntryEqual(PyObject * firstValue,
                          PyObject * secondValue,
                          PythonStateComparisonCache & comparisonCache)
{
  if (firstValue == secondValue)
    return true;
  const Bool firstHasFunc = pythonHasAttribute(firstValue, "__func__", comparisonCache);
  const Bool secondHasFunc = pythonHasAttribute(secondValue, "__func__", comparisonCache);
  if (firstHasFunc || secondHasFunc)
  {
    if (!firstHasFunc || !secondHasFunc)
      return false;
    if (Py_TYPE(firstValue) != Py_TYPE(secondValue))
      return false;
    static const char * const wrapperAttributes[] = {"__func__"};
    return pythonStateAttributesEqual(firstValue, secondValue, wrapperAttributes, 1, comparisonCache);
  }
  const Bool firstHasFget = pythonHasAttribute(firstValue, "fget", comparisonCache);
  const Bool secondHasFget = pythonHasAttribute(secondValue, "fget", comparisonCache);
  if (firstHasFget || secondHasFget)
  {
    if (!firstHasFget || !secondHasFget)
      return false;
    if (Py_TYPE(firstValue) != Py_TYPE(secondValue))
      return false;
    static const char * const propertyAttributes[] = {"fget", "fset", "fdel"};
    return pythonStateAttributesEqual(firstValue, secondValue, propertyAttributes, 3, comparisonCache);
  }
  const Bool firstCallable = PyCallable_Check(firstValue) != 0;
  const Bool secondCallable = PyCallable_Check(secondValue) != 0;
  if (firstCallable || secondCallable)
  {
    if (!firstCallable || !secondCallable)
      return false;
    return pythonStateObjectsEqual(firstValue, secondValue, comparisonCache);
  }
  const Bool firstIsSlotDescriptor = pythonIsSlotDescriptor(firstValue);
  const Bool secondIsSlotDescriptor = pythonIsSlotDescriptor(secondValue);
  if (firstIsSlotDescriptor || secondIsSlotDescriptor)
  {
    if (!firstIsSlotDescriptor || !secondIsSlotDescriptor)
      return false;
    static const char * const slotDescriptorAttributes[] = {"__name__"};
    return pythonStateAttributesEqual(firstValue, secondValue, slotDescriptorAttributes, 1, comparisonCache);
  }
  const Bool firstHasDescriptorGet = pythonHasAttribute(firstValue, "__get__", comparisonCache);
  const Bool secondHasDescriptorGet = pythonHasAttribute(secondValue, "__get__", comparisonCache);
  if (firstHasDescriptorGet != secondHasDescriptorGet)
    return false;
  return pythonStateObjectsEqual(firstValue, secondValue, comparisonCache);
}

inline
Bool pythonTypeDictsEqual(PyObject * firstClass,
                          PyObject * secondClass,
                          PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer firstDict(pythonGetAttribute(firstClass, "__dict__", comparisonCache));
  if (firstDict.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondDict(pythonGetAttribute(secondClass, "__dict__", comparisonCache));
  if (secondDict.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer firstKeys(PyMapping_Keys(firstDict.get()));
  if (firstKeys.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondKeys(PyMapping_Keys(secondDict.get()));
  if (secondKeys.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const Py_ssize_t firstKeyCount = PySequence_Size(firstKeys.get());
  if (firstKeyCount < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  for (Py_ssize_t i = 0; i < firstKeyCount; ++i)
  {
    ScopedPyObjectPointer key(PySequence_GetItem(firstKeys.get(), i));
    if (key.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!PyUnicode_Check(key.get()))
      continue;
    String keyName;
    if (!pythonUnicodeToString(key.get(), keyName))
      return false;
    if (pythonTypeInfrastructureName(keyName))
      continue;
    if (!pythonMappingContainsKey(secondDict.get(), key.get()))
      return false;
    ScopedPyObjectPointer firstValue(PyObject_GetItem(firstDict.get(), key.get()));
    if (firstValue.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer secondValue(PyObject_GetItem(secondDict.get(), key.get()));
    if (secondValue.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!pythonTypeEntryEqual(firstValue.get(), secondValue.get(), comparisonCache))
      return false;
  }
  const Py_ssize_t secondKeyCount = PySequence_Size(secondKeys.get());
  if (secondKeyCount < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  for (Py_ssize_t i = 0; i < secondKeyCount; ++i)
  {
    ScopedPyObjectPointer key(PySequence_GetItem(secondKeys.get(), i));
    if (key.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!PyUnicode_Check(key.get()))
      continue;
    String keyName;
    if (!pythonUnicodeToString(key.get(), keyName))
      return false;
    if (pythonTypeInfrastructureName(keyName))
      continue;
    if (!pythonMappingContainsKey(firstDict.get(), key.get()))
      return false;
  }
  return true;
}

// Compare the behavior defined by two distinct classes sharing the same module
// and qualified name, such as local classes created by a factory or recreated
// by dill.  Shared base classes are identical and do not need comparison.
inline
Bool pythonTypeMethodsEqual(PyObject * first,
                            PyObject * second,
                            PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer firstMro(pythonGetAttribute(reinterpret_cast<PyObject *>(Py_TYPE(first)), "__mro__", comparisonCache));
  if (firstMro.isNull() || !PyTuple_Check(firstMro.get()))
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer secondMro(pythonGetAttribute(reinterpret_cast<PyObject *>(Py_TYPE(second)), "__mro__", comparisonCache));
  if (secondMro.isNull() || !PyTuple_Check(secondMro.get()))
  {
    pythonClearComparisonError();
    return false;
  }
  const Py_ssize_t firstClassCount = PySequence_Size(firstMro.get());
  const Py_ssize_t secondClassCount = PySequence_Size(secondMro.get());
  if ((firstClassCount < 0) || (secondClassCount < 0))
  {
    pythonClearComparisonError();
    return false;
  }
  if (firstClassCount != secondClassCount)
    return false;
  for (Py_ssize_t i = 0; i < firstClassCount; ++i)
  {
    ScopedPyObjectPointer firstClass(PySequence_GetItem(firstMro.get(), i));
    ScopedPyObjectPointer secondClass(PySequence_GetItem(secondMro.get(), i));
    if (firstClass.isNull() || secondClass.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (firstClass.get() == secondClass.get())
      continue;
    if (!pythonTypeDictsEqual(firstClass.get(), secondClass.get(), comparisonCache))
      return false;
  }
  return true;
}

inline
Bool pythonInstancesEqual(PyObject * first,
                          PyObject * second,
                          Bool & compared,
                          PythonStateComparisonCache & comparisonCache)
{
  compared = false;
  ScopedPyObjectPointer firstDict(pythonGetAttribute(first, "__dict__", comparisonCache));
  if (firstDict.isNull())
    pythonClearComparisonError();
  ScopedPyObjectPointer secondDict(pythonGetAttribute(second, "__dict__", comparisonCache));
  if (secondDict.isNull())
    pythonClearComparisonError();
  const Bool firstHasDict = firstDict.get() && PyDict_Check(firstDict.get());
  const Bool secondHasDict = secondDict.get() && PyDict_Check(secondDict.get());
  if (firstHasDict || secondHasDict)
  {
    if (!firstHasDict || !secondHasDict)
      return false;
    if (!pythonStateObjectsEqual(firstDict.get(), secondDict.get(), comparisonCache))
      return false;
    compared = true;
  }
  const Bool firstHasPartial = pythonHasAttribute(first, "func", comparisonCache)
                               && pythonHasAttribute(first, "args", comparisonCache)
                               && pythonHasAttribute(first, "keywords", comparisonCache);
  const Bool secondHasPartial = pythonHasAttribute(second, "func", comparisonCache)
                                && pythonHasAttribute(second, "args", comparisonCache)
                                && pythonHasAttribute(second, "keywords", comparisonCache);
  if (firstHasPartial || secondHasPartial)
  {
    if (!firstHasPartial || !secondHasPartial)
      return false;
    static const char * const partialAttributes[] = {"func", "args", "keywords"};
    if (!pythonStateAttributesEqual(first, second, partialAttributes, 3, comparisonCache))
      return false;
    compared = true;
  }
  Bool slotsCompared = false;
  if (!pythonSlotsEqual(first, second, slotsCompared, comparisonCache))
    return false;
  compared = compared || slotsCompared;
  if ((Py_TYPE(first) != Py_TYPE(second))
      && !pythonTypeMethodsEqual(first, second, comparisonCache))
    return false;
  return true;
}

// Check whether a value uses the default identity comparison of object, in
// which case structural state comparison is conclusive for distinct
// instances. Types that define their own __eq__ (such as ndarray subclasses)
// must also compare their native value state.
inline
Bool pythonUsesDefaultObjectEquality(PyObject * value,
                                     PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer builtinsModule(PyImport_ImportModule("builtins"));
  if (builtinsModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer objectType(PyObject_GetAttrString(builtinsModule.get(), "object"));
  if (objectType.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer objectEquality(PyObject_GetAttrString(objectType.get(), "__eq__"));
  if (objectEquality.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer typeEquality(pythonGetAttribute(reinterpret_cast<PyObject *>(Py_TYPE(value)), "__eq__", comparisonCache));
  if (typeEquality.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  return typeEquality.get() == objectEquality.get();
}

// Check whether a value is a NumPy masked array (or a subclass) without
// importing NumPy: its type hierarchy contains numpy.ma.MaskedArray.
inline
Bool pythonIsMaskedArray(PyObject * value,
                         PythonStateComparisonCache & comparisonCache)
{
  ScopedPyObjectPointer mro(pythonGetAttribute(reinterpret_cast<PyObject *>(Py_TYPE(value)), "__mro__", comparisonCache));
  if (mro.isNull() || !PyTuple_Check(mro.get()))
  {
    pythonClearComparisonError();
    return false;
  }
  const Py_ssize_t classCount = PySequence_Size(mro.get());
  if (classCount < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  for (Py_ssize_t i = 0; i < classCount; ++i)
  {
    ScopedPyObjectPointer baseClass(PySequence_GetItem(mro.get(), i));
    if (baseClass.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer className(pythonGetAttribute(baseClass.get(), "__name__", comparisonCache));
    if (className.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer moduleName(pythonGetAttribute(baseClass.get(), "__module__", comparisonCache));
    if (moduleName.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!PyUnicode_Check(className.get()) || !PyUnicode_Check(moduleName.get()))
      continue;
    String classNameText;
    String moduleNameText;
    if (!pythonUnicodeToString(className.get(), classNameText)
        || !pythonUnicodeToString(moduleName.get(), moduleNameText))
      return false;
    // NumPy 1.x defines MaskedArray in numpy.ma.core while newer releases
    // report numpy.ma as its module name.
    if ((classNameText == "MaskedArray")
        && ((moduleNameText == "numpy.ma")
            || (moduleNameText == "numpy.ma.core")))
      return true;
  }
  return false;
}

// Recursively compare two Python callback-state values.  Bound methods compare
// their function and receiver; functions compare by bytecode, constants,
// defaults, closure and relevant global bindings; code objects by their code
// fields; dictionaries compare key by key; lists and tuples compare element
// by element; closure cells compare their contents; instances compare their
// dictionary, slot values and partial arguments; and any other object compares
// through Python equality (or elementwise equality for array-like results).
// Pairs already under comparison are treated as equal so self-referential
// state terminates.
inline
Bool pythonStateObjectsEqualImpl(PyObject * first,
                                 PyObject * second,
                                 PythonStateComparisonCache & comparisonCache)
{
  const Bool firstHasSelf = pythonHasAttribute(first, "__self__", comparisonCache);
  const Bool secondHasSelf = pythonHasAttribute(second, "__self__", comparisonCache);
  const Bool firstHasFunc = pythonHasAttribute(first, "__func__", comparisonCache);
  const Bool secondHasFunc = pythonHasAttribute(second, "__func__", comparisonCache);
  const Bool firstIsMethod = firstHasSelf && firstHasFunc;
  const Bool secondIsMethod = secondHasSelf && secondHasFunc;
  if (firstIsMethod || secondIsMethod)
  {
    if (!firstIsMethod || !secondIsMethod)
      return false;
    static const char * const methodAttributes[] = {"__func__", "__self__"};
    return pythonStateAttributesEqual(first, second, methodAttributes, 2, comparisonCache);
  }
  const Bool firstHasCode = pythonHasAttribute(first, "__code__", comparisonCache);
  const Bool secondHasCode = pythonHasAttribute(second, "__code__", comparisonCache);
  if (firstHasCode || secondHasCode)
  {
    if (!firstHasCode || !secondHasCode)
      return false;
    static const char * const functionAttributes[] = {
      "__code__", "__defaults__", "__kwdefaults__", "__closure__",
      "__annotations__", "__dict__", "__module__", "__qualname__"
    };
    if (!pythonStateAttributesEqual(first, second, functionAttributes, 8, comparisonCache))
      return false;
    return pythonFunctionGlobalsEqual(first, second, comparisonCache);
  }
  const Bool firstHasBytecode = pythonHasAttribute(first, "co_code", comparisonCache);
  const Bool secondHasBytecode = pythonHasAttribute(second, "co_code", comparisonCache);
  if (firstHasBytecode || secondHasBytecode)
  {
    if (!firstHasBytecode || !secondHasBytecode)
      return false;
    static const char * const codeAttributes[] = {
      "co_code", "co_consts", "co_names", "co_varnames", "co_freevars",
      "co_cellvars", "co_argcount", "co_posonlyargcount", "co_kwonlyargcount",
      "co_flags", "co_firstlineno", "co_filename", "co_name",
      "co_exceptiontable"
    };
    const Bool firstHasExceptionTable = pythonHasAttribute(first, "co_exceptiontable", comparisonCache);
    const Bool secondHasExceptionTable = pythonHasAttribute(second, "co_exceptiontable", comparisonCache);
    if (firstHasExceptionTable != secondHasExceptionTable)
      return false;
    const UnsignedInteger codeAttributeCount = firstHasExceptionTable ? 14 : 13;
    return pythonStateAttributesEqual(first, second, codeAttributes, codeAttributeCount, comparisonCache);
  }
  Bool instancesCompared = false;
  if (!(comparisonCache.hasNoInstanceAttributes(first)
        && comparisonCache.hasNoInstanceAttributes(second)))
  {
    if (!pythonInstancesEqual(first, second, instancesCompared, comparisonCache))
      return false;
  }
  if (PyDict_Check(first))
  {
    if (PyDict_Size(first) != PyDict_Size(second))
      return false;
    // Snapshot entries with strong references before lookup can invoke key
    // hash/equality hooks that mutate or clear the first dictionary.
    ScopedPyObjectPointer items(PyDict_Items(first));
    if (items.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    const Py_ssize_t itemCount = PyList_Size(items.get());
    if (itemCount < 0)
    {
      pythonClearComparisonError();
      return false;
    }
    Bool dictionaryLookupHookFree = PyDict_CheckExact(first)
                                        && PyDict_CheckExact(second)
                                        && pythonDictKeysHookFree(first)
                                        && pythonDictKeysHookFree(second);
    UnsignedInteger dictionaryKeyGeneration = comparisonCache.generation();
    for (Py_ssize_t i = 0; i < itemCount; ++i)
    {
      PyObject * item = PyList_GetItem(items.get(), i);
      if ((item == nullptr) || !PyTuple_Check(item) || (PyTuple_Size(item) != 2))
      {
        pythonClearComparisonError();
        return false;
      }
      PyObject * key = PyTuple_GetItem(item, 0);
      PyObject * value = PyTuple_GetItem(item, 1);
      if ((key == nullptr) || (value == nullptr))
      {
        pythonClearComparisonError();
        return false;
      }
      // A value comparison hook may mutate either dictionary, so revalidate
      // stored keys after any invalidation before trusting a lookup.
      if (dictionaryLookupHookFree
          && (comparisonCache.generation() != dictionaryKeyGeneration))
      {
        dictionaryLookupHookFree = pythonDictKeysHookFree(first)
                                   && pythonDictKeysHookFree(second);
        dictionaryKeyGeneration = comparisonCache.generation();
      }
      if (!dictionaryLookupHookFree)
      {
        comparisonCache.invalidateCompleted();
        dictionaryKeyGeneration = comparisonCache.generation();
      }
      PyObject * otherValue = PyDict_GetItemWithError(second, key);
      if (otherValue == nullptr)
      {
        pythonClearComparisonError();
        return false;
      }
      Py_INCREF(otherValue);
      ScopedPyObjectPointer otherValueRef(otherValue);
      if (!pythonStateObjectsEqual(value, otherValueRef.get(), comparisonCache))
        return false;
    }
    return true;
  }
  if (PyList_Check(first) || PyTuple_Check(first))
  {
    const Bool sequenceAccessHookFree = (PyList_CheckExact(first) || PyTuple_CheckExact(first))
                                        && (PyList_CheckExact(second) || PyTuple_CheckExact(second));
    if (!sequenceAccessHookFree)
      comparisonCache.invalidateCompleted();
    const Py_ssize_t size = PySequence_Size(first);
    if (size < 0)
    {
      pythonClearComparisonError();
      return false;
    }
    if (!sequenceAccessHookFree)
      comparisonCache.invalidateCompleted();
    const Py_ssize_t secondSize = PySequence_Size(second);
    if (secondSize < 0)
    {
      pythonClearComparisonError();
      return false;
    }
    if (size != secondSize)
      return false;
    for (Py_ssize_t i = 0; i < size; ++i)
    {
      if (!sequenceAccessHookFree)
        comparisonCache.invalidateCompleted();
      ScopedPyObjectPointer firstItem(PySequence_GetItem(first, i));
      if (firstItem.isNull())
      {
        pythonClearComparisonError();
        return false;
      }
      if (!sequenceAccessHookFree)
        comparisonCache.invalidateCompleted();
      ScopedPyObjectPointer secondItem(PySequence_GetItem(second, i));
      if (secondItem.isNull())
      {
        pythonClearComparisonError();
        return false;
      }
      if (!pythonStateObjectsEqual(firstItem.get(), secondItem.get(), comparisonCache))
        return false;
    }
    return true;
  }
#ifdef Py_LIMITED_API
  ScopedPyObjectPointer typesModule(PyImport_ImportModule("types"));
  if (typesModule.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  ScopedPyObjectPointer cellType(PyObject_GetAttrString(typesModule.get(), "CellType"));
  if (cellType.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  const Bool firstIsCell = reinterpret_cast<PyObject *>(Py_TYPE(first)) == cellType.get();
  const Bool secondIsCell = reinterpret_cast<PyObject *>(Py_TYPE(second)) == cellType.get();
#else
  const Bool firstIsCell = PyCell_Check(first) != 0;
  const Bool secondIsCell = PyCell_Check(second) != 0;
#endif
  if (firstIsCell || secondIsCell)
  {
    if (!firstIsCell || !secondIsCell)
      return false;
    ScopedPyObjectPointer firstContents(pythonGetAttribute(first, "cell_contents", comparisonCache));
    Bool firstEmpty = false;
    if (firstContents.isNull())
    {
      if (!PyErr_ExceptionMatches(PyExc_ValueError))
      {
        pythonClearComparisonError();
        return false;
      }
      PyErr_Clear();
      firstEmpty = true;
    }
    ScopedPyObjectPointer secondContents(pythonGetAttribute(second, "cell_contents", comparisonCache));
    Bool secondEmpty = false;
    if (secondContents.isNull())
    {
      if (!PyErr_ExceptionMatches(PyExc_ValueError))
      {
        pythonClearComparisonError();
        return false;
      }
      PyErr_Clear();
      secondEmpty = true;
    }
    if (firstEmpty || secondEmpty)
      return firstEmpty && secondEmpty;
    return pythonStateObjectsEqual(firstContents.get(), secondContents.get(), comparisonCache);
  }
  if (instancesCompared && pythonUsesDefaultObjectEquality(first, comparisonCache))
    return true;
  ScopedPyObjectPointer firstShape(pythonGetAttribute(first, "shape", comparisonCache));
  if (firstShape.isNull())
    pythonClearComparisonError();
  ScopedPyObjectPointer secondShape(pythonGetAttribute(second, "shape", comparisonCache));
  if (secondShape.isNull())
    pythonClearComparisonError();
  const Bool firstHasShape = !firstShape.isNull();
  const Bool secondHasShape = !secondShape.isNull();
  if (firstHasShape || secondHasShape)
  {
    if (!firstHasShape || !secondHasShape)
      return false;
    pythonInvalidateIfEqualityMayRunHooks(firstShape.get(), secondShape.get(), comparisonCache);
    const int shapeComparison = PyObject_RichCompareBool(firstShape.get(), secondShape.get(), Py_EQ);
    if (shapeComparison < 0)
    {
      pythonClearComparisonError();
      return false;
    }
    if (shapeComparison != 1)
      return false;
  }
  const Bool firstIsMaskedArray = !comparisonCache.hasNoInstanceAttributes(first)
                                  && pythonIsMaskedArray(first, comparisonCache);
  const Bool secondIsMaskedArray = !comparisonCache.hasNoInstanceAttributes(second)
                                   && pythonIsMaskedArray(second, comparisonCache);
  if (firstIsMaskedArray || secondIsMaskedArray)
  {
    if (!firstIsMaskedArray || !secondIsMaskedArray)
      return false;
    ScopedPyObjectPointer firstMask(pythonGetAttribute(first, "mask", comparisonCache));
    if (firstMask.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer secondMask(pythonGetAttribute(second, "mask", comparisonCache));
    if (secondMask.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    if (!pythonStateObjectsEqual(firstMask.get(), secondMask.get(), comparisonCache))
      return false;
    ScopedPyObjectPointer firstData(pythonGetAttribute(first, "data", comparisonCache));
    if (firstData.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    ScopedPyObjectPointer secondData(pythonGetAttribute(second, "data", comparisonCache));
    if (secondData.isNull())
    {
      pythonClearComparisonError();
      return false;
    }
    return pythonStateObjectsEqual(firstData.get(), secondData.get(), comparisonCache);
  }
  pythonInvalidateIfEqualityMayRunHooks(first, second, comparisonCache);
  const int comparison = PyObject_RichCompareBool(first, second, Py_EQ);
  if (comparison == 1)
    return true;
  if (comparison == 0)
  {
    const Bool firstIsSynchronizationPrimitive = pythonIsThreadSynchronizationPrimitive(first);
    const Bool secondIsSynchronizationPrimitive = pythonIsThreadSynchronizationPrimitive(second);
    if (!firstIsSynchronizationPrimitive || !secondIsSynchronizationPrimitive)
      return false;
    return pythonThreadSynchronizationPrimitiveStateEqual(first, second, comparisonCache);
  }
  if (!PyErr_ExceptionMatches(PyExc_ValueError))
  {
    pythonClearComparisonError();
    return false;
  }
  pythonClearComparisonError();
  comparisonCache.invalidateCompleted();
  ScopedPyObjectPointer elementwise(PyObject_RichCompare(first, second, Py_EQ));
  if (elementwise.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  comparisonCache.invalidateCompleted();
  ScopedPyObjectPointer allResult(PyObject_CallMethod(elementwise.get(), const_cast<char *>("all"), nullptr));
  if (allResult.isNull())
  {
    pythonClearComparisonError();
    return false;
  }
  comparisonCache.invalidateCompleted();
  const int allComparison = PyObject_IsTrue(allResult.get());
  if (allComparison < 0)
  {
    pythonClearComparisonError();
    return false;
  }
  return allComparison == 1;
}

inline
Bool pythonStateObjectsEqual(PyObject * first,
                             PyObject * second,
                             PythonStateComparisonCache & comparisonCache)
{
  if (first == second)
    return true;
  if ((first == nullptr) || (second == nullptr))
    return false;
  Py_INCREF(first);
  Py_INCREF(second);
  ScopedPyObjectPointer firstRef(first);
  ScopedPyObjectPointer secondRef(second);
  if (!pythonTypesEqual(first, second, comparisonCache))
    return false;
  if (comparisonCache.contains(first, second))
    return true;
  PythonStateComparisonDepthGuard depthGuard(comparisonCache);
  if (!depthGuard.entered())
    return false;
  comparisonCache.begin(first, second);
  const Bool equal = pythonStateObjectsEqualImpl(first, second, comparisonCache);
  comparisonCache.end(first, second, equal);
  return equal;
}

// Compare two Python wrapper objects by their callback state.  An unchanged
// deep copy preserves the top-level functions and containers while creating
// new instances for stateful callables; the recursive comparison above keeps
// such copies equal and returns false for different callbacks.
inline
Bool pythonCallablesEqual(PyObject * first, PyObject * second)
{
  if (first == second)
    return true;
  if ((first == nullptr) || (second == nullptr))
    return false;
  const PyGILState_STATE gilState = PyGILState_Ensure();
  Bool equal = false;
  try
  {
    PythonStateComparisonCache comparisonCache;
    equal = pythonStateObjectsEqual(first, second, comparisonCache);
    if (PyErr_Occurred())
      handleException();
  }
  catch (...)
  {
    PyGILState_Release(gilState);
    throw;
  }
  PyGILState_Release(gilState);
  return equal;
}

inline
PyObject* deepCopy(PyObject* pyObj)
{
  ScopedPyObjectPointer copyModule(PyImport_ImportModule("copy"));
  if (copyModule.isNull())
    handleException();

  ScopedPyObjectPointer deepCopyMethod(PyObject_GetAttrString(copyModule.get(), "deepcopy"));
  if (deepCopyMethod.isNull())
    throw InternalException(HERE) << "cannot access deepcopy()";

  PyObject* pyObjDeepCopy = PyObject_CallFunctionObjArgs(deepCopyMethod.get(), pyObj, NULL);
  if (pyObjDeepCopy == NULL)
    handleException();
  return pyObjDeepCopy;
}


// this is where we go on SIGINT (CTRL-C)
inline void SignalHandler(int /*signum*/)
{
  // will exit but likely crash the interpreter
  throw InterruptionException(HERE) << "Exiting on SIGINT";
}


class ScopedSignalHandler
{
public:
  ScopedSignalHandler()
  {
    previousHandler_ = std::signal(SIGINT, SignalHandler);
  }

  ~ScopedSignalHandler()
  {
    std::signal(SIGINT, previousHandler_); // restore previous handler
  }

private:
  void (*previousHandler_)(int) = nullptr;
};


// substitute for SWIG_Python_AppendOutput as API broke with SWIG 4.3
// and it seems we cannot use SWIG_AppendOutput instead
inline PyObject* AppendOutput(PyObject* result, PyObject* obj)
{
  if (!result)
  {
    result = obj;
  }
  else if (result == Py_None)
  {
    Py_XDECREF(result);
    result = obj;
  }
  else
  {
    if (!PyList_Check(result))
    {
      PyObject *o2 = result;
      result = PyList_New(1);
      if (result)
      {
        PyList_SetItem(result, 0, o2);
      }
      else
      {
        Py_XDECREF(obj);
        return o2;
      }
    }
    PyList_Append(result, obj);
    Py_XDECREF(obj);
  }
  return result;
}

END_NAMESPACE_OPENTURNS

#endif /* OPENTURNS_PYTHONWRAPPINGFUNCTIONS_HXX */
