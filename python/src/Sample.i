// SWIG file Sample.i

%{
#include "openturns/PythonWrappingFunctions.hxx"
#include "openturns/SampleImplementation.hxx"
#include "openturns/Sample.hxx"
%}

%include Sample_doc.i

%template(_SampleImplementationTypedInterfaceObject) OT::TypedInterfaceObject<OT::SampleImplementation>;
%template(SampleCollection)            OT::Collection<OT::Sample>;

#define OT_TYPECHECK_NUMERICALSAMPLE 5

%typemap(in) const Sample & ($1_basetype temp) {
  if (! SWIG_IsOK(SWIG_ConvertPtr($input, (void **) &$1, $1_descriptor, SWIG_POINTER_NO_NULL))) {
    try {
      temp = OT::convert<OT::_PySequence_, OT::Sample>($input);
      $1 = &temp;
    } catch (const OT::InvalidArgumentException &) {
      SWIG_exception(SWIG_TypeError, "Object passed as argument is not convertible to a Sample");
    }
  }
}

%typemap(typecheck,precedence=OT_TYPECHECK_NUMERICALSAMPLE) const Sample & {
  $1 = SWIG_IsOK(SWIG_ConvertPtr($input, NULL, $1_descriptor, SWIG_POINTER_NO_NULL))
    || OT::isAPythonBufferOf<OT::Scalar, 2>($input)
    || OT::isAPythonSequenceOf<OT::_PySequence_>($input);
}

%apply const Sample & { const OT::Sample & };

%typemap(in) const UnsignedIntegerCollection & ($1_basetype temp) {
  if (! SWIG_IsOK(SWIG_ConvertPtr($input, (void **) &$1, $1_descriptor, SWIG_POINTER_NO_NULL))) {
    try {
      temp = OT::convert<OT::_PySequence_, OT::Collection<OT::UnsignedInteger> >($input);
      $1 = &temp;
    } catch (const OT::InvalidArgumentException &) {
      SWIG_exception(SWIG_TypeError, "Object passed as argument is not convertible to a collection of UnsignedInteger");
    }
  }
}

%apply const UnsignedIntegerCollection & { const OT::Sample::UnsignedIntegerCollection &, const OT::SampleImplementation::UnsignedIntegerCollection & };

%rename(__contains__) OT::Sample::contains;
%rename(__baseaddress__) OT::Sample::data;
%rename(__elementsize__) OT::Sample::elementSize;

%ignore OT::SampleImplementation::toDataContainer;
%ignore OT::SampleImplementation::FromDataContainer;
%ignore OT::SampleImplementation::FromDataContainerView;

%include openturns/SampleImplementation.hxx
%include openturns/Sample.hxx


%typemap(in) const SampleCollection & ($1_basetype temp) {
  if (! SWIG_IsOK(SWIG_ConvertPtr($input, (void **) &$1, $1_descriptor, SWIG_POINTER_NO_NULL))) {
    try {
      temp = OT::convert<OT::_PySequence_, OT::Collection<OT::Sample> >($input);
      $1 = &temp;
    } catch (const OT::InvalidArgumentException &) {
      SWIG_exception(SWIG_TypeError, "Object passed as argument is not convertible to a collection of Sample");
    }
  }
}

%typemap(typecheck,precedence=SWIG_TYPECHECK_POINTER) const SampleCollection & {
  $1 = SWIG_IsOK(SWIG_ConvertPtr($input, NULL, $1_descriptor, SWIG_POINTER_NO_NULL))
    || OT::canConvertCollectionObjectFromPySequence< OT::Sample >($input);
}

%apply const SampleCollection & { const OT::ProcessSample::SampleCollection &};

%pythoncode %{
# Helpers _ot_ufunc_convert/_ot_ufunc_out_is_ot for numpy __array_ufunc__
# delegation are defined once in Description.i (same SWIG module).
# This code has been added to conform to Numpy ndarray interface
# that tries to reuse the data stored in the Sample (zero copy)
# see http://docs.scipy.org/doc/numpy/reference/arrays.interface.html#arrays-interface
# for details.
# See python doc http://docs.python.org/reference/datamodel.html?highlight=getattribute#object.__getattribute__
# for details on how to write such a method.
# Lifetime contract of the zero-copy view: np.asarray(smp) borrows the
# internal buffer (ndarray.base keeps the Sample proxy alive, but not the
# buffer itself). Any size-changing mutation (add, resize, clear, erase)
# may reallocate the buffer and invalidates outstanding views; reading such
# a view afterwards is a use-after-free. Call .copy() on the array if it
# must outlive mutations of the Sample.
def __Sample_getattribute(self, name):
    """Implement attribute accesses."""
    if name == "__array_interface__":
        # Keep a nonzero address even when empty: a NULL data pointer
        # makes some numpy versions skip the interface and fall back to
        # sequence conversion. With a 0 in the shape it is never dereferenced.
        self.__dict__["__array_interface__"] = {"shape": (self.getSize(), self.getDimension()),
                                                "typestr": f"|f{self.__elementsize__()}",
                                                "data": (int(self.__baseaddress__() or 1), True),
                                                "version": 3,
                                                }
    return super(Sample, self).__getattribute__(name)
Sample.__getattribute__ = __Sample_getattribute

# Numpy compatibility: delegate ufuncs to ndarrays (element-wise).
# Note: ot.Sample.__eq__ keeps whole-object semantics (returns Bool); for element-wise
# comparison use numpy ufuncs, e.g. np.equal(smp, 1) or np.asarray(smp) == 1,
# then np.where(...) works on the resulting boolean ndarray.
def __Sample___array_ufunc__(self, ufunc, method, *inputs, **kwargs):
    if method == "at" and inputs and _ot_ufunc_is_ot(inputs[0]):
        # In-place ufuncs write through the first operand: converting it
        # to a temporary ndarray would silently drop the update
        return NotImplemented
    out = kwargs.get("out", None)
    if _ot_ufunc_out_is_ot(out):
        return NotImplemented
    new_inputs = tuple(_ot_ufunc_convert(x) for x in inputs)
    new_kwargs = dict(kwargs)
    # Only where (besides out, handled above) can carry an array-like
    # operand; converting every keyword would silently alter future kwargs.
    if "where" in new_kwargs:
        new_kwargs["where"] = _ot_ufunc_convert(new_kwargs["where"])
    return getattr(ufunc, method)(*new_inputs, **new_kwargs)
Sample.__array_ufunc__ = __Sample___array_ufunc__
Sample.__array_priority__ = 10000

def __Sample_asDataFrame(self):
    """
    Convert to pandas DataFrame.

    Returns
    -------
    df : pandas DataFrame
        The converted data
    """
    from pandas import DataFrame
    df = DataFrame.from_records(self, columns=self.getDescription())
    return df
Sample.asDataFrame = __Sample_asDataFrame

def __Sample_BuildFromDataFrame(df):
    """
    Convert a pandas DataFrame to Sample.

    Parameters
    ----------
    df : pandas DataFrame
        The data to convert

    Returns
    -------
    sample : :class:`~openturns.Sample`
        The converted sample
    """
    sample = openturns.Sample(df.values)
    sample.setDescription(df.columns)
    return sample
Sample.BuildFromDataFrame = __Sample_BuildFromDataFrame



def __Sample_describe(self, percentiles=None):
    """
    Descriptive statistics of the sample.

    Parameters
    ----------
    percentiles : sequence of float, optional
        Probabilities in ]0, 1[ of the additional quantiles.
        Default quantiles are 0.25, 0.5 and 0.75.

    Returns
    -------
    stats : dict
        Mapping of statistic names ('count', 'mean', 'std', 'min',
        'max' and 'XX%' quantiles) to :class:`~openturns.Point` values
        (the count is stored as a float).
    """
    if percentiles is None:
        percentiles = [0.25, 0.5, 0.75]
    for prob in percentiles:
        if not 0.0 < prob < 1.0:
            raise ValueError(f"Percentile {prob} is outside ]0, 1[.")
    stats = dict()
    stats["count"] = openturns.Point([self.getSize()] * self.getDimension())
    stats["mean"] = self.computeMean()
    stats["std"] = self.computeStandardDeviation()
    stats["min"] = self.getMin()
    for prob in percentiles:
        # The %g label rounds to 6 significant digits, which can turn a
        # probability strictly inside ]0, 1[ into a boundary label such as
        # "100%". Keep the exact value in that case, and on a collision with
        # an already inserted key, so no row is mislabelled or overwritten.
        key = f"{100.0 * prob:g}%"
        if key in stats or not 0.0 < 100.0 * prob < 100.0 or float(key[:-1]) != 100.0 * prob:
            key = f"{100.0 * prob!r}%"
        stats[key] = self.computeQuantilePerComponent(prob)
    stats["max"] = self.getMax()
    return stats
Sample.describe = __Sample_describe

def __Sample_summary(self, percentiles=None):
    """
    Descriptive statistics of the sample as a table.

    Parameters
    ----------
    percentiles : sequence of float, optional
        Probabilities in ]0, 1[ of the additional quantiles.
        Default quantiles are 0.25, 0.5 and 0.75.

    Returns
    -------
    summary : str
        Table of the descriptive statistics, with one row per statistic
        and one column per sample component.
    """
    stats = self.describe(percentiles)
    names = list(self.getDescription())
    if not names or any(not name for name in names):
        names = [f"X{i}" for i in range(self.getDimension())]
    width = max([8] + [len(name) for name in stats])
    lines = [f'{"":>{width}}' + "".join(f"{name:>12}" for name in names)]
    for name, values in stats.items():
        lines.append(
            f"{name:>{width}}"
            + "".join(f"{value:>12.6g}" for value in values)
        )
    return "\n".join(lines)
Sample.summary = __Sample_summary



def __Sample_repr_html(self):
    """Get HTML representation."""
    desc = self.getDescription()
    ell_threshold = openturns.common.ResourceMap.GetAsUnsignedInteger("Sample-PrintEllipsisThreshold")
    ell_size = openturns.common.ResourceMap.GetAsUnsignedInteger("Sample-PrintEllipsisSize")
    fmt = openturns.common.ResourceMap.GetAsString("Sample-PrintFormat")
    size = self.getSize()
    dim = self.getDimension()
    ellipsis = size * dim > ell_threshold
    html = "<table><thead>\n"
    if not desc.isBlank():
        if ellipsis and dim > 2 * ell_size:
            html += "  <tr><th></th><th>"
            html += "</th><th>".join(desc[0:ell_size])
            html += f'</th><th colspan="{dim - 2 * ell_size}">...</th><th>'
            html += "</th><th>".join(desc[-ell_size:])
            html += "</th></tr>\n"
        else:
            html += "  <tr><td></td><th>" + "</th><th>".join(desc) + "</th></tr>\n"
    html += "</thead><tbody>\n"
    for i in range(size):
        if ellipsis and size > 2 * ell_size:
            if i == ell_size:
                html += f'<tr><td colspan="{dim + 1}">...</td></tr>\n'
                continue
            else:
                if i > ell_size and i < size - ell_size:
                    continue
        if ellipsis and dim > 2 * ell_size:
            html += f"  <tr><th>{i}"
            if dim > 0:
                html += "</th><td>"
            html += "</td><td>".join([fmt.format(x) for x in self[i, 0:ell_size]])
            html += f'<td colspan="{dim - 2 * ell_size}">...</td><td>'
            html += "</td><td>".join([fmt.format(x) for x in self[i, -ell_size:]])
            html += "</td></tr>\n"
        else:
            html += f"  <tr><th>{i}"
            if dim > 0:
                html += "</th><td>" + "</td><td>".join([fmt.format(x) for x in self[i]])
            html += "</td></tr>\n"
    html += "</tbody></table>"
    return html

Sample._repr_html_ = __Sample_repr_html
%}

namespace OT {
%extend Sample {

Point __getitem__(SignedInteger index) const
{
  OT::UnsignedInteger size = self->getSize();
  if (index < 0)
    index += self->getSize();
  if (index < 0)
    throw OT::OutOfBoundException(HERE) << "index should be in [-" << size << ", " << size - 1 << "]." ;
  return self->at(index);
}

void __setitem__ (SignedInteger index,
                  const Point & val)
{
  OT::UnsignedInteger size = self->getSize();
  if (index < 0)
    index += self->getSize();
  if (index < 0)
    throw OT::OutOfBoundException(HERE) << "index should be in [-" << size << ", " << size - 1 << "]." ;
  // CopyOnWrite only if index is ok
  self->copyOnWrite();
  self->at(index) = val;
}

UnsignedInteger __len__() const
{
  return self->getSize();
}


PyObject * __getitem__(PyObject * args) const
{
  if (!PyTuple_Check(args))
  {
    if (PySlice_Check(args))
    {
      // case 0.1: [slice] => Sample
      Py_ssize_t start = 0;
      Py_ssize_t stop = 0;
      Py_ssize_t step = 0;
      Py_ssize_t size = 0;

      if (PySlice_Unpack(args, &start, &stop, &step) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__getitem__: PySlice_Unpack failed";
      size = PySlice_AdjustIndices(self->getSize(), &start, &stop, step);

      OT::Sample result(size, self->getDimension());
      for (Py_ssize_t i = 0; i < size; ++ i)
        result.at(i) = self->at(start + i * step);
      result.setDescription(self->getDescription());
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PySequence_Check(args))
    {
      // case 0.2: [sequence] => Sample
      OT::ScopedPyObjectPointer seq(PySequence_Fast(args, ""));
      const Py_ssize_t size = OT::Sequence_Fast_GET_SIZE(seq.get());
      OT::Sample result(size, self->getDimension());
      for (Py_ssize_t i = 0; i < size; ++ i)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq.get(), i);
        long index = 0;
        if (OT::isAPython<OT::_NumPyInt_>(elt))
          index = OT::convert< OT::_NumPyInt_, OT::SignedInteger>(elt);
        else
          throw OT::InvalidArgumentException(HERE) << "Indexing list expects int type";
        OT::Sequence_Fast_DECREF_ITEM(elt);
        if (index < 0)
          index += self->getSize();
        if (index < 0)
          throw OT::OutOfBoundException(HERE) << "index should be in [-" << size << ", " << size - 1 << "]." ;
        result.at(i) = self->at(index);
      }
      result.setDescription(self->getDescription());
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PyObject_HasAttrString(args, "__int__"))
    {
      // case 0.3: [numpy.int64] => Point
      OT::ScopedPyObjectPointer intValue(PyObject_CallMethod(args, const_cast<char *>("__int__"), const_cast<char *>("()")));
      if (intValue.isNull())
        OT::handleException();
      long index = PyLong_AsLong(intValue.get());
      if (index < 0)
        index += self->getSize();
      if (index < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;
      OT::Point result(self->at(index));
      return SWIG_NewPointerObj((new OT::Point(static_cast< const OT::Point& >(result))), SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_OWN);
    }
  }

  PyObject * obj1 = 0;
  PyObject * obj2 = 0;
  if (!PyArg_ParseTuple(args, "OO:Sample___getitem__", &obj1, &obj2)) SWIG_fail;

  if (OT::isAPython< OT::_PyLong_ >(obj1))
  {
    long index1 = 0;
    int ecode1 = SWIG_AsVal_long(obj1, &index1);
    if (!SWIG_IsOK(ecode1))
      SWIG_exception_fail(SWIG_ArgError(ecode1), "in method '" "Sample___getitem__" "', argument " "2"" of type '" "OT::UnsignedInteger""'");
    if (index1 < 0)
      index1 += self->getSize();
    if (index1 < 0)
      throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 1.1: [int/int] => float
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2)) {
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      }
      if (index2 < 0) {
        index2 += self->getDimension();
      }
      if (index2 < 0) {
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
      }
      return OT::convert< OT::Scalar, OT::_PyFloat_>(self->at(index1, index2));
    }
    else if (PySlice_Check(obj2))
    {
      // case 1.2: [int/slice] => Point
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__getitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      OT::Point result(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
        result.at(j) = self->at(index1, start2 + j * step2);
      return SWIG_NewPointerObj((new OT::Point(static_cast< const OT::Point& >(result))), SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_OWN);
    }
    else if (PySequence_Check(obj2))
    {
      // case 1.3: [int/sequence] => Point
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      const Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());
      OT::Point result(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          result[j] = self->at(index1, index2);
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }
      return SWIG_NewPointerObj((new OT::Point(static_cast< const OT::Point& >(result))), SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_OWN);
    }
  }
  else if (PySlice_Check(obj1))
  {
    Py_ssize_t start1 = 0;
    Py_ssize_t stop1 = 0;
    Py_ssize_t step1 = 0;
    Py_ssize_t size1 = 0;

    if (PySlice_Unpack(obj1, &start1, &stop1, &step1) < 0)
      throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
    size1 = PySlice_AdjustIndices(self->getSize(), &start1, &stop1, step1);

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 2.1: [slice/int] => Sample
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2))
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      if (index2 < 0)
        index2 += self->getDimension();
      if (index2 < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;

      OT::Sample result(size1, 1);
      for (Py_ssize_t i = 0; i < size1; ++ i)
        result.at(i, 0) = self->at(start1 + i * step1, index2);
      result.setDescription(OT::Description(1, self->getDescription()[index2]));
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PySlice_Check(obj2))
    {
      // case 2.2: [slice/slice] => Sample
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__getitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      OT::Sample result(size1, size2);
      if (step2 == 1)
      {
        for (Py_ssize_t i = 0; i < size1; ++ i)
          std::copy(self->getImplementation()->data_begin() + (start1 + i * step1) * self->getDimension() + start2,
                    self->getImplementation()->data_begin() + (start1 + i * step1) * self->getDimension() + start2 + size2,
                    result.getImplementation()->data_begin() + i * size2);
      }
      else
      {
        for (Py_ssize_t i = 0; i < size1; ++ i)
          for (Py_ssize_t j = 0; j < size2; ++ j)
            result.at(i, j) = self->at(start1 + i * step1, start2 + j * step2);
      }
      OT::Description entireDescription(self->getDescription());
      OT::Description description(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
        description[j] = entireDescription[start2 + j*step2];
      result.setDescription(description);
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PySequence_Check(obj2))
    {
      // case 2.3: [slice/sequence] => Sample
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());
      OT::Sample result(size1, size2);
      OT::Indices indices2(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          indices2[j] = index2;
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }
      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          result.at(i, j) = self->at(start1 + i * step1, indices2[j]);
      OT::Description description(self->getDescription());
      OT::Description marginalDescription(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
        marginalDescription[j] = description[indices2[j]];
      result.setDescription(marginalDescription);
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
  }
  else if (PySequence_Check(obj1))
  {
    OT::ScopedPyObjectPointer seq1(PySequence_Fast(obj1, ""));
    const Py_ssize_t size1 = OT::Sequence_Fast_GET_SIZE(seq1.get());
    OT::Indices indices1(size1);
    for (Py_ssize_t i = 0; i < size1; ++ i)
    {
      PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq1.get(), i);
      if (PyLong_Check(elt))
      {
        long index1 = PyLong_AsLong(elt);
        if (index1 < 0)
          index1 += self->getSize();
        if (index1 < 0)
          throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;
        indices1[i] = index1;
      }
      else
        SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
      OT::Sequence_Fast_DECREF_ITEM(elt);
    }

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 3.1: [sequence/int] => Sample
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2))
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      if (index2 < 0)
        index2 += self->getDimension();
      if (index2 < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
      OT::Sample result(size1, 1);
      for (Py_ssize_t i = 0; i < size1; ++ i)
        result.at(i, 0) = self->at(indices1[i], index2);
      result.setDescription(OT::Description(1, self->getDescription()[index2]));
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PySlice_Check(obj2))
    {
      // case 3.2: [sequence/slice] => Sample
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__getitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      OT::Sample result(size1, size2);
      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          result.at(i, j) = self->at(indices1[i], start2 + j * step2);
      OT::Description description(self->getDescription());
      OT::Description marginalDescription(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
        marginalDescription[j] = description[start2 + j*step2];
      result.setDescription(marginalDescription);
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
    else if (PySequence_Check(obj2))
    {
      // case 3.3: [sequence/sequence] => Sample
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      const Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());
      OT::Indices indices2(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          indices2[j] = index2;
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }
      OT::Sample result(size1, size2);
      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          result.at(i, j) = self->at(indices1[i], indices2[j]);
      OT::Description description(self->getDescription());
      OT::Description marginalDescription(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
        marginalDescription[j] = description[indices2[j]];
      result.setDescription(marginalDescription);
      return SWIG_NewPointerObj(new OT::Sample(result), SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_OWN);
    }
  }
  else
    SWIG_exception(SWIG_TypeError, "Sample.__getitem__ expects int, slice or sequence arguments");
fail:
  return NULL;
}



void __setitem__(PyObject * args, PyObject * valObj)
{
  if (!PyTuple_Check(args))
  {
    if (PySlice_Check(args))
    {
      // case 0.1: [slice] <= Sample
      Py_ssize_t start = 0;
      Py_ssize_t stop = 0;
      Py_ssize_t step = 0;
      Py_ssize_t size = 0;

      if (PySlice_Unpack(args, &start, &stop, &step) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
      size = PySlice_AdjustIndices(self->getSize(), &start, &stop, step);

      OT::Sample temp;
      OT::Sample *val = 0;
      if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_NO_NULL))) {
        temp = OT::convert< OT::_PySequence_, OT::Sample >(valObj);
        val = &temp;
      }
      for (Py_ssize_t i = 0; i < size; ++ i)
        self->at(start + i*step) = val->at(i);
    }
    else if (PySequence_Check(args))
    {
      // case 0.2: [sequence] <= Sample
      OT::ScopedPyObjectPointer seq(PySequence_Fast(args, ""));
      const Py_ssize_t size = OT::Sequence_Fast_GET_SIZE(seq.get());
      OT::Sample temp;
      OT::Sample *val = 0;
      if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_NO_NULL))) {
        temp = OT::convert< OT::_PySequence_, OT::Sample >(valObj);
        val = &temp;
      }
      assert(val);
      for (Py_ssize_t i = 0; i < size; ++ i)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq.get(), i);
        long index = 0;
        if (OT::isAPython<OT::_NumPyInt_>(elt))
          index = OT::convert< OT::_NumPyInt_, OT::SignedInteger>(elt);
        else
          throw OT::InvalidArgumentException(HERE) << "Indexing list expects int type";
        OT::Sequence_Fast_DECREF_ITEM(elt);
        if (index < 0)
          index += self->getSize();
        if (index < 0)
          throw OT::OutOfBoundException(HERE) << "index should be in [-" << size << ", " << size - 1 << "]." ;
        self->at(index) = val->at(i);
      }
    }
    else if (PyObject_HasAttrString(args, "__int__"))
    {
      // case 0.3: [numpy.int64] <= Point
      OT::ScopedPyObjectPointer intValue(PyObject_CallMethod(args, const_cast<char *>("__int__"), const_cast<char *>("()")));
      if (intValue.isNull())
        OT::handleException();
      long index = PyLong_AsLong(intValue.get());
      if (index < 0)
        index += self->getSize();
      if (index < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;
      OT::Point temp;
      OT::Point *val = 0;
      if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_NO_NULL))) {
        temp = OT::convert<OT::_PySequence_, OT::Point>(valObj);
        val = &temp;
      }
      assert(val);
      self->at(index) = temp;
    }
    return;
  }

  PyObject * obj1 = 0;
  PyObject * obj2 = 0;
  if (!PyArg_ParseTuple(args, "OO:Sample___getitem__", &obj1, &obj2)) SWIG_fail;

  if (OT::isAPython< OT::_PyLong_ >(obj1))
  {
    long index1 = 0;
    int ecode1 = SWIG_AsVal_long(obj1, &index1);
    if (!SWIG_IsOK(ecode1))
      SWIG_exception_fail(SWIG_ArgError(ecode1), "in method '" "Sample___getitem__" "', argument " "2"" of type '" "OT::UnsignedInteger""'");
    if (index1 < 0)
      index1 += self->getSize();
    if (index1 < 0)
      throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 1.1: [int/int] <= float
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2)) {
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      }
      if (index2 < 0) {
        index2 += self->getDimension();
      }
      if (index2 < 0) {
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
      }

      const OT::Scalar val = OT::checkAndConvert<OT::_PyFloat_, OT::Scalar>(valObj);
      self->at(index1, index2) = val;
    }
    else if (PySlice_Check(obj2))
    {
      // case 1.2: [int/slice] <= Point
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      OT::Point temp;
      OT::Point *val = 0;
      if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_NO_NULL))) {
        temp = OT::convert<OT::_PySequence_, OT::Point>(valObj);
        val = &temp;
      }

      for (Py_ssize_t j = 0; j < size2; ++ j)
        self->at(index1, start2 + j * step2) = val->at(j);
    }
    else if (PySequence_Check(obj2))
    {
      // case 1.3: [int/sequence] <= Point
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      const Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());

      OT::Indices indices2(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          indices2[j] = index2;
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }

      OT::Point temp;
      OT::Point *val = 0;
      if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Point *"), SWIG_POINTER_NO_NULL))) {
        temp = OT::convert<OT::_PySequence_, OT::Point>(valObj);
        val = &temp;
      }

      for (Py_ssize_t j = 0; j < size2; ++ j)
        self->at(index1, indices2[j]) = val->at(j);
    }
  }
  else if (PySlice_Check(obj1))
  {
    Py_ssize_t start1 = 0;
    Py_ssize_t stop1 = 0;
    Py_ssize_t step1 = 0;
    Py_ssize_t size1 = 0;

    if (PySlice_Unpack(obj1, &start1, &stop1, &step1) < 0)
      throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
    size1 = PySlice_AdjustIndices(self->getSize(), &start1, &stop1, step1);

    OT::Sample temp;
    OT::Sample *val = 0;
    if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_NO_NULL))) {
      temp = OT::convert<OT::_PySequence_, OT::Sample>(valObj);
      val = &temp;
    }

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 2.1: [slice/int] <= Sample
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2))
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      if (index2 < 0)
        index2 += self->getDimension();
      if (index2 < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;

      for (Py_ssize_t i = 0; i < size1; ++ i)
        self->at(start1 + i * step1, index2) = val->at(i, 0);
    }
    else if (PySlice_Check(obj2))
    {
      // case 2.2: [slice/slice] <= Sample
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      if (val->getSize() < static_cast<OT::UnsignedInteger>(size1) ||
          val->getDimension() < static_cast<OT::UnsignedInteger>(size2))
        throw OT::InvalidArgumentException(HERE) << "Assigned Sample is too small for the selected slice";
      if (step2 == 1)
      {
        self->copyOnWrite();
        for (Py_ssize_t i = 0; i < size1; ++ i)
          std::copy(val->getImplementation()->data_begin() + i * val->getDimension(),
                    val->getImplementation()->data_begin() + i * val->getDimension() + size2,
                    self->getImplementation()->data_begin() + (start1 + i * step1) * self->getDimension() + start2);
      }
      else
      {
        for (Py_ssize_t i = 0; i < size1; ++ i)
          for (Py_ssize_t j = 0; j < size2; ++ j)
            self->at(start1 + i * step1, start2 + j * step2) = val->at(i, j);
      }
    }
    else if (PySequence_Check(obj2))
    {
      // case 2.3: [slice/sequence] <= Sample
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());
      OT::Indices indices2(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          indices2[j] = index2;
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }
      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          self->at(start1 + i * step1, indices2[j]) = val->at(i, j);
    }
  }
  else if (PySequence_Check(obj1))
  {
    OT::ScopedPyObjectPointer seq1(PySequence_Fast(obj1, ""));
    const Py_ssize_t size1 = OT::Sequence_Fast_GET_SIZE(seq1.get());
    OT::Indices indices1(size1);
    for (Py_ssize_t i = 0; i < size1; ++ i)
    {
      PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq1.get(), i);
      if (PyLong_Check(elt))
      {
        long index1 = PyLong_AsLong(elt);
        if (index1 < 0)
          index1 += self->getSize();
        if (index1 < 0)
          throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getSize() << ", " << self->getSize() - 1 << "]." ;
        indices1[i] = index1;
      }
      else
        SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
      OT::Sequence_Fast_DECREF_ITEM(elt);
    }

    OT::Sample temp;
    OT::Sample *val = 0;
    if (! SWIG_IsOK(SWIG_ConvertPtr(valObj, (void **) &val, SWIG_TypeQuery("OT::Sample *"), SWIG_POINTER_NO_NULL))) {
      temp = OT::convert<OT::_PySequence_, OT::Sample>(valObj);
      val = &temp;
    }

    if (OT::isAPython< OT::_PyLong_ >(obj2))
    {
      // case 3.1: [sequence/int] <= Sample
      long index2 = 0;
      int ecode2 = SWIG_AsVal_long(obj2, &index2);
      if (!SWIG_IsOK(ecode2))
        SWIG_exception_fail(SWIG_ArgError(ecode2), "in method '" "Sample___getitem__" "', argument " "3"" of type '" "OT::UnsignedInteger""'");
      if (index2 < 0)
        index2 += self->getDimension();
      if (index2 < 0)
        throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
      for (Py_ssize_t i = 0; i < size1; ++ i)
        self->at(indices1[i], index2) = val->at(i, 0);
    }
    else if (PySlice_Check(obj2))
    {
      // case 3.2: [sequence/slice] <= Sample
      Py_ssize_t start2 = 0;
      Py_ssize_t stop2 = 0;
      Py_ssize_t step2 = 0;
      Py_ssize_t size2 = 0;

      if (PySlice_Unpack(obj2, &start2, &stop2, &step2) < 0)
        throw OT::InvalidArgumentException(HERE) << "Sample.__setitem__: PySlice_Unpack failed";
      size2 = PySlice_AdjustIndices(self->getDimension(), &start2, &stop2, step2);

      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          self->at(indices1[i], start2 + j * step2) = val->at(i, j);
    }
    else if (PySequence_Check(obj2))
    {
      // case 3.3: [sequence/sequence] <= Sample
      OT::ScopedPyObjectPointer seq2(PySequence_Fast(obj2, ""));
      const Py_ssize_t size2 = OT::Sequence_Fast_GET_SIZE(seq2.get());
      OT::Indices indices2(size2);
      for (Py_ssize_t j = 0; j < size2; ++ j)
      {
        PyObject * elt = OT::Sequence_Fast_GET_ITEM(seq2.get(), j);
        if (PyLong_Check(elt))
        {
          long index2 = PyLong_AsLong(elt);
          if (index2 < 0)
            index2 += self->getDimension();
          if (index2 < 0)
            throw OT::OutOfBoundException(HERE) << "index should be in [-" << self->getDimension() << ", " << self->getDimension() - 1 << "]." ;
          indices2[j] = index2;
        }
        else
          SWIG_exception(SWIG_TypeError, "Indexing list expects int type");
        OT::Sequence_Fast_DECREF_ITEM(elt);
      }
      for (Py_ssize_t i = 0; i < size1; ++ i)
        for (Py_ssize_t j = 0; j < size2; ++ j)
          self->at(indices1[i], indices2[j]) = val->at(i, j);
    }
  }
  else
    SWIG_exception(SWIG_TypeError, "Sample.__setitem__ expects int, slice or sequence arguments");
fail:
  return;
}

Sample(const Sample & other)
{
  return new OT::Sample( other );
}

Sample(PyObject * pyObj)
{
  return new OT::Sample( OT::convert< OT::_PySequence_, OT::Sample>(pyObj) );  
}

// mimic built-in list.index operator
UnsignedInteger index(const Point & value)
{
  const OT::UnsignedInteger result = self->find(value);
  if (result >= self->getSize())
    throw OT::InvalidArgumentException(HERE) << value << " is not in Sample";
  return result;
}

Bool __eq__(const Sample & other) { return (*self) == other; }

#if SWIG_VERSION >= 0x040200
Sample __iadd__(const Scalar value)
{
  *self += value;
  return *self;
}

Sample __iadd__(const Point & pt)
{
  *self += pt;
  return *self;
}

Sample __iadd__(const Sample & other)
{
  *self += other;
  return *self;
}

Sample __isub__(const Scalar value)
{
  *self -= value;
  return *self;
}

Sample __isub__(const Point & pt)
{
  *self -= pt;
  return *self;
}

Sample __isub__(const Sample & other)
{
  *self -= other;
  return *self;
}
#else
// Fallback for SWIG<4.2: slot wrappers (__iadd__, ...) turn any exception
// into NotImplemented, losing the dimension message. Expose
// the operations under non-slot names (normal wrappers propagate) and
// alias them to the dunders in %pythoncode below. The slot then calls the
// builtin directly, so there is no per-call Python overhead.
Sample _iadd(const Scalar value)
{
  *self += value;
  return *self;
}

Sample _iadd(const Point & pt)
{
  *self += pt;
  return *self;
}

Sample _iadd(const Sample & other)
{
  *self += other;
  return *self;
}

Sample _isub(const Scalar value)
{
  *self -= value;
  return *self;
}

Sample _isub(const Point & pt)
{
  *self -= pt;
  return *self;
}

Sample _isub(const Sample & other)
{
  *self -= other;
  return *self;
}
#endif

Sample __rmul__(Scalar s)
{
  return s * (*self);
}

} // %extend
} // namespace OT

#if SWIG_VERSION < 0x040200
%pythoncode %{
# Fallback for SWIG<4.2, see dimension note above
Sample.__iadd__ = Sample._iadd
Sample.__isub__ = Sample._isub
%}
#endif

