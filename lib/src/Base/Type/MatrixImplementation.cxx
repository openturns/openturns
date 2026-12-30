//                                               -*- C++ -*-
/**
 *  @brief MatrixImplementation implements the classical mathematical MatrixImplementation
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
#include <functional>
#include <numeric>
#include <algorithm>

#include "openturns/MatrixImplementation.hxx"
#include "openturns/ComplexMatrixImplementation.hxx"
#include "openturns/PersistentObjectFactory.hxx"
#include "openturns/AlgebraEngine.hxx"
#include "openturns/Lapack.hxx"
#include "openturns/ResourceMap.hxx"
#include "openturns/SpecFunc.hxx"
#include "openturns/Exception.hxx"
#include "openturns/Sample.hxx"

BEGIN_NAMESPACE_OPENTURNS

CLASSNAMEINIT(MatrixImplementation)


static const Factory<MatrixImplementation> Factory_MatrixImplementation;

// All the pivots with a magnitude less than this threshold are considered as zero
/* Default constructor */
MatrixImplementation::MatrixImplementation()
  : PersistentObject()
  , nbRows_(0)
  , nbColumns_(0)
  , data_()
{
  // Nothing to do
}

#ifndef SWIG
/* Copy constructor */
MatrixImplementation::MatrixImplementation(const MatrixImplementation & other)
  : PersistentObject(other)
  , nbRows_(other.nbRows_)
  , nbColumns_(other.nbColumns_)
  , data_(other.data_)
{
}

/* Assignment operator */
MatrixImplementation & MatrixImplementation::operator = (const MatrixImplementation & other)
{
  if (this != &other)
  {
    PersistentObject::operator = (other);
    nbRows_ = other.nbRows_;
    nbColumns_ = other.nbColumns_;
    data_ = other.data_;
  }
  return *this;
}
#endif

/* Constructor with size (rowDim and colDim) */
/* The MatrixImplementation is made up of a collection of rowDim*colDim elements */
/* The MatrixImplementation is viewed as a set of column vectors read one after another */
MatrixImplementation::MatrixImplementation(const UnsignedInteger rowDim,
    const UnsignedInteger colDim)
  : PersistentObject()
  , nbRows_(rowDim)
  , nbColumns_(colDim)
  , data_(rowDim, colDim, 0.0)
{
  // Nothing to do
}

/* Constructor from external collection */
MatrixImplementation::MatrixImplementation(const UnsignedInteger rowDim,
    const UnsignedInteger colDim,
    const Collection<Scalar> & elementsValues)
  : PersistentObject()
  , nbRows_(rowDim)
  , nbColumns_(colDim)
  , data_(rowDim, colDim, 0.0)
{
  const UnsignedInteger matrixSize = std::min(rowDim * colDim, elementsValues.getSize());
  std::copy(elementsValues.begin(), elementsValues.begin() + matrixSize, begin());
}

/* Virtual constructor */
MatrixImplementation * MatrixImplementation::clone() const
{
  return new MatrixImplementation(*this);
}


namespace
{
String matrixValuesToString(const MatrixImplementation & matrix)
{
  OSS oss(true);
  oss << "[";
  std::copy( matrix.begin(), matrix.end(), OSS_iterator<Scalar>(oss, ",") );
  oss << "]";
  return String(oss);
}
}

/* String converter */
String MatrixImplementation::__repr__() const
{
  return OSS(true) << "class=" << getClassName()
         << " name=" << getName()
         << " rows=" << nbRows_
         << " columns=" << nbColumns_
         << " values=" << matrixValuesToString(*this);
}

String MatrixImplementation::__str__(const String & offset) const
{
  OSS oss(false);
  if (nbRows_ == 0 || nbColumns_ == 0) return "[]";

  if ( (nbRows_ >= ResourceMap::GetAsUnsignedInteger("Matrix-size-visible-in-str-from")) ||
       (nbColumns_ >= ResourceMap::GetAsUnsignedInteger("Matrix-size-visible-in-str-from")) )
    oss << nbRows_ << "x" << nbColumns_ << "\n";

  size_t lwidth(0);
  size_t rwidth(0);
  for ( UnsignedInteger i = 0; i < nbRows_; ++i )
    for ( UnsignedInteger j = 0; j < nbColumns_; ++j )
    {
      String st(OSS() << (*this)(i, j));
      size_t dotpos(st.find( '.' ));
      lwidth = std::max( lwidth, (dotpos != String::npos) ? dotpos             : st.size() );
      rwidth = std::max( rwidth, (dotpos != String::npos) ? st.size() - dotpos : 0         );
    }

  const char * bracket("[");
  const char * newline("");
  const char * noffset("");
  for ( UnsignedInteger i = 0; i < nbRows_; ++i, newline = "\n", noffset = offset.c_str(), bracket = " " )
  {
    oss << newline << noffset << bracket << "[ ";
    const char * sep("");
    for ( UnsignedInteger j = 0; j < nbColumns_; ++j, sep = " " )
    {
      String st(OSS() << (*this)(i, j));
      size_t dotpos(st.find( '.' ));
      oss << sep << String( lwidth - ((dotpos != String::npos) ? dotpos : st.size()), ' ' )
          << st
          << String( rwidth - ((dotpos != String::npos) ? st.size() - dotpos : 0), ' ' );
    }
    oss << " ]";
  }
  oss << "]";
  return oss;
}

/* Operator () gives access to the elements of the MatrixImplementation (to modify these elements) */
/* The element of the MatrixImplementation is designated by its row number i and its column number j */
/* the first element of the MatrixImplementation is m(0,0) */
Scalar & MatrixImplementation::operator() (const UnsignedInteger i,
    const UnsignedInteger j)
{
  if (!(i < nbRows_)) throw OutOfBoundException(HERE) << "i (" << i << ") must be less than row dim (" << nbRows_ << ")";
  if (!(j < nbColumns_)) throw OutOfBoundException(HERE) << "j (" << j << ") must be less than column dim (" << nbColumns_ << ")";
  return operator[](convertPosition(i, j));
}

/* Operator () gives access to the elements of the MatrixImplementation (read only) */
/* The element of the MatrixImplementation is designated by its row number i and its column number j */
const Scalar & MatrixImplementation::operator() (const UnsignedInteger i,
    const UnsignedInteger j)  const
{
  if (!(i < nbRows_)) throw OutOfBoundException(HERE) << "i (" << i << ") must be less than row dim (" << nbRows_ << ")";
  if (!(j < nbColumns_)) throw OutOfBoundException(HERE) << "j (" << j << ") must be less than column dim (" << nbColumns_ << ")";
  return operator[](convertPosition(i, j));
}


/* Get the dimensions of the MatrixImplementation : number of rows */
UnsignedInteger MatrixImplementation::getNbRows() const
{
  return nbRows_;
}

/* Get the dimensions of the MatrixImplementation : number of columns */
UnsignedInteger MatrixImplementation::getNbColumns() const
{
  return nbColumns_;
}

/* Get the dimensions of the MatrixImplementation : dimension (square matrix : nbRows_) */
UnsignedInteger MatrixImplementation::getDimension() const
{
  return nbRows_;
}

/* MatrixImplementation transpose */
MatrixImplementation MatrixImplementation::transpose() const
{
  MatrixImplementation trans(nbColumns_, nbRows_);
  // The source matrix is accessed columnwise in the natural order
  for (UnsignedInteger j = 0; j < nbColumns_; ++j)
    for (UnsignedInteger i = 0; i < nbRows_; ++i)
      trans(j, i) = operator()(i, j);
  return trans;
}

void MatrixImplementation::resize(const UnsignedInteger newRowDim,
                                  const UnsignedInteger newColDim)
{
  // Preserve the leading (minRows x minCols) submatrix, zero-fill the rest
  MatrixImplementation tmp(newRowDim, newColDim);
  const UnsignedInteger minRows = std::min(nbRows_, newRowDim);
  const UnsignedInteger minCols = std::min(nbColumns_, newColDim);
  for (UnsignedInteger j = 0; j < minCols; ++j)
    std::copy(data() + j * nbRows_, data() + j * nbRows_ + minRows, tmp.data() + j * newRowDim);
  nbRows_ = newRowDim;
  nbColumns_ = newColDim;
  data_ = tmp.data_;
}

/* MatrixImplementation reshape */
MatrixImplementation MatrixImplementation::reshape(const UnsignedInteger newRowDim,
    const UnsignedInteger newColDim) const
{
  return MatrixImplementation(newRowDim, newColDim, begin(), end());
}

void MatrixImplementation::reshapeInPlace(const UnsignedInteger newRowDim,
    const UnsignedInteger newColDim)
{
  if (newRowDim * newColDim != getSize())
  {
    MatrixImplementation tmp(newRowDim, newColDim);
    const UnsignedInteger size = std::min(getSize(), tmp.getSize());
    std::copy(begin(), begin() + size, tmp.begin());
    data_ = tmp.data_;
  }
  nbRows_ = newRowDim;
  nbColumns_ = newColDim;
}


/* Row extraction */
const MatrixImplementation MatrixImplementation::getRow(const UnsignedInteger rowIndex) const
{
  if (!(rowIndex < nbRows_)) throw OutOfBoundException(HERE) << "Error: the row index=" << rowIndex << " must be less than the row number=" << nbRows_;
  MatrixImplementation row(1, nbColumns_);
  for (UnsignedInteger i = 0; i < nbColumns_; ++i) row(0, i) = (*this)(rowIndex, i);
  return row;
}

const MatrixImplementation MatrixImplementation::getRowSym(const UnsignedInteger rowIndex) const
{
  if (!(rowIndex < nbRows_)) throw OutOfBoundException(HERE) << "Error: the row index=" << rowIndex << " must be less than the row number=" << nbRows_;
  MatrixImplementation row(1, nbColumns_);
  for (UnsignedInteger i = 0; i < rowIndex; ++i) row(0, i) = (*this)(rowIndex, i);
  for (UnsignedInteger i = rowIndex; i < nbColumns_; ++i) row(0, i) = (*this)(i, rowIndex);
  return row;
}

/* Column extraction */
const MatrixImplementation MatrixImplementation::getColumn(const UnsignedInteger columnIndex) const
{
  if (!(columnIndex < nbColumns_)) throw OutOfBoundException(HERE) << "Error: the column index=" << columnIndex << " must be less than the column number=" << nbColumns_;
  MatrixImplementation column(nbRows_, 1);
  for (UnsignedInteger i = 0; i < nbRows_; ++i) column(i, 0) = (*this)(i, columnIndex);
  return column;
}

const MatrixImplementation MatrixImplementation::getColumnSym(const UnsignedInteger columnIndex) const
{
  if (!(columnIndex < nbColumns_)) throw OutOfBoundException(HERE) << "Error: the column index=" << columnIndex << " must be less than the column number=" << nbColumns_;
  MatrixImplementation column(nbRows_, 1);
  for (UnsignedInteger i = 0; i < columnIndex; ++i) column(i, 0) = (*this)(columnIndex, i);
  for (UnsignedInteger i = columnIndex; i < nbRows_; ++i) column(i, 0) = (*this)(i, columnIndex);
  return column;
}


/* MatrixImplementation addition (must have the same dimensions) */
MatrixImplementation MatrixImplementation::operator+ (const MatrixImplementation & matrix) const
{
  if ((nbRows_ != matrix.nbRows_ ) || (nbColumns_ != matrix.nbColumns_ )) throw InvalidDimensionException(HERE) << "Cannot add matrices with incompatible dimensions";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::Axpy(1.0, data_, matrix.data_), nbRows_, nbColumns_);
}

/* In-place MatrixImplementation addition (must have the same dimensions) */
MatrixImplementation & MatrixImplementation::operator+= (const MatrixImplementation & matrix)
{
  if ((nbRows_ != matrix.nbRows_ ) || (nbColumns_ != matrix.nbColumns_ )) throw InvalidDimensionException(HERE) << "Cannot add matrices with incompatible dimensions";
  // Write back in place to preserve view sharing
  const DataContainer result(AlgebraEngine::Axpy(1.0, matrix.data_, data_));
  std::copy(result.data(), result.data() + nbRows_ * nbColumns_, data_.data());
  return *this;
}

/* MatrixImplementation subtraction (must have the same dimensions) */
MatrixImplementation MatrixImplementation::operator- (const MatrixImplementation & matrix) const
{
  if ((nbRows_ != matrix.nbRows_ ) || (nbColumns_ != matrix.nbColumns_ )) throw InvalidDimensionException(HERE) << "Cannot subtract matrices with incompatible dimensions";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::Axpy(-1.0, matrix.data_, data_), nbRows_, nbColumns_);
}

/* In-place MatrixImplementation subtraction (must have the same dimensions) */
MatrixImplementation & MatrixImplementation::operator-= (const MatrixImplementation & matrix)
{
  if ((nbRows_ != matrix.nbRows_ ) || (nbColumns_ != matrix.nbColumns_ )) throw InvalidDimensionException(HERE) << "Cannot subtract matrices with incompatible dimensions";
  // Write back in place to preserve view sharing
  const DataContainer result(AlgebraEngine::Axpy(-1.0, matrix.data_, data_));
  std::copy(result.data(), result.data() + nbRows_ * nbColumns_, data_.data());
  return *this;
}

/* MatrixImplementation multiplications (must have consistent dimensions) */
MatrixImplementation MatrixImplementation::genProd (const MatrixImplementation & matrix,
    const Bool transposeLeft,
    const Bool transposeRight) const
{
  // Multiply an mxk matrix op(A) by a kxn matrix op(B),
  // where op(A) == A if transposeLeft == false, op(A) == A^t else
  // and op(B) == B if transposeRight == false, op(B) == B^t else
  int m(transposeLeft ? nbColumns_ : nbRows_);
  int k(transposeLeft ? nbRows_ : nbColumns_);
  int l(transposeRight ? matrix.nbColumns_ : matrix.nbRows_);
  int n(transposeRight ? matrix.nbRows_ : matrix.nbColumns_);
  if (k != l) throw InvalidDimensionException(HERE) << "Invalid dimensions in matrix/matrix product left="
        << nbRows_ << "x" << nbColumns_
        << " right=" << matrix.nbRows_ << "x"
        << matrix.nbColumns_ << ", left is transposed=" << (transposeLeft ? "true" : "false") << ", right is transposed=" << (transposeRight ? "true" : "false");

  MatrixImplementation mult(m, n);
  if ((m == 0) || (n == 0) || (k == 0)) return mult;
  if (transposeLeft || transposeRight)
  {
    // The engine has no transpose flags: materialize the transposed operands
    const DataContainer left(transposeLeft ? AlgebraEngine::Transpose(data_) : data_);
    const DataContainer right(transposeRight ? AlgebraEngine::Transpose(matrix.data_) : matrix.data_);
    return MatrixImplementation::FromDataContainer(AlgebraEngine::MatrixProduct(left, right), m, n);
  }
  return MatrixImplementation::FromDataContainer(AlgebraEngine::MatrixProduct(data_, matrix.data_), m, n);
}

MatrixImplementation MatrixImplementation::symProd (const MatrixImplementation & matrix,
    const char symSide) const
{
  const MatrixImplementation & left = (symSide == 'L') ? *this : matrix;
  const MatrixImplementation & right = (symSide == 'L') ? matrix : *this;

  if (left.nbColumns_ != right.nbRows_) throw InvalidDimensionException(HERE) << "Invalid dimensions in matrix/matrix product"
        << " left=" << left.nbRows_ << "x" << left.nbColumns_
        << " right=" << right.nbRows_ << "x" << right.nbColumns_;

  MatrixImplementation mult(left.nbRows_, right.nbColumns_);
  if ((left.nbRows_ == 0) || (left.nbColumns_ == 0) || (right.nbRows_ == 0) || (right.nbColumns_ == 0)) return mult;

  char side = symSide;
  char uplo = 'L';
  int m = left.nbRows_;
  int n = right.nbColumns_;
  int lda = nbRows_;
  int ldb = matrix.nbRows_;
  double alpha = 1.0;
  double beta = 0.0;
  int lside = 1;
  int luplo = 1;
  dsymm_(&side, &uplo, &m, &n, &alpha, const_cast<double*>(data()), &lda, const_cast<double*>(matrix.data()), &ldb, &beta, &mult[0], &m, &lside, &luplo);
  return mult;
}

/* Multiplications with a Point (must have consistent dimensions) */
Point MatrixImplementation::genVectProd (const Point & pt, const Bool transposed) const
{
  int k = transposed ? nbRows_ : nbColumns_;
  if (k != (int)pt.getDimension()) throw InvalidDimensionException(HERE) << "Invalid dimension in matrix/vector product: columns=" << k << " / vector dimension=" << pt.getDimension() << ".";

  int l = transposed ? nbColumns_ : nbRows_;
  Point prod(l);
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return prod;
  if (transposed)
  {
    // The engine has no transpose flag: materialize the transposed matrix
    const DataContainer transposedMatrix(AlgebraEngine::Transpose(data_));
    return Point::FromDataContainer(AlgebraEngine::MatrixPointProduct(transposedMatrix, pt.toDataContainer()));
  }
  return Point::FromDataContainer(AlgebraEngine::MatrixPointProduct(data_, pt.toDataContainer()));
}

/* Multiplications with a SampleImplementation (must have consistent dimensions)
   If side=='L', we compute this * S, otherwise we compute S * this */
Sample MatrixImplementation::genSampleProd (const Sample & sample, const Bool transposeMatrix, const Bool transposeSample, const char side) const
{
  // Sample and matrices are stored in reverse order, thus instead of computing
  // P = this * S, we compute P^T = S^T * this^T and S^T has a column-major order
  // as expected by dgemm.
  // Likewise when side is 'R', we compute P^T = this^T * S^T instead of P = S * this.
  const UnsignedInteger matrixRows(transposeMatrix ? nbColumns_ : nbRows_);
  const UnsignedInteger matrixColumns(transposeMatrix ? nbRows_ : nbColumns_);
  const UnsignedInteger sampleRows(transposeSample ? sample.getDimension() : sample.getSize());
  const UnsignedInteger sampleColumns(transposeSample ? sample.getSize() : sample.getDimension());
  if (side == 'L' && matrixColumns != sampleRows) throw InvalidDimensionException(HERE) << "Invalid dimension in matrix*sample product: columns=" << matrixColumns << " / sample rows=" << sampleRows << ".";
  if (side == 'R' && matrixRows != sampleColumns) throw InvalidDimensionException(HERE) << "Invalid dimension in sample*matrix product: rows=" << matrixRows << " / sample columns=" << sampleColumns << ".";

  const UnsignedInteger prodRows(side == 'L' ? matrixRows : sampleRows);
  const UnsignedInteger prodColumns(side == 'L' ? sampleColumns : matrixColumns);
  Sample prod(prodRows, prodColumns);
  if (nbRows_ == 0 || nbColumns_ == 0) return prod;
  // The engine works column-major: stage both operands column-major,
  // multiply, then convert back to the row-major Sample layout
  DataContainer sampleColMajor(sample.getSize(), sample.getDimension(), 0.0, DataContainer::COLUMN_MAJOR);
  for (UnsignedInteger i = 0; i < sample.getSize(); ++i)
    for (UnsignedInteger j = 0; j < sample.getDimension(); ++j) sampleColMajor(i, j) = sample(i, j);
  const DataContainer transposedSample(AlgebraEngine::Transpose(sampleColMajor));
  const DataContainer transposedMatrix(AlgebraEngine::Transpose(data_));
  DataContainer colMajorProd;
  if (side == 'L')
  {
    // P = opM(this) * opS(sample), stored column-major like prod is row-major
    const DataContainer & left = transposeMatrix ? transposedMatrix : data_;
    const DataContainer & right = transposeSample ? transposedSample : sampleColMajor;
    colMajorProd = AlgebraEngine::MatrixProduct(left, right);
    for (UnsignedInteger i = 0; i < prodRows; ++i)
      for (UnsignedInteger j = 0; j < prodColumns; ++j) prod(i, j) = colMajorProd(i, j);
  }
  else
  {
    // P^T = opM(this) * opS(sample): the matrix operand comes first,
    // and the result is transposed back on the way out
    const DataContainer & left = transposeMatrix ? data_ : transposedMatrix;
    const DataContainer & right = transposeSample ? sampleColMajor : transposedSample;
    colMajorProd = AlgebraEngine::MatrixProduct(left, right);
    for (UnsignedInteger i = 0; i < prodRows; ++i)
      for (UnsignedInteger j = 0; j < prodColumns; ++j) prod(i, j) = colMajorProd(j, i);
  }

  return prod;
}

Point MatrixImplementation::symVectProd (const Point & pt) const
{
  if (nbColumns_ != pt.getDimension() ) throw InvalidDimensionException(HERE) << "Invalid dimension in matrix/vector product";

  Point prod(nbRows_);
  // In this case, nbRows_ == nbColumns_
  if (nbRows_ == 0) return prod;
  return Point::FromDataContainer(AlgebraEngine::SymMatrixPointProduct(data_, pt.toDataContainer()));
}

/* Gram matrix. If transpose == true, compute M^T.M, else M.M^T. */
MatrixImplementation MatrixImplementation::computeGram (const Bool transposed) const
{
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return MatrixImplementation(0, 0);
  const UnsignedInteger n = transposed ? nbColumns_ : nbRows_;
  // The historical convention is a lower-only result (upper left to zeros,
  // healed lazily by symmetrize-on-access); restore it explicitly so raw
  // readers observe exactly the historical storage
  MatrixImplementation gram = MatrixImplementation::FromDataContainer(AlgebraEngine::ComputeGram(data_, transposed), n, n);
  gram.triangularize(true);
  return gram;
}

/* Multiplication by a Scalar */
MatrixImplementation MatrixImplementation::operator* (const Scalar s) const
{
  if (s == 0.0) return MatrixImplementation(nbRows_, nbColumns_);
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return *this;
  return MatrixImplementation::FromDataContainer(AlgebraEngine::Scale(data_, s), nbRows_, nbColumns_);
}

/* In-place Multiplication by a Scalar */
MatrixImplementation & MatrixImplementation::operator*= (const Scalar s)
{
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return *this;
  // Write back in place to preserve view sharing
  const DataContainer result(AlgebraEngine::Scale(data_, s));
  std::copy(result.data(), result.data() + nbRows_ * nbColumns_, data_.data());
  return *this;
}

/* Division by a Scalar*/
MatrixImplementation MatrixImplementation::operator/ (const Scalar s) const
{
  if (!(s < 0.0 || s > 0.0)) throw InvalidArgumentException(HERE) << "Trying to divide matrix by 0";
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return *this;
  return MatrixImplementation::FromDataContainer(AlgebraEngine::Scale(data_, 1.0 / s), nbRows_, nbColumns_);
}

/* In-place division by a Scalar */
MatrixImplementation & MatrixImplementation::operator/= (const Scalar s)
{
  if (!(s < 0.0 || s > 0.0)) throw InvalidArgumentException(HERE) << "Trying to divide matrix by 0 in place";
  if ((nbRows_ == 0) || (nbColumns_ == 0)) return *this;
  // Write back in place to preserve view sharing
  const DataContainer result(AlgebraEngine::Scale(data_, 1.0 / s));
  std::copy(result.data(), result.data() + nbRows_ * nbColumns_, data_.data());
  return *this;
}

MatrixImplementation MatrixImplementation::triangularProd(const MatrixImplementation & matrix,
    const char triangularSide,
    const char upperLower) const
{
  if (nbColumns_ != matrix.nbRows_) throw InvalidDimensionException(HERE) << "Invalid dimensions in matrix/matrix product left="
        << nbRows_ << "x" << nbColumns_
        << " right=" << matrix.nbRows_ << "x"
        << matrix.nbColumns_;

  MatrixImplementation mult(matrix);
  if ((nbRows_ == 0) || (nbColumns_ == 0) || (matrix.nbColumns_ == 0)) return mult;
  return MatrixImplementation::FromDataContainer(AlgebraEngine::TriangularProd(data_, matrix.data_, triangularSide, upperLower), nbRows_, matrix.nbColumns_);
}

/* Integer power, general matrix */
MatrixImplementation MatrixImplementation::genPower(const UnsignedInteger n) const
{
  Bool first = true;
  UnsignedInteger exponent = n;
  MatrixImplementation y;
  MatrixImplementation z(*this);
  while (exponent > 0)
  {
    // t is the right bit of exponent
    const UnsignedInteger t = exponent % 2;
    // remove last bit from exponent
    exponent /= 2;
    // if right bit is 1
    if (t != 0)
    {
      // if it is the rightmost bit equals to 1
      if (first)
      {
        first = false;
        y = z;
      }
      else y = y.genProd(z);
      // if no more bit to consider
      if (exponent == 0) return y;
    }
    // Square the contribution
    z = z.genProd(z);
  }
  return y;
}

/* Integer power, symmetric matrix */
MatrixImplementation MatrixImplementation::symPower(const UnsignedInteger n) const
{
  Bool first = true;
  UnsignedInteger exponent = n;
  MatrixImplementation y;
  MatrixImplementation z(*this);
  while (exponent > 0)
  {
    // t is the right bit of exponent
    const UnsignedInteger t = exponent % 2;
    // remove last bit from exponent
    exponent /= 2;
    // if right bit is 1
    if (t != 0)
    {
      // if it is the rightmost bit equals to 1
      if (first)
      {
        first = false;
        y = z;
      }
      else y = y.symProd(z, 'L');
      // if no more bit to consider
      if (exponent == 0) return y;
    }
    // Square the contribution
    z = z.symProd(z, 'L');
  }
  return y;
}

/* Empty returns true if there is no element in the MatrixImplementation */
Bool MatrixImplementation::isEmpty() const
{
  return ((nbRows_ == 0)  || (nbColumns_ == 0));
}

/* Returns true if triangular lower or upper */
Bool MatrixImplementation::isTriangular(Bool lower) const
{
  if ( nbRows_ == nbColumns_ )
  {
    for ( UnsignedInteger j = 1; j < nbColumns_; ++ j )
      for ( UnsignedInteger i = 0; i < j; ++ i )
        if ( std::abs( (*this)[lower ?  convertPosition(i, j) : convertPosition(j, i)] ) > 0. )
          return false;
    return true;
  }
  else
    return false;
}

/* Comparison operator */
Bool MatrixImplementation::operator == (const MatrixImplementation & other) const
{
  Bool equality = true;
  if (this != &other)
  {
    equality = (nbRows_ == other.nbRows_ && nbColumns_ == other.nbColumns_ && std::equal(begin(), end(), other.begin()));
  }
  return equality;
}


Bool MatrixImplementation::isSymmetric() const
{
  const Scalar epsilon = ResourceMap::GetAsScalar("Matrix-SymmetryThreshold");
  if ( nbRows_ == nbColumns_ )
  {
    for ( UnsignedInteger i = 1; i < nbRows_; ++ i )
      for ( UnsignedInteger j = 0; j < i; ++ j )
        if ( std::abs(this->operator[](convertPosition(i, j)) - operator[](convertPosition(j, i))) > epsilon)
          return false;
    return true;
  }
  else
    return false;
}


/* Copy the lower triangle into the upper one, used by symmetric matrices */
void MatrixImplementation::symmetrize() const
{
  MatrixImplementation *refThis(const_cast<MatrixImplementation *>(this));
  // Loop over the upper triangle
  for (UnsignedInteger j = 0; j < nbColumns_; ++j)
    for (UnsignedInteger i = 0; i < j; ++i)
      refThis->operator[](convertPosition(i, j)) = operator[](convertPosition(j, i));
}

/* Fill the relevant triangle with zero */
void MatrixImplementation::triangularize(const Bool isLowerTriangular) const
{
  MatrixImplementation *refThis(const_cast<MatrixImplementation *>(this));
  if (isLowerTriangular)
  {
    for (UnsignedInteger j = 0; j < nbColumns_; ++j)
      for (UnsignedInteger i = 0; i < j; ++i)
        refThis->operator[](convertPosition(i, j)) = 0.0;
  }
  else
  {
    for (UnsignedInteger j = 0; j < nbColumns_; ++j)
      for (UnsignedInteger i = j + 1; i < nbRows_; ++i)
        refThis->operator[](convertPosition(i, j)) = 0.0;
  }
}

/* Check if the matrix values belong to (-1;1) */
Bool MatrixImplementation::hasUnitRange() const
{
  Bool unitRange = true;
  for (UnsignedInteger i = 0; i < nbRows_; ++i)
    for (UnsignedInteger j = 0; j < nbColumns_; ++j)
    {
      if (std::abs(this->operator[](convertPosition(i, j))) > 1.0)
      {
        unitRange = false;
        break;
      }
    }
  return unitRange;
}

/* Set small elements to zero */
MatrixImplementation MatrixImplementation::clean(const Scalar threshold) const
{
  // Nothing to do for nonpositive threshold
  if (threshold <= 0.0) return *this;
  MatrixImplementation result(nbRows_, nbColumns_);
  for (UnsignedInteger j = 0; j < nbColumns_; ++j)
    for (UnsignedInteger i = 0; i < nbRows_; ++i)
    {
      const Scalar value = (*this)(i, j);
      // Things are done this way to prevent spurious -0.0
      if (std::abs(value) < 0.5 * threshold) result(i, j) = 0.0;
      else result(i, j) = threshold * round(value / threshold);
    }
  return result;
}

/* Set small elements to zero */
MatrixImplementation MatrixImplementation::cleanSym(const Scalar threshold) const
{
  symmetrize();
  return clean(threshold);
}

/* Resolution of a linear system : rectangular matrix
 * MX = b, M is an mxn matrix, b is an mxq matrix and
 * X is an nxq matrix */
MatrixImplementation MatrixImplementation::solveLinearSystemRectInPlace(const MatrixImplementation & b)
{
  if (nbRows_ != b.nbRows_) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  int m = nbRows_;
  int n = nbColumns_;
  // B is an extended copy of b, it must be large enough to store the solution, see LAPACK documentation
  int p = std::max(m, n);
  int q = b.nbColumns_;
  MatrixImplementation B(p, q);
  for(UnsignedInteger j = 0; j < static_cast<UnsignedInteger>(q); ++j)
    std::copy(b.begin() + j * m, b.begin() + j * m + m, B.begin() + j * p);
  int nrhs = q;
  int lwork = -1;
  double lwork_d = -1.;
  int info = -1;
  std::vector<int> jpiv(n);
  double rcond = ResourceMap::GetAsScalar("Matrix-DefaultSmallPivot");
  int rank = -1;

  dgelsy_(&m, &n, &nrhs, &(*this)[0], &m, &B[0], &p, &jpiv[0], &rcond, &rank, &lwork_d, &lwork, &info);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dgelsy_(&m, &n, &nrhs, &(*this)[0], &m, &B[0], &p, &jpiv[0], &rcond, &rank, &work[0], &lwork, &info);

  MatrixImplementation result(n, q);
  for(UnsignedInteger j = 0; j < static_cast<UnsignedInteger>(q); ++j)
    std::copy(&B(0, j), &B(0, j) + n, &result(0, j));
  return result;
}

MatrixImplementation MatrixImplementation::solveLinearSystemRect(const MatrixImplementation & b) const
{
  if (nbRows_ != b.nbRows_) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::SolveLinearSystemRectangular(data_, b.data_, ResourceMap::GetAsScalar("Matrix-DefaultSmallPivot")), nbColumns_, b.nbColumns_);
}

/* Resolution of a linear system : rectangular matrix
 * Mx = b, M is an mxn matrix, b is an m-dimensional
 * vector and x is an n-dimensional vector */
Point MatrixImplementation::solveLinearSystemRectInPlace(const Point & b)
{
  const UnsignedInteger m = b.getDimension();
  if (nbRows_ != m) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << m << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  // Solve the matrix linear system
  MatrixImplementation B(m, 1, b.begin(), b.end());
  const MatrixImplementation x(solveLinearSystemRectInPlace(B));
  return Point(x.begin(), x.end());
}

Point MatrixImplementation::solveLinearSystemRect(const Point & b) const
{
  MatrixImplementation A(*this);
  return A.solveLinearSystemRectInPlace(b);
}

/* Resolution of a linear system : triangular matrix */
MatrixImplementation MatrixImplementation::solveLinearSystemTriInPlace (const MatrixImplementation & b,
    const Bool lower,
    const Bool transposed)
{
  if (nbRows_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";

  // We must copy the right-hand side because it will be overwritten by the operation
  MatrixImplementation B(b);
  // side tells if we solve M.X = alpha.B or X.M = alpha.B
  char side = 'L';
  int lside = 1;
  // M must be triangular. uplo tells if it is upper or lower triangular
  char uplo = lower ? 'L' : 'U';
  int luplo = 1;
  // transa tells if M is transposed or not
  char transa = transposed ? 'T' : 'N';
  int ltransa = 1;
  // diag tells if M is unit diagonal or not
  char diag = 'N';
  int ldiag = 1;
  // the row dimension of M
  int m = B.nbRows_;
  // the column dimension of M
  int n = B.nbColumns_;
  // we solve the case alpha=1
  double alpha = 1.0;
  // leading dimension of M
  int lda = nbRows_;
  // leading dimension of B
  int ldb = b.nbRows_;
  dtrsm_(&side, &uplo, &transa, &diag, &m, &n, &alpha, const_cast<double*>(&((*this)[0])), &lda, const_cast<double*>(&(B[0])), &ldb, &lside, &luplo, &ltransa, &ldiag);
  return B;
}

MatrixImplementation MatrixImplementation::solveLinearSystemTri(const MatrixImplementation & b,
    const Bool lower,
    const Bool transposed) const
{
  if (nbRows_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::SolveLinearSystemTriangular(data_, b.data_, lower, transposed), b.nbRows_, b.nbColumns_);
}

/* Resolution of a linear system : triangular matrix */
Point MatrixImplementation::solveLinearSystemTriInPlace(const Point & b,
    const Bool lower,
    const Bool transposed)
{
  const UnsignedInteger m = b.getDimension();
  if (nbRows_ != m) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << m << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  MatrixImplementation B(m, 1, b.begin(), b.end());
  const MatrixImplementation x(solveLinearSystemTriInPlace(B, lower, transposed));
  return Point(x.begin(), x.end());
}

Point MatrixImplementation::solveLinearSystemTri(const Point & b,
    const Bool lower,
    const Bool transposed) const
{
  const UnsignedInteger m = b.getDimension();
  if (nbRows_ != m) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << m << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  return Point::FromDataContainer(AlgebraEngine::SolveLinearSystemTriangular(data_, b.toDataContainer(), lower, transposed));
}

/* Resolution of a linear system : square matrix */
MatrixImplementation MatrixImplementation::solveLinearSystemSquareInPlace(const MatrixImplementation & b)
{
  if (nbColumns_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";

  // We must copy the right-hand side because it will be overwritten by the operation
  MatrixImplementation B(b);
  int m = nbRows_;
  int nrhs = B.nbColumns_;
  int info;
  std::vector<int> ipiv(m);
  dgesv_(&m, &nrhs, &(*this)[0], &m, &ipiv[0], &B[0], &m, &info);
  if (info != 0) throw NotDefinedException(HERE) << "Error: the matrix is singular.";
  return B;
}

MatrixImplementation MatrixImplementation::solveLinearSystemSquare(const MatrixImplementation & b) const
{
  if (nbColumns_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::SolveLinearSystem(data_, b.data_), nbRows_, b.nbColumns_);
}

/* Square matrix inverse */
MatrixImplementation MatrixImplementation::inverseSquare() const
{
  if (nbColumns_ != nbRows_ ) throw InvalidDimensionException(HERE) << "The matrix has " << nbRows_ << " and " << nbColumns_ << ", expected a square matrix.";
  MatrixImplementation identity(nbRows_, nbColumns_);
  for(UnsignedInteger i = 0; i < nbRows_; ++i)
    identity(i, i) = 1.0;
  MatrixImplementation A(*this);
  const MatrixImplementation inverseMatrix(A.solveLinearSystemSquareInPlace(identity));
  return inverseMatrix;
}

/* Symmetric matrix inverse */
MatrixImplementation MatrixImplementation::inverseSym() const
{
  if (nbColumns_ != nbRows_ ) throw InvalidDimensionException(HERE) << "The matrix has " << nbRows_ << " and " << nbColumns_ << ", expected a square matrix.";
  MatrixImplementation identity(nbRows_, nbColumns_);
  for(UnsignedInteger i = 0; i < nbRows_; ++i)
    identity(i, i) = 1.0;
  MatrixImplementation A(*this);
  const MatrixImplementation inverseMatrix(A.solveLinearSystemSymInPlace(identity));
  return inverseMatrix;
}

/* Resolution of a linear system : square matrix */
Point MatrixImplementation::solveLinearSystemSquareInPlace(const Point & b)
{
  const UnsignedInteger m = b.getDimension();
  if (nbRows_ != m) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << m << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  MatrixImplementation B(m, 1, b.begin(), b.end());
  const MatrixImplementation x(solveLinearSystemSquareInPlace(B));
  return Point(x.begin(), x.end());
}

Point MatrixImplementation::solveLinearSystemSquare(const Point & b) const
{
  const UnsignedInteger m = b.getDimension();
  if (nbRows_ != m) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << m << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  return Point::FromDataContainer(AlgebraEngine::SolveLinearSystem(data_, b.toDataContainer()));
}

/* Resolution of a linear system : symmetric matrix */
MatrixImplementation MatrixImplementation::solveLinearSystemSymInPlace(const MatrixImplementation & b)
{
  if (nbColumns_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";

  char uplo = 'L';
  // We must copy the right-hand side as it will be overwritten by the operation
  MatrixImplementation B(b);
  int n = nbRows_;
  int nrhs = B.nbColumns_;
  int lwork = -1;
  double lwork_d = -1.;
  int info = -1;
  std::vector<int> ipiv(n);
  int luplo = 1;

  dsysv_(&uplo, &n, &nrhs, &(*this)[0], &n, &ipiv[0], &B[0], &n, &lwork_d, &lwork, &info, &luplo);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dsysv_(&uplo, &n, &nrhs, &(*this)[0], &n, &ipiv[0], &B[0], &n, &work[0], &lwork, &info, &luplo);

  if (info != 0) throw NotDefinedException(HERE) << "Error: the matrix is singular.";
  return B;
}

MatrixImplementation MatrixImplementation::solveLinearSystemSym(const MatrixImplementation & b) const
{
  if (nbColumns_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::SolveLinearSystemSymmetric(data_, b.data_), nbRows_, b.nbColumns_);
}

/* Resolution of a linear system : symmetric matrix */
Point MatrixImplementation::solveLinearSystemSymInPlace(const Point & b)
{
  const UnsignedInteger dimension = b.getDimension();
  if (nbRows_ != dimension) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << dimension << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  MatrixImplementation B(dimension, 1, b.begin(), b.end());
  const MatrixImplementation x(solveLinearSystemSymInPlace(B));
  return Point(x.begin(), x.end());
}

Point MatrixImplementation::solveLinearSystemSym(const Point & b) const
{
  MatrixImplementation A(*this);
  return A.solveLinearSystemSymInPlace(b);
}

/* Resolution of a linear system : covariance matrix */
MatrixImplementation MatrixImplementation::solveLinearSystemCovInPlace(const MatrixImplementation & b)
{
  if (nbRows_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";

  char uplo = 'L';
  // We must copy the right-hand side as it will be overwritten by the operation
  MatrixImplementation B(b);
  int n = nbRows_;
  int nrhs = B.nbColumns_;
  int info;
  int luplo = 1;
  dposv_(&uplo, &n, &nrhs, &(*this)[0], &n, &B[0], &n, &info, &luplo);
  if (info != 0) throw NotDefinedException(HERE) << "Error: the matrix is singular.";
  return B;
}

MatrixImplementation MatrixImplementation::solveLinearSystemCov(const MatrixImplementation & b) const
{
  if (nbRows_ != b.nbRows_ ) throw InvalidDimensionException(HERE) << "The right-hand side has row dimension=" << b.nbRows_ << ", expected " << nbRows_;
  if (!(nbRows_ > 0 && nbColumns_ > 0 && b.nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix or empty right-hand side";
  return MatrixImplementation::FromDataContainer(AlgebraEngine::SolveLinearSystemSPD(data_, b.data_), nbRows_, b.nbColumns_);
}

/* Resolution of a linear system : symmetric matrix */
Point MatrixImplementation::solveLinearSystemCovInPlace(const Point & b)
{
  const UnsignedInteger dimension = b.getDimension();
  if (nbRows_ != dimension) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << dimension << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  MatrixImplementation B(dimension, 1, b.begin(), b.end());
  const MatrixImplementation x(solveLinearSystemCovInPlace(B));
  return Point(x.begin(), x.end());
}

Point MatrixImplementation::solveLinearSystemCov(const Point & b) const
{
  const UnsignedInteger dimension = b.getDimension();
  if (nbRows_ != dimension) throw InvalidDimensionException(HERE) << "The right-hand side dimension is " << dimension << ", expected " << nbRows_;
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Cannot solve a linear system with empty matrix";
  return Point::FromDataContainer(AlgebraEngine::SolveLinearSystemSPD(data_, b.toDataContainer()));
}

/* Compute determinant */
Scalar MatrixImplementation::computeLogAbsoluteDeterminant(Scalar & sign) const
{
  if (!(nbRows_ > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the determinant of an empty matrix";
  return AlgebraEngine::ComputeLogAbsoluteDeterminant(data_, sign);
}

Scalar MatrixImplementation::computeLogAbsoluteDeterminantInPlace(Scalar & sign)
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the determinant of an empty matrix";
  Scalar logAbsoluteDeterminant = 0.0;
  sign = 1.0;
  if (n <= 2)
  {
    Scalar value = 0.0;
    if (n == 1) value = (*this)(0, 0);
    else value = (*this)(0, 0) * (*this)(1, 1) - (*this)(0, 1) * (*this)(1, 0);
    if (value == 0.0)
    {
      sign = 0.0;
      logAbsoluteDeterminant = SpecFunc::LowestScalar;
    }
    else
    {
      sign = (value > 0.0 ? 1.0 : -1.0);
      logAbsoluteDeterminant = log(std::abs(value));
    }
  } // n <= 2
  else
  {
    std::vector<int> ipiv (n);
    int info = -1;

    // LU Factorization with LAPACK
    dgetrf_(&n, &n, &(*this)[0], &n, &ipiv[0], &info);
    if (info > 0) return SpecFunc::LowestScalar;
    // Determinant computation
    for (UnsignedInteger i = 0; i < ipiv.size(); ++i)
    {
      const Scalar pivot = (*this)[i * (ipiv.size() + 1)];
      if (std::abs(pivot) == 0.0)
      {
        logAbsoluteDeterminant = SpecFunc::LowestScalar;
        sign = 0.0;
      }
      else
      {
        logAbsoluteDeterminant += log(std::abs(pivot));
      }
      if (pivot < 0.0) sign = -sign;
      if (ipiv[i] != int(i + 1)) sign = -sign;
    }
  } // n > 2
  return logAbsoluteDeterminant;
}

/* Compute determinant */
Scalar MatrixImplementation::computeDeterminant() const
{
  if (!(nbRows_ > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the determinant of an empty matrix";
  if (nbRows_ == 1) return (*this)(0, 0);
  if (nbRows_ == 2) return (*this)(0, 0) * (*this)(1, 1) - (*this)(0, 1) * (*this)(1, 0);
  Scalar sign = 0.0;
  const Scalar logAbsoluteDeterminant = AlgebraEngine::ComputeLogAbsoluteDeterminant(data_, sign);
  if (logAbsoluteDeterminant <= SpecFunc::LowestScalar) return 0.0;
  return sign * exp(logAbsoluteDeterminant);
}

Scalar MatrixImplementation::computeDeterminantInPlace()
{
  if (nbRows_ == 1) return (*this)(0, 0);
  if (nbRows_ == 2) return (*this)(0, 0) * (*this)(1, 1) - (*this)(0, 1) * (*this)(1, 0);
  Scalar sign = 0.0;
  const Scalar logAbsoluteDeterminant = computeLogAbsoluteDeterminantInPlace(sign);
  if (logAbsoluteDeterminant <= SpecFunc::LowestScalar) return 0.0;
  return sign * exp(logAbsoluteDeterminant);
}

/* Compute determinant for a symmetric matrix */
Scalar MatrixImplementation::computeLogAbsoluteDeterminantSym(Scalar & sign) const
{
  MatrixImplementation A(*this);
  A.symmetrize();
  return A.computeLogAbsoluteDeterminant(sign);
}

Scalar MatrixImplementation::computeLogAbsoluteDeterminantSymInPlace(Scalar & sign)
{
  symmetrize();
  return computeLogAbsoluteDeterminantInPlace(sign);
}

/* Compute determinant for a symmetric matrix */
Scalar MatrixImplementation::computeDeterminantSym() const
{
  MatrixImplementation A(*this);
  A.symmetrize();
  return A.computeDeterminant();
}


Scalar MatrixImplementation::computeDeterminantSymInPlace()
{
  if (nbRows_ == 1) return (*this)(0, 0);
  if (nbRows_ == 2) return (*this)(0, 0) * (*this)(1, 1) - (*this)(1, 0) * (*this)(1, 0);
  Scalar sign = 0.0;
  const Scalar logAbsoluteDeterminant = computeLogAbsoluteDeterminantSymInPlace(sign);
  if (logAbsoluteDeterminant <= SpecFunc::LowestScalar) return 0.0;
  return sign * exp(logAbsoluteDeterminant);
}

/* Compute trace */
Scalar MatrixImplementation::computeTrace() const
{
  return AlgebraEngine::ComputeTrace(data_);
}

/* Compute the eigenvalues of a square matrix */
MatrixImplementation::ComplexCollection MatrixImplementation::computeEigenValuesSquare() const
{
  if (!(nbRows_ > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  const DataContainer eigenValues(AlgebraEngine::ComputeEigenValuesSquare(data_));
  ComplexCollection result(nbRows_);
  for (UnsignedInteger i = 0; i < nbRows_; ++i) result[i] = Complex(eigenValues[2 * i], eigenValues[2 * i + 1]);
  return result;
}

MatrixImplementation::ComplexCollection MatrixImplementation::computeEigenValuesSquareInPlace()
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  char jobvl = 'N';
  char jobvr = 'N';
  Point wr(n, 0.0);
  Point wi(n, 0.0);
  double vl = 0.;
  double vr = 0.;
  int ldvl = 1;
  int ldvr = 1;
  int lwork = -1;
  double lwork_d = -1.;
  int info = -1;
  int ljobvl = 1;
  int ljobvr = 1;

  dgeev_(&jobvl, &jobvr, &n, &(*this)[0], &n, &wr[0], &wi[0], &vl, &ldvl, &vr, &ldvr, &lwork_d, &lwork, &info, &ljobvl, &ljobvr);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dgeev_(&jobvl, &jobvr, &n, &(*this)[0], &n, &wr[0], &wi[0], &vl, &ldvl, &vr, &ldvr, &work[0], &lwork, &info, &ljobvl, &ljobvr);

  if (info != 0) throw InternalException(HERE) << "Error: the QR algorithm failed to converge.";
  ComplexCollection eigenValues(n);
  for (UnsignedInteger i = 0; i < static_cast<UnsignedInteger>(n); ++i) eigenValues[i] = Complex(wr[i], wi[i]);
  return eigenValues;
}

MatrixImplementation::ComplexCollection MatrixImplementation::computeEVSquare(ComplexMatrixImplementation & v) const
{
  MatrixImplementation A(*this);
  return A.computeEVSquareInPlace(v);
}

MatrixImplementation::ComplexCollection MatrixImplementation::computeEVSquareInPlace(ComplexMatrixImplementation & v)
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  char jobvl = 'N';
  char jobvr = 'V';
  Point wr(n, 0.0);
  Point wi(n, 0.0);
  double vl = 0.0;
  MatrixImplementation vr(n, n);
  int ldvl = 1;
  int ldvr = n;
  int lwork = -1;
  double lwork_d = -1.0;
  int info = -1;
  int ljobvl = 1;
  int ljobvr = 1;

  dgeev_(&jobvl, &jobvr, &n, &(*this)[0], &n, &wr[0], &wi[0], &vl, &ldvl, &vr[0], &ldvr, &lwork_d, &lwork, &info, &ljobvl, &ljobvr);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dgeev_(&jobvl, &jobvr, &n, &(*this)[0], &n, &wr[0], &wi[0], &vl, &ldvl, &vr[0], &ldvr, &work[0], &lwork, &info, &ljobvl, &ljobvr);

  // Cast the eigenvalues into OpenTURNS data structures
  ComplexCollection eigenValues(n);
  for (UnsignedInteger i = 0; i < static_cast<UnsignedInteger>(n); ++i)
  {
    eigenValues[i] = Complex(wr[i], wi[i]);
  }
  if (info != 0) throw InternalException(HERE) << "Error: the QR algorithm failed to converge.";
  // Cast the eigenvectors into OpenTURNS data structures
  v = ComplexMatrixImplementation(n, n);
  UnsignedInteger j = 0;
  while (j < static_cast<UnsignedInteger>(n))
  {
    // Real eigenvalue
    if (wi[j] == 0.0)
    {
      for (UnsignedInteger i = 0; i < static_cast<UnsignedInteger>(n); ++i) v(i, j) = vr(i, j);
      ++j;
    }
    // Complex conjugate pair of eigenvalues
    else
    {
      for (UnsignedInteger i = 0; i < static_cast<UnsignedInteger>(n); ++i)
      {
        v(i, j)     = Complex(vr(i, j),  vr(i, j + 1));
        v(i, j + 1) = Complex(vr(i, j), -vr(i, j + 1));
      }
      j += 2;
    }
  } // Conversion of eigenvectors
  return eigenValues;
}

/* Compute the eigenvalues of a symmetric matrix */
Point MatrixImplementation::computeEigenValuesSym() const
{
  if (!(nbRows_ > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  return Point::FromDataContainer(AlgebraEngine::ComputeEigenValuesSymmetric(data_));
}

Point MatrixImplementation::computeEigenValuesSymInPlace()
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  char jobz = 'N';
  char uplo = 'L';
  Point w(n, 0.0);
  int lwork = -1;
  double lwork_d = -1.0;
  int info = -1;
  int ljobz = 1;
  int luplo = 1;

  dsyev_(&jobz, &uplo, &n, &(*this)[0], &n, &w[0], &lwork_d, &lwork, &info, &ljobz, &luplo);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dsyev_(&jobz, &uplo, &n, &(*this)[0], &n, &w[0], &work[0], &lwork, &info, &ljobz, &luplo);

  if (info != 0) throw InternalException(HERE) << "Error: the QR algorithm failed to converge.";
  return w;
}


Point MatrixImplementation::computeEVSym(MatrixImplementation & v) const
{
  MatrixImplementation A(*this);
  return A.computeEVSymInPlace(v);
}

Point MatrixImplementation::computeEVSymInPlace(MatrixImplementation & v)
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the eigenvalues of an empty matrix";
  char jobz = 'V';
  char uplo = 'L';
  Point w(n, 0.0);
  int lwork = -1;
  double lwork_d = -1.0;
  int info = -1;
  int ljobz = 1;
  int luplo = 1;

  dsyev_(&jobz, &uplo, &n, &(*this)[0], &n, &w[0], &lwork_d, &lwork, &info, &ljobz, &luplo);
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  dsyev_(&jobz, &uplo, &n, &(*this)[0], &n, &w[0], &work[0], &lwork, &info, &ljobz, &luplo);

  if (info != 0) throw InternalException(HERE) << "Error: the QR algorithm failed to converge.";
  v = *this;
  return w;
}

/* Compute the largest eigenvalue module using power iterations, square matrix */
Bool MatrixImplementation::computeLargestEigenValueModuleSquare(Scalar & maximumModule,
    const UnsignedInteger maximumIterations,
    const Scalar epsilon) const
{
  const UnsignedInteger dimension = getNbRows();
  Point currentEigenVector(dimension, 1.0);
  Point nextEigenVector(genVectProd(currentEigenVector));
  Scalar nextEigenValue = nextEigenVector.norm();
  if (!std::isfinite(nextEigenValue))
    throw InvalidArgumentException(HERE) << "Cannot compute eigen value due to nan/inf values";
  maximumModule = nextEigenValue / std::sqrt(1.0 * dimension);
  Bool found = false;
  Scalar precision = 0.0;
  for (UnsignedInteger iteration = 0; iteration < maximumIterations && !found; ++iteration)
  {
    LOGDEBUG(OSS() << "(" << iteration << ") maximum module=" << maximumModule);
    currentEigenVector = nextEigenVector / nextEigenValue;
    nextEigenVector = genVectProd(currentEigenVector);
    nextEigenValue = nextEigenVector.norm();
    precision = std::abs(nextEigenValue - maximumModule);
    found = precision <= epsilon * nextEigenValue;
    LOGDEBUG(OSS() << "(" << iteration << ") precision=" << precision << ", relative precision=" << precision / nextEigenValue << ", found=" << found);
    maximumModule = nextEigenValue;
  }
  return found;
}

/* Compute the largest eigenvalue module using power iterations, symmetric matrix */
Bool MatrixImplementation::computeLargestEigenValueModuleSym(Scalar & maximumModule,
    const UnsignedInteger maximumIterations,
    const Scalar epsilon) const
{
  const UnsignedInteger dimension = getNbRows();
  Point currentEigenVector(dimension, 1.0);
  Point nextEigenVector(symVectProd(currentEigenVector));
  Scalar nextEigenValue = nextEigenVector.norm();
  if (!std::isfinite(nextEigenValue))
    throw InvalidArgumentException(HERE) << "Cannot compute eigen value due to nan/inf values";
  if (!(nextEigenValue > 0.0) && (dimension > 0))
  {
    // The starting vector lies in the nullspace: a single power iteration
    // cannot cover all invariant subspaces (eg block-diagonal matrices where
    // the first nonzero basis product misses the dominant block), fall back
    // to the full symmetric eigensolver (eigenvalues are ascending, the zero
    // matrix gives a zero module)
    const Point eigenValues(computeEigenValuesSym());
    maximumModule = std::max(std::abs(eigenValues[0]), std::abs(eigenValues[dimension - 1]));
    return true;
  }
  if (!(nextEigenValue > 0.0))
  {
    // Empty matrix
    maximumModule = 0.0;
    return true;
  }
  maximumModule = nextEigenValue / std::sqrt(1.0 * dimension);
  Bool found = false;
  Scalar precision = 0.0;
  for (UnsignedInteger iteration = 0; iteration < maximumIterations && !found; ++iteration)
  {
    LOGDEBUG(OSS() << "(" << iteration << ") maximum module=" << maximumModule);
    currentEigenVector = nextEigenVector / nextEigenValue;
    nextEigenVector = symVectProd(currentEigenVector);
    nextEigenValue = nextEigenVector.norm();
    precision = std::abs(nextEigenValue - maximumModule);
    found = precision <= epsilon * nextEigenValue;
    LOGDEBUG(OSS() << "(" << iteration << ") precision=" << precision << ", relative precision=" << precision / nextEigenValue << ", found=" << found);
    maximumModule = nextEigenValue;
  }
  return found;
}

/* Compute the singular values of a matrix */
Point MatrixImplementation::computeSingularValues() const
{
  if (!(nbRows_ > 0 && nbColumns_ > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the singular values of an empty matrix";

  // check for nans, cf https://github.com/Reference-LAPACK/lapack/issues/469
  for (UnsignedInteger j = 0; j < getNbColumns(); ++ j)
    for (UnsignedInteger i = 0; i < getNbRows(); ++ i)
      if (!std::isfinite(operator()(i, j)))
        throw InvalidArgumentException(HERE) << "Cannot compute singular values due to nan/inf values";

  return Point::FromDataContainer(AlgebraEngine::ComputeSingularValues(data_));
}

Point MatrixImplementation::computeSingularValuesInPlace()
{
  int m = nbRows_;
  int n = nbColumns_;
  if (!(m > 0 && n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the singular values of an empty matrix";

  // check for nans, cf https://github.com/Reference-LAPACK/lapack/issues/469
  for (UnsignedInteger j = 0; j < getNbColumns(); ++ j)
    for (UnsignedInteger i = 0; i < getNbRows(); ++ i)
      if (!std::isfinite(operator()(i, j)))
        throw InvalidArgumentException(HERE) << "Cannot compute singular values due to nan/inf values";

  char jobz = 'N';
  Point S(std::min(m, n), 0.0);
  Point work(1, 0.0);
  MatrixImplementation u(1, 1);
  int ldu = 1;
  int ldvt = 1;
  MatrixImplementation vT(1, 1);
  int lwork = -1;
  std::vector<int> iwork(8 * std::min(m, n));
  int info = 0;
  int ljobz = 1;

  // First call to compute the optimal work size
  dgesdd_(&jobz, &m, &n, &(*this)[0], &m, &S[0], &u[0], &ldu, &vT[0], &ldvt, &work[0], &lwork, &iwork[0], &info, &ljobz);
  lwork = static_cast<int>(work[0]);
  work = Point(lwork, 0.0);
  // Second call to compute the SVD
  dgesdd_(&jobz, &m, &n, &(*this)[0], &m, &S[0], &u[0], &ldu, &vT[0], &ldvt, &work[0], &lwork, &iwork[0], &info, &ljobz);

  if (info != 0) throw InternalException(HERE) << "Error: the updating process failed.";
  return S;
}

/* Compute the singular values and singular decomposition of a matrix */
Point MatrixImplementation::computeSVD(MatrixImplementation & u,
                                       MatrixImplementation & vT,
                                       const Bool fullSVD) const
{
  DataContainer U, VT, S;
  AlgebraEngine::ComputeSVD(data_, U, S, VT, fullSVD);
  const UnsignedInteger m = nbRows_;
  const UnsignedInteger n = nbColumns_;
  const UnsignedInteger k = std::min(m, n);
  u = MatrixImplementation::FromDataContainer(U, m, fullSVD ? m : k);
  vT = MatrixImplementation::FromDataContainer(VT, fullSVD ? n : k, n);
  Point result(k);
  for (UnsignedInteger i = 0; i < k; ++i) result[i] = S[i];
  return result;
}

Point MatrixImplementation::computeSVDInPlace(MatrixImplementation & u,
    MatrixImplementation & vT,
    const Bool fullSVD)
{
  int m = nbRows_;
  int n = nbColumns_;
  if (!(m > 0 && n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the singular values decomposition of an empty matrix";
  char jobz = (fullSVD ? 'A' : 'S');
  int ldu = m;
  u = MatrixImplementation(m, (fullSVD ? m : std::min(m, n)));
  int ldvt = (fullSVD ? n : std::min(m, n));
  vT = MatrixImplementation((fullSVD ? n : std::min(m, n)), n);
  Point S(std::min(m, n), 0.0);
  Point work = {0.0};
  int lwork = -1;
  std::vector<int> iwork(8 * std::min(m, n));
  int info = 0;
  int ljobz = 1;

  // First call to compute the optimal work size
  dgesdd_(&jobz, &m, &n, &(*this)[0], &m, &S[0], &u[0], &ldu, &vT[0], &ldvt, &work[0], &lwork, &iwork[0], &info, &ljobz);
  lwork = static_cast<int>(work[0]);
  work = Point(lwork, 0.0);
  // Second call to compute the SVD
  dgesdd_(&jobz, &m, &n, &(*this)[0], &m, &S[0], &u[0], &ldu, &vT[0], &ldvt, &work[0], &lwork, &iwork[0], &info, &ljobz);

  if (info != 0) throw InternalException(HERE) << "Error: LAPACK trouble in computing SVD decomposition, return code is " << info;
  return S;
}




/* Check if the matrix is SPD */
Bool MatrixImplementation::isPositiveDefinite() const
{
  if (!(nbRows_ > 0)) throw InvalidDimensionException(HERE) << "Cannot check the definite positiveness of an empty matrix";
  return AlgebraEngine::IsPositiveDefinite(data_);
}

MatrixImplementation::ScalarCollection MatrixImplementation::triangularVectProd(const ScalarCollection & pt,
    const char side,
    const Bool transpose) const
{
  DataContainer x(pt.getSize());
  for (UnsignedInteger i = 0; i < pt.getSize(); ++i) x[i] = pt[i];
  const DataContainer result(AlgebraEngine::TriangularPointProduct(data_, x, side, transpose));
  ScalarCollection values(nbRows_);
  for (UnsignedInteger i = 0; i < nbRows_; ++i) values[i] = result[i];
  return values;
}

Point MatrixImplementation::triangularVectProd(const Point & pt,
    const char side,
    const Bool transpose) const
{
  return triangularVectProd(pt.getCollection(), side, transpose);
}

/* Build the Cholesky factorization of the matrix */
MatrixImplementation MatrixImplementation::computeCholesky() const
{
  MatrixImplementation result = MatrixImplementation::FromDataContainer(AlgebraEngine::ComputeCholesky(data_), nbRows_, nbColumns_);
  result.setName("");
  return result;
}

MatrixImplementation MatrixImplementation::computeCholeskyInPlace()
{
  int n = nbRows_;
  if (!(n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the Cholesky decomposition of an empty matrix";
  int info = 0;
  char uplo = 'L';
  int luplo = 1;

  dpotrf_(&uplo, &n, &(*this)[0], &n, &info, &luplo);
  if (info != 0) throw NotSymmetricDefinitePositiveException(HERE) << "Error: the matrix is not definite positive.";
  // ensure upper triangle is zero
  for (UnsignedInteger j = 1; j < (UnsignedInteger)(n); ++ j)
    std::fill_n(&(*this)(0, j), j, 0.0);
  setName("");
  return *this;
}

MatrixImplementation MatrixImplementation::computeRegularizedCholesky() const
{
  Bool continuationCondition = true;
  Scalar maxEV = -1.0;
  const Scalar startingScaling = ResourceMap::GetAsScalar("Matrix-StartingScaling");
  const Scalar maximalScaling = ResourceMap::GetAsScalar("Matrix-MaximalScaling");
  Scalar cumulatedScaling = 0.0;
  Scalar scaling = startingScaling;
  MatrixImplementation choleskyFactor;
  MatrixImplementation work(*this);
  while (continuationCondition)
  {
    try
    {
      choleskyFactor = work.computeCholeskyInPlace();
      continuationCondition = false;
    }
    // If the factorization failed regularize the matrix
    // Here we use a generic exception as different exceptions may be thrown
    catch (const Exception &)
    {
      // If the largest eigenvalue module has not been computed yet...
      if (maxEV < 0.0)
      {
        const Bool found = computeLargestEigenValueModuleSym(maxEV);
        if (!found) throw InternalException(HERE) << "In MatrixImplementation::computeRegularizedCholesky, could not find largest eigenvalue module up to the desired precision";
        LOGDEBUG(OSS() << "maxEV=" << maxEV);
        if (!(maxEV > 0.0)) throw InvalidArgumentException(HERE) << "In MatrixImplementation::computeRegularizedCholesky, cannot relatively regularize a matrix with zero spectral scale";
        scaling *= maxEV;
      }
      cumulatedScaling += scaling ;
      LOGDEBUG(OSS() << "scaling=" << scaling << ", cumulatedScaling=" << cumulatedScaling);
      // Unroll the regularization to optimize the computation
      work = *this;
      for (UnsignedInteger i = 0; i < work.getDimension(); ++ i)
        work(i, i) += cumulatedScaling;
      scaling *= 2.0;
      continuationCondition = scaling < maxEV * maximalScaling;
    }
  }
  if (maxEV > 0.0 && scaling >= maximalScaling * maxEV)
    throw InvalidArgumentException(HERE) << "In MatrixImplementation::computeRegularizedCholesky, could not compute the Cholesky factor."
                                         << " Scaling up to "  << cumulatedScaling << " was not enough";
  if (cumulatedScaling > 0.0)
    LOGINFO(OSS() <<  "Scaling up to " << cumulatedScaling << " was needed in order to factorize the matrix.");
  return choleskyFactor;
}

/* Update in-place the Cholesky factor L of an SPD matrix M given a rank-one update vv^T, ie L becomes Lnew such that LnewLnew^t = Mnew with Mnew = M + vv^t */
void MatrixImplementation::CholeskyUpdate(MatrixImplementation & cholesky,
    const Point & vector)
{
  UnsignedInteger dimension = cholesky.nbRows_;
  if (dimension != cholesky.nbColumns_) throw InvalidDimensionException(HERE) << "Cannot update a non-square Cholesky factor";
  if (dimension != vector.getDimension()) throw InvalidDimensionException(HERE) << "Incompatible Cholesky factor dimension and vector dimension";
  // Working copy of vector
  Point work(vector);
  int size = dimension;
  int one = 1;
  UnsignedInteger shift = 0;
  // Parameters of the Givens rotation
  double cosI = 0.;
  double sinI = 0.;
  for (UnsignedInteger i = 0; i < dimension - 1; ++i)
  {
    // Generate Givens rotation
    drotg_(&cholesky[shift], &work[i], &cosI, &sinI);
    // Flip rotation if negative diagonal entry
    if (cholesky[shift] < 0.0)
    {
      cholesky[shift] = -cholesky[shift];
      cosI = -cosI;
      sinI = -sinI;
    }
    --size;
    // Perform the rotation
    drot_(&size, &cholesky[shift + 1], &one, &work[i + 1], &one, &cosI, &sinI);
    shift += dimension + 1;
  }
  // Last rotation
  // Generate Givens rotation
  drotg_(&cholesky[shift], &work[dimension - 1], &cosI, &sinI);
  // Flip rotation if negative diagonal entry
  if (cholesky[shift] < 0.0) cholesky[shift] = -cholesky[shift];
}

/* Downdate in-place the Cholesky factor L of an SPD matrix M given a rank-one downdate vv^T, ie L becomes Lnew such that LnewLnew^t = Mnew with Mnew = M - vv^t */
void MatrixImplementation::CholeskyDowndate(MatrixImplementation & cholesky,
    const Point & vector)
{
  UnsignedInteger dimension = cholesky.nbRows_;
  if (dimension != cholesky.nbColumns_) throw InvalidDimensionException(HERE) << "Cannot update a non-square Cholesky factor";
  if (dimension != vector.getDimension()) throw InvalidDimensionException(HERE) << "Incompatible Cholesky factor dimension and vector dimension";
  // Working copy of vector
  Point work(cholesky.solveLinearSystemTri(vector));
  // Parameters of the Givens rotation
  Scalar qs = sqrt(1.0 - work.normSquare());
  Point cosI(dimension);
  Point sinI(dimension);
  for (SignedInteger i = dimension - 1; i >= 0; --i)
  {
    // Generate Givens rotation
    drotg_(&qs, &work[i], &cosI[i], &sinI[i]);
    // Flip rotation if negative diagonal entry
    if (qs < 0.0)
    {
      qs = -qs;
      cosI[i] = -cosI[i];
      sinI[i] = -sinI[i];
    }
  }
  work = Point(dimension, 0.0);
  int size(0);
  int one = 1;
  UnsignedInteger shift = (dimension - 1) * (dimension + 1);
  for (SignedInteger i = dimension - 1; i >= 0; --i)
  {
    ++size;
    // Perform the rotation
    drot_(&size, &work[i], &one, &cholesky[shift], &one, &cosI[i], &sinI[i]);
    if (cholesky[shift] < 0.0)
    {
      qs = -1.0;
      dscal_(&size, &qs, &cholesky[shift], &one);
    }
    shift -= dimension + 1;
  }
}

/* Build the QR factorization of the mxn matrix A
   Case m >= n:
   [R]
   A = [Q1 Q2][0]
   with Q1 a mxn matrix, Q2 a (m-n)xm matrix, R a nxn upper triangular matrix.
   [R]
   If fullQR == true, the matrices [Q1 Q2] and [0] are returned
   Else it is the matrices [Q1] and [R] that are returned.
   Case m < n:
   A = [Q][R1 R2]
   with Q a mxm matrix, R1 a mxm upper triangular matrix, R2 a mx(m-n) matrix.
   If fullQR == true or false, the matrices [Q] and [R1 R2] are returned
*/
MatrixImplementation MatrixImplementation::computeQR(MatrixImplementation & R, const Bool fullQR) const
{
  DataContainer Q, Rdc;
  AlgebraEngine::ComputeQR(data_, Q, Rdc, fullQR);
  const UnsignedInteger m = nbRows_;
  const UnsignedInteger n = nbColumns_;
  const UnsignedInteger k = std::min(m, n);
  const UnsignedInteger p = fullQR ? m : k;
  R = MatrixImplementation::FromDataContainer(Rdc, p, n);
  MatrixImplementation Qmat = MatrixImplementation::FromDataContainer(Q, m, p);
  Qmat.setName("");
  return Qmat;
}

MatrixImplementation MatrixImplementation::computeQRInPlace(MatrixImplementation & R, const Bool fullQR)
{
  int m = nbRows_;
  int n = nbColumns_;
  int lda = nbRows_;

  if (!(m > 0 && n > 0)) throw InvalidDimensionException(HERE) << "Cannot compute the QR decomposition of an empty matrix";
  int k = std::min(m, n);
  Point tau(k);
  int lwork = -1;
  int info = -1;
  double lwork_d = -1.;

  // First call to dgeqrf to get the optimal size for the working space
  dgeqrf_(&m, &n, &(*this)[0], &lda, &tau[0], &lwork_d, &lwork, &info);
  if (info != 0) throw InternalException(HERE) << "Lapack DGEQRF: error code=" << info;
  // Here is the optimal size of the working space
  lwork = static_cast<int>(lwork_d);
  Point work(lwork);
  // Second call to compute the decomposition
  dgeqrf_(&m, &n, &(*this)[0], &lda, &tau[0], &work[0], &lwork, &info);
  if (info != 0) throw InternalException(HERE) << "Lapack DGEQRF: error code=" << info;

  // Rebuild R
  int p(fullQR ? m : k);
  R = MatrixImplementation(p, n);
  for ( UnsignedInteger i = 0; i < static_cast<UnsignedInteger>(k) ; ++ i )
    for ( UnsignedInteger j = i; j < static_cast<UnsignedInteger>(n); ++ j )
      R(i, j) = operator()(i, j);

  // Rebuild Q
  // It is done using the product of the reflectors computed by dgeqrf
  // First call to dorgqr to get the optimal size for the working space
  lwork = -1;
  dorgqr_(&m, &p, &k, &(*this)[0], &lda, &tau[0], &lwork_d, &lwork, &info);
  if (info != 0) throw InternalException(HERE) << "Lapack DORGQR: error code=" << info;
  // Here is the optimal size of the working space
  lwork = static_cast<int>(lwork_d);
  work = Point(lwork);
  // Second call to compute the product of reflectors
  if (fullQR && (m > n))
  {
    // Here we must copy Q into a larger matrix to get the desired mxm Q factor before the call to dorgqr
    resize(m, m);
  }
  dorgqr_(&m, &p, &k, &(*this)[0], &lda, &tau[0], &work[0], &lwork, &info);
  if (m < n)
  {
    // Here we must copy Q into a smaller matrix to get the desired mxm Q factor after the call to dorgqr
    resize(m, m);
  }
  if (info != 0) throw InternalException(HERE) << "Lapack DORGQR: error code=" << info;
  setName("");
  return *this;
}

/* Method save() stores the object through the StorageManager */
void MatrixImplementation::save(Advocate & adv) const
{
  PersistentObject::save(adv);
  // Same layout as the former PersistentCollection<Scalar>: a size attribute
  // followed by the values, so existing studies remain readable.
  adv.saveAttribute("size", getSize());
  AdvocateIterator<Scalar> adv_it(adv);
  const Scalar * pData = data();
  const UnsignedInteger totalSize = getSize();
  for (UnsignedInteger i = 0; i < totalSize; ++i, ++adv_it)
  {
    *adv_it = pData[i];
  }
  adv.saveAttribute( "nbRows_",    nbRows_);
  adv.saveAttribute( "nbColumns_", nbColumns_);
}

/* Method load() reloads the object from the StorageManager */
void MatrixImplementation::load(Advocate & adv)
{
  PersistentObject::load(adv);
  UnsignedInteger size = 0;
  adv.loadAttribute("size", size);
  adv.loadAttribute( "nbRows_",    nbRows_);
  adv.loadAttribute( "nbColumns_", nbColumns_);
  data_ = DataContainer(nbRows_, nbColumns_, 0.0);
  AdvocateIterator<Scalar> adv_it(adv);
  Scalar * pData = data();
  for (UnsignedInteger i = 0; i < size; ++i, ++adv_it)
  {
    pData[i] = adv_it();
  }
}

UnsignedInteger MatrixImplementation::stride(const UnsignedInteger dim) const
{
  UnsignedInteger stride = elementSize();
  if (dim > 0)
    stride *= nbRows_;
  return stride;
}

/* Convert to DataContainer (column-major) */
DataContainer MatrixImplementation::toDataContainer() const
{
  if (nbRows_ == 0 || nbColumns_ == 0) return DataContainer();
  return data_;
}

/* Construct a MatrixImplementation from a DataContainer (column-major) */
MatrixImplementation MatrixImplementation::FromDataContainer(const DataContainer & dc,
    UnsignedInteger nbRows,
    UnsignedInteger nbColumns)
{
  const UnsignedInteger expectedSize = nbRows * nbColumns;
  if (expectedSize == 0) return MatrixImplementation(nbRows, nbColumns);
  if (dc.getSize() * dc.getDimension() != expectedSize)
    throw InvalidArgumentException(HERE)
        << "DataContainer size " << dc.getSize() * dc.getDimension()
        << " does not match matrix dimensions " << nbRows << "x" << nbColumns;
  return MatrixImplementation(nbRows, nbColumns, dc.data(), dc.data() + expectedSize);
}

/* Size in bytes of one element */
UnsignedInteger MatrixImplementation::elementSize() const
{
  return sizeof(Scalar);
}


/** Diagonal extraction */
MatrixImplementation MatrixImplementation::getDiagonal(const SignedInteger k) const
{
  const SignedInteger m = nbRows_;
  const SignedInteger n = nbColumns_;
  if (k >= n) throw OutOfBoundException(HERE) << "One must have k < nbColumns";
  if (-k > m) throw OutOfBoundException(HERE) << "One must have -nbRows < k ";

  /* First step: the size of the diagonal */
  const UnsignedInteger nElt = (k >= 0 ? std::min(m, n - k) : std::min(m + k, n));

  /* Extraction */
  MatrixImplementation diag(nElt, 1);
  UnsignedInteger index = (k >= 0 ? k * m : -k);
  const SignedInteger stride = m + 1;
  for(UnsignedInteger l = 0; l < nElt; ++l)
  {
    diag(l, 0) = (*this)[index];//(l, l + k);
    index += stride;
  }
  return diag;
}

/** Extract diagonal */
Point MatrixImplementation::getDiagonalAsPoint(const SignedInteger k) const
{
  const SignedInteger m = nbRows_;
  const SignedInteger n = nbColumns_;
  if (k >= n)
    throw OutOfBoundException(HERE) << "One must have k < nbColumns";
  if (-k > m)
    throw OutOfBoundException(HERE) << "One must have -nbRows < k ";

  /* First step: the size of the diagonal */
  const UnsignedInteger nElt = (k >= 0 ? std::min(m, n - k) : std::min(m + k, n));

  /* Extraction */
  Point diag(nElt);
  UnsignedInteger index = (k >= 0 ? k * m : -k);
  const SignedInteger stride = m + 1;
  for (UnsignedInteger l = 0; l < nElt; ++l)
  {
    diag[l] = (*this)[index]; //(l, l + k);
    index += stride;
  }
  return diag;
}

/** Fill diagonal with values */
void MatrixImplementation::setDiagonal(const MatrixImplementation &diag, const SignedInteger k)
{
  const SignedInteger m = nbRows_;
  const SignedInteger n = nbColumns_;
  if (k >= n)
    throw OutOfBoundException(HERE) << "One must have k < nbColumns";
  if (-k > m)
    throw OutOfBoundException(HERE) << "One must have -nbRows < k ";
  if ((diag.getNbRows() > 1) && (diag.getNbColumns() > 1))
    throw InvalidDimensionException(HERE) << "Diag matrix must have one dimension equals to 1.";
  /* First step: the size of the diagonal */
  const SignedInteger nElt = (k >= 0 ? std::min(m, n - k) : std::min(m + k, n));

  /* Extraction */
  const SignedInteger stride = m + 1;
  UnsignedInteger index = (k >= 0 ? k * m : -k);
  for (SignedInteger l = 0; l < nElt; ++l)
  {
    (*this)[index] = diag[l];
    index += stride;
  }
}

/** Fill a diagonal with values */
void MatrixImplementation::setDiagonal(const Point &diag, const SignedInteger k)
{
  const SignedInteger m = nbRows_;
  const SignedInteger n = nbColumns_;
  if (k >= n)
    throw OutOfBoundException(HERE) << "One must have k < nbColumns";
  if (-k > m)
    throw OutOfBoundException(HERE) << "One must have -nbRows < k ";
  /* First step: the size of the diagonal */
  const UnsignedInteger nElt = (k >= 0 ? std::min(m, n - k) : std::min(m + k, n));

  /* Extraction */
  if (diag.getSize() != nElt)
    throw InvalidDimensionException(HERE) << "Dimension mismatch.";
  const SignedInteger stride = m + 1;
  UnsignedInteger index = (k >= 0 ? k * m : -k);
  for (UnsignedInteger l = 0; l < nElt; ++l)
  {
    (*this)[index] = diag[l];
    index += stride;
  }
}

/** Fill diagonal with the same value */
void MatrixImplementation::setDiagonal(const Scalar value, const SignedInteger k)
{
  const SignedInteger m = nbRows_;
  const SignedInteger n = nbColumns_;
  if (k >= n)
    throw OutOfBoundException(HERE) << "One must have k < nbColumns";
  if (-k > m)
    throw OutOfBoundException(HERE) << "One must have -nbRows < k ";
  /* First step: the size of the diagonal */
  const SignedInteger nElt = (k >= 0 ? std::min(m, n - k) : std::min(m + k, n));

  /* Extraction */
  const SignedInteger stride = m + 1;
  UnsignedInteger index = (k >= 0 ? k * m : -k);
  for (SignedInteger l = 0; l < nElt; ++l)
  {
    (*this)[index] = value;
    index += stride;
  }
}

/** Hadamard product aka elementwise product */
MatrixImplementation MatrixImplementation::computeHadamardProduct(const MatrixImplementation &other) const
{
  /* Check sizes */
  if (other.getNbRows() != nbRows_) throw InvalidDimensionException(HERE) << "Matrices should have the same number of rows!";
  if (other.getNbColumns() != nbColumns_) throw InvalidDimensionException(HERE) << "Matrices should have the same number of columns!";

  /* Result */
  MatrixImplementation result(nbRows_, nbColumns_);

  /* TODO: is there any better implementation ? */
  for(UnsignedInteger j = 0; j < nbColumns_; ++j)
  {
    for(UnsignedInteger i = 0; i < nbRows_; ++i)
    {
      result(i, j) = (*this)(i, j) * other(i, j);
    }
  }
  return result;
}

/** Sum of all coefficients */
Scalar MatrixImplementation::computeSumElements() const
{
  /* Check sizes */
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Matrices should have positive number of rows!";
  if (nbColumns_ == 0) throw InvalidDimensionException(HERE) << "Matrices should have positive number of columns!";

  /* Result */
  const Scalar sum = std::accumulate(begin(), end(), 0.0);

  return sum;
}

/** Square all elements */
void MatrixImplementation::squareElements()
{
  /* Check sizes */
  if (nbRows_ == 0) throw InvalidDimensionException(HERE) << "Matrices should have positive number of rows!";
  if (nbColumns_ == 0) throw InvalidDimensionException(HERE) << "Matrices should have positive number of columns!";


  /* TODO: is there any better implementation ? */
  for(UnsignedInteger j = 0; j < nbColumns_; ++j)
  {
    for(UnsignedInteger i = 0; i < nbRows_; ++i)
    {
      (*this)(i, j) *= (*this)(i, j);
    }
  }
}

/** The Frobenius norm */
Scalar MatrixImplementation::frobeniusNorm() const
{
  return AlgebraEngine::Norm(data_);
}

END_NAMESPACE_OPENTURNS
