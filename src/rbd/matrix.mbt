// Small dense matrices for joint-space quantities (mass matrix, Jacobians).

///|
/// Dense row-major matrix.
pub(all) struct Matrix {
  rows : Int32
  cols : Int32
  data : FixedArray[Double]
}

///|
/// The `rows` x `cols` matrix of zeros.
pub fn Matrix::zero(rows : Int32, cols : Int32) -> Matrix {
  { rows, cols, data: FixedArray::make(rows * cols, 0.0), }
}

///|
/// Entry in row `r`, column `c`, both counted from 0.
pub fn Matrix::at(self : Matrix, r : Int32, c : Int32) -> Double {
  self.data[self.cols * r + c]
}

///|
/// Store `x` in row `r`, column `c`.
pub fn Matrix::set(self : Matrix, r : Int32, c : Int32, x : Double) -> Unit {
  self.data[self.cols * r + c] = x
}

///|
/// The transposed matrix, as a new one.
pub fn Matrix::transpose(self : Matrix) -> Matrix {
  let out = Matrix::zero(self.cols, self.rows)
  for r in 0..<self.rows {
    for c in 0..<self.cols {
      out.set(c, r, self.at(r, c))
    }
  }
  out
}

///|
/// Matrix product. Aborts if the sizes do not fit.
pub impl Mul for Matrix with fn mul(a, b) {
  if a.cols != b.rows {
    abort("Matrix: cannot multiply \{a.rows}x\{a.cols} by \{b.rows}x\{b.cols}")
  }
  let out = Matrix::zero(a.rows, b.cols)
  for r in 0..<a.rows {
    for k in 0..<a.cols {
      let x = a.at(r, k)
      for c in 0..<b.cols {
        out.set(r, c, out.at(r, c) + x * b.at(k, c))
      }
    }
  }
  out
}

///|
/// Matrix times vector. Aborts if the sizes do not fit.
pub fn Matrix::mul_vec(
  self : Matrix,
  x : FixedArray[Double],
) -> FixedArray[Double] {
  if x.length() != self.cols {
    abort("Matrix: cannot multiply \{self.rows}x\{self.cols} by \{x.length()}")
  }
  let y = FixedArray::make(self.rows, 0.0)
  for r in 0..<self.rows {
    let mut s = 0.0
    for c in 0..<self.cols {
      s = s + self.data[self.cols * r + c] * x[c]
    }
    y[r] = s
  }
  y
}

///|
/// Lower triangular L with A = L L^T, row-major, for symmetric positive
/// definite A. Aborts if A is not positive definite.
fn Matrix::cholesky(self : Matrix) -> FixedArray[Double] {
  let n = self.rows
  let l = FixedArray::make(n * n, 0.0)
  for j in 0..<n {
    let mut d = self.data[n * j + j]
    for k in 0..<j {
      d = d - l[n * j + k] * l[n * j + k]
    }
    if !(d > 0.0) {
      abort("cholesky_solve: matrix is not positive definite")
    }
    let ljj = d.sqrt()
    l[n * j + j] = ljj
    for i in (j + 1)..<n {
      let mut s = self.data[n * i + j]
      for k in 0..<j {
        s = s - l[n * i + k] * l[n * j + k]
      }
      l[n * i + j] = s / ljj
    }
  }
  l
}

///|
/// Solve L L^T x = b for the factor from `Matrix::cholesky`.
fn solve_factored(
  l : FixedArray[Double],
  b : FixedArray[Double],
) -> FixedArray[Double] {
  let n = b.length()
  // L y = b, then L^T x = y.
  let y = FixedArray::make(n, 0.0)
  for i in 0..<n {
    let mut s = b[i]
    for k in 0..<i {
      s = s - l[n * i + k] * y[k]
    }
    y[i] = s / l[n * i + i]
  }
  let x = FixedArray::make(n, 0.0)
  for ii in 0..<n {
    let i = n - 1 - ii
    let mut s = y[i]
    for k in (i + 1)..<n {
      s = s - l[n * k + i] * x[k]
    }
    x[i] = s / l[n * i + i]
  }
  x
}

///|
/// Solve A x = b for symmetric positive definite A by Cholesky
/// factorisation. Aborts if A is not positive definite or the sizes do not
/// fit.
pub fn Matrix::cholesky_solve(
  self : Matrix,
  b : FixedArray[Double],
) -> FixedArray[Double] {
  if self.cols != self.rows || b.length() != self.rows {
    abort(
      "cholesky_solve: \{self.rows}x\{self.cols} matrix, vector of \{b.length()}",
    )
  }
  solve_factored(self.cholesky(), b)
}

///|
/// Solve the small dense system A x = b by Gaussian elimination with
/// partial pivoting; A is n x n, row-major. Used for the joint-space
/// articulated inertia D in the ABA.
fn solve_small(
  a : FixedArray[Double],
  b : FixedArray[Double],
  n : Int32,
) -> FixedArray[Double] {
  let m = FixedArray::make(n * n, 0.0)
  let x = FixedArray::make(n, 0.0)
  for k in 0..<(n * n) {
    m[k] = a[k]
  }
  for k in 0..<n {
    x[k] = b[k]
  }
  for c in 0..<n {
    let mut p = c
    for r in (c + 1)..<n {
      if m[n * r + c].abs() > m[n * p + c].abs() {
        p = r
      }
    }
    if p != c {
      for k in 0..<n {
        let t = m[n * c + k]
        m[n * c + k] = m[n * p + k]
        m[n * p + k] = t
      }
      let t = x[c]
      x[c] = x[p]
      x[p] = t
    }
    for r in (c + 1)..<n {
      let f = m[n * r + c] / m[n * c + c]
      for k in c..<n {
        m[n * r + k] = m[n * r + k] - f * m[n * c + k]
      }
      x[r] = x[r] - f * x[c]
    }
  }
  for ii in 0..<n {
    let i = n - 1 - ii
    let mut s = x[i]
    for k in (i + 1)..<n {
      s = s - m[n * i + k] * x[k]
    }
    x[i] = s / m[n * i + i]
  }
  x
}

///|
/// Inverse of a small dense matrix, column by column.
fn invert_small(a : FixedArray[Double], n : Int32) -> FixedArray[Double] {
  let inv = FixedArray::make(n * n, 0.0)
  for c in 0..<n {
    let e = FixedArray::make(n, 0.0)
    e[c] = 1.0
    let col = solve_small(a, e, n)
    for r in 0..<n {
      inv[n * r + c] = col[r]
    }
  }
  inv
}
