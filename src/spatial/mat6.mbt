// 6x6 matrices mapping motions to forces, used for articulated-body
// inertias in the ABA. Row-major, linear components first.

///|
/// A 6x6 matrix, stored row by row. Rows and columns are linear part first.
pub(all) struct Mat6 {
  data : FixedArray[Double]
}

///|
/// The matrix of zeros.
pub fn Mat6::zero() -> Mat6 {
  { data: FixedArray::make(36, 0.0), }
}

///|
/// Entry in row `r`, column `c`, both counted from 0.
pub fn Mat6::at(self : Mat6, r : Int32, c : Int32) -> Double {
  self.data[6 * r + c]
}

///|
/// Store `x` in row `r`, column `c`.
pub fn Mat6::set(self : Mat6, r : Int32, c : Int32, x : Double) -> Unit {
  self.data[6 * r + c] = x
}

///|
/// An independent copy.
pub fn Mat6::copy(self : Mat6) -> Mat6 {
  let d = FixedArray::make(36, 0.0)
  for k in 0..<36 {
    d[k] = self.data[k]
  }
  { data: d, }
}

///|
/// The 6x6 matrix of a spatial inertia.
pub fn Mat6::from_inertia(i : Inertia) -> Mat6 {
  let r = Mat6::zero()
  let m = i.mass
  let c = Mat3::skew(i.com)
  let mc = c.scale(m)
  let lower = i.rot_inertia - (c * c).scale(m)
  for a in 0..<3 {
    r.set(a, a, m)
    for b in 0..<3 {
      r.set(a, 3 + b, -mc.at(a, b))
      r.set(3 + a, b, mc.at(a, b))
      r.set(3 + a, 3 + b, lower.at(a, b))
    }
  }
  r
}

///|
/// The force I v of an inertia-like matrix on a motion.
pub fn Mat6::mul_motion(self : Mat6, v : Motion) -> Force {
  let out = FixedArray::make(6, 0.0)
  for r in 0..<6 {
    let mut s = 0.0
    for c in 0..<6 {
      s = s + self.data[6 * r + c] * v.at(c)
    }
    out[r] = s
  }
  {
    lin: Vec3::new(out[0], out[1], out[2]),
    ang: Vec3::new(out[3], out[4], out[5]),
  }
}

///|
/// In-place `self += other`.
pub fn Mat6::add_assign(self : Mat6, other : Mat6) -> Unit {
  for k in 0..<36 {
    self.data[k] = self.data[k] + other.data[k]
  }
}

///|
/// In-place `self -= a * b^T` for force columns `a` and `b` weighted by
/// `w`: self -= sum_jk a_j w_jk b_k^T. Used for I - U D^-1 U^T.
pub fn Mat6::sub_weighted_outer(
  self : Mat6,
  a : Array[Force],
  w : FixedArray[Double],
  b : Array[Force],
) -> Unit {
  let n = a.length()
  for j in 0..<n {
    for k in 0..<n {
      let wjk = w[n * j + k]
      if wjk != 0.0 {
        for r in 0..<6 {
          let ar = a[j].at(r) * wjk
          for c in 0..<6 {
            self.data[6 * r + c] = self.data[6 * r + c] - ar * b[k].at(c)
          }
        }
      }
    }
  }
}

///|
/// The matrix of a motion-to-force map given in the child frame of `x`,
/// expressed in the parent frame: X* I X^-1, where X* acts on forces.
pub fn SE3::act_mat6(self : SE3, i : Mat6) -> Mat6 {
  // Force transform F = [[R, 0], [P R, R]] with P = [p]x; the result is
  // F I F^T.
  let f = Mat6::zero()
  let r = self.rot
  let pr = Mat3::skew(self.trans) * r
  for a in 0..<3 {
    for b in 0..<3 {
      f.set(a, b, r.at(a, b))
      f.set(3 + a, 3 + b, r.at(a, b))
      f.set(3 + a, b, pr.at(a, b))
    }
  }
  let t = Mat6::zero()
  for a in 0..<6 {
    for b in 0..<6 {
      let mut s = 0.0
      for k in 0..<6 {
        s = s + f.data[6 * a + k] * i.data[6 * k + b]
      }
      t.data[6 * a + b] = s
    }
  }
  let out = Mat6::zero()
  for a in 0..<6 {
    for b in 0..<6 {
      let mut s = 0.0
      for k in 0..<6 {
        s = s + t.data[6 * a + k] * f.data[6 * b + k]
      }
      out.data[6 * a + b] = s
    }
  }
  out
}
