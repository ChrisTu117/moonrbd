// Exponential and logarithm maps: from a constant velocity held for one
// unit of time to the displacement it causes, and back.

///|
/// sin t / t, (1 - cos t) / t^2 and (t - sin t) / t^3 as functions of t^2,
/// by their series where the quotients would lose digits.
fn exp_coefficients(t2 : Double) -> (Double, Double, Double) {
  if t2 < 1.0e-4 {
    (
      1.0 - t2 / 6.0 * (1.0 - t2 / 20.0 * (1.0 - t2 / 42.0)),
      0.5 * (1.0 - t2 / 12.0 * (1.0 - t2 / 30.0 * (1.0 - t2 / 56.0))),
      (1.0 - t2 / 20.0 * (1.0 - t2 / 42.0 * (1.0 - t2 / 72.0))) / 6.0,
    )
  } else {
    let t = t2.sqrt()
    let s = @math.sin(t)
    let h = @math.sin(0.5 * t)
    (s / t, 2.0 * h * h / t2, (t - s) / (t2 * t))
  }
}

///|
/// Rotation by |w| radians about the direction of `w`.
pub fn Quaternion::exp(w : Vec3) -> Quaternion {
  let t2 = w.dot(w)
  let (sinc, _, _) = exp_coefficients(0.25 * t2)
  let k = 0.5 * sinc
  { x: k * w.x, y: k * w.y, z: k * w.z, w: @math.cos(0.5 * t2.sqrt()), }
}

///|
/// Rotation vector of a unit quaternion, the inverse of `Quaternion::exp`:
/// the axis times the angle, with the angle between 0 and pi.
pub fn Quaternion::log(self : Quaternion) -> Vec3 {
  // Of q and -q, the one with w >= 0 has the angle of at most pi.
  let s = if self.w < 0.0 { -1.0 } else { 1.0 }
  let v = Vec3::new(s * self.x, s * self.y, s * self.z)
  let n = v.norm()
  v.scale(if n == 0.0 { 2.0 } else { 2.0 * @math.atan2(n, s * self.w) / n })
}

///|
/// Rotation matrix by |w| radians about the direction of `w`.
pub fn Mat3::exp(w : Vec3) -> Mat3 {
  let (a, b, _) = exp_coefficients(w.dot(w))
  let k = Mat3::skew(w)
  Mat3::identity() + k.scale(a) + (k * k).scale(b)
}

///|
/// Rotation vector of a rotation matrix, the inverse of `Mat3::exp`, with
/// the angle between 0 and pi.
pub fn Mat3::log(self : Mat3) -> Vec3 {
  Quaternion::from_mat3(self).log()
}

///|
/// The displacement of a frame that moves for one unit of time with the
/// constant spatial velocity `m`, expressed in the moving frame.
pub fn SE3::exp(m : Motion) -> SE3 {
  let w = m.ang
  let (_, b, c) = exp_coefficients(w.dot(w))
  let wv = w.cross(m.lin)
  { rot: Mat3::exp(w), trans: m.lin + wv.scale(b) + w.cross(wv).scale(c), }
}

///|
/// The spatial velocity that causes this displacement in one unit of time,
/// the inverse of `SE3::exp`, with a rotation of at most pi.
/// `(a.inverse() * b).log()` is the pose error between frames `a` and `b`,
/// seen from `a`.
pub fn SE3::log(self : SE3) -> Motion {
  let w = self.rot.log()
  let t2 = w.dot(w)
  // (1 - (t/2) cot(t/2)) / t^2
  let k = if t2 < 1.0e-4 {
    (1.0 + t2 / 60.0 * (1.0 + t2 / 42.0)) / 12.0
  } else {
    let h = 0.5 * t2.sqrt()
    (1.0 - h * @math.cos(h) / @math.sin(h)) / t2
  }
  let wp = w.cross(self.trans)
  { lin: self.trans - wp.scale(0.5) + w.cross(wp).scale(k), ang: w, }
}
