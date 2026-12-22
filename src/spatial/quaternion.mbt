// Unit quaternions, stored as Pinocchio stores orientations in q:
// (x, y, z, w).

///|
/// The quaternion x i + y j + z k + w. Rotations are unit quaternions, and
/// a quaternion and its negative are the same rotation.
#derive(Eq, Debug)
pub(all) struct Quaternion {
  x : Double
  y : Double
  z : Double
  w : Double
}

///|
/// The quaternion with these components, the scalar part `w` last.
pub fn Quaternion::new(
  x : Double,
  y : Double,
  z : Double,
  w : Double,
) -> Quaternion {
  { x, y, z, w, }
}

///|
/// No rotation: (0, 0, 0, 1).
pub fn Quaternion::identity() -> Quaternion {
  { x: 0.0, y: 0.0, z: 0.0, w: 1.0, }
}

///|
/// The inverse rotation of a unit quaternion.
pub fn Quaternion::conj(self : Quaternion) -> Quaternion {
  { x: -self.x, y: -self.y, z: -self.z, w: self.w, }
}

///|
/// Composition: `a * b` rotates by `b` first, then by `a`, like the product
/// of their matrices.
pub impl Mul for Quaternion with fn mul(a, b) {
  {
    x: a.w * b.x + a.x * b.w + a.y * b.z - a.z * b.y,
    y: a.w * b.y - a.x * b.z + a.y * b.w + a.z * b.x,
    z: a.w * b.z + a.x * b.y - a.y * b.x + a.z * b.w,
    w: a.w * b.w - a.x * b.x - a.y * b.y - a.z * b.z,
  }
}

///|
/// Scaled to unit length. Aborts for the zero quaternion.
pub fn Quaternion::normalize(self : Quaternion) -> Quaternion {
  let n = (self.x * self.x + self.y * self.y + self.z * self.z + self.w * self.w).sqrt()
  if !(n > 0.0) {
    abort("Quaternion::normalize: no direction")
  }
  { x: self.x / n, y: self.y / n, z: self.z / n, w: self.w / n, }
}

///|
/// The rotation matrix of a unit quaternion.
pub fn Quaternion::to_mat3(self : Quaternion) -> Mat3 {
  Mat3::from_quaternion(self.x, self.y, self.z, self.w)
}

///|
/// Unit quaternion of a rotation matrix (Shepperd's method: divide by the
/// largest component, which keeps full precision at every angle).
pub fn Quaternion::from_mat3(r : Mat3) -> Quaternion {
  let trace = r.m00 + r.m11 + r.m22
  let q : Quaternion = if trace > 0.0 {
    let s = 2.0 * (1.0 + trace).sqrt()
    {
      x: (r.m21 - r.m12) / s,
      y: (r.m02 - r.m20) / s,
      z: (r.m10 - r.m01) / s,
      w: 0.25 * s,
    }
  } else if r.m00 >= r.m11 && r.m00 >= r.m22 {
    let s = 2.0 * (1.0 + r.m00 - r.m11 - r.m22).sqrt()
    {
      x: 0.25 * s,
      y: (r.m01 + r.m10) / s,
      z: (r.m02 + r.m20) / s,
      w: (r.m21 - r.m12) / s,
    }
  } else if r.m11 >= r.m22 {
    let s = 2.0 * (1.0 + r.m11 - r.m00 - r.m22).sqrt()
    {
      x: (r.m01 + r.m10) / s,
      y: 0.25 * s,
      z: (r.m12 + r.m21) / s,
      w: (r.m02 - r.m20) / s,
    }
  } else {
    let s = 2.0 * (1.0 + r.m22 - r.m00 - r.m11).sqrt()
    {
      x: (r.m02 + r.m20) / s,
      y: (r.m12 + r.m21) / s,
      z: 0.25 * s,
      w: (r.m10 - r.m01) / s,
    }
  }
  q.normalize()
}
