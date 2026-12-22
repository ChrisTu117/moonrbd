// 3-vectors and 3x3 matrices.

///|
/// A vector in R^3.
#derive(Eq, Debug)
pub(all) struct Vec3 {
  x : Double
  y : Double
  z : Double
}

///|
/// The vector (x, y, z).
pub fn Vec3::new(x : Double, y : Double, z : Double) -> Vec3 {
  { x, y, z, }
}

///|
/// The vector of zeros.
pub fn Vec3::zero() -> Vec3 {
  { x: 0.0, y: 0.0, z: 0.0, }
}

///|
/// Sum, entry by entry.
pub impl Add for Vec3 with fn add(a, b) {
  { x: a.x + b.x, y: a.y + b.y, z: a.z + b.z, }
}

///|
/// Difference, entry by entry.
pub impl Sub for Vec3 with fn sub(a, b) {
  { x: a.x - b.x, y: a.y - b.y, z: a.z - b.z, }
}

///|
/// The opposite vector.
pub impl Neg for Vec3 with fn neg(a) {
  { x: -a.x, y: -a.y, z: -a.z, }
}

///|
/// The vector times `s`.
pub fn Vec3::scale(self : Vec3, s : Double) -> Vec3 {
  { x: self.x * s, y: self.y * s, z: self.z * s, }
}

///|
/// Scalar product.
pub fn Vec3::dot(self : Vec3, b : Vec3) -> Double {
  self.x * b.x + self.y * b.y + self.z * b.z
}

///|
/// Vector product `self` x `b`.
pub fn Vec3::cross(self : Vec3, b : Vec3) -> Vec3 {
  {
    x: self.y * b.z - self.z * b.y,
    y: self.z * b.x - self.x * b.z,
    z: self.x * b.y - self.y * b.x,
  }
}

///|
/// Length.
pub fn Vec3::norm(self : Vec3) -> Double {
  self.dot(self).sqrt()
}

///|
/// Component `i` (0, 1 or 2).
pub fn Vec3::at(self : Vec3, i : Int32) -> Double {
  match i {
    0 => self.x
    1 => self.y
    _ => self.z
  }
}

///|
/// A 3x3 matrix, row-major.
#derive(Eq, Debug)
pub(all) struct Mat3 {
  m00 : Double
  m01 : Double
  m02 : Double
  m10 : Double
  m11 : Double
  m12 : Double
  m20 : Double
  m21 : Double
  m22 : Double
}

///|
/// The matrix with these entries, row by row.
pub fn Mat3::new(
  m00 : Double,
  m01 : Double,
  m02 : Double,
  m10 : Double,
  m11 : Double,
  m12 : Double,
  m20 : Double,
  m21 : Double,
  m22 : Double,
) -> Mat3 {
  { m00, m01, m02, m10, m11, m12, m20, m21, m22, }
}

///|
/// The identity matrix.
pub fn Mat3::identity() -> Mat3 {
  Mat3::new(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)
}

///|
/// The matrix of zeros.
pub fn Mat3::zero() -> Mat3 {
  Mat3::new(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
}

///|
/// Diagonal matrix.
pub fn Mat3::diag(a : Double, b : Double, c : Double) -> Mat3 {
  Mat3::new(a, 0.0, 0.0, 0.0, b, 0.0, 0.0, 0.0, c)
}

///|
/// Symmetric matrix from its six independent entries, in the order used by
/// URDF: ixx, ixy, ixz, iyy, iyz, izz.
pub fn Mat3::symmetric(
  xx : Double,
  xy : Double,
  xz : Double,
  yy : Double,
  yz : Double,
  zz : Double,
) -> Mat3 {
  Mat3::new(xx, xy, xz, xy, yy, yz, xz, yz, zz)
}

///|
/// Entry in row `r`, column `c`.
pub fn Mat3::at(self : Mat3, r : Int32, c : Int32) -> Double {
  match (r, c) {
    (0, 0) => self.m00
    (0, 1) => self.m01
    (0, 2) => self.m02
    (1, 0) => self.m10
    (1, 1) => self.m11
    (1, 2) => self.m12
    (2, 0) => self.m20
    (2, 1) => self.m21
    _ => self.m22
  }
}

///|
/// The matrix [v]x with [v]x w = v x w.
pub fn Mat3::skew(v : Vec3) -> Mat3 {
  Mat3::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}

///|
/// Matrix times vector.
pub fn Mat3::mul_vec(self : Mat3, v : Vec3) -> Vec3 {
  {
    x: self.m00 * v.x + self.m01 * v.y + self.m02 * v.z,
    y: self.m10 * v.x + self.m11 * v.y + self.m12 * v.z,
    z: self.m20 * v.x + self.m21 * v.y + self.m22 * v.z,
  }
}

///|
/// Transpose times vector, without forming the transpose.
pub fn Mat3::tmul_vec(self : Mat3, v : Vec3) -> Vec3 {
  {
    x: self.m00 * v.x + self.m10 * v.y + self.m20 * v.z,
    y: self.m01 * v.x + self.m11 * v.y + self.m21 * v.z,
    z: self.m02 * v.x + self.m12 * v.y + self.m22 * v.z,
  }
}

///|
/// Matrix product.
pub impl Mul for Mat3 with fn mul(a, b) {
  {
    m00: a.m00 * b.m00 + a.m01 * b.m10 + a.m02 * b.m20,
    m01: a.m00 * b.m01 + a.m01 * b.m11 + a.m02 * b.m21,
    m02: a.m00 * b.m02 + a.m01 * b.m12 + a.m02 * b.m22,
    m10: a.m10 * b.m00 + a.m11 * b.m10 + a.m12 * b.m20,
    m11: a.m10 * b.m01 + a.m11 * b.m11 + a.m12 * b.m21,
    m12: a.m10 * b.m02 + a.m11 * b.m12 + a.m12 * b.m22,
    m20: a.m20 * b.m00 + a.m21 * b.m10 + a.m22 * b.m20,
    m21: a.m20 * b.m01 + a.m21 * b.m11 + a.m22 * b.m21,
    m22: a.m20 * b.m02 + a.m21 * b.m12 + a.m22 * b.m22,
  }
}

///|
/// Sum, entry by entry.
pub impl Add for Mat3 with fn add(a, b) {
  {
    m00: a.m00 + b.m00,
    m01: a.m01 + b.m01,
    m02: a.m02 + b.m02,
    m10: a.m10 + b.m10,
    m11: a.m11 + b.m11,
    m12: a.m12 + b.m12,
    m20: a.m20 + b.m20,
    m21: a.m21 + b.m21,
    m22: a.m22 + b.m22,
  }
}

///|
/// Difference, entry by entry.
pub impl Sub for Mat3 with fn sub(a, b) {
  a + b.scale(-1.0)
}

///|
/// The matrix times `s`.
pub fn Mat3::scale(self : Mat3, s : Double) -> Mat3 {
  {
    m00: self.m00 * s,
    m01: self.m01 * s,
    m02: self.m02 * s,
    m10: self.m10 * s,
    m11: self.m11 * s,
    m12: self.m12 * s,
    m20: self.m20 * s,
    m21: self.m21 * s,
    m22: self.m22 * s,
  }
}

///|
/// The transposed matrix; for a rotation, its inverse.
pub fn Mat3::transpose(self : Mat3) -> Mat3 {
  Mat3::new(
    self.m00,
    self.m10,
    self.m20,
    self.m01,
    self.m11,
    self.m21,
    self.m02,
    self.m12,
    self.m22,
  )
}

///|
/// Rotation by `angle` (rad) about the unit vector `axis` (Rodrigues).
pub fn Mat3::axis_angle(axis : Vec3, angle : Double) -> Mat3 {
  let c = @math.cos(angle)
  let s = @math.sin(angle)
  let t = 1.0 - c
  let x = axis.x
  let y = axis.y
  let z = axis.z
  Mat3::new(
    t * x * x + c,
    t * x * y - s * z,
    t * x * z + s * y,
    t * x * y + s * z,
    t * y * y + c,
    t * y * z - s * x,
    t * x * z - s * y,
    t * y * z + s * x,
    t * z * z + c,
  )
}

///|
/// Rotation matrix of the unit quaternion (x, y, z, w).
pub fn Mat3::from_quaternion(
  x : Double,
  y : Double,
  z : Double,
  w : Double,
) -> Mat3 {
  Mat3::new(
    1.0 - 2.0 * (y * y + z * z),
    2.0 * (x * y - z * w),
    2.0 * (x * z + y * w),
    2.0 * (x * y + z * w),
    1.0 - 2.0 * (x * x + z * z),
    2.0 * (y * z - x * w),
    2.0 * (x * z - y * w),
    2.0 * (y * z + x * w),
    1.0 - 2.0 * (x * x + y * y),
  )
}

///|
/// Rotation from roll, pitch, yaw (rad) as URDF defines them:
/// R = Rz(yaw) Ry(pitch) Rx(roll).
pub fn Mat3::from_rpy(roll : Double, pitch : Double, yaw : Double) -> Mat3 {
  Mat3::axis_angle(Vec3::new(0.0, 0.0, 1.0), yaw) *
  Mat3::axis_angle(Vec3::new(0.0, 1.0, 0.0), pitch) *
  Mat3::axis_angle(Vec3::new(1.0, 0.0, 0.0), roll)
}
