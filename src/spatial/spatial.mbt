// Spatial algebra in the convention of Pinocchio: six-dimensional motion
// and force vectors with the linear part first, rigid transforms (SE3)
// that map coordinates in a child frame to its parent frame, and spatial
// inertias stored as mass, centre of mass and rotational inertia about the
// centre of mass.

///|
/// Rigid transform: a point with coordinates `x` in the child frame has
/// coordinates `rot * x + trans` in the parent frame.
#derive(Eq, Debug)
pub(all) struct SE3 {
  rot : Mat3
  trans : Vec3
}

///|
/// The transform x -> rot x + trans, from child to parent coordinates.
pub fn SE3::new(rot : Mat3, trans : Vec3) -> SE3 {
  { rot, trans, }
}

///|
/// The transform that changes nothing.
pub fn SE3::identity() -> SE3 {
  { rot: Mat3::identity(), trans: Vec3::zero(), }
}

///|
/// Composition: `(a * b).act_point(x) == a.act_point(b.act_point(x))`.
pub impl Mul for SE3 with fn mul(a, b) {
  { rot: a.rot * b.rot, trans: a.rot.mul_vec(b.trans) + a.trans, }
}

///|
/// The transform from parent to child coordinates.
pub fn SE3::inverse(self : SE3) -> SE3 {
  let rt = self.rot.transpose()
  { rot: rt, trans: -rt.mul_vec(self.trans), }
}

///|
/// Parent coordinates of a point given in child coordinates.
pub fn SE3::act_point(self : SE3, x : Vec3) -> Vec3 {
  self.rot.mul_vec(x) + self.trans
}

///|
/// Spatial velocity or acceleration: `lin` is the velocity of the point at
/// the frame origin, `ang` the angular velocity.
#derive(Eq, Debug)
pub(all) struct Motion {
  lin : Vec3
  ang : Vec3
}

///|
/// A spatial velocity or acceleration: linear part, then angular part.
pub fn Motion::new(lin : Vec3, ang : Vec3) -> Motion {
  { lin, ang, }
}

///|
/// No motion.
pub fn Motion::zero() -> Motion {
  { lin: Vec3::zero(), ang: Vec3::zero(), }
}

///|
/// Sum of two motions given in the same frame.
pub impl Add for Motion with fn add(a, b) {
  { lin: a.lin + b.lin, ang: a.ang + b.ang, }
}

///|
/// Difference of two motions given in the same frame.
pub impl Sub for Motion with fn sub(a, b) {
  { lin: a.lin - b.lin, ang: a.ang - b.ang, }
}

///|
/// The opposite motion.
pub impl Neg for Motion with fn neg(a) {
  { lin: -a.lin, ang: -a.ang, }
}

///|
/// The motion times `s`.
pub fn Motion::scale(self : Motion, s : Double) -> Motion {
  { lin: self.lin.scale(s), ang: self.ang.scale(s), }
}

///|
/// Component `i`: 0..2 linear, 3..5 angular.
pub fn Motion::at(self : Motion, i : Int32) -> Double {
  if i < 3 {
    self.lin.at(i)
  } else {
    self.ang.at(i - 3)
  }
}

///|
/// Spatial cross product of motions, `self x m`.
pub fn Motion::cross(self : Motion, m : Motion) -> Motion {
  {
    lin: self.ang.cross(m.lin) + self.lin.cross(m.ang),
    ang: self.ang.cross(m.ang),
  }
}

///|
/// Spatial cross product of a motion with a force, `self x* f`.
pub fn Motion::cross_force(self : Motion, f : Force) -> Force {
  {
    lin: self.ang.cross(f.lin),
    ang: self.ang.cross(f.ang) + self.lin.cross(f.lin),
  }
}

///|
/// Power: the scalar product of a motion and a force.
pub fn Motion::dot(self : Motion, f : Force) -> Double {
  self.lin.dot(f.lin) + self.ang.dot(f.ang)
}

///|
/// Spatial force: `lin` is the force, `ang` the moment about the frame
/// origin.
#derive(Eq, Debug)
pub(all) struct Force {
  lin : Vec3
  ang : Vec3
}

///|
/// A spatial force: linear force, then moment about the frame's origin.
pub fn Force::new(lin : Vec3, ang : Vec3) -> Force {
  { lin, ang, }
}

///|
/// No force.
pub fn Force::zero() -> Force {
  { lin: Vec3::zero(), ang: Vec3::zero(), }
}

///|
/// Sum of two forces given in the same frame.
pub impl Add for Force with fn add(a, b) {
  { lin: a.lin + b.lin, ang: a.ang + b.ang, }
}

///|
/// Difference of two forces given in the same frame.
pub impl Sub for Force with fn sub(a, b) {
  { lin: a.lin - b.lin, ang: a.ang - b.ang, }
}

///|
/// The opposite force.
pub impl Neg for Force with fn neg(a) {
  { lin: -a.lin, ang: -a.ang, }
}

///|
/// The force times `s`.
pub fn Force::scale(self : Force, s : Double) -> Force {
  { lin: self.lin.scale(s), ang: self.ang.scale(s), }
}

///|
/// Component `i`: 0..2 force, 3..5 moment.
pub fn Force::at(self : Force, i : Int32) -> Double {
  if i < 3 {
    self.lin.at(i)
  } else {
    self.ang.at(i - 3)
  }
}

///|
/// Express a motion given in the child frame in the parent frame.
pub fn SE3::act_motion(self : SE3, m : Motion) -> Motion {
  let ang = self.rot.mul_vec(m.ang)
  { lin: self.rot.mul_vec(m.lin) + self.trans.cross(ang), ang, }
}

///|
/// Express a motion given in the parent frame in the child frame.
pub fn SE3::act_inv_motion(self : SE3, m : Motion) -> Motion {
  {
    lin: self.rot.tmul_vec(m.lin - self.trans.cross(m.ang)),
    ang: self.rot.tmul_vec(m.ang),
  }
}

///|
/// Express a force given in the child frame in the parent frame.
pub fn SE3::act_force(self : SE3, f : Force) -> Force {
  let lin = self.rot.mul_vec(f.lin)
  { lin, ang: self.rot.mul_vec(f.ang) + self.trans.cross(lin), }
}

///|
/// Express a force given in the parent frame in the child frame.
pub fn SE3::act_inv_force(self : SE3, f : Force) -> Force {
  {
    lin: self.rot.tmul_vec(f.lin),
    ang: self.rot.tmul_vec(f.ang - self.trans.cross(f.lin)),
  }
}

///|
/// Spatial inertia of a rigid body: mass, centre of mass and rotational
/// inertia about the centre of mass, all in the frame it is expressed in.
#derive(Eq, Debug)
pub(all) struct Inertia {
  mass : Double
  com : Vec3
  rot_inertia : Mat3
}

///|
/// A rigid body: its mass, its centre of mass in the joint frame, and its
/// rotational inertia about the centre of mass, in the axes of that frame.
pub fn Inertia::new(mass : Double, com : Vec3, rot_inertia : Mat3) -> Inertia {
  { mass, com, rot_inertia, }
}

///|
/// A body without mass.
pub fn Inertia::zero() -> Inertia {
  { mass: 0.0, com: Vec3::zero(), rot_inertia: Mat3::zero(), }
}

///|
/// Momentum of the body moving with spatial velocity `v`.
pub fn Inertia::mul_motion(self : Inertia, v : Motion) -> Force {
  let lin = (v.lin - self.com.cross(v.ang)).scale(self.mass)
  { lin, ang: self.rot_inertia.mul_vec(v.ang) + self.com.cross(lin), }
}

///|
/// Inertia of two bodies rigidly joined, both expressed in the same frame.
pub impl Add for Inertia with fn add(a, b) {
  let m = a.mass + b.mass
  if m == 0.0 {
    return {
      mass: 0.0,
      com: Vec3::zero(),
      rot_inertia: a.rot_inertia + b.rot_inertia,
    }
  }
  let com = (a.com.scale(a.mass) + b.com.scale(b.mass)).scale(1.0 / m)
  // Parallel-axis theorem, moving both rotational inertias to the new
  // centre of mass.
  let da = a.com - com
  let db = b.com - com
  let sa = Mat3::skew(da)
  let sb = Mat3::skew(db)
  let rot_inertia = a.rot_inertia +
    b.rot_inertia -
    (sa * sa).scale(a.mass) -
    (sb * sb).scale(b.mass)
  { mass: m, com, rot_inertia, }
}

///|
/// Express an inertia given in the child frame in the parent frame.
pub fn SE3::act_inertia(self : SE3, i : Inertia) -> Inertia {
  {
    mass: i.mass,
    com: self.act_point(i.com),
    rot_inertia: self.rot * i.rot_inertia * self.rot.transpose(),
  }
}

///|
/// Kinetic energy of the body moving with spatial velocity `v`.
pub fn Inertia::kinetic_energy(self : Inertia, v : Motion) -> Double {
  0.5 * v.dot(self.mul_motion(v))
}
