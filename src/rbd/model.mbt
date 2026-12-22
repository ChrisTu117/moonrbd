// Kinematic trees: joints, their placements and the bodies attached to
// them. Joint 0 is the fixed world ("universe"); every other joint has a
// parent with a smaller index, as in Pinocchio.

///|
/// Joint types. Axes are given in the joint frame; `Model::add_joint` scales
/// them to unit length.
#derive(Eq, Debug)
pub(all) enum JointKind {
  /// One rotational degree of freedom about `axis`.
  Revolute(@spatial.Vec3)
  /// One translational degree of freedom along `axis`.
  Prismatic(@spatial.Vec3)
  /// Rotation in all three directions: q is a unit quaternion
  /// (x, y, z, w), v the angular velocity in the joint frame.
  Spherical
  /// Six degrees of freedom: q is the position followed by a unit
  /// quaternion (x, y, z, w); v is the spatial velocity in the joint frame
  /// (linear, then angular), as in Pinocchio.
  FreeFlyer
}

///|
/// Number of configuration variables of a joint.
pub fn JointKind::nq(self : JointKind) -> Int32 {
  match self {
    Revolute(_) | Prismatic(_) => 1
    Spherical => 4
    FreeFlyer => 7
  }
}

///|
/// Number of velocity variables (degrees of freedom) of a joint.
pub fn JointKind::nv(self : JointKind) -> Int32 {
  match self {
    Revolute(_) | Prismatic(_) => 1
    Spherical => 3
    FreeFlyer => 6
  }
}

///|
/// Motion subspace S: column k is the joint-frame spatial velocity produced
/// by unit velocity of degree of freedom k. Constant for every joint type
/// here, so the bias acceleration S-dot q-dot is zero.
pub fn JointKind::subspace(self : JointKind) -> Array[@spatial.Motion] {
  let z = @spatial.Vec3::zero()
  let ex = @spatial.Vec3::new(1.0, 0.0, 0.0)
  let ey = @spatial.Vec3::new(0.0, 1.0, 0.0)
  let ez = @spatial.Vec3::new(0.0, 0.0, 1.0)
  match self {
    Revolute(axis) => [@spatial.Motion::new(z, axis)]
    Prismatic(axis) => [@spatial.Motion::new(axis, z)]
    Spherical =>
      [
        @spatial.Motion::new(z, ex),
        @spatial.Motion::new(z, ey),
        @spatial.Motion::new(z, ez),
      ]
    FreeFlyer =>
      [
        @spatial.Motion::new(ex, z),
        @spatial.Motion::new(ey, z),
        @spatial.Motion::new(ez, z),
        @spatial.Motion::new(z, ex),
        @spatial.Motion::new(z, ey),
        @spatial.Motion::new(z, ez),
      ]
  }
}

///|
/// Transform from the joint's frame after motion to its frame at rest, for
/// the configuration variables q[iq..iq+nq).
pub fn JointKind::transform(
  self : JointKind,
  q : FixedArray[Double],
  iq : Int32,
) -> @spatial.SE3 {
  match self {
    Revolute(axis) =>
      @spatial.SE3::new(
        @spatial.Mat3::axis_angle(axis, q[iq]),
        @spatial.Vec3::zero(),
      )
    Prismatic(axis) =>
      @spatial.SE3::new(@spatial.Mat3::identity(), axis.scale(q[iq]))
    Spherical =>
      @spatial.SE3::new(
        @spatial.Mat3::from_quaternion(q[iq], q[iq + 1], q[iq + 2], q[iq + 3]),
        @spatial.Vec3::zero(),
      )
    FreeFlyer =>
      @spatial.SE3::new(
        @spatial.Mat3::from_quaternion(
          q[iq + 3],
          q[iq + 4],
          q[iq + 5],
          q[iq + 6],
        ),
        @spatial.Vec3::new(q[iq], q[iq + 1], q[iq + 2]),
      )
  }
}

///|
/// A kinematic tree with rigid bodies attached to its joints.
pub(all) struct Model {
  /// Joint names; index 0 is "universe".
  names : Array[String]
  /// Parent joint of each joint; parents[0] is 0.
  parents : Array[Int32]
  /// Joint types; kinds[0] is unused.
  kinds : Array[JointKind]
  /// Placement of each joint frame (at rest) in its parent joint frame.
  placements : Array[@spatial.SE3]
  /// Inertia of everything rigidly attached to each joint, in its frame.
  inertias : Array[@spatial.Inertia]
  /// Start of each joint's variables in q and in v.
  idx_q : Array[Int32]
  idx_v : Array[Int32]
  mut nq : Int32
  mut nv : Int32
  /// Gravity as a spatial acceleration in the world frame. Default
  /// (0, 0, -9.81) m/s^2, the same as Pinocchio.
  mut gravity : @spatial.Motion
  /// Operational frames (tool tips, sensors, feet) fixed to joints.
  frames : Array[Frame]
}

///|
/// A frame rigidly attached to joint `joint`, at `placement` in the joint
/// frame.
pub(all) struct Frame {
  name : String
  joint : Int32
  placement : @spatial.SE3
}

///|
/// An empty model: only the fixed world, joint 0.
pub fn Model::new() -> Model {
  {
    names: ["universe"],
    parents: [0],
    kinds: [Revolute(@spatial.Vec3::new(0.0, 0.0, 1.0))],
    placements: [@spatial.SE3::identity()],
    inertias: [@spatial.Inertia::zero()],
    idx_q: [0],
    idx_v: [0],
    nq: 0,
    nv: 0,
    gravity: @spatial.Motion::new(
      @spatial.Vec3::new(0.0, 0.0, -9.81),
      @spatial.Vec3::zero(),
    ),
    frames: [],
  }
}

///|
/// Number of joints including the world joint 0.
pub fn Model::njoints(self : Model) -> Int32 {
  self.parents.length()
}

///|
/// The joint with its axis scaled to unit length.
fn JointKind::with_unit_axis(self : JointKind) -> JointKind {
  let unit = fn(axis : @spatial.Vec3) {
    let n = axis.norm()
    if !(n > 0.0) {
      abort("add_joint: the joint axis has no direction")
    }
    axis.scale(1.0 / n)
  }
  match self {
    Revolute(axis) => Revolute(unit(axis))
    Prismatic(axis) => Prismatic(unit(axis))
    Spherical | FreeFlyer => self
  }
}

///|
/// Add a joint under `parent`, at `placement` in the parent joint's frame.
/// Returns its index. Aborts if the parent does not exist or the axis of a
/// revolute or prismatic joint is zero.
pub fn Model::add_joint(
  self : Model,
  parent : Int32,
  kind : JointKind,
  placement : @spatial.SE3,
  name : String,
) -> Int32 {
  if parent < 0 || parent >= self.njoints() {
    abort("add_joint: no joint \{parent}")
  }
  self.names.push(name)
  self.parents.push(parent)
  self.kinds.push(kind.with_unit_axis())
  self.placements.push(placement)
  self.inertias.push(@spatial.Inertia::zero())
  self.idx_q.push(self.nq)
  self.idx_v.push(self.nv)
  self.nq = self.nq + kind.nq()
  self.nv = self.nv + kind.nv()
  self.njoints() - 1
}

///|
/// Attach a rigid body with `inertia` (given in the body frame) to `joint`;
/// the body frame is at `placement` in the joint frame.
pub fn Model::append_body(
  self : Model,
  joint : Int32,
  inertia : @spatial.Inertia,
  placement~ : @spatial.SE3 = @spatial.SE3::identity(),
) -> Unit {
  self.inertias[joint] = self.inertias[joint] + placement.act_inertia(inertia)
}

///|
/// Index of the joint called `name`, if any.
pub fn Model::joint_id(self : Model, name : String) -> Int32? {
  for i, n in self.names {
    if n == name {
      return Some(i)
    }
  }
  None
}

///|
/// The rest configuration: zero for revolute and prismatic joints,
/// identity rotation for spherical and free-flyer joints.
pub fn Model::neutral(self : Model) -> FixedArray[Double] {
  let q = FixedArray::make(self.nq, 0.0)
  for i in 1..<self.njoints() {
    let iq = self.idx_q[i]
    match self.kinds[i] {
      Spherical => q[iq + 3] = 1.0
      FreeFlyer => q[iq + 6] = 1.0
      _ => ()
    }
  }
  q
}

///|
/// Total mass of the bodies in the model.
pub fn Model::total_mass(self : Model) -> Double {
  // Joint 0 is the fixed world; a body attached to it does not move and,
  // as in Pinocchio, does not count.
  let mut m = 0.0
  for i in 1..<self.inertias.length() {
    m = m + self.inertias[i].mass
  }
  m
}

///|
/// Add an operational frame fixed to `joint` at `placement` in the joint
/// frame. Returns its index.
pub fn Model::add_frame(
  self : Model,
  name : String,
  joint : Int32,
  placement : @spatial.SE3,
) -> Int32 {
  if joint < 0 || joint >= self.njoints() {
    abort("add_frame: no joint \{joint}")
  }
  self.frames.push({ name, joint, placement, })
  self.frames.length() - 1
}

///|
/// Index of the frame called `name`, if any.
pub fn Model::frame_id(self : Model, name : String) -> Int32? {
  for i, f in self.frames {
    if f.name == name {
      return Some(i)
    }
  }
  None
}
