// Kinematic Jacobians of joint frames and operational frames.

///|
/// The frame in which a Jacobian expresses velocities, as in Pinocchio.
#derive(Eq, Debug)
pub(all) enum ReferenceFrame {
  /// The moving frame itself: J v is the body velocity in that frame.
  Local
  /// The world frame: J v is the spatial velocity of the body, taken at the
  /// world origin.
  World
  /// Origin at the moving frame, axes parallel to the world: J v is the
  /// velocity of the frame origin and the angular velocity, in world axes.
  LocalWorldAligned
}

///|
/// World placement of operational frame `frame` for configuration `q`.
pub fn frame_placement(
  model : Model,
  q : FixedArray[Double],
  frame : Int32,
) -> @spatial.SE3 {
  let f = model.frames[frame]
  forward_kinematics(model, q).to_world[f.joint] * f.placement
}

///|
/// 6 x nv Jacobian of a frame fixed at `offset` in joint `joint`'s frame.
/// Rows are linear then angular.
fn attached_jacobian(
  model : Model,
  kin : Kinematics,
  joint : Int32,
  offset : @spatial.SE3,
  reference : ReferenceFrame,
) -> Matrix {
  let jac = Matrix::zero(6, model.nv)
  let o_m_f = kin.to_world[joint] * offset
  let mut j = joint
  while j > 0 {
    let iv = model.idx_v[j]
    for k, col in model.kinds[j].subspace() {
      // The column in the world frame, then in the requested frame.
      let w = kin.to_world[j].act_motion(col)
      let m = match reference {
        World => w
        Local => o_m_f.act_inv_motion(w)
        LocalWorldAligned => {
          let l = o_m_f.act_inv_motion(w)
          @spatial.Motion::new(
            o_m_f.rot.mul_vec(l.lin),
            o_m_f.rot.mul_vec(l.ang),
          )
        }
      }
      for r in 0..<6 {
        jac.set(r, iv + k, m.at(r))
      }
    }
    j = model.parents[j]
  }
  jac
}

///|
/// Jacobian of joint `joint`'s frame: `J v` is that frame's velocity,
/// expressed in `reference`. Columns of joints that do not move it are 0.
pub fn joint_jacobian(
  model : Model,
  q : FixedArray[Double],
  joint : Int32,
  reference~ : ReferenceFrame = Local,
) -> Matrix {
  check_configuration(model, q, "joint_jacobian")
  if joint < 0 || joint >= model.njoints() {
    abort("joint_jacobian: no joint \{joint}")
  }
  attached_jacobian(
    model,
    forward_kinematics(model, q),
    joint,
    @spatial.SE3::identity(),
    reference,
  )
}

///|
/// Jacobian of operational frame `frame`.
pub fn frame_jacobian(
  model : Model,
  q : FixedArray[Double],
  frame : Int32,
  reference~ : ReferenceFrame = Local,
) -> Matrix {
  check_configuration(model, q, "frame_jacobian")
  let f = model.frames[frame]
  attached_jacobian(
    model,
    forward_kinematics(model, q),
    f.joint,
    f.placement,
    reference,
  )
}

///|
/// 3 x nv Jacobian of the whole model's centre of mass, in the world frame:
/// `J v` is the velocity of the centre of mass.
pub fn com_jacobian(model : Model, q : FixedArray[Double]) -> Matrix {
  check_configuration(model, q, "com_jacobian")
  let kin = forward_kinematics(model, q)
  let jac = Matrix::zero(3, model.nv)
  let total = model.total_mass()
  for i in 1..<model.njoints() {
    let inertia = model.inertias[i]
    if inertia.mass == 0.0 {
      continue
    }
    let c = @spatial.SE3::new(@spatial.Mat3::identity(), inertia.com)
    let part = attached_jacobian(model, kin, i, c, LocalWorldAligned)
    let w = inertia.mass / total
    for r in 0..<3 {
      for k in 0..<model.nv {
        jac.set(r, k, jac.at(r, k) + w * part.at(r, k))
      }
    }
  }
  jac
}
