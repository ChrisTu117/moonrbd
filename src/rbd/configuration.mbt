// Moving in configuration space. q holds quaternions where v holds angular
// velocities, so stepping q along v, and the difference between two
// configurations, are not plain additions and subtractions.

///|
fn vec3_at(x : FixedArray[Double], i : Int32) -> @spatial.Vec3 {
  @spatial.Vec3::new(x[i], x[i + 1], x[i + 2])
}

///|
fn quaternion_at(q : FixedArray[Double], i : Int32) -> @spatial.Quaternion {
  @spatial.Quaternion::new(q[i], q[i + 1], q[i + 2], q[i + 3])
}

///|
fn put_vec3(x : FixedArray[Double], i : Int32, v : @spatial.Vec3) -> Unit {
  for k in 0..<3 {
    x[i + k] = v.at(k)
  }
}

///|
fn put_quaternion(
  q : FixedArray[Double],
  i : Int32,
  r : @spatial.Quaternion,
) -> Unit {
  q[i] = r.x
  q[i + 1] = r.y
  q[i + 2] = r.z
  q[i + 3] = r.w
}

///|
/// The configuration reached from `q` after moving with joint velocity `v`
/// for a time `dt`; the time step of a simulation.
///
/// This is q + dt v for revolute and prismatic joints. Spherical and
/// free-flyer joints turn and travel with their body-frame velocity held
/// constant, and their quaternions stay normalised, so repeated steps do
/// not drift off the unit sphere. The same as `pinocchio.integrate(model,
/// q, dt * v)`.
pub fn integrate(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  dt~ : Double = 1.0,
) -> FixedArray[Double] {
  check_configuration(model, q, "integrate")
  check_vector(model, v, "v", "integrate")
  let out = q.copy()
  for i in 1..<model.njoints() {
    let iq = model.idx_q[i]
    let iv = model.idx_v[i]
    match model.kinds[i] {
      Revolute(_) | Prismatic(_) => out[iq] = q[iq] + dt * v[iv]
      Spherical => {
        let turn = @spatial.Quaternion::exp(vec3_at(v, iv).scale(dt))
        put_quaternion(out, iq, (quaternion_at(q, iq) * turn).normalize())
      }
      FreeFlyer => {
        let step = @spatial.Motion::new(vec3_at(v, iv), vec3_at(v, iv + 3)).scale(
          dt,
        )
        let r = quaternion_at(q, iq + 3)
        let travel = r.to_mat3().mul_vec(@spatial.SE3::exp(step).trans)
        put_vec3(out, iq, vec3_at(q, iq) + travel)
        let turn = @spatial.Quaternion::exp(step.ang)
        put_quaternion(out, iq + 3, (r * turn).normalize())
      }
    }
  }
  out
}

///|
/// The joint velocity that moves the model from configuration `from` to
/// configuration `to` in one unit of time: `integrate(model, from,
/// difference(model, from, to))` is `to`. This is the configuration error
/// to use in a feedback controller. Rotations take the short way round
/// (at most pi). The same as `pinocchio.difference`.
pub fn difference(
  model : Model,
  from : FixedArray[Double],
  to : FixedArray[Double],
) -> FixedArray[Double] {
  check_configuration(model, from, "difference")
  check_configuration(model, to, "difference")
  let out = FixedArray::make(model.nv, 0.0)
  for i in 1..<model.njoints() {
    let iq = model.idx_q[i]
    let iv = model.idx_v[i]
    match model.kinds[i] {
      Revolute(_) | Prismatic(_) => out[iv] = to[iq] - from[iq]
      Spherical => {
        let turn = quaternion_at(from, iq).conj() * quaternion_at(to, iq)
        put_vec3(out, iv, turn.log())
      }
      FreeFlyer => {
        let r = quaternion_at(from, iq + 3)
        let turn = r.conj() * quaternion_at(to, iq + 3)
        let travel = r.to_mat3().tmul_vec(vec3_at(to, iq) - vec3_at(from, iq))
        let step = @spatial.SE3::new(turn.to_mat3(), travel).log()
        put_vec3(out, iv, step.lin)
        put_vec3(out, iv + 3, step.ang)
      }
    }
  }
  out
}
