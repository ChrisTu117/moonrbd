// Inverse kinematics: find joint angles that put the tool at a given pose.
//
// Newton's method with damping. The error is the motion that would take the
// tool to the target, log(T^-1 T_target), and the tool's local Jacobian says
// how the joints produce such a motion. The program aborts if a target is
// not reached.

///|
/// Joint angles that place `frame` at `target`, starting from `start`, and
/// the number of steps taken; None if it does not converge.
fn solve(
  model : @rbd.Model,
  frame : Int32,
  target : @spatial.SE3,
  start : FixedArray[Double],
) -> (FixedArray[Double], Int32)? {
  let mut q = start
  for step in 0..<100 {
    let at = @rbd.frame_placement(model, q, frame)
    let m = (at.inverse() * target).log()
    let error = FixedArray::makei(6, r => m.at(r))
    let size = @common.largest(error)
    if size < 1.0e-12 {
      return Some((q, step))
    }
    // dq = J^T (J J^T + damping)^-1 error. The damping keeps steps finite
    // near singular poses and fades as the error does.
    let j = @rbd.frame_jacobian(model, q, frame)
    let a = j * j.transpose()
    let damping = 1.0e-2 * size * size + 1.0e-15
    for r in 0..<6 {
      a.set(r, r, a.at(r, r) + damping)
    }
    let dq = j.transpose().mul_vec(a.cholesky_solve(error))
    // Far from the target, do not turn any joint by more than 0.5 rad.
    let limit = 0.5 / @common.largest(dq).max(0.5)
    q = @rbd.integrate(model, q, dq, dt=limit)
  }
  None
}

///|
fn main raise {
  let arm = @urdf.load_urdf(@common.arm_urdf)
  let tool = arm.frame_id("tool").unwrap()
  let start : FixedArray[Double] = [0.0, 0.4, 0.9, 0.0, 0.6, 0.0]
  let mut most = 0
  let mut worst = 0.0
  let targets = 50
  for k in 0..<targets {
    // A pose the arm can certainly reach: that of some other joint angles.
    let hidden = FixedArray::makei(6, i => {
      start[i] + 0.9 * @math.sin((7 * k + 3 * i + 1).to_double())
    })
    let target = @rbd.frame_placement(arm, hidden, tool)
    guard solve(arm, tool, target, start) is Some((q, steps)) else {
      abort("target \{k} not reached")
    }
    let error = (@rbd.frame_placement(arm, q, tool).inverse() * target).log()
    worst = worst.max(error.lin.norm()).max(error.ang.norm())
    if steps > most {
      most = steps
    }
  }
  println("\{targets} tool poses reached in at most \{most} steps each")
  println("largest remaining error: \{@common.small(worst)} (m or rad)")
  if !(worst < 1.0e-10) {
    abort("a pose is off")
  }
  println("ok")
}
