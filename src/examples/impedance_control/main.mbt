// Impedance control: the tool behaves like a mass on a spring.
//
// The controller pulls the tool towards a fixed pose with a virtual spring;
// the tool's Jacobian turns that force into motor torques (tau = J^T f, plus
// gravity). Damping in proportion to the mass matrix lets every motion of
// the arm die out at the same rate. Someone then leans on the tool with a
// constant force, which reaches the simulated arm through the same
// Jacobian. The tool must come to rest where the spring force equals the
// push: 20 N against 500 N/m is 4 cm. The program aborts if it does not.

///|
fn main raise {
  let arm = @urdf.load_urdf(@common.arm_urdf)
  let tool = arm.frame_id("tool").unwrap()
  let mut q : FixedArray[Double] = [0.0, 0.4, 0.9, 0.0, 0.6, 0.0]
  let mut v = FixedArray::make(arm.nv, 0.0)
  let home = @rbd.frame_placement(arm, q, tool)
  let stiffness = 500.0 // N/m
  let turning_stiffness = 20.0 // N m/rad
  let damping = 12.0 // 1/s
  let push : FixedArray[Double] = [12.0, -16.0, 0.0, 0.0, 0.0, 0.0]
  let dt = 1.0e-3
  let mut offset = @spatial.Vec3::zero()
  for step in 0..<4000 {
    let at = @rbd.frame_placement(arm, q, tool)
    offset = at.trans - home.trans
    // Forces at the tool tip, in world axes.
    let to_joints = @rbd.frame_jacobian(
      arm,
      q,
      tool,
      reference=LocalWorldAligned,
    ).transpose()
    let turned = at.rot.mul_vec((at.rot.transpose() * home.rot).log())
    let spring = FixedArray::makei(6, r => {
      if r < 3 {
        -stiffness * offset.at(r)
      } else {
        turning_stiffness * turned.at(r - 3)
      }
    })
    let gravity = @rbd.gravity_torques(arm, q)
    let brake = @rbd.crba(arm, q).mul_vec(v)
    let motors = @common.add_scaled(
      @common.add_scaled(gravity, to_joints.mul_vec(spring), 1.0),
      brake,
      -damping,
    )
    let tau = @common.add_scaled(motors, to_joints.mul_vec(push), 1.0)
    let (q_next, v_next) = @common.simulate(arm, q, v, tau, dt)
    q = q_next
    v = v_next
    if step % 1000 == 999 {
      let t = (step + 1).to_double() * dt
      println(
        "t = \{t} s  tool moved [\{@common.fixed(offset.x)}, \{@common.fixed(offset.y)}, \{@common.fixed(offset.z)}] m",
      )
    }
  }
  let want = @spatial.Vec3::new(12.0, -16.0, 0.0).scale(1.0 / stiffness)
  let miss = (offset - want).norm()
  println("push / stiffness = [\{want.x}, \{want.y}, \{want.z}] m")
  println("difference: \{@common.small(miss)} m")
  if !(miss < 1.0e-5) {
    abort("the tool does not rest where the spring balances the push")
  }
  println("ok")
}
