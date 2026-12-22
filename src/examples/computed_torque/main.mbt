// Make a six-axis arm follow a fast trajectory.
//
// The controller turns the wanted acceleration into motor torques with rnea,
// the inverse dynamics (computed-torque control). For comparison the same
// trajectory is run without the model's feedforward: the same gains and
// gravity compensation, but nothing that anticipates the acceleration or
// the Coriolis forces. The arm itself is simulated with aba.
//
// Torques are held constant between updates, as motor drives do. That is
// what limits computed torque here: twice as many updates per second leave
// half of the error. The program aborts if the errors are
// larger than that.

///|
/// Wanted position, velocity and acceleration of every joint at time `t`.
fn trajectory(
  t : Double,
) -> (FixedArray[Double], FixedArray[Double], FixedArray[Double]) {
  let centre = [0.0, 0.4, 0.9, 0.0, 0.6, 0.0]
  let w = 3.0 // rad/s
  let phase = fn(i : Int32) { w * t + 0.7 * i.to_double() }
  (
    FixedArray::makei(6, i => centre[i] + 0.5 * @math.sin(phase(i))),
    FixedArray::makei(6, i => 0.5 * w * @math.cos(phase(i))),
    FixedArray::makei(6, i => -0.5 * w * w * @math.sin(phase(i))),
  )
}

///|
/// Largest joint error between 1 s and 2 s, starting 0.1 rad off, with
/// `rate` torque updates per second.
fn run(arm : @rbd.Model, rate : Int32, feedforward~ : Bool) -> Double {
  let dt = 1.0 / rate.to_double()
  let kp = 400.0 // 1/s^2: errors die out like a 20 rad/s critically damped spring
  let kd = 40.0
  let (q0, v0, _) = trajectory(0.0)
  let mut q = q0.map(x => x + 0.1)
  let mut v = v0
  let mut worst = 0.0
  for step in 0..<(2 * rate) {
    let (q_ref, v_ref, a_ref) = trajectory(step.to_double() * dt)
    let error = @rbd.difference(arm, q, q_ref)
    if step >= rate {
      worst = worst.max(@common.largest(error))
    }
    // The acceleration that makes the error die out.
    let a = FixedArray::makei(6, i => {
      kp * error[i] +
      kd * (v_ref[i] - v[i]) +
      (if feedforward { a_ref[i] } else { 0.0 })
    })
    let tau = if feedforward {
      @rbd.rnea(arm, q, v, a)
    } else {
      @rbd.rnea(arm, q, FixedArray::make(6, 0.0), a)
    }
    let (q_next, v_next) = @common.simulate(arm, q, v, tau, dt)
    q = q_next
    v = v_next
  }
  worst
}

///|
fn main raise {
  let arm = @urdf.load_urdf(@common.arm_urdf)
  let plain = run(arm, 1000, feedforward=false)
  let computed = run(arm, 1000, feedforward=true)
  let faster = run(arm, 2000, feedforward=true)
  println("largest joint error once settled, 0.5 rad sine at 3 rad/s:")
  println(
    "  gains and gravity compensation, 1 kHz: \{@common.small(plain)} rad",
  )
  println(
    "  computed torque (rnea), 1 kHz:         \{@common.small(computed)} rad",
  )
  println(
    "  computed torque (rnea), 2 kHz:         \{@common.small(faster)} rad",
  )
  if !(computed < 0.02 * plain && faster < 0.6 * computed) {
    abort("computed torque does not track the trajectory")
  }
  println("ok")
}
