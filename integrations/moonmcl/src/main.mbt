// moonmcl's controllers on a robot from a URDF file, with moonrbd as the
// model of the robot.
//
// moonmcl (https://github.com/moonbitstack/moonmcl) is a motion control
// library for MoonBit. Its computed-torque controller asks for a mass matrix
// and gravity forces, its iterative LQR for a plant that can take a step and
// differentiate it. Here both get them from moonrbd. The program aborts if
// one of them does not bring the arm to its goal.

///|
/// A robot whose joints all turn or slide, as moonmcl sees a plant: the
/// state is q followed by `scale` v, the input the joint forces. A step
/// holds the forces for `dt` (semi-implicit Euler).
///
/// The iterative LQR weights all states alike, so `scale` decides how much a
/// speed counts against a position error.
struct Robot {
  model : @rbd.Model
  scale : Double
}

///|
fn vector(x : FixedArray[Double]) -> @moonvec.NDArray {
  @spec.vof(x[:])
}

///|
fn array(x : @moonvec.NDArray) -> FixedArray[Double] {
  FixedArray::makei(@spec.vlen(x), i => @spec.vget(x, i))
}

///|
fn matrix(m : @rbd.Matrix) -> @moonvec.NDArray {
  let out = @spec.mzeros(m.rows, m.cols)
  for r in 0..<m.rows {
    for c in 0..<m.cols {
      @spec.mset(out, r, c, m.at(r, c))
    }
  }
  out
}

///|
fn Robot::state(
  self : Robot,
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> @moonvec.NDArray {
  let n = self.model.nv
  vector(
    FixedArray::makei(2 * n, i => {
      if i < n {
        q[i]
      } else {
        self.scale * v[i - n]
      }
    }),
  )
}

///|
fn Robot::split(
  self : Robot,
  x : @moonvec.NDArray,
) -> (FixedArray[Double], FixedArray[Double]) {
  let n = self.model.nv
  (
    FixedArray::makei(n, i => @spec.vget(x, i)),
    FixedArray::makei(n, i => @spec.vget(x, n + i) / self.scale),
  )
}

///|
impl @spec.Model for Robot with fn step(self, x, u, dt) {
  let (q, v) = self.split(x)
  let v = @common.add_scaled(v, @rbd.aba(self.model, q, v, array(u)), dt)
  self.state(@common.add_scaled(q, v, dt), v)
}

///|
impl @spec.Model for Robot with fn observe(_, x) {
  x
}

///|
/// The exact derivative of `step`. Without this function moonmcl would use
/// finite differences, 4 nv calls of `step`.
impl @spec.Model for Robot with fn step_jacobian(self, x, u, dt) {
  let (q, v) = self.split(x)
  let n = self.model.nv
  let d = @rbd.aba_derivatives(self.model, q, v, array(u))
  let j = @spec.mzeros(2 * n, 2 * n)
  for r in 0..<n {
    for c in 0..<n {
      let one = if r == c { 1.0 } else { 0.0 }
      let vq = dt * d.dqdd_dq.at(r, c)
      let vv = one + dt * d.dqdd_dv.at(r, c)
      @spec.mset(j, r, c, one + dt * vq)
      @spec.mset(j, r, n + c, dt * vv / self.scale)
      @spec.mset(j, n + r, c, self.scale * vq)
      @spec.mset(j, n + r, n + c, vv)
    }
  }
  j
}

///|
/// The same robot, with moonmcl's finite differences.
struct WithoutDerivatives(Robot)

///|
impl @spec.Model for WithoutDerivatives with fn step(self, x, u, dt) {
  @spec.Model::step(self.0, x, u, dt)
}

///|
impl @spec.Model for WithoutDerivatives with fn observe(_, x) {
  x
}

///|
let start : FixedArray[Double] = [0.0, 0.4, 0.9, 0.0, 0.6, 0.0]

///|
let goal : FixedArray[Double] = [0.6, 0.2, 1.2, -0.4, 0.9, 0.3]

///|
/// Largest difference between the exact step derivative and moonmcl's
/// finite differences, at a state where every joint moves.
fn check_derivatives(robot : Robot) -> Double {
  let n = robot.model.nv
  let x = robot.state(
    FixedArray::makei(n, i => 0.5 * @math.sin((3 * i + 1).to_double())),
    FixedArray::makei(n, i => 2.0 * @math.cos((2 * i).to_double())),
  )
  let u = vector(FixedArray::makei(n, i => 10.0 * @math.cos(i.to_double())))
  let exact = @spec.Model::step_jacobian(robot, x, u, 0.02)
  let numeric = @spec.Model::step_jacobian(
    WithoutDerivatives(robot),
    x,
    u,
    0.02,
  )
  let mut worst = 0.0
  for r in 0..<(2 * n) {
    for c in 0..<(2 * n) {
      worst = worst.max(
        (@spec.mget(exact, r, c) - @spec.mget(numeric, r, c)).abs(),
      )
    }
  }
  worst
}

///|
/// Joint error after moonmcl's computed-torque controller has moved the
/// simulated arm for 2 s.
fn computed_torque(arm : @rbd.Model) -> Double raise {
  let law = @control.ComputedTorque::new(
    inertia=q => matrix(@rbd.crba(arm, array(q))),
    gravity=q => vector(@rbd.gravity_torques(arm, array(q))),
    kp=100.0,
    kd=20.0,
  )
  let rest = FixedArray::make(arm.nv, 0.0)
  let mut q = start
  let mut v = rest
  for _ in 0..<2000 {
    let tau = law.effort(
      q=vector(q),
      qd=vector(v),
      q_desired=vector(goal),
      qd_desired=vector(rest),
      qdd_desired=vector(rest),
    )
    let (q_next, v_next) = @common.simulate(arm, q, v, array(tau), 1.0e-3)
    q = q_next
    v = v_next
  }
  @common.largest(@rbd.difference(arm, q, goal))
}

///|
/// Joint error and speed at the end of a one-second motion planned by
/// moonmcl's iterative LQR.
fn plan(robot : Robot) -> (Double, Double) raise {
  let rest = FixedArray::make(robot.model.nv, 0.0)
  let hold = vector(@rbd.gravity_torques(robot.model, start))
  let dt = 0.02
  let torques = @control.ilqr(
    model=robot,
    start=robot.state(start, rest),
    goal=robot.state(goal, rest),
    controls=Array::make(50, hold),
    dt~,
    config={
      ..@control.ilqr_config,
      input_weight: 1.0e-7,
      regularisation: 1.0e-9,
    },
  )
  let mut x = robot.state(start, rest)
  for u in torques {
    x = @spec.Model::step(robot, x, u, dt)
  }
  let (q, v) = robot.split(x)
  (@common.largest(@rbd.difference(robot.model, q, goal)), @common.largest(v))
}

///|
fn main raise {
  let arm = @urdf.load_urdf(@common.arm_urdf)
  let robot : Robot = { model: arm, scale: 0.1, }
  let derivative_error = check_derivatives(robot)
  let torque_error = computed_torque(arm)
  let (plan_error, plan_speed) = plan(robot)
  println(
    "derivative of a step, exact against finite differences: \{@common.small(derivative_error)}",
  )
  println(
    "computed torque, joint error after 2 s: \{@common.small(torque_error)} rad",
  )
  println(
    "iterative LQR, after a 1 s motion: joint error \{@common.small(plan_error)} rad, speed \{@common.small(plan_speed)} rad/s",
  )
  if !(derivative_error < 1.0e-6 &&
    torque_error < 1.0e-6 &&
    plan_error < 2.0e-3 &&
    plan_speed < 0.1) {
    abort("moonmcl does not bring the arm to its goal")
  }
  println("ok")
}
