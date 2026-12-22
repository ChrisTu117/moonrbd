// A double pendulum swinging under gravity. moonrbd's forward dynamics
// (ABA) is checked against the textbook closed-form equations of motion
// at every step, and total energy is tracked over 10 s of simulation.
// The program aborts if either check fails.

///|
let m1 : Double = 1.0

///|
let m2 : Double = 0.5

///|
let l1 : Double = 1.0

///|
let l2 : Double = 0.7

///|
let g : Double = 9.81

///|
/// Two hinges about x; each link is a point mass at its far end.
fn build() -> @rbd.Model {
  let model = @rbd.Model::new()
  let x = @spatial.Vec3::new(1.0, 0.0, 0.0)
  let point = fn(m : Double, l : Double) {
    @spatial.Inertia::new(
      m,
      @spatial.Vec3::new(0.0, 0.0, -l),
      @spatial.Mat3::zero(),
    )
  }
  let shoulder = model.add_joint(
    0,
    Revolute(x),
    @spatial.SE3::identity(),
    "shoulder",
  )
  model.append_body(shoulder, point(m1, l1))
  let elbow = model.add_joint(
    shoulder,
    Revolute(x),
    @spatial.SE3::new(
      @spatial.Mat3::identity(),
      @spatial.Vec3::new(0.0, 0.0, -l1),
    ),
    "elbow",
  )
  model.append_body(elbow, point(m2, l2))
  model
}

///|
/// Closed-form accelerations, with both angles measured from the downward
/// vertical (absolute angles t1 and t2 = q1 + q2).
fn closed_form(
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> FixedArray[Double] {
  let t1 = q[0]
  let t2 = q[0] + q[1]
  let w1 = v[0]
  let w2 = v[0] + v[1]
  let d = t1 - t2
  let den = 2.0 * m1 + m2 - m2 * @math.cos(2.0 * d)
  let a1 = (
      -g * (2.0 * m1 + m2) * @math.sin(t1) -
      m2 * g * @math.sin(t1 - 2.0 * t2) -
      2.0 * @math.sin(d) * m2 * (w2 * w2 * l2 + w1 * w1 * l1 * @math.cos(d))
    ) /
    (l1 * den)
  let a2 = 2.0 *
    @math.sin(d) *
    (
      w1 * w1 * l1 * (m1 + m2) +
      g * (m1 + m2) * @math.cos(t1) +
      w2 * w2 * l2 * m2 * @math.cos(d)
    ) /
    (l2 * den)
  [a1, a2 - a1]
}

///|
fn main {
  let model = build()
  let q : FixedArray[Double] = [2.0, -1.0]
  let v : FixedArray[Double] = [0.0, 0.5]
  let tau : FixedArray[Double] = [0.0, 0.0]
  let energy = fn() {
    @rbd.kinetic_energy(model, q, v) + @rbd.potential_energy(model, q)
  }
  let e0 = energy()
  let dt = 1.0e-3
  let mut worst = 0.0
  let mut max_drift = 0.0
  let acc = fn(q : FixedArray[Double], v : FixedArray[Double]) {
    let a = @rbd.aba(model, q, v, tau)
    let want = closed_form(q, v)
    for k in 0..<2 {
      let err = (a[k] - want[k]).abs()
      if err > worst {
        worst = err
      }
    }
    a
  }
  let step = fn(
    x : FixedArray[Double],
    d : FixedArray[Double],
    h : Double,
  ) -> FixedArray[Double] {
    [x[0] + h * d[0], x[1] + h * d[1]]
  }
  for n in 1..<=10000 {
    // Classical Runge-Kutta.
    let a1 = acc(q, v)
    let q2 = step(q, v, dt / 2.0)
    let v2 = step(v, a1, dt / 2.0)
    let a2 = acc(q2, v2)
    let q3 = step(q, v2, dt / 2.0)
    let v3 = step(v, a2, dt / 2.0)
    let a3 = acc(q3, v3)
    let q4 = step(q, v3, dt)
    let v4 = step(v, a3, dt)
    let a4 = acc(q4, v4)
    for k in 0..<2 {
      q[k] = q[k] + dt / 6.0 * (v[k] + 2.0 * v2[k] + 2.0 * v3[k] + v4[k])
      v[k] = v[k] + dt / 6.0 * (a1[k] + 2.0 * a2[k] + 2.0 * a3[k] + a4[k])
    }
    let drift = (energy() - e0).abs()
    if drift > max_drift {
      max_drift = drift
    }
    if n % 2000 == 0 {
      let t = n.to_double() * dt
      println("t = \{t} s  q = [\{fmt(q[0])}, \{fmt(q[1])}] rad")
    }
  }
  println("largest |ABA - closed form| = \{worst} rad/s^2")
  println("largest energy drift over 10 s = \{max_drift} J (E0 = \{fmt(e0)} J)")
  if worst > 1.0e-10 {
    abort("ABA disagrees with the closed-form equations of motion")
  }
  if max_drift > 1.0e-6 {
    abort("energy drift too large")
  }
  println("ok")
}

///|
fn fmt(x : Double) -> String {
  let r = @math.round(x * 10000.0) / 10000.0
  r.to_string()
}
