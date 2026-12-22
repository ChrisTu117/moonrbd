// Properties that must hold for any model, checked without reference
// data, plus closed-form results for a simple pendulum.

///|
/// A tree whose joints are not numbered depth-first (joint 3 hangs off
/// joint 1 after joint 2 hangs off the world), mixing every joint type.
fn awkward_tree() -> @rbd.Model {
  let m = @rbd.Model::new()
  let ax = @spatial.Vec3::new(0.6, -0.48, 0.64)
  let place = fn(k : Double) {
    @spatial.SE3::new(
      @spatial.Mat3::from_rpy(0.3 * k, -0.2 * k, 0.1 + k),
      @spatial.Vec3::new(0.1 * k, -0.2, 0.15 * k),
    )
  }
  let body = fn(k : Double) {
    @spatial.Inertia::new(
      1.0 + 0.5 * k,
      @spatial.Vec3::new(0.05 * k, 0.1, -0.03 * k),
      @spatial.Mat3::symmetric(0.3 + k, 0.01, -0.02, 0.4, 0.03, 0.5 + k),
    )
  }
  let kinds : Array[(Int32, @rbd.JointKind)] = [
    (0, Revolute(ax)),
    (0, Prismatic(@spatial.Vec3::new(0.0, 0.0, 1.0))),
    (1, Spherical),
    (2, Revolute(@spatial.Vec3::new(1.0, 0.0, 0.0))),
    (3, FreeFlyer),
    (1, Prismatic(ax)),
  ]
  for k, pk in kinds {
    let x = k.to_double()
    let id = m.add_joint(pk.0, pk.1, place(x), "j\{k}")
    m.append_body(id, body(x))
  }
  m
}

///|
fn awkward_state() -> (FixedArray[Double], FixedArray[Double]) {
  let m = awkward_tree()
  let q = m.neutral()
  // Revolute, prismatic, spherical quaternion, revolute, free flyer, prismatic.
  let raw : FixedArray[Double] = [
    0.7, -0.3, 0.1, 0.5, -0.2, 0.8, 1.2, 0.4, -0.1, 0.2, 0.3, -0.6, 0.2, 0.7, 0.25,
  ]
  for k in 0..<q.length() {
    q[k] = raw[k]
  }
  normalize(q, 2)
  normalize(q, 10)
  let v : FixedArray[Double] = FixedArray::make(m.nv, 0.0)
  for k in 0..<m.nv {
    v[k] = @math.sin(1.7 * k.to_double() + 0.3)
  }
  (q, v)
}

///|
fn normalize(q : FixedArray[Double], at : Int32) -> Unit {
  let n = (q[at] * q[at] +
  q[at + 1] * q[at + 1] +
  q[at + 2] * q[at + 2] +
  q[at + 3] * q[at + 3]).sqrt()
  for k in 0..<4 {
    q[at + k] = q[at + k] / n
  }
}

///|
fn near(what : String, got : Double, want : Double, tol : Double) -> Unit raise {
  if !((got - want).abs() <= tol * (1.0 + want.abs())) {
    fail("\{what}: got \{got}, expected \{want}")
  }
}

///|
test "mass matrix equals RNEA columns on a non-depth-first tree" {
  let m = awkward_tree()
  assert_eq(m.nq, 15)
  assert_eq(m.nv, 13)
  let (q, _) = awkward_state()
  let mm = @rbd.crba(m, q)
  let z = FixedArray::make(m.nv, 0.0)
  let g = @rbd.gravity_torques(m, q)
  for c in 0..<m.nv {
    let e = FixedArray::make(m.nv, 0.0)
    e[c] = 1.0
    let col = @rbd.rnea(m, q, z, e)
    for r in 0..<m.nv {
      near("M[\{r},\{c}]", mm.at(r, c), col[r] - g[r], 1.0e-12)
      near("M symmetric", mm.at(r, c), mm.at(c, r), 1.0e-12)
    }
  }
}

///|
test "ABA inverts RNEA and agrees with M^-1 (tau - nle)" {
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let a = FixedArray::make(m.nv, 0.0)
  for k in 0..<m.nv {
    a[k] = @math.cos(0.9 * k.to_double())
  }
  let tau = @rbd.rnea(m, q, v, a)
  let back = @rbd.aba(m, q, v, tau)
  for k in 0..<m.nv {
    near("aba(rnea(a))[\{k}]", back[k], a[k], 1.0e-10)
  }
  // Same answer through the mass matrix (also checks it is positive
  // definite, or the Cholesky factorisation aborts).
  let nle = @rbd.nonlinear_effects(m, q, v)
  let rhs = FixedArray::make(m.nv, 0.0)
  for k in 0..<m.nv {
    rhs[k] = tau[k] - nle[k]
  }
  let x = @rbd.crba(m, q).cholesky_solve(rhs)
  for k in 0..<m.nv {
    near("M^-1 (tau - nle)[\{k}]", x[k], a[k], 1.0e-10)
  }
}

///|
test "kinetic energy is v^T M v / 2" {
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let mv = @rbd.crba(m, q).mul_vec(v)
  let mut e = 0.0
  for k in 0..<m.nv {
    e = e + 0.5 * v[k] * mv[k]
  }
  near("kinetic", @rbd.kinetic_energy(m, q, v), e, 1.0e-12)
}

///|
test "dqdd/dtau is the inverse of the mass matrix" {
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let f = @rbd.aba_derivatives(m, q, v, FixedArray::make(m.nv, 0.0))
  let one = f.dqdd_dtau * @rbd.crba(m, q)
  let swapped = @rbd.crba(m, q).transpose() * f.dqdd_dtau.transpose()
  for r in 0..<m.nv {
    for c in 0..<m.nv {
      let want = if r == c { 1.0 } else { 0.0 }
      near("M^-1 M", one.at(r, c), want, 1.0e-13)
      near("(M^-1 M)^T", swapped.at(r, c), one.at(c, r), 1.0e-15)
    }
  }
}

///|
test "joint axes need not have unit length" {
  let arm = fn(k : Double) {
    let m = @rbd.Model::new()
    let axis = @spatial.Vec3::new(0.0, 0.6, 0.8)
    let body = @spatial.Inertia::new(
      1.5,
      @spatial.Vec3::new(0.1, 0.2, 0.3),
      @spatial.Mat3::diag(0.1, 0.2, 0.3),
    )
    let at = @spatial.SE3::new(
      @spatial.Mat3::from_rpy(0.1, 0.2, 0.3),
      @spatial.Vec3::new(0.0, 0.1, 0.5),
    )
    let j1 = m.add_joint(0, Revolute(axis.scale(k)), at, "turn")
    m.append_body(j1, body)
    let j2 = m.add_joint(j1, Prismatic(axis.scale(k)), at, "slide")
    m.append_body(j2, body)
    @rbd.rnea(m, [0.4, 0.2], [1.0, -0.5], [0.3, 0.7])
  }
  let want = arm(1.0)
  for k in [0.01, 3.0] {
    let got = arm(k)
    near("turn", got[0], want[0], 1.0e-14)
    near("slide", got[1], want[1], 1.0e-14)
  }
}

///|
/// A point mass `mass` at distance `len` below a revolute joint about x.
fn pendulum(mass : Double, len : Double) -> @rbd.Model {
  let m = @rbd.Model::new()
  let j = m.add_joint(
    0,
    Revolute(@spatial.Vec3::new(1.0, 0.0, 0.0)),
    @spatial.SE3::identity(),
    "hinge",
  )
  m.append_body(
    j,
    @spatial.Inertia::new(
      mass,
      @spatial.Vec3::new(0.0, 0.0, -len),
      @spatial.Mat3::zero(),
    ),
  )
  m
}

///|
test "simple pendulum: closed-form mass, gravity torque and acceleration" {
  let mass = 2.0
  let len = 0.75
  let g = 9.81
  let m = pendulum(mass, len)
  for th in [-2.5, -0.4, 0.0, 0.3, 1.9] {
    let q : FixedArray[Double] = [th]
    let s = @math.sin(th)
    near("M", @rbd.crba(m, q).at(0, 0), mass * len * len, 1.0e-14)
    near("g(q)", @rbd.gravity_torques(m, q)[0], mass * g * len * s, 1.0e-14)
    near("free fall", @rbd.aba(m, q, [0.8], [0.0])[0], -g / len * s, 1.0e-14)
    near(
      "potential",
      @rbd.potential_energy(m, q),
      -mass * g * len * @math.cos(th),
      1.0e-14,
    )
    near(
      "kinetic",
      @rbd.kinetic_energy(m, q, [0.8]),
      0.5 * mass * len * len * 0.64,
      1.0e-14,
    )
  }
}

///|
test "energy is conserved when a revolute arm swings freely" {
  let m = build(manipulator_joints)
  let n = m.nv
  let q = FixedArray::make(n, 0.0)
  let v = FixedArray::make(n, 0.0)
  for k in 0..<n {
    q[k] = 0.4 * @math.sin(k.to_double() + 1.0)
    v[k] = 0.5 * @math.cos(2.0 * k.to_double())
  }
  let zero = FixedArray::make(n, 0.0)
  let energy = fn(q, v) {
    @rbd.kinetic_energy(m, q, v) + @rbd.potential_energy(m, q)
  }
  let e0 = energy(q, v)
  // Classical Runge-Kutta, 1 s at 1 ms steps.
  let dt = 1.0e-3
  let shifted = fn(x : FixedArray[Double], d : FixedArray[Double], h : Double) {
    let out = FixedArray::make(n, 0.0)
    for k in 0..<n {
      out[k] = x[k] + h * d[k]
    }
    out
  }
  for _ in 0..<1000 {
    let a1 = @rbd.aba(m, q, v, zero)
    let q2 = shifted(q, v, dt / 2.0)
    let v2 = shifted(v, a1, dt / 2.0)
    let a2 = @rbd.aba(m, q2, v2, zero)
    let q3 = shifted(q, v2, dt / 2.0)
    let v3 = shifted(v, a2, dt / 2.0)
    let a3 = @rbd.aba(m, q3, v3, zero)
    let q4 = shifted(q, v3, dt)
    let v4 = shifted(v, a3, dt)
    let a4 = @rbd.aba(m, q4, v4, zero)
    for k in 0..<n {
      q[k] = q[k] + dt / 6.0 * (v[k] + 2.0 * v2[k] + 2.0 * v3[k] + v4[k])
      v[k] = v[k] + dt / 6.0 * (a1[k] + 2.0 * a2[k] + 2.0 * a3[k] + a4[k])
    }
  }
  near("total energy after 1 s", energy(q, v), e0, 1.0e-9)
}

///|
test "frame Jacobian matches a finite difference of the frame's motion" {
  // On a tree with spherical and free-flyer joints: moving q along v for
  // +-h displaces the frame by J v h, in the frame's own coordinates.
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let offset = @spatial.SE3::new(
    @spatial.Mat3::from_rpy(0.2, 0.1, -0.3),
    @spatial.Vec3::new(0.05, 0.0, 0.1),
  )
  let h = 1.0e-5
  for joint in 1..<m.njoints() {
    let tip = m.add_frame("tip\{joint}", joint, offset)
    let at = fn(dt : Double) {
      @rbd.frame_placement(m, @rbd.integrate(m, q, v, dt~), tip)
    }
    let moved = (at(-h).inverse() * at(h)).log().scale(0.5 / h)
    let jv = @rbd.frame_jacobian(m, q, tip).mul_vec(v)
    for r in 0..<6 {
      near("joint \{joint} J v[\{r}]", jv[r], moved.at(r), 1.0e-8)
    }
  }
}

///|
test "dynamics derivatives match central finite differences" {
  // Including the tangent-space q-derivatives of spherical and free-flyer
  // joints, by stepping q with `integrate`.
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let n = m.nv
  let a = FixedArray::makei(n, k => 0.5 - 0.2 * k.to_double())
  let tau = FixedArray::makei(n, k => @math.cos(1.1 * k.to_double()))
  let d = @rbd.rnea_derivatives(m, q, v, a)
  let f = @rbd.aba_derivatives(m, q, v, tau)
  let h = 1.0e-6
  for k in 0..<n {
    let e = FixedArray::make(n, 0.0)
    e[k] = 1.0
    let moved = fn(dt : Double) { @rbd.integrate(m, q, e, dt~) }
    let faster = fn(dv : Double) {
      let x = v.copy()
      x[k] = x[k] + dv
      x
    }
    let slope = fn(
      what : String,
      exact : @rbd.Matrix,
      up : FixedArray[Double],
      down : FixedArray[Double],
    ) raise {
      for r in 0..<n {
        near(what, exact.at(r, k), (up[r] - down[r]) * (0.5 / h), 2.0e-7)
      }
    }
    slope(
      "dtau/dq",
      d.dtau_dq,
      @rbd.rnea(m, moved(h), v, a),
      @rbd.rnea(m, moved(-h), v, a),
    )
    slope(
      "dtau/dv",
      d.dtau_dv,
      @rbd.rnea(m, q, faster(h), a),
      @rbd.rnea(m, q, faster(-h), a),
    )
    slope(
      "dqdd/dq",
      f.dqdd_dq,
      @rbd.aba(m, moved(h), v, tau),
      @rbd.aba(m, moved(-h), v, tau),
    )
    slope(
      "dqdd/dv",
      f.dqdd_dv,
      @rbd.aba(m, q, faster(h), tau),
      @rbd.aba(m, q, faster(-h), tau),
    )
  }
}

///|
test "integrate and difference undo each other" {
  let m = awkward_tree()
  let (q, v) = awkward_state()
  let to = @rbd.integrate(m, q, v, dt=0.8)
  let back = @rbd.difference(m, q, to)
  for k in 0..<m.nv {
    near("difference[\{k}]", back[k], 0.8 * v[k], 1.0e-14)
  }
  let zero = @rbd.difference(m, q, q)
  for k in 0..<m.nv {
    near("no difference", zero[k], 0.0, 1.0e-15)
  }
  // Quaternions stay normalised over many steps.
  let mut x = q
  for _ in 0..<1000 {
    x = @rbd.integrate(m, x, v, dt=0.01)
  }
  for at in [2, 10] {
    let mut n = 0.0
    for k in at..<(at + 4) {
      n = n + x[k] * x[k]
    }
    near("|quaternion|^2", n, 1.0, 1.0e-15)
  }
}

///|
/// Linear momentum of the whole model and its angular momentum about the
/// centre of mass, in world axes. Joint 1 must be a free flyer, so the
/// first six rows of M v are the total momentum, seen from the base.
fn momentum(
  m : @rbd.Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> (@spatial.Vec3, @spatial.Vec3) {
  let mv = @rbd.crba(m, q).mul_vec(v)
  let base = @rbd.forward_kinematics(m, q).to_world[1]
  let h = base.act_force(
    @spatial.Force::new(
      @spatial.Vec3::new(mv[0], mv[1], mv[2]),
      @spatial.Vec3::new(mv[3], mv[4], mv[5]),
    ),
  )
  (h.lin, h.ang - @rbd.center_of_mass(m, q).cross(h.lin))
}

///|
test "a robot in free flight keeps its momentum while its motors work" {
  // The humanoid is thrown and moves its limbs. Motor torques are internal
  // forces: whatever they do, the centre of mass must follow a parabola and
  // the angular momentum about it must not change.
  let m = build(humanoid_joints)
  let n = m.nv
  let mut q = m.neutral()
  let mut v = FixedArray::makei(n, k => 0.4 * @math.sin(k.to_double()))
  let mass = m.total_mass()
  let c0 = @rbd.center_of_mass(m, q)
  let (p0, l0) = momentum(m, q, v)
  let dt = 1.0e-3
  let steps = 200
  let torque = fn(t : Double) {
    FixedArray::makei(n, k => {
      if k < 6 {
        0.0
      } else {
        0.2 * @math.sin(20.0 * t + k.to_double())
      }
    })
  }
  let plus = fn(x : FixedArray[Double], d : FixedArray[Double], h : Double) {
    FixedArray::makei(n, k => x[k] + h * d[k])
  }
  for i in 0..<steps {
    // Midpoint rule.
    let t = i.to_double() * dt
    let a1 = @rbd.aba(m, q, v, torque(t))
    let v_mid = plus(v, a1, dt / 2.0)
    let q_mid = @rbd.integrate(m, q, v, dt=dt / 2.0)
    let a2 = @rbd.aba(m, q_mid, v_mid, torque(t + dt / 2.0))
    q = @rbd.integrate(m, q, v_mid, dt~)
    v = plus(v, a2, dt)
  }
  let t = steps.to_double() * dt
  let (p, l) = momentum(m, q, v)
  let g = m.gravity.lin
  let c = @rbd.center_of_mass(m, q)
  for r in 0..<3 {
    near("momentum[\{r}]", p.at(r), p0.at(r) + mass * g.at(r) * t, 1.0e-5)
    near("angular momentum[\{r}]", l.at(r), l0.at(r), 1.0e-5)
    near(
      "centre of mass[\{r}]",
      c.at(r),
      c0.at(r) + p0.at(r) / mass * t + 0.5 * g.at(r) * t * t,
      1.0e-5,
    )
  }
}
