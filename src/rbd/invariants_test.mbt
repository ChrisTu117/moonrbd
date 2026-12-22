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
test "frame Jacobian matches a central finite difference of its position" {
  let m = build(manipulator_joints)
  let tool = m.add_frame(
    "tip",
    m.njoints() - 1,
    @spatial.SE3::new(
      @spatial.Mat3::from_rpy(0.2, 0.1, -0.3),
      @spatial.Vec3::new(0.05, 0.0, 0.1),
    ),
  )
  let n = m.nv
  let q = FixedArray::make(n, 0.0)
  let v = FixedArray::make(n, 0.0)
  for k in 0..<n {
    q[k] = 0.3 * k.to_double() - 0.5
    v[k] = @math.cos(1.3 * k.to_double())
  }
  let h = 1.0e-6
  let moved = fn(s : Double) {
    let qs = FixedArray::make(n, 0.0)
    for k in 0..<n {
      qs[k] = q[k] + s * v[k]
    }
    @rbd.frame_placement(m, qs, tool).trans
  }
  let fd = (moved(h) - moved(-h)).scale(0.5 / h)
  let jv = @rbd.frame_jacobian(m, q, tool, reference=LocalWorldAligned).mul_vec(
    v,
  )
  for r in 0..<3 {
    near("d/dt p[\{r}]", jv[r], fd.at(r), 1.0e-7)
  }
}

///|
test "dynamics derivatives match central finite differences" {
  let m = build(manipulator_joints)
  let n = m.nv
  let q = FixedArray::make(n, 0.0)
  let v = FixedArray::make(n, 0.0)
  let a = FixedArray::make(n, 0.0)
  for k in 0..<n {
    q[k] = 0.7 * @math.sin(2.0 * k.to_double() + 0.5)
    v[k] = @math.cos(k.to_double())
    a[k] = 0.5 - 0.2 * k.to_double()
  }
  let d = @rbd.rnea_derivatives(m, q, v, a)
  let f = @rbd.aba_derivatives(m, q, v, a)
  let h = 1.0e-6
  let bump = fn(x : FixedArray[Double], k : Int32, s : Double) {
    let y = x.copy()
    y[k] = y[k] + s
    y
  }
  for k in 0..<n {
    let tq = @rbd.rnea(m, bump(q, k, h), v, a)
    let tq_ = @rbd.rnea(m, bump(q, k, -h), v, a)
    let tv = @rbd.rnea(m, q, bump(v, k, h), a)
    let tv_ = @rbd.rnea(m, q, bump(v, k, -h), a)
    let aq = @rbd.aba(m, bump(q, k, h), v, a)
    let aq_ = @rbd.aba(m, bump(q, k, -h), v, a)
    let av = @rbd.aba(m, q, bump(v, k, h), a)
    let av_ = @rbd.aba(m, q, bump(v, k, -h), a)
    for r in 0..<n {
      let s = 0.5 / h
      near("dtau/dq", d.dtau_dq.at(r, k), (tq[r] - tq_[r]) * s, 1.0e-6)
      near("dtau/dv", d.dtau_dv.at(r, k), (tv[r] - tv_[r]) * s, 1.0e-6)
      near("dqdd/dq", f.dqdd_dq.at(r, k), (aq[r] - aq_[r]) * s, 1.0e-6)
      near("dqdd/dv", f.dqdd_dv.at(r, k), (av[r] - av_[r]) * s, 1.0e-6)
    }
  }
}
