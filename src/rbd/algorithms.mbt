// Kinematics and dynamics algorithms over a Model, following Featherstone,
// "Rigid Body Dynamics Algorithms" (2008), in the frame conventions of
// Pinocchio: every quantity of joint i is expressed in joint i's frame.

///|
/// Placements of every joint frame: `to_parent[i]` in its parent joint
/// frame, `to_world[i]` in the world frame.
pub(all) struct Kinematics {
  to_parent : Array[@spatial.SE3]
  to_world : Array[@spatial.SE3]
}

///|
/// Abort if `q` is not a configuration of the model: wrong length, or a
/// quaternion that is not normalised, most often because it was left at
/// zero. The tolerance is far above the rounding errors of a simulation.
fn check_configuration(
  model : Model,
  q : FixedArray[Double],
  what : String,
) -> Unit {
  if q.length() != model.nq {
    abort("\{what}: q has \{q.length()} entries, model has nq = \{model.nq}")
  }
  for i in 1..<model.njoints() {
    let at = match model.kinds[i] {
      Revolute(_) | Prismatic(_) => continue
      Spherical => model.idx_q[i]
      FreeFlyer => model.idx_q[i] + 3
    }
    let mut n2 = 0.0
    for k in at..<(at + 4) {
      n2 = n2 + q[k] * q[k]
    }
    if !((n2 - 1.0).abs() <= 1.0e-3) {
      abort(
        "\{what}: the quaternion of joint \"\{model.names[i]}\", q[\{at}] to q[\{at + 3}], has length \{n2.sqrt()} instead of 1; start from model.neutral() and step with integrate",
      )
    }
  }
}

///|
/// Abort if `x`, called `name` in the message, does not have one entry per
/// degree of freedom.
fn check_vector(
  model : Model,
  x : FixedArray[Double],
  name : String,
  what : String,
) -> Unit {
  if x.length() != model.nv {
    abort(
      "\{what}: \{name} has \{x.length()} entries, model has nv = \{model.nv}",
    )
  }
}

///|
/// Forward kinematics: the placement of every joint frame for
/// configuration `q`.
pub fn forward_kinematics(model : Model, q : FixedArray[Double]) -> Kinematics {
  check_configuration(model, q, "forward_kinematics")
  let n = model.njoints()
  let to_parent = Array::make(n, @spatial.SE3::identity())
  let to_world = Array::make(n, @spatial.SE3::identity())
  for i in 1..<n {
    to_parent[i] = model.placements[i] *
      model.kinds[i].transform(q, model.idx_q[i])
    to_world[i] = to_world[model.parents[i]] * to_parent[i]
  }
  { to_parent, to_world, }
}

///|
/// Joint velocity S q-dot of joint `i`.
fn joint_motion(
  model : Model,
  s : Array[@spatial.Motion],
  i : Int32,
  x : FixedArray[Double],
) -> @spatial.Motion {
  let iv = model.idx_v[i]
  let mut m = @spatial.Motion::zero()
  for k, col in s {
    m = m + col.scale(x[iv + k])
  }
  m
}

///|
/// Body velocities of every joint frame, in their own frames.
fn velocities(
  model : Model,
  kin : Kinematics,
  subspaces : Array[Array[@spatial.Motion]],
  v : FixedArray[Double],
) -> Array[@spatial.Motion] {
  let n = model.njoints()
  let vel = Array::make(n, @spatial.Motion::zero())
  for i in 1..<n {
    let vj = joint_motion(model, subspaces[i], i, v)
    vel[i] = kin.to_parent[i].act_inv_motion(vel[model.parents[i]]) + vj
  }
  vel
}

///|
fn subspaces(model : Model) -> Array[Array[@spatial.Motion]] {
  let out = []
  for k in model.kinds {
    out.push(k.subspace())
  }
  out
}

///|
/// Inverse dynamics by the recursive Newton-Euler algorithm (RNEA): the
/// joint forces tau that produce acceleration `a` at configuration `q` and
/// velocity `v`, including gravity.
pub fn rnea(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  a : FixedArray[Double],
) -> FixedArray[Double] {
  check_configuration(model, q, "rnea")
  check_vector(model, v, "v", "rnea")
  check_vector(model, a, "a", "rnea")
  let n = model.njoints()
  let kin = forward_kinematics(model, q)
  let sub = subspaces(model)
  let vel = Array::make(n, @spatial.Motion::zero())
  let acc = Array::make(n, @spatial.Motion::zero())
  let f = Array::make(n, @spatial.Force::zero())
  // Gravity enters as an upward acceleration of the base.
  acc[0] = -model.gravity
  for i in 1..<n {
    let p = model.parents[i]
    let vj = joint_motion(model, sub[i], i, v)
    vel[i] = kin.to_parent[i].act_inv_motion(vel[p]) + vj
    acc[i] = kin.to_parent[i].act_inv_motion(acc[p]) +
      joint_motion(model, sub[i], i, a) +
      vel[i].cross(vj)
    let inertia = model.inertias[i]
    f[i] = inertia.mul_motion(acc[i]) +
      vel[i].cross_force(inertia.mul_motion(vel[i]))
  }
  let tau = FixedArray::make(model.nv, 0.0)
  for ii in 1..<n {
    let i = n - ii
    let iv = model.idx_v[i]
    for k, col in sub[i] {
      tau[iv + k] = col.dot(f[i])
    }
    let p = model.parents[i]
    if p > 0 {
      f[p] = f[p] + kin.to_parent[i].act_force(f[i])
    }
  }
  tau
}

///|
/// Joint forces that balance gravity at configuration `q`.
pub fn gravity_torques(
  model : Model,
  q : FixedArray[Double],
) -> FixedArray[Double] {
  let z = FixedArray::make(model.nv, 0.0)
  rnea(model, q, z, z)
}

///|
/// Coriolis, centrifugal and gravity terms C(q, v) v + g(q).
pub fn nonlinear_effects(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> FixedArray[Double] {
  rnea(model, q, v, FixedArray::make(model.nv, 0.0))
}

///|
/// Joint-space mass matrix M(q) by the composite rigid body algorithm
/// (CRBA). The full symmetric matrix is returned.
pub fn crba(model : Model, q : FixedArray[Double]) -> Matrix {
  check_configuration(model, q, "crba")
  let n = model.njoints()
  let kin = forward_kinematics(model, q)
  let sub = subspaces(model)
  let mm = Matrix::zero(model.nv, model.nv)
  let comp = Array::make(n, @spatial.Inertia::zero())
  for i in 1..<n {
    comp[i] = model.inertias[i]
  }
  for ii in 1..<n {
    let i = n - ii
    let iv = model.idx_v[i]
    // Forces needed to accelerate the subtree of i along each column of S.
    let forces = []
    for col in sub[i] {
      forces.push(comp[i].mul_motion(col))
    }
    for a, sa in sub[i] {
      for b, fb in forces {
        mm.set(iv + a, iv + b, sa.dot(fb))
      }
    }
    // Carry the forces up to every ancestor.
    let mut j = i
    while model.parents[j] > 0 {
      for b in 0..<forces.length() {
        forces[b] = kin.to_parent[j].act_force(forces[b])
      }
      j = model.parents[j]
      let jv = model.idx_v[j]
      for a, sa in sub[j] {
        for b, fb in forces {
          let x = sa.dot(fb)
          mm.set(jv + a, iv + b, x)
          mm.set(iv + b, jv + a, x)
        }
      }
    }
    let p = model.parents[i]
    if p > 0 {
      comp[p] = comp[p] + kin.to_parent[i].act_inertia(comp[i])
    }
  }
  mm
}

///|
/// Forward dynamics by the articulated-body algorithm (ABA): the joint
/// accelerations produced by joint forces `tau` at configuration `q` and
/// velocity `v`, including gravity. O(n) in the number of joints.
pub fn aba(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  tau : FixedArray[Double],
) -> FixedArray[Double] {
  check_configuration(model, q, "aba")
  check_vector(model, v, "v", "aba")
  check_vector(model, tau, "tau", "aba")
  let n = model.njoints()
  let kin = forward_kinematics(model, q)
  let sub = subspaces(model)
  let vel = Array::make(n, @spatial.Motion::zero())
  let bias = Array::make(n, @spatial.Motion::zero())
  let ia = Array::make(n, @spatial.Mat6::zero())
  let pa = Array::make(n, @spatial.Force::zero())
  // Pass 1: velocities, bias accelerations, rigid-body inertias.
  for i in 1..<n {
    let p = model.parents[i]
    let vj = joint_motion(model, sub[i], i, v)
    vel[i] = kin.to_parent[i].act_inv_motion(vel[p]) + vj
    bias[i] = vel[i].cross(vj)
    let inertia = model.inertias[i]
    ia[i] = @spatial.Mat6::from_inertia(inertia)
    pa[i] = vel[i].cross_force(inertia.mul_motion(vel[i]))
  }
  // Pass 2: articulated inertias, from the leaves to the root.
  let us = Array::make(n, [])
  let dinv = Array::make(n, FixedArray::make(0, 0.0))
  let u = Array::make(n, FixedArray::make(0, 0.0))
  for ii in 1..<n {
    let i = n - ii
    let nv = sub[i].length()
    let iv = model.idx_v[i]
    let ucols = []
    for col in sub[i] {
      ucols.push(ia[i].mul_motion(col))
    }
    let d = FixedArray::make(nv * nv, 0.0)
    for a in 0..<nv {
      for b in 0..<nv {
        d[nv * a + b] = sub[i][a].dot(ucols[b])
      }
    }
    let di = invert_small(d, nv)
    let ui = FixedArray::make(nv, 0.0)
    for a in 0..<nv {
      ui[a] = tau[iv + a] - sub[i][a].dot(pa[i])
    }
    us[i] = ucols
    dinv[i] = di
    u[i] = ui
    let p = model.parents[i]
    if p > 0 {
      // Ia = IA - U D^-1 U^T, pa = pA + Ia c + U D^-1 u.
      let iacc = ia[i].copy()
      iacc.sub_weighted_outer(ucols, di, ucols)
      let mut pai = pa[i] + iacc.mul_motion(bias[i])
      for a in 0..<nv {
        let mut s = 0.0
        for b in 0..<nv {
          s = s + di[nv * a + b] * ui[b]
        }
        pai = pai + ucols[a].scale(s)
      }
      ia[p].add_assign(kin.to_parent[i].act_mat6(iacc))
      pa[p] = pa[p] + kin.to_parent[i].act_force(pai)
    }
  }
  // Pass 3: accelerations, from the root to the leaves.
  let qdd = FixedArray::make(model.nv, 0.0)
  let acc = Array::make(n, @spatial.Motion::zero())
  acc[0] = -model.gravity
  for i in 1..<n {
    let p = model.parents[i]
    let nv = sub[i].length()
    let iv = model.idx_v[i]
    let ai = kin.to_parent[i].act_inv_motion(acc[p]) + bias[i]
    let rhs = FixedArray::make(nv, 0.0)
    for a in 0..<nv {
      rhs[a] = u[i][a] - ai.dot(us[i][a])
    }
    let mut acc_i = ai
    for a in 0..<nv {
      let mut s = 0.0
      for b in 0..<nv {
        s = s + dinv[i][nv * a + b] * rhs[b]
      }
      qdd[iv + a] = s
      acc_i = acc_i + sub[i][a].scale(s)
    }
    acc[i] = acc_i
  }
  qdd
}

///|
/// Kinetic energy of the whole model at configuration `q` and velocity `v`.
pub fn kinetic_energy(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> Double {
  check_configuration(model, q, "kinetic_energy")
  check_vector(model, v, "v", "kinetic_energy")
  let kin = forward_kinematics(model, q)
  let vel = velocities(model, kin, subspaces(model), v)
  let mut e = 0.0
  for i in 1..<model.njoints() {
    e = e + model.inertias[i].kinetic_energy(vel[i])
  }
  e
}

///|
/// Gravitational potential energy, zero at the world origin.
pub fn potential_energy(model : Model, q : FixedArray[Double]) -> Double {
  let kin = forward_kinematics(model, q)
  let mut e = 0.0
  for i in 1..<model.njoints() {
    let inertia = model.inertias[i]
    let c = kin.to_world[i].act_point(inertia.com)
    e = e - inertia.mass * model.gravity.lin.dot(c)
  }
  e
}

///|
/// Centre of mass of the whole model in the world frame; the world origin
/// if no moving body has mass.
pub fn center_of_mass(model : Model, q : FixedArray[Double]) -> @spatial.Vec3 {
  let kin = forward_kinematics(model, q)
  let mut m = 0.0
  let mut s = @spatial.Vec3::zero()
  for i in 1..<model.njoints() {
    let inertia = model.inertias[i]
    s = s + kin.to_world[i].act_point(inertia.com).scale(inertia.mass)
    m = m + inertia.mass
  }
  if m == 0.0 {
    s
  } else {
    s.scale(1.0 / m)
  }
}
