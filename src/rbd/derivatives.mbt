// Exact partial derivatives of inverse and forward dynamics, by
// differentiating each pass of the RNEA in forward mode: one tangent pass
// per degree of freedom, over the joints it moves and the ones that carry
// them.
//
// Configuration derivatives are taken in the tangent space, as in
// Pinocchio: moving joint j by dq along its k-th degree of freedom changes
// its transform from X to X exp(S_k dq), a small motion of the child frame
// along its own subspace. For revolute and prismatic joints this is the
// ordinary derivative in q; for spherical and free-flyer joints it is the
// derivative with respect to a local rotation (and translation).

///|
/// Partial derivatives of joint forces with respect to q (in the tangent
/// space), v and a. Each is nv x nv; `dtau_da` is the mass matrix.
pub(all) struct RneaDerivatives {
  dtau_dq : Matrix
  dtau_dv : Matrix
  dtau_da : Matrix
}

///|
/// Partial derivatives of joint accelerations with respect to q (in the
/// tangent space), v and tau. Each is nv x nv; `dqdd_dtau` is the inverse
/// of the mass matrix.
pub(all) struct AbaDerivatives {
  dqdd_dq : Matrix
  dqdd_dv : Matrix
  dqdd_dtau : Matrix
}

///|
/// Index of the joint that owns velocity variable `k`, and the column of
/// its subspace.
fn dof_owner(model : Model, k : Int32) -> (Int32, Int32) {
  for i in 1..<model.njoints() {
    let iv = model.idx_v[i]
    if k >= iv && k < iv + model.kinds[i].nv() {
      return (i, k - iv)
    }
  }
  abort("dof_owner: no degree of freedom \{k}")
}

///|
/// Derivatives of `rnea(model, q, v, a)`.
pub fn rnea_derivatives(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  a : FixedArray[Double],
) -> RneaDerivatives {
  check_configuration(model, q, "rnea_derivatives")
  check_vector(model, v, "v", "rnea_derivatives")
  check_vector(model, a, "a", "rnea_derivatives")
  let n = model.njoints()
  let nv = model.nv
  let kin = forward_kinematics(model, q)
  let sub = subspaces(model)
  // Nominal pass, keeping what the tangent passes need: the parent's
  // velocity and acceleration seen in each joint frame, each joint's own
  // velocity, and the total force transmitted through each joint.
  let vj = Array::make(n, @spatial.Motion::zero())
  let vel = Array::make(n, @spatial.Motion::zero())
  let acc = Array::make(n, @spatial.Motion::zero())
  let vp_in = Array::make(n, @spatial.Motion::zero())
  let ap_in = Array::make(n, @spatial.Motion::zero())
  let momentum = Array::make(n, @spatial.Force::zero())
  let force = Array::make(n, @spatial.Force::zero())
  acc[0] = -model.gravity
  for i in 1..<n {
    let p = model.parents[i]
    let x = kin.to_parent[i]
    vj[i] = joint_motion(model, sub[i], i, v)
    vp_in[i] = x.act_inv_motion(vel[p])
    ap_in[i] = x.act_inv_motion(acc[p])
    vel[i] = vp_in[i] + vj[i]
    acc[i] = ap_in[i] + joint_motion(model, sub[i], i, a) + vel[i].cross(vj[i])
    let inertia = model.inertias[i]
    momentum[i] = inertia.mul_motion(vel[i])
    force[i] = inertia.mul_motion(acc[i]) + vel[i].cross_force(momentum[i])
  }
  for ii in 1..<n {
    let i = n - ii
    let p = model.parents[i]
    if p > 0 {
      force[p] = force[p] + kin.to_parent[i].act_force(force[i])
    }
  }
  let dtau_dq = Matrix::zero(nv, nv)
  let dtau_dv = Matrix::zero(nv, nv)
  let dv = Array::make(n, @spatial.Motion::zero())
  let da = Array::make(n, @spatial.Motion::zero())
  let df = Array::make(n, @spatial.Force::zero())
  // Joints that the current direction affects. Motion changes only in the
  // subtree of joint j, forces also in the joints between it and the world.
  let active = Array::make(n, false)
  // One tangent pass for direction `k`; `wrt_q` selects q or v.
  let tangent = fn(k : Int32, wrt_q : Bool, out : Matrix) {
    let (j, col) = dof_owner(model, k)
    let xi = sub[j][col]
    for i in 1..<n {
      let p = model.parents[i]
      active[i] = i == j || (i > j && active[p])
      if !active[i] {
        continue
      }
      let x = kin.to_parent[i]
      let mut dvi = @spatial.Motion::zero()
      let mut dai = @spatial.Motion::zero()
      let mut dvj = @spatial.Motion::zero()
      if i == j {
        if wrt_q {
          // d/ddq exp(-S dq) m = -S x m.
          dvi = dvi - xi.cross(vp_in[i])
          dai = dai - xi.cross(ap_in[i])
        } else {
          dvj = xi
          dvi = dvi + xi
        }
      } else {
        dvi = x.act_inv_motion(dv[p])
        dai = x.act_inv_motion(da[p])
      }
      dai = dai + dvi.cross(vj[i]) + vel[i].cross(dvj)
      dv[i] = dvi
      da[i] = dai
      let inertia = model.inertias[i]
      df[i] = inertia.mul_motion(dai) +
        dvi.cross_force(momentum[i]) +
        vel[i].cross_force(inertia.mul_motion(dvi))
    }
    for ii in 1..<n {
      let i = n - ii
      if !active[i] {
        continue
      }
      let iv = model.idx_v[i]
      for c, s in sub[i] {
        out.set(iv + c, k, s.dot(df[i]))
      }
      let p = model.parents[i]
      if p > 0 {
        let mut carried = df[i]
        if wrt_q && i == j {
          // d/ddq X exp(S dq)* F = X (S x* F).
          carried = carried + xi.cross_force(force[i])
        }
        if !active[p] {
          active[p] = true
          df[p] = @spatial.Force::zero()
        }
        df[p] = df[p] + kin.to_parent[i].act_force(carried)
      }
    }
  }
  for k in 0..<nv {
    tangent(k, true, dtau_dq)
    tangent(k, false, dtau_dv)
  }
  { dtau_dq, dtau_dv, dtau_da: crba(model, q), }
}

///|
/// Derivatives of `aba(model, q, v, tau)`, from the derivatives of the
/// RNEA at the resulting acceleration: dqdd/dx = -M^-1 dtau/dx.
pub fn aba_derivatives(
  model : Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  tau : FixedArray[Double],
) -> AbaDerivatives {
  let qdd = aba(model, q, v, tau)
  let d = rnea_derivatives(model, q, v, qdd)
  let nv = model.nv
  let l = d.dtau_da.cholesky()
  let dqdd_dq = Matrix::zero(nv, nv)
  let dqdd_dv = Matrix::zero(nv, nv)
  let dqdd_dtau = Matrix::zero(nv, nv)
  for c in 0..<nv {
    let bq = FixedArray::make(nv, 0.0)
    let bv = FixedArray::make(nv, 0.0)
    let e = FixedArray::make(nv, 0.0)
    for r in 0..<nv {
      bq[r] = -d.dtau_dq.at(r, c)
      bv[r] = -d.dtau_dv.at(r, c)
    }
    e[c] = 1.0
    let xq = solve_factored(l, bq)
    let xv = solve_factored(l, bv)
    let xe = solve_factored(l, e)
    for r in 0..<nv {
      dqdd_dq.set(r, c, xq[r])
      dqdd_dv.set(r, c, xv[r])
      dqdd_dtau.set(r, c, xe[r])
    }
  }
  { dqdd_dq, dqdd_dv, dqdd_dtau, }
}
