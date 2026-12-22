// Checks every algorithm against reference values computed by Pinocchio
// (tools/gen_pinocchio.py) on three models: a 6-joint manipulator, a
// floating-base humanoid and a random tree with every joint type, free
// flyers in the middle of the tree included.

///|
fn build(joints : Array[(Int32, String, FixedArray[Double])]) -> @rbd.Model {
  let model = @rbd.Model::new()
  for k, j in joints {
    let (parent, kind, p) = j
    let axis = @spatial.Vec3::new(p[0], p[1], p[2])
    let kind : @rbd.JointKind = match kind {
      "R" => Revolute(axis)
      "P" => Prismatic(axis)
      "S" => Spherical
      _ => FreeFlyer
    }
    let placement = @spatial.SE3::new(
      @spatial.Mat3::new(p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11]),
      @spatial.Vec3::new(p[12], p[13], p[14]),
    )
    let id = model.add_joint(parent, kind, placement, "j\{k}")
    let inertia = @spatial.Inertia::new(
      p[15],
      @spatial.Vec3::new(p[16], p[17], p[18]),
      @spatial.Mat3::new(
        p[19],
        p[20],
        p[21],
        p[22],
        p[23],
        p[24],
        p[25],
        p[26],
        p[27],
      ),
    )
    model.append_body(id, inertia)
  }
  model
}

///|
fn close(what : String, got : Double, want : Double) -> Unit raise {
  let tol = 1.0e-9 * (1.0 + want.abs())
  if (got - want).abs() > tol || got.is_nan() {
    fail("\{what}: got \{got}, Pinocchio \{want}")
  }
}

///|
fn close_all(
  what : String,
  got : FixedArray[Double],
  want : FixedArray[Double],
) -> Unit raise {
  assert_eq(got.length(), want.length())
  for k in 0..<want.length() {
    close("\{what}[\{k}]", got[k], want[k])
  }
}

///|
/// Equal up to the sign of each quaternion: q and -q are one rotation.
fn close_configuration(
  what : String,
  model : @rbd.Model,
  got : FixedArray[Double],
  want : FixedArray[Double],
) -> Unit raise {
  let want = want.copy()
  for i in 1..<model.njoints() {
    let at = match model.kinds[i] {
      Spherical => model.idx_q[i]
      FreeFlyer => model.idx_q[i] + 3
      _ => continue
    }
    let mut dot = 0.0
    for k in at..<(at + 4) {
      dot = dot + got[k] * want[k]
    }
    if dot < 0.0 {
      for k in at..<(at + 4) {
        want[k] = -want[k]
      }
    }
  }
  close_all(what, got, want)
}

///|
fn se3_of(p : FixedArray[Double]) -> @spatial.SE3 {
  @spatial.SE3::new(
    @spatial.Mat3::new(p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8]),
    @spatial.Vec3::new(p[9], p[10], p[11]),
  )
}

///|
fn check_model(
  name : String,
  joints : Array[(Int32, String, FixedArray[Double])],
  frame : (Int32, FixedArray[Double]),
  cases : Array[RefCase],
) -> Unit raise {
  let model = build(joints)
  let tool = model.add_frame("tool", frame.0, se3_of(frame.1))
  let last = model.njoints() - 1
  for c, rc in cases {
    let tag = "\{name} case \{c}"
    let kin = @rbd.forward_kinematics(model, rc.q)
    for i in 1..<model.njoints() {
      let m = kin.to_world[i]
      let base = 12 * (i - 1)
      for r in 0..<3 {
        for s in 0..<3 {
          close(
            "\{tag} oMi[\{i}].R",
            m.rot.at(r, s),
            rc.placements[base + 3 * r + s],
          )
        }
        close("\{tag} oMi[\{i}].p", m.trans.at(r), rc.placements[base + 9 + r])
      }
    }
    close_all("\{tag} rnea", @rbd.rnea(model, rc.q, rc.v, rc.a), rc.rnea)
    close_all("\{tag} aba", @rbd.aba(model, rc.q, rc.v, rc.tau), rc.aba)
    close_all("\{tag} nle", @rbd.nonlinear_effects(model, rc.q, rc.v), rc.nle)
    close_all("\{tag} gravity", @rbd.gravity_torques(model, rc.q), rc.gravity)
    close_all("\{tag} crba", @rbd.crba(model, rc.q).data, rc.mass_matrix)
    close("\{tag} kinetic", @rbd.kinetic_energy(model, rc.q, rc.v), rc.kinetic)
    close("\{tag} potential", @rbd.potential_energy(model, rc.q), rc.potential)
    let com = @rbd.center_of_mass(model, rc.q)
    for r in 0..<3 {
      close("\{tag} com", com.at(r), rc.com[r])
    }
    let jac = fn(reference) {
      @rbd.joint_jacobian(model, rc.q, last, reference~).data
    }
    close_all("\{tag} J local", jac(Local), rc.jac_local)
    close_all("\{tag} J world", jac(World), rc.jac_world)
    close_all(
      "\{tag} J local-world-aligned",
      jac(LocalWorldAligned),
      rc.jac_lwa,
    )
    let f = @rbd.frame_placement(model, rc.q, tool)
    for r in 0..<3 {
      for s in 0..<3 {
        close("\{tag} oMf.R", f.rot.at(r, s), rc.frame_placement[3 * r + s])
      }
      close("\{tag} oMf.p", f.trans.at(r), rc.frame_placement[9 + r])
    }
    close_all(
      "\{tag} frame J local",
      @rbd.frame_jacobian(model, rc.q, tool, reference=Local).data,
      rc.frame_jac_local,
    )
    close_all(
      "\{tag} frame J local-world-aligned",
      @rbd.frame_jacobian(model, rc.q, tool, reference=LocalWorldAligned).data,
      rc.frame_jac_lwa,
    )
    close_all("\{tag} com J", @rbd.com_jacobian(model, rc.q).data, rc.com_jac)
    close_configuration(
      "\{tag} integrate",
      model,
      @rbd.integrate(model, rc.q, rc.v),
      rc.q_next,
    )
    let next = cases[(c + 1) % cases.length()].q
    close_all(
      "\{tag} difference",
      @rbd.difference(model, rc.q, next),
      rc.to_next,
    )
    if rc.dtau_dq.length() > 0 {
      let d = @rbd.rnea_derivatives(model, rc.q, rc.v, rc.a)
      close_all("\{tag} dtau/dq", d.dtau_dq.data, rc.dtau_dq)
      close_all("\{tag} dtau/dv", d.dtau_dv.data, rc.dtau_dv)
      close_all("\{tag} dtau/da", d.dtau_da.data, rc.mass_matrix)
      let f = @rbd.aba_derivatives(model, rc.q, rc.v, rc.tau)
      close_all("\{tag} dqdd/dq", f.dqdd_dq.data, rc.dqdd_dq)
      close_all("\{tag} dqdd/dv", f.dqdd_dv.data, rc.dqdd_dv)
      close_all("\{tag} dqdd/dtau", f.dqdd_dtau.data, rc.minv)
    }
  }
}

///|
test "manipulator matches Pinocchio" {
  check_model(
    "manipulator", manipulator_joints, manipulator_frame, manipulator_cases,
  )
}

///|
test "humanoid (free-flyer base) matches Pinocchio" {
  check_model("humanoid", humanoid_joints, humanoid_frame, humanoid_cases)
}

///|
test "random tree with every joint type matches Pinocchio" {
  check_model(
    "mixed_tree", mixed_tree_joints, mixed_tree_frame, mixed_tree_cases,
  )
}
