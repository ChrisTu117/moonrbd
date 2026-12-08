// Checks every algorithm against reference values computed by Pinocchio
// (tools/gen_pinocchio.py) on three models: a 6-joint manipulator, a
// floating-base humanoid and a random tree with every joint type.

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
fn check_model(
  name : String,
  joints : Array[(Int32, String, FixedArray[Double])],
  cases : Array[RefCase],
) -> Unit raise {
  let model = build(joints)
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
  }
}

///|
test "manipulator matches Pinocchio" {
  check_model("manipulator", manipulator_joints, manipulator_cases)
}

///|
test "humanoid (free-flyer base) matches Pinocchio" {
  check_model("humanoid", humanoid_joints, humanoid_cases)
}

///|
test "random tree with every joint type matches Pinocchio" {
  check_model("mixed_tree", mixed_tree_joints, mixed_tree_cases)
}
