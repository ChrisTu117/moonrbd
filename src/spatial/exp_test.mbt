// Exponential and logarithm maps against a 50-digit matrix exponential.

///|
fn near(what : String, got : Double, want : Double, tol : Double) -> Unit raise {
  if !((got - want).abs() <= tol * (1.0 + want.abs())) {
    fail("\{what}: got \{got}, expected \{want}")
  }
}

///|
test "SE3 and quaternion exponentials match a 50-digit matrix exponential" {
  for k, c in exp_cases {
    let (m, t) = c
    let w = @spatial.Vec3::new(m[3], m[4], m[5])
    let got = @spatial.SE3::exp(
      @spatial.Motion::new(@spatial.Vec3::new(m[0], m[1], m[2]), w),
    )
    let turn = @spatial.Quaternion::exp(w).to_mat3()
    for r in 0..<3 {
      for s in 0..<3 {
        near("case \{k} R", got.rot.at(r, s), t[3 * r + s], 1.0e-15)
        near("case \{k} quaternion", turn.at(r, s), t[3 * r + s], 1.0e-15)
      }
      near("case \{k} p", got.trans.at(r), t[9 + r], 1.0e-15)
    }
  }
}

///|
test "SE3 logarithm recovers the velocity from the displacement" {
  for k, c in exp_cases {
    let (m, t) = c
    let got = @spatial.SE3::new(
      @spatial.Mat3::new(t[0], t[1], t[2], t[3], t[4], t[5], t[6], t[7], t[8]),
      @spatial.Vec3::new(t[9], t[10], t[11]),
    ).log()
    for r in 0..<6 {
      near("case \{k} log[\{r}]", got.at(r), m[r], 1.0e-14)
    }
  }
}

///|
test "quaternion algebra follows rotation matrices" {
  let a = @spatial.Quaternion::new(0.3, -0.5, 0.2, 0.7).normalize()
  let b = @spatial.Quaternion::new(-0.8, 0.1, 0.4, -0.1).normalize()
  let same = fn(what, p : @spatial.Mat3, q : @spatial.Mat3) raise {
    for r in 0..<3 {
      for s in 0..<3 {
        near(what, p.at(r, s), q.at(r, s), 1.0e-15)
      }
    }
  }
  same("product", (a * b).to_mat3(), a.to_mat3() * b.to_mat3())
  same("inverse", a.conj().to_mat3(), a.to_mat3().transpose())
  same("identity", (a * a.conj()).to_mat3(), @spatial.Mat3::identity())
  // from_mat3 picks a different formula for each largest component.
  for
    q in [
      @spatial.Quaternion::new(0.1, 0.2, -0.1, 0.9),
      @spatial.Quaternion::new(0.9, 0.2, -0.1, 0.1),
      @spatial.Quaternion::new(0.2, 0.9, -0.1, 0.1),
      @spatial.Quaternion::new(-0.1, 0.2, 0.9, 0.1),
      @spatial.Quaternion::new(0.0, 1.0, 0.0, 0.0),
    ] {
    let r = q.normalize().to_mat3()
    same("from_mat3", @spatial.Quaternion::from_mat3(r).to_mat3(), r)
  }
}
