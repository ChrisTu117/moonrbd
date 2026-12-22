// Wrong arguments must stop the program with a message, not give a wrong
// result. A test whose name starts with "panic" passes if its body aborts.

///|
/// A body on a floating base: q is a position and a quaternion.
fn floating_body() -> @rbd.Model {
  let m = @rbd.Model::new()
  let base = m.add_joint(0, FreeFlyer, @spatial.SE3::identity(), "base")
  m.append_body(
    base,
    @spatial.Inertia::new(
      1.0,
      @spatial.Vec3::zero(),
      @spatial.Mat3::diag(1.0, 1.0, 1.0),
    ),
  )
  m
}

///|
test "a slightly rounded quaternion is accepted" {
  let m = floating_body()
  let q : FixedArray[Double] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.6, 0.80001]
  ignore(@rbd.forward_kinematics(m, q))
}

///|
test "panic a quaternion left at zero" {
  let m = floating_body()
  ignore(@rbd.forward_kinematics(m, FixedArray::make(m.nq, 0.0)))
}

///|
test "panic a quaternion that is not normalised" {
  let m = floating_body()
  let q = m.neutral()
  q[6] = 2.0
  ignore(@rbd.rnea(m, q, FixedArray::make(6, 0.0), FixedArray::make(6, 0.0)))
}

///|
test "panic q of the wrong length" {
  let m = floating_body()
  ignore(@rbd.crba(m, FixedArray::make(6, 0.0)))
}

///|
test "panic v of the wrong length" {
  let m = floating_body()
  ignore(@rbd.kinetic_energy(m, m.neutral(), FixedArray::make(7, 0.0)))
}

///|
test "panic a joint axis without a direction" {
  let m = @rbd.Model::new()
  ignore(
    m.add_joint(
      0,
      Revolute(@spatial.Vec3::zero()),
      @spatial.SE3::identity(),
      "stuck",
    ),
  )
}

///|
test "panic a joint under a parent that does not exist" {
  let m = @rbd.Model::new()
  ignore(m.add_joint(3, Spherical, @spatial.SE3::identity(), "lost"))
}
