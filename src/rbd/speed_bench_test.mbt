// Speed of the algorithms, run by `moon bench`: a 6-joint arm and a
// humanoid with a floating base and 28 joints.

///|
fn measure(b : @bench.T, m : @rbd.Model) -> Unit {
  let q = @rbd.integrate(
    m,
    m.neutral(),
    FixedArray::makei(m.nv, k => 0.3 * @math.sin(k.to_double())),
  )
  let v = FixedArray::makei(m.nv, k => @math.cos(k.to_double()))
  let x = FixedArray::makei(m.nv, k => @math.sin(2.0 * k.to_double()))
  b.bench(name="rnea", () => b.keep(@rbd.rnea(m, q, v, x)))
  b.bench(name="aba", () => b.keep(@rbd.aba(m, q, v, x)))
  b.bench(name="crba", () => b.keep(@rbd.crba(m, q)))
  b.bench(name="rnea_derivatives", () => {
    b.keep(@rbd.rnea_derivatives(m, q, v, x))
  })
  b.bench(name="aba_derivatives", () => b.keep(@rbd.aba_derivatives(m, q, v, x)))
}

///|
test "6-joint arm" (b : @bench.T) {
  measure(b, build(manipulator_joints))
}

///|
test "humanoid, 34 degrees of freedom" (b : @bench.T) {
  measure(b, build(humanoid_joints))
}
