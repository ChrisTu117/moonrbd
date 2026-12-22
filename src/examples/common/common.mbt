// What the examples share: a robot arm, a simulation step and number
// formatting.

///|
/// A made-up six-axis arm of about 1 m reach and 23 kg, laid out like a
/// common industrial robot: yaw, shoulder, elbow, and a wrist whose three
/// axes meet in one point. The flange carries a 1.5 kg gripper, and the
/// frame "tool" is its tip.
pub let arm_urdf : String =
  #|<robot name="six_axis_arm">
  #|  <link name="base"/>
  #|  <link name="turret"><inertial>
  #|    <origin xyz="0.02 0 0.1"/><mass value="8"/>
  #|    <inertia ixx="0.05" ixy="0" ixz="0" iyy="0.05" iyz="0" izz="0.04"/>
  #|  </inertial></link>
  #|  <link name="upper_arm"><inertial>
  #|    <origin xyz="0 0 0.2"/><mass value="7"/>
  #|    <inertia ixx="0.12" ixy="0" ixz="0" iyy="0.12" iyz="0" izz="0.015"/>
  #|  </inertial></link>
  #|  <link name="elbow_block"><inertial>
  #|    <origin xyz="0 0 0.08"/><mass value="3.5"/>
  #|    <inertia ixx="0.018" ixy="0" ixz="0" iyy="0.018" iyz="0" izz="0.006"/>
  #|  </inertial></link>
  #|  <link name="forearm"><inertial>
  #|    <origin xyz="0 0 0.1"/><mass value="2"/>
  #|    <inertia ixx="0.01" ixy="0" ixz="0" iyy="0.01" iyz="0" izz="0.002"/>
  #|  </inertial></link>
  #|  <link name="wrist"><inertial>
  #|    <origin xyz="0 0 0.03"/><mass value="1.2"/>
  #|    <inertia ixx="0.002" ixy="0" ixz="0" iyy="0.002" iyz="0" izz="0.001"/>
  #|  </inertial></link>
  #|  <link name="flange"><inertial>
  #|    <origin xyz="0 0 0.05"/><mass value="1.5"/>
  #|    <inertia ixx="0.005" ixy="0" ixz="0" iyy="0.005" iyz="0" izz="0.004"/>
  #|  </inertial></link>
  #|  <link name="tool"/>
  #|  <joint name="yaw" type="revolute">
  #|    <parent link="base"/><child link="turret"/>
  #|    <origin xyz="0 0 0.2"/><axis xyz="0 0 1"/>
  #|    <limit lower="-3" upper="3" effort="150" velocity="3"/>
  #|  </joint>
  #|  <joint name="shoulder" type="revolute">
  #|    <parent link="turret"/><child link="upper_arm"/>
  #|    <origin xyz="0.05 0 0.2"/><axis xyz="0 1 0"/>
  #|    <limit lower="-2" upper="2" effort="150" velocity="3"/>
  #|  </joint>
  #|  <joint name="elbow" type="revolute">
  #|    <parent link="upper_arm"/><child link="elbow_block"/>
  #|    <origin xyz="0 0 0.45"/><axis xyz="0 1 0"/>
  #|    <limit lower="-2.6" upper="2.6" effort="100" velocity="3"/>
  #|  </joint>
  #|  <joint name="forearm_roll" type="revolute">
  #|    <parent link="elbow_block"/><child link="forearm"/>
  #|    <origin xyz="0 0 0.2"/><axis xyz="0 0 1"/>
  #|    <limit lower="-3" upper="3" effort="40" velocity="4"/>
  #|  </joint>
  #|  <joint name="wrist_pitch" type="revolute">
  #|    <parent link="forearm"/><child link="wrist"/>
  #|    <origin xyz="0 0 0.2"/><axis xyz="0 1 0"/>
  #|    <limit lower="-2" upper="2" effort="40" velocity="4"/>
  #|  </joint>
  #|  <joint name="flange_roll" type="revolute">
  #|    <parent link="wrist"/><child link="flange"/>
  #|    <origin xyz="0 0 0.08"/><axis xyz="0 0 1"/>
  #|    <limit lower="-3" upper="3" effort="20" velocity="6"/>
  #|  </joint>
  #|  <joint name="tool_mount" type="fixed">
  #|    <parent link="flange"/><child link="tool"/>
  #|    <origin xyz="0 0 0.12"/>
  #|  </joint>
  #|</robot>

///|
/// a + h b, entry by entry.
pub fn add_scaled(
  a : FixedArray[Double],
  b : FixedArray[Double],
  h : Double,
) -> FixedArray[Double] {
  FixedArray::makei(a.length(), i => a[i] + h * b[i])
}

///|
/// Simulate the robot for `dt` with joint forces `tau` held constant, by
/// the classical Runge-Kutta method on q'' = aba(q, v, tau).
pub fn simulate(
  model : @rbd.Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
  tau : FixedArray[Double],
  dt : Double,
) -> (FixedArray[Double], FixedArray[Double]) {
  let a1 = @rbd.aba(model, q, v, tau)
  let v2 = add_scaled(v, a1, dt / 2.0)
  let a2 = @rbd.aba(model, @rbd.integrate(model, q, v, dt=dt / 2.0), v2, tau)
  let v3 = add_scaled(v, a2, dt / 2.0)
  let a3 = @rbd.aba(model, @rbd.integrate(model, q, v2, dt=dt / 2.0), v3, tau)
  let v4 = add_scaled(v, a3, dt)
  let a4 = @rbd.aba(model, @rbd.integrate(model, q, v3, dt~), v4, tau)
  let mean = fn(
    x1 : FixedArray[Double],
    x2 : FixedArray[Double],
    x3 : FixedArray[Double],
    x4 : FixedArray[Double],
  ) {
    FixedArray::makei(x1.length(), i => {
      (x1[i] + 2.0 * x2[i] + 2.0 * x3[i] + x4[i]) / 6.0
    })
  }
  let q_next = @rbd.integrate(model, q, mean(v, v2, v3, v4), dt~)
  (q_next, add_scaled(v, mean(a1, a2, a3, a4), dt))
}

///|
/// Largest absolute entry.
pub fn largest(x : FixedArray[Double]) -> Double {
  let mut m = 0.0
  for e in x {
    if e.abs() > m {
      m = e.abs()
    }
  }
  m
}

///|
/// `x` rounded to `digits` decimals, for printing.
pub fn fixed(x : Double, digits~ : Int32 = 4) -> String {
  let k = @math.pow(10.0, digits.to_double())
  (@math.round(x * k) / k).to_string()
}

///|
/// `x` with two significant digits, like 3.1e-7, for printing small errors.
pub fn small(x : Double) -> String {
  if x == 0.0 {
    return "0"
  }
  let e = @math.floor(@math.log10(x.abs()))
  let m = @math.round(x / @math.pow(10.0, e - 1.0)) / 10.0
  "\{m}e\{e.to_int()}"
}
