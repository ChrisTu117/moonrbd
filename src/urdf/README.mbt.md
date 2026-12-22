# `urdf`: load a robot from URDF

The code blocks in this file are compiled and run by `moon test`.

```mbt check
///|
let two_link_arm : String =
  #|<robot name="arm">
  #|  <link name="base"/>
  #|  <link name="upper">
  #|    <inertial>
  #|      <origin xyz="0 0 0.25"/>
  #|      <mass value="2.0"/>
  #|      <inertia ixx="0.04" ixy="0" ixz="0" iyy="0.04" iyz="0" izz="0.002"/>
  #|    </inertial>
  #|  </link>
  #|  <link name="lower">
  #|    <inertial>
  #|      <origin xyz="0 0 0.2"/>
  #|      <mass value="1.0"/>
  #|      <inertia ixx="0.013" ixy="0" ixz="0" iyy="0.013" iyz="0" izz="0.001"/>
  #|    </inertial>
  #|  </link>
  #|  <link name="tip"/>
  #|  <joint name="shoulder" type="revolute">
  #|    <parent link="base"/><child link="upper"/>
  #|    <axis xyz="0 1 0"/>
  #|    <limit lower="-3" upper="3" effort="40" velocity="2"/>
  #|  </joint>
  #|  <joint name="elbow" type="revolute">
  #|    <parent link="upper"/><child link="lower"/>
  #|    <origin xyz="0 0 0.5"/>
  #|    <axis xyz="0 1 0"/>
  #|    <limit lower="-3" upper="3" effort="40" velocity="2"/>
  #|  </joint>
  #|  <joint name="tip_fixed" type="fixed">
  #|    <parent link="lower"/><child link="tip"/>
  #|    <origin xyz="0 0 0.4"/>
  #|  </joint>
  #|</robot>

///|
/// Round to 4 decimals and list, for display.
fn r4(xs : Array[Double]) -> String {
  let parts = xs.map(x => (@math.round(x * 10000.0) / 10000.0).to_string())
  parts.join(", ")
}

///|
test "two-link arm: dynamics and the tool tip" {
  let arm = @urdf.load_urdf(two_link_arm)
  let q : FixedArray[Double] = [0.5, -0.8] // rad
  let v : FixedArray[Double] = [0.2, 0.1] // rad/s
  // Joint torques that hold the arm still against gravity (N m).
  let g = @rbd.gravity_torques(arm, q)
  inspect(
    r4([g[0], g[1]]),
    content=(
      #|-4.1234, 0.5798
    ),
  )
  // Joint-space mass matrix (kg m^2).
  let m = @rbd.crba(arm, q)
  inspect(
    r4([m.at(0, 0), m.at(0, 1), m.at(1, 1)]),
    content=(
      #|0.6073, 0.1227, 0.053
    ),
  )
  // Accelerations when the motors are off (rad/s^2).
  let a = @rbd.aba(arm, q, v, [0.0, 0.0])
  inspect(
    r4([a[0], a[1]]),
    content=(
      #|16.8672, -49.9256
    ),
  )
  // Where the tool tip is (m), and its Jacobian.
  let tip = arm.frame_id("tip").unwrap()
  let p = @rbd.frame_placement(arm, q, tip).trans
  inspect(
    r4([p.x, p.y, p.z]),
    content=(
      #|0.1215, 0, 0.8209
    ),
  )
  let j = @rbd.frame_jacobian(arm, q, tip, reference=LocalWorldAligned)
  inspect(
    r4([j.at(0, 0), j.at(0, 1), j.at(2, 0), j.at(2, 1)]),
    content=(
      #|0.8209, 0.3821, -0.1215, 0.1182
    ),
  )
}
```
