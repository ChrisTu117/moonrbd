// A four-legged robot jumps and swings its legs in the air.
//
// Its base is not attached to anything: `floating_base=true` gives the torso
// six degrees of freedom, with its orientation as a quaternion. The leg
// motors push only against the robot itself, so the centre of mass has to
// follow the parabola of a thrown stone and the angular momentum about it
// has to stay the same, however the legs move. The program checks both at
// every step and aborts if either is violated.

///|
/// URDF of a 10 kg torso with four two-joint legs, 15.2 kg in all.
fn quadruped() -> String {
  let xml = StringBuilder()
  xml.write_string(
    (
      #|<robot name="quadruped">
      #|  <link name="torso"><inertial>
      #|    <mass value="10"/>
      #|    <inertia ixx="0.05" ixy="0" ixz="0" iyy="0.2" iyz="0" izz="0.22"/>
      #|  </inertial></link>
      #|
    ),
  )
  for
    leg in [
      ("fl", 0.2, 0.1),
      ("fr", 0.2, -0.1),
      ("hl", -0.2, 0.1),
      ("hr", -0.2, -0.1),
    ] {
    let (n, x, y) = leg
    xml.write_string(
      (
        $|<link name="\{n}_thigh"><inertial>
        $|  <origin xyz="0 0 -0.08"/><mass value="1"/>
        $|  <inertia ixx="0.005" ixy="0" ixz="0" iyy="0.005" iyz="0" izz="0.001"/>
        $|</inertial></link>
        $|<link name="\{n}_shin"><inertial>
        $|  <origin xyz="0 0 -0.1"/><mass value="0.3"/>
        $|  <inertia ixx="0.001" ixy="0" ixz="0" iyy="0.001" iyz="0" izz="0.0001"/>
        $|</inertial></link>
        $|<joint name="\{n}_hip" type="revolute">
        $|  <parent link="torso"/><child link="\{n}_thigh"/>
        $|  <origin xyz="\{x} \{y} 0"/><axis xyz="0 1 0"/>
        $|</joint>
        $|<joint name="\{n}_knee" type="revolute">
        $|  <parent link="\{n}_thigh"/><child link="\{n}_shin"/>
        $|  <origin xyz="0 0 -0.2"/><axis xyz="0 1 0"/>
        $|</joint>
        $|
      ),
    )
  }
  xml.write_string("</robot>")
  xml.to_string()
}

///|
/// Total linear momentum, and angular momentum about the centre of mass, in
/// world axes. The first six rows of M(q) v are the momentum of the whole
/// robot seen from its floating base.
fn momentum(
  robot : @rbd.Model,
  q : FixedArray[Double],
  v : FixedArray[Double],
) -> (@spatial.Vec3, @spatial.Vec3) {
  let mv = @rbd.crba(robot, q).mul_vec(v)
  let base = @rbd.forward_kinematics(robot, q).to_world[1]
  let h = base.act_force(
    @spatial.Force::new(
      @spatial.Vec3::new(mv[0], mv[1], mv[2]),
      @spatial.Vec3::new(mv[3], mv[4], mv[5]),
    ),
  )
  (h.lin, h.ang - @rbd.center_of_mass(robot, q).cross(h.lin))
}

///|
fn main raise {
  let robot = @urdf.load_urdf(quadruped(), floating_base=true)
  let mut q = robot.neutral()
  let mut v = FixedArray::make(robot.nv, 0.0)
  v[2] = 3.0 // jumps up at 3 m/s
  v[4] = 1.0 // and pitches forward at 1 rad/s
  let mass = robot.total_mass()
  let start = @rbd.center_of_mass(robot, q)
  let (p0, l0) = momentum(robot, q, v)
  let dt = 1.0e-3
  let mut off_parabola = 0.0
  let mut spin_change = 0.0
  for step in 0..<600 {
    // Motors: swing every leg back and forth.
    let t = step.to_double() * dt
    let tau = FixedArray::makei(robot.nv, i => {
      if i < 6 {
        0.0
      } else {
        let swing = 0.8 * @math.sin(10.0 * t + i.to_double())
        8.0 * (swing - q[i + 1]) - 0.3 * v[i]
      }
    })
    let (q_next, v_next) = @common.simulate(robot, q, v, tau, dt)
    q = q_next
    v = v_next
    let t = t + dt
    let fall = @spatial.Vec3::new(0.0, 0.0, -0.5 * 9.81 * t * t)
    let com = @rbd.center_of_mass(robot, q)
    let (_, l) = momentum(robot, q, v)
    off_parabola = off_parabola.max(
      (com - (start + p0.scale(t / mass) + fall)).norm(),
    )
    spin_change = spin_change.max((l - l0).norm())
    if step % 100 == 99 {
      let torso = @spatial.Quaternion::new(q[3], q[4], q[5], q[6])
      println(
        "t = \{@common.fixed(t)} s  centre of mass at \{@common.fixed(com.z - start.z)} m, torso pitched \{@common.fixed(torso.log().y)} rad, front left hip \{@common.fixed(q[7])} rad",
      )
    }
  }
  println(
    "angular momentum \{@common.fixed(l0.norm())} kg m^2/s, largest change \{@common.small(spin_change)}",
  )
  println(
    "largest distance from the parabola: \{@common.small(off_parabola)} m",
  )
  if !(off_parabola < 1.0e-5 && spin_change < 1.0e-5) {
    abort("free flight must conserve momentum")
  }
  println("ok")
}
