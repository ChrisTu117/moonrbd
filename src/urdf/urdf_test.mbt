// The URDF loader against Pinocchio's URDF parser on tools/test_robot.urdf,
// plus error handling.

///|
fn close(what : String, got : Double, want : Double) -> Unit raise {
  if !((got - want).abs() <= 1.0e-9 * (1.0 + want.abs())) {
    fail("\{what}: got \{got}, Pinocchio \{want}")
  }
}

///|
fn check(
  tag : String,
  model : @rbd.Model,
  names : Array[String],
  frames : Array[(String, Int32, FixedArray[Double])],
  cases : Array[UrdfCase],
) -> Unit raise {
  assert_eq(model.names[1:].to_owned(), names)
  assert_eq(model.frames.map(f => f.name), frames.map(f => f.0))
  for k, f in frames {
    let got = model.frames[k]
    assert_eq(got.joint, f.1)
    for r in 0..<3 {
      for s in 0..<3 {
        close("\{tag} \{f.0}.R", got.placement.rot.at(r, s), f.2[3 * r + s])
      }
      close("\{tag} \{f.0}.p", got.placement.trans.at(r), f.2[9 + r])
    }
  }
  for c, rc in cases {
    let t = "\{tag} case \{c}"
    for k, f in frame_names {
      let id = model.frame_id(f).unwrap()
      let m = @rbd.frame_placement(model, rc.q, id)
      for r in 0..<3 {
        for s in 0..<3 {
          close("\{t} \{f}.R", m.rot.at(r, s), rc.frames[12 * k + 3 * r + s])
        }
        close("\{t} \{f}.p", m.trans.at(r), rc.frames[12 * k + 9 + r])
      }
    }
    let tau = @rbd.rnea(model, rc.q, rc.v, rc.a)
    for k in 0..<model.nv {
      close("\{t} rnea[\{k}]", tau[k], rc.rnea[k])
    }
    let mm = @rbd.crba(model, rc.q).data
    for k in 0..<mm.length() {
      close("\{t} M[\{k}]", mm[k], rc.mass_matrix[k])
    }
    let com = @rbd.center_of_mass(model, rc.q)
    for r in 0..<3 {
      close("\{t} com", com.at(r), rc.com[r])
    }
    close("\{t} total mass", model.total_mass(), rc.total_mass)
  }
}

///|
test "fixed-base URDF matches Pinocchio's parser" {
  let model = @urdf.load_urdf(test_robot)
  assert_eq(model.nq, 7)
  check("fixed", model, fixed_joint_names, fixed_frames, fixed_cases)
}

///|
test "floating-base URDF matches Pinocchio's parser" {
  let model = @urdf.load_urdf(test_robot, floating_base=true)
  assert_eq(model.nq, 14)
  check(
    "floating", model, floating_joint_names, floating_frames, floating_cases,
  )
}

///|
fn error_of(text : String) -> String {
  try @urdf.load_urdf(text) catch {
    e => "\{e}"
  } noraise {
    _ => "no error"
  }
}

///|
test "malformed input is reported, not crashed on" {
  inspect(
    error_of("<robot><link name='a'></robot>"),
    content=(
      #|URDF is not well-formed XML: line 1: </robot> closes <link>
    ),
  )
  inspect(
    error_of(
      "<robot name='r'>\n<link name='a'/>\n<joint name='j' type='revolute'><parent link='a'/><child link='b'/></joint></robot>",
    ),
    content=(
      #|invalid URDF: joint j: no link b
    ),
  )
  inspect(
    error_of("<robot><link name='a'/><link name='b'/></robot>"),
    content=(
      #|invalid URDF: expected one root link, found 2
    ),
  )
  inspect(
    error_of(
      "<robot><link name='a'><inertial><mass value='1.x'/></inertial></link></robot>",
    ),
    content=(
      #|invalid URDF: link a inertial value: '1.x' is not a number
    ),
  )
  inspect(
    error_of(
      "<robot><link name='a'/><link name='b'/><joint name='j' type='planar'><parent link='a'/><child link='b'/></joint></robot>",
    ),
    content=(
      #|invalid URDF: joint j: type planar is not supported
    ),
  )
  inspect(
    error_of("<?xml version='1.0'?><!-- c --><robot><link name='a'/></robot>"),
    content=(
      #|no error
    ),
  )
}
