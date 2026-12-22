// Build a Model from a URDF robot description, following the conventions
// of Pinocchio's URDF parser so that joint numbering, frames and inertias
// come out the same.

///|
/// Errors from reading a URDF file.
#derive(Debug)
pub(all) suberror UrdfError {
  /// The text is not well-formed XML.
  XmlError(String)
  /// Well-formed XML that is not a URDF moonrbd can load.
  Invalid(String)
}

///|
/// The message, for people.
pub impl Show for UrdfError with fn output(self, logger) {
  match self {
    XmlError(m) => logger.write_string("URDF is not well-formed XML: \{m}")
    Invalid(m) => logger.write_string("invalid URDF: \{m}")
  }
}

///|
fn parse_numbers(
  s : String,
  n : Int32,
  what : String,
) -> Array[Double] raise UrdfError {
  let out = []
  let flat = s
    .replace_all(old="\t", new=" ")
    .replace_all(old="\n", new=" ")
    .replace_all(old="\r", new=" ")
  for p in flat.split(" ") {
    if p == "" {
      continue
    }
    let x = @string.parse_double(p) catch {
      _ => raise Invalid("\{what}: '\{p}' is not a number")
    }
    out.push(x)
  }
  if out.length() != n {
    raise Invalid("\{what}: expected \{n} numbers, got '\{s}'")
  }
  out
}

///|
fn vec_attr(
  e : Element,
  key : String,
  default : @spatial.Vec3,
  what : String,
) -> @spatial.Vec3 raise UrdfError {
  match e.attr(key) {
    None => default
    Some(s) => {
      let v = parse_numbers(s, 3, "\{what} \{key}")
      @spatial.Vec3::new(v[0], v[1], v[2])
    }
  }
}

///|
/// The `<origin xyz rpy>` child of `e`, identity if absent.
fn origin_of(e : Element, what : String) -> @spatial.SE3 raise UrdfError {
  match e.child("origin") {
    None => @spatial.SE3::identity()
    Some(o) => {
      let xyz = vec_attr(o, "xyz", @spatial.Vec3::zero(), what)
      let rpy = vec_attr(o, "rpy", @spatial.Vec3::zero(), what)
      @spatial.SE3::new(@spatial.Mat3::from_rpy(rpy.x, rpy.y, rpy.z), xyz)
    }
  }
}

///|
fn number_attr(
  e : Element,
  key : String,
  what : String,
) -> Double raise UrdfError {
  match e.attr(key) {
    None => raise Invalid("\{what}: missing attribute \{key}")
    Some(s) => parse_numbers(s, 1, "\{what} \{key}")[0]
  }
}

///|
/// Inertia of a link in its own frame, from its `<inertial>` element.
fn link_inertia(
  link : Element,
  name : String,
) -> @spatial.Inertia raise UrdfError {
  guard link.child("inertial") is Some(inertial) else {
    return @spatial.Inertia::zero()
  }
  let what = "link \{name} inertial"
  let mass = match inertial.child("mass") {
    Some(m) => number_attr(m, "value", what)
    None => raise Invalid("\{what}: missing <mass>")
  }
  let rot = match inertial.child("inertia") {
    Some(i) =>
      @spatial.Mat3::symmetric(
        number_attr(i, "ixx", what),
        number_attr(i, "ixy", what),
        number_attr(i, "ixz", what),
        number_attr(i, "iyy", what),
        number_attr(i, "iyz", what),
        number_attr(i, "izz", what),
      )
    None => raise Invalid("\{what}: missing <inertia>")
  }
  origin_of(inertial, what).act_inertia(
    @spatial.Inertia::new(mass, @spatial.Vec3::zero(), rot),
  )
}

///|
priv struct UrdfJoint {
  name : String
  kind : String
  parent : String
  child : String
  origin : @spatial.SE3
  axis : @spatial.Vec3
}

///|
fn read_joint(e : Element) -> UrdfJoint raise UrdfError {
  guard e.attr("name") is Some(name) else {
    raise Invalid("a <joint> has no name")
  }
  let what = "joint \{name}"
  guard e.attr("type") is Some(kind) else {
    raise Invalid("\{what}: missing type")
  }
  let link_of = fn(tag : String) raise UrdfError {
    match e.child(tag) {
      Some(c) =>
        match c.attr("link") {
          Some(l) => l
          None => raise Invalid("\{what}: <\{tag}> has no link")
        }
      None => raise Invalid("\{what}: missing <\{tag}>")
    }
  }
  // Fixed and floating joints have no axis; exporters often write
  // <axis xyz="0 0 0"/> for them, so it is not read.
  let default_axis = @spatial.Vec3::new(1.0, 0.0, 0.0)
  let axis = match e.child("axis") {
    Some(a) if kind != "fixed" && kind != "floating" =>
      vec_attr(a, "xyz", default_axis, what)
    _ => default_axis
  }
  let len = axis.norm()
  if len == 0.0 {
    raise Invalid("\{what}: zero axis")
  }
  {
    name,
    kind,
    parent: link_of("parent"),
    child: link_of("child"),
    origin: origin_of(e, what),
    axis: axis.scale(1.0 / len),
  }
}

///|
/// Build a model from URDF text.
///
/// Joints are numbered depth-first from the root link, visiting the
/// children of each link in alphabetical order of joint name, as
/// Pinocchio does. Fixed joints are merged: the child link's inertia is
/// added to the nearest moving ancestor joint. Every link and every joint,
/// fixed or moving, gets an operational frame of the same name, in the order
/// Pinocchio lists them (its frame 0, "universe", is joint 0 here). With
/// `floating_base` the root link is attached to the world by a free-flyer
/// joint named "root_joint".
///
/// Supported joint types: revolute, continuous (as a revolute joint with
/// one angle; Pinocchio uses cos and sin instead), prismatic, fixed and
/// floating. Planar joints raise `Invalid`.
pub fn load_urdf(
  text : String,
  floating_base~ : Bool = false,
) -> @rbd.Model raise UrdfError {
  let robot = parse_xml(text)
  if robot.name != "robot" {
    raise Invalid("root element is <\{robot.name}>, expected <robot>")
  }
  let links : Map[String, Element] = Map([])
  let joints = []
  for e in robot.children {
    match e.name {
      "link" =>
        match e.attr("name") {
          Some(n) => {
            if links.contains(n) {
              raise Invalid("two links called \{n}")
            }
            links[n] = e
          }
          None => raise Invalid("a <link> has no name")
        }
      "joint" => joints.push(read_joint(e))
      _ => ()
    }
  }
  let parent_joint : Map[String, String] = Map([])
  let children : Map[String, Array[UrdfJoint]] = Map([])
  for j in joints {
    if !links.contains(j.parent) {
      raise Invalid("joint \{j.name}: no link \{j.parent}")
    }
    if !links.contains(j.child) {
      raise Invalid("joint \{j.name}: no link \{j.child}")
    }
    if parent_joint.get(j.child) is Some(other) {
      raise Invalid("link \{j.child} is the child of \{other} and \{j.name}")
    }
    parent_joint[j.child] = j.name
    match children.get(j.parent) {
      Some(list) => list.push(j)
      None => children[j.parent] = [j]
    }
  }
  let roots = []
  for name, _ in links {
    if !parent_joint.contains(name) {
      roots.push(name)
    }
  }
  if roots.length() != 1 {
    raise Invalid("expected one root link, found \{roots.length()}")
  }
  let model = @rbd.Model::new()
  let mut base = 0
  if floating_base {
    base = model.add_joint(0, FreeFlyer, @spatial.SE3::identity(), "root_joint")
    model.add_frame("root_joint", base, @spatial.SE3::identity()) |> ignore
  }
  let visited = [0]
  // Depth-first walk; `offset` places the current link in the frame of the
  // moving joint `joint` it is rigidly attached to.
  fn walk(link : String, joint : Int32, offset : @spatial.SE3) raise UrdfError {
    visited[0] = visited[0] + 1
    let inertia = link_inertia(links[link], link)
    // A massless link can still carry rotational inertia.
    if inertia.mass != 0.0 || inertia.rot_inertia != @spatial.Mat3::zero() {
      model.append_body(joint, inertia, placement=offset)
    }
    model.add_frame(link, joint, offset) |> ignore
    let kids = match children.get(link) {
      Some(list) => list.copy()
      None => []
    }
    // Alphabetical, like the std::map in urdfdom. `String::compare` would
    // put shorter names first.
    kids.sort_by((a, b) => a.name.lexical_compare(b.name))
    for j in kids {
      let placement = offset * j.origin
      let kind : @rbd.JointKind? = match j.kind {
        "revolute" | "continuous" => Some(Revolute(j.axis))
        "prismatic" => Some(Prismatic(j.axis))
        "floating" => Some(FreeFlyer)
        "fixed" => None
        other =>
          raise Invalid("joint \{j.name}: type \{other} is not supported")
      }
      match kind {
        None => {
          model.add_frame(j.name, joint, placement) |> ignore
          walk(j.child, joint, placement)
        }
        Some(k) => {
          let id = model.add_joint(joint, k, placement, j.name)
          model.add_frame(j.name, id, @spatial.SE3::identity()) |> ignore
          walk(j.child, id, @spatial.SE3::identity())
        }
      }
    }
  }

  walk(roots[0], base, @spatial.SE3::identity())
  if visited[0] != links.length() {
    raise Invalid("the links do not form a single tree")
  }
  model
}
