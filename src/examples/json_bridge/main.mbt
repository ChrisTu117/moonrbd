// moonrbd behind a pipe: one JSON request per line on stdin, one JSON
// answer per line on stdout. tools/check_robots.py uses it to compare
// moonrbd with Pinocchio on published robots, and any language that can
// start a process can use it the same way.
//
//   request  {"urdf": "<robot ...", "floating": false,
//             "q": [...], "v": [...], "a": [...], "tau": [...]}
//   answer   {"names": [...], "rnea": [...], ...} or {"error": "..."}
//
//   moon build --target js src/examples/json_bridge
//   node _build/js/debug/build/examples/json_bridge/json_bridge.js < requests

///|
extern "js" fn read_stdin() -> String =
  #|() => require("fs").readFileSync(0, "utf8")

///|
/// A JSON array; results of a singular model may be NaN or infinite, which
/// JSON has no notation for, so those become null.
fn numbers(xs : FixedArray[Double]) -> Json {
  let out = []
  for x in xs {
    out.push(
      if x.is_nan() || x.is_inf() {
        Json::null()
      } else {
        Json::number(x)
      },
    )
  }
  Json::array(out)
}

///|
fn scalar(x : Double) -> Json {
  numbers([x])
}

///|
fn integers(xs : Array[Int32]) -> Json {
  Json::array(xs.map(x => Json::number(x.to_double())))
}

///|
fn strings(xs : Array[String]) -> Json {
  Json::array(xs.map(x => Json::string(x)))
}

///|
/// Rotation (row-major), then translation.
fn flat(m : @spatial.SE3) -> FixedArray[Double] {
  let out = FixedArray::make(12, 0.0)
  for r in 0..<3 {
    for c in 0..<3 {
      out[3 * r + c] = m.rot.at(r, c)
    }
    out[9 + r] = m.trans.at(r)
  }
  out
}

///|
fn vector(
  request : Map[String, Json],
  key : String,
) -> FixedArray[Double] raise Failure {
  guard request.get(key) is Some(Array(xs)) else {
    fail("'\{key}' must be an array of numbers")
  }
  let out = FixedArray::make(xs.length(), 0.0)
  for i, x in xs {
    guard x is Number(d, ..) else { fail("'\{key}'[\{i}] is not a number") }
    out[i] = d
  }
  out
}

///|
fn answer(line : String) -> Map[String, Json] raise {
  guard @json.parse(line) is Object(request) else {
    fail("a request must be a JSON object")
  }
  guard request.get("urdf") is Some(String(text)) else {
    fail("'urdf' must be a string")
  }
  let model = @urdf.load_urdf(
    text,
    floating_base=request.get("floating") is Some(True),
  )
  let q = vector(request, "q")
  let v = vector(request, "v")
  let a = vector(request, "a")
  let tau = vector(request, "tau")
  if q.length() != model.nq {
    fail("q has \{q.length()} entries, the robot needs \{model.nq}")
  }
  for x in [v, a, tau] {
    if x.length() != model.nv {
      fail("v, a and tau need \{model.nv} entries each")
    }
  }
  let com = @rbd.center_of_mass(model, q)
  let last = model.frames.length() - 1
  let jacobian = fn(reference) {
    numbers(@rbd.frame_jacobian(model, q, last, reference~).data)
  }
  let d = @rbd.rnea_derivatives(model, q, v, a)
  {
    "names": strings(model.names),
    "parents": integers(model.parents),
    "frame_names": strings(model.frames.map(f => f.name)),
    "frame_joints": integers(model.frames.map(f => f.joint)),
    "frame_placements": Json::array(
      model.frames.map(f => numbers(flat(f.placement))),
    ),
    "total_mass": scalar(model.total_mass()),
    "com": numbers([com.x, com.y, com.z]),
    "rnea": numbers(@rbd.rnea(model, q, v, a)),
    "nonlinear_effects": numbers(@rbd.nonlinear_effects(model, q, v)),
    "gravity_torques": numbers(@rbd.gravity_torques(model, q)),
    "crba": numbers(@rbd.crba(model, q).data),
    "aba": numbers(@rbd.aba(model, q, v, tau)),
    "kinetic_energy": scalar(@rbd.kinetic_energy(model, q, v)),
    "potential_energy": scalar(@rbd.potential_energy(model, q)),
    "dtau_dq": numbers(d.dtau_dq.data),
    "dtau_dv": numbers(d.dtau_dv.data),
    "com_jacobian": numbers(@rbd.com_jacobian(model, q).data),
    "last_frame_placement": numbers(flat(@rbd.frame_placement(model, q, last))),
    "last_frame_jacobian_local": jacobian(Local),
    "last_frame_jacobian_world": jacobian(World),
    "last_frame_jacobian_lwa": jacobian(LocalWorldAligned),
  }
}

///|
fn main {
  for line in read_stdin().split("\n") {
    if line.trim(chars=" \t\r") == "" {
      continue
    }
    let out = answer(line.to_owned()) catch {
      e => { "error": Json::string("\{e}") }
    }
    println(Json::object(out).stringify())
  }
}
