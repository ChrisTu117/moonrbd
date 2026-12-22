"""Compare moonrbd with Pinocchio on published robots.

Loads the URDF files listed in tools/robots.txt (Panda, UR5, Talos, iCub,
ANYmal, Go2, ...; from https://github.com/Gepetto/example-robot-data at a
fixed commit) with both libraries, with a fixed and with a floating base,
and compares joint order, every frame, and the kinematics and dynamics of
random states. Exits with status 1 if anything differs.

Usage:
    python3 -m venv /tmp/pyref && /tmp/pyref/bin/pip install pin==4.1.0 numpy
    /tmp/pyref/bin/python tools/check_robots.py [--table docs/robots.md]

Needs moon and node on the PATH. The files are downloaded once, to
_build/robots; pass --robots DIR to use another folder of URDF files.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pinocchio as pin

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
COMMIT = "8f5f4206ef32a3604d3c8f615e11e0c5554fc2dd"
RAW = f"https://raw.githubusercontent.com/Gepetto/example-robot-data/{COMMIT}/robots/"
STATES = 2
# Same bound as the unit tests: |got - want| <= TOL * (1 + |want|).
TOL = 1e-9


def download(folder):
    with open(os.path.join(ROOT, "tools/robots.txt")) as f:
        names = f.read().split()

    def fetch(name):
        path = os.path.join(folder, name)
        if not os.path.exists(path):
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with urllib.request.urlopen(RAW + name, timeout=60) as r:
                data = r.read()
            with open(path, "wb") as f:
                f.write(data)

    with ThreadPoolExecutor(8) as pool:
        list(pool.map(fetch, names))
    return names


def build_bridge():
    subprocess.run(["moon", "build", "--target", "js", "src/examples/json_bridge"],
                   cwd=ROOT, check=True, stdout=subprocess.DEVNULL)
    return os.path.join(ROOT, "_build/js/debug/build/examples/json_bridge/json_bridge.js")


def ask(bridge, requests):
    """moonrbd's answers, from one node process per processor."""
    n = os.cpu_count() or 1
    size = max(1, math.ceil(len(requests) / n))

    def run(part):
        text = "\n".join(json.dumps(r) for r in part)
        out = subprocess.run(["node", bridge], input=text, capture_output=True, text=True, check=True)
        return [json.loads(line) for line in out.stdout.splitlines()]

    parts = [requests[i : i + size] for i in range(0, len(requests), size)]
    with ThreadPoolExecutor(n) as pool:
        return [answer for part in pool.map(run, parts) for answer in part]


def random_state(model, rng):
    """A random configuration, as Pinocchio and as moonrbd store it."""
    q = np.zeros(model.nq)
    ours = []
    for j in model.joints[1:]:
        i = j.idx_q
        if j.shortname() == "JointModelFreeFlyer":
            quat = rng.normal(size=4)
            q[i : i + 3] = rng.uniform(-1, 1, 3)
            q[i + 3 : i + 7] = quat / np.linalg.norm(quat)
            ours += list(q[i : i + 7])
        elif (j.nq, j.nv) == (2, 1):
            # "continuous" joint: (cos, sin) in Pinocchio, one angle here.
            angle = rng.uniform(-math.pi, math.pi)
            q[i], q[i + 1] = math.cos(angle), math.sin(angle)
            ours.append(angle)
        elif j.nq == 1:
            q[i] = rng.uniform(-1.5, 1.5)
            ours.append(q[i])
        else:
            raise ValueError(f"no counterpart for {j.shortname()}")
    return q, ours


def flat(m):
    return np.concatenate([m.rotation.flatten(), m.translation])


def reference(model, q, v, a, tau):
    """Pinocchio's answer, under the key names of the JSON bridge."""
    data = model.createData()
    rf = pin.ReferenceFrame
    frames = list(model.frames)[1:]  # without "universe"
    last = model.nframes - 1
    pin.framesForwardKinematics(model, data, q)
    exact = {
        "names": list(model.names),
        "parents": [int(p) for p in model.parents],
        "frame_names": [f.name for f in frames],
        "frame_joints": [int(f.parentJoint) for f in frames],
    }
    num = {
        "frame_placements": np.array([flat(f.placement) for f in frames]),
        "last_frame_placement": flat(data.oMf[last]),
        "total_mass": pin.computeTotalMass(model),
        "com": pin.centerOfMass(model, data, q).copy(),
        "rnea": pin.rnea(model, data, q, v, a).copy(),
        "nonlinear_effects": pin.nonLinearEffects(model, data, q, v).copy(),
        "gravity_torques": pin.computeGeneralizedGravity(model, data, q).copy(),
        "aba": pin.aba(model, data, q, v, tau).copy(),
        "kinetic_energy": pin.computeKineticEnergy(model, data, q, v),
        "potential_energy": pin.computePotentialEnergy(model, data, q),
        "com_jacobian": pin.jacobianCenterOfMass(model, data, q).copy(),
    }
    m = pin.crba(model, data, q).copy()
    num["crba"] = np.triu(m) + np.triu(m, 1).T
    dq, dv, _ = pin.computeRNEADerivatives(model, data, q, v, a)
    num["dtau_dq"], num["dtau_dv"] = dq.copy(), dv.copy()
    for key, frame in (("local", rf.LOCAL), ("world", rf.WORLD), ("lwa", rf.LOCAL_WORLD_ALIGNED)):
        num["last_frame_jacobian_" + key] = pin.computeFrameJacobian(model, data, q, last, frame).copy()
    return exact, {k: np.asarray(x, float).flatten() for k, x in num.items()}


def compare(got, exact, num, worst):
    """Largest error and a list of problems."""
    if "error" in got:
        return math.inf, ["moonrbd: " + got["error"]]
    problems = [f"{k} differ" for k, want in exact.items() if got[k] != want]
    largest = 0.0
    for k, want in num.items():
        if k == "com" and num["total_mass"] == 0:
            continue  # undefined when nothing moves; moonrbd returns the origin
        have = np.array([math.nan if x is None else x for x in np.ravel(np.array(got[k], object))], float)
        if have.shape != want.shape:
            problems.append(f"{k}: {have.size} values, expected {want.size}")
        elif not np.isfinite(want).all():
            # Undefined for this robot (see "singular" below): moonrbd must
            # not pretend otherwise.
            if np.isfinite(have).all():
                problems.append(f"{k}: finite here, not finite in Pinocchio")
        elif want.size:
            err = np.abs(have - want) / (1 + np.abs(want))
            err = math.inf if np.isnan(err).any() else float(err.max())
            largest = max(largest, err)
            worst[k] = max(worst.get(k, 0.0), err)
            if err > TOL:
                problems.append(f"{k}: error {err:.2g}")
    return largest, problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--robots", help="folder with URDF files (default: download)")
    ap.add_argument("--table", help="write the results as a Markdown table")
    args = ap.parse_args()

    folder = args.robots or os.path.join(ROOT, "_build/robots")
    if args.robots:
        names = sorted(os.path.relpath(os.path.join(d, f), folder)
                       for d, _, files in os.walk(folder) for f in files if f.endswith(".urdf"))
    else:
        names = download(folder)

    rng = np.random.default_rng(20261222)
    jobs, requests, invalid = [], [], []
    for name in names:
        with open(os.path.join(folder, name), encoding="utf-8") as f:
            text = f.read()
        for floating in (False, True):
            try:
                base = [pin.JointModelFreeFlyer()] if floating else []
                model = pin.buildModelFromXML(text, *base)
            except ValueError:
                invalid.append(name)
                requests.append({"urdf": text, "floating": floating, "q": [], "v": [], "a": [], "tau": []})
                jobs.append((name, floating, None, None, None))
                continue
            for _ in range(STATES):
                q, ours = random_state(model, rng)
                v, a, tau = (rng.normal(size=model.nv) for _ in range(3))
                requests.append({"urdf": text, "floating": floating, "q": ours,
                                 "v": list(v), "a": list(a), "tau": list(tau)})
                jobs.append((name, floating, model, *reference(model, q, v, a, tau)))

    answers = ask(build_bridge(), requests)
    assert len(answers) == len(jobs)

    worst, errors, dofs, singular, failed = {}, {}, {}, set(), 0
    for (name, floating, model, exact, num), got in zip(jobs, answers):
        if model is None:
            if "error" not in got:
                failed += 1
                print(f"{name}: Pinocchio rejects this file, moonrbd loads it")
            continue
        largest, problems = compare(got, exact, num, worst)
        errors[name, floating] = max(errors.get((name, floating), 0.0), largest)
        dofs[name] = model.nv - (6 if floating else 0)
        if not np.isfinite(num["aba"]).all():
            singular.add(name)
        for p in problems:
            failed += 1
            print(f"{name}{' (floating base)' if floating else ''}: {p}")

    print(f"{len(dofs)} robots, {len(errors)} models, {len(jobs) - len(invalid)} states")
    print("rejected by both:", ", ".join(sorted(set(invalid))) or "none")
    print("singular (massless moving links, no finite accelerations in either):",
          ", ".join(sorted(singular)) or "none")
    print("largest error |got - want| / (1 + |want|):")
    for k, e in sorted(worst.items(), key=lambda kv: -kv[1]):
        print(f"  {k:28s} {e:.1e}")
    print("FAILED:" if failed else "ok:", failed, "differences")

    if args.table:
        with open(args.table, "w", encoding="utf-8") as f:
            f.write(TABLE_HEAD.format(robots=len(dofs), models=len(errors), states=STATES,
                                      version=pin.__version__, commit=COMMIT, short=COMMIT[:7]))
            for name in sorted(dofs):
                note = " (1)" if name in singular else ""
                f.write(f"| {name}{note} | {dofs[name]} | {errors[name, False]:.0e} | {errors[name, True]:.0e} |\n")
            f.write(TABLE_FOOT.format(invalid=", ".join(sorted(set(invalid)))))
    sys.exit(1 if failed else 0)


TABLE_HEAD = """# Published robots, moonrbd against Pinocchio

Written by [tools/check_robots.py](../tools/check_robots.py); do not edit by hand.

{robots} robots from
[example-robot-data](https://github.com/Gepetto/example-robot-data/tree/{commit}/robots)
(commit {short}), each loaded with a fixed and with a floating base
({models} models) by moonrbd and by Pinocchio {version}. Joint names and
order, parents, and the name, joint and placement of every frame are the
same. The table gives the largest error `|got - want| / (1 + |want|)` over
{states} random states per model, for RNEA, ABA, the mass matrix, bias and
gravity forces, energies, centre of mass and its Jacobian, the placement
and the three Jacobians of the last frame, and the derivatives of RNEA.

| Robot | Joint DoF | Fixed base | Floating base |
| --- | --- | --- | --- |
"""

TABLE_FOOT = """
(1) Some moving links have no mass or inertia, so the mass matrix is
singular and forward dynamics is undefined; both libraries return
non-finite accelerations. Everything else is compared.

Both libraries reject {invalid}, which is not a complete URDF file.
"""

if __name__ == "__main__":
    main()
