"""Generate reference data for moonrbd's tests with Pinocchio.

Pinocchio (https://github.com/stack-of-tasks/pinocchio) is an independent,
widely used C++ implementation of the same algorithms. This script builds
three models with Pinocchio's own API, draws random states, and records
Pinocchio's results. The MoonBit tests rebuild each model from the recorded
parameters and must reproduce every value.

Usage:
    python3 -m venv /tmp/pyref && /tmp/pyref/bin/pip install pin==4.1.0 numpy
    /tmp/pyref/bin/python tools/gen_pinocchio.py && moon fmt

Writes src/rbd/pinocchio_data_test.mbt.
"""
import math
import os

import numpy as np
import pinocchio as pin

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = 5


def random_tree(rng):
    """A tree with every joint type moonrbd supports, random parameters.

    Joints are numbered depth-first (each new joint hangs off the last joint
    or one of its ancestors), which Pinocchio's CRBA requires.
    """
    m = pin.Model()
    chain = [0]  # the last joint and its ancestors
    for k in range(10):
        depth = int(rng.integers(0, len(chain)))
        parent = chain[depth]
        r = pin.rpy.rpyToMatrix(*rng.uniform(-math.pi, math.pi, 3))
        placement = pin.SE3(r, rng.uniform(-0.5, 0.5, 3))
        kind = k % 5
        axis = rng.normal(size=3)
        axis /= np.linalg.norm(axis)
        if kind == 0:
            j = pin.JointModelRevoluteUnaligned(*axis)
        elif kind == 1:
            j = pin.JointModelPrismaticUnaligned(*axis)
        elif kind == 2:
            j = pin.JointModelSpherical()
        elif kind == 3:
            j = [pin.JointModelRX(), pin.JointModelRY(), pin.JointModelRZ()][k % 3]
        else:
            j = [pin.JointModelPX(), pin.JointModelPY(), pin.JointModelPZ()][k % 3]
        jid = m.addJoint(parent, j, placement, f"j{k}")
        a = rng.normal(size=(3, 3))
        inertia = pin.Inertia(
            float(rng.uniform(0.5, 3.0)),
            rng.uniform(-0.2, 0.2, 3),
            a @ a.T + 0.05 * np.eye(3),
        )
        m.appendBodyToJoint(jid, inertia, pin.SE3.Identity())
        chain = chain[: depth + 1] + [jid]
    return m


def kind_of(j):
    s = j.shortname()
    if s == "JointModelFreeFlyer":
        return "F", [0.0, 0.0, 0.0]
    if s == "JointModelSpherical":
        return "S", [0.0, 0.0, 0.0]
    unit = {"X": [1.0, 0.0, 0.0], "Y": [0.0, 1.0, 0.0], "Z": [0.0, 0.0, 1.0]}
    if s in ("JointModelRX", "JointModelRY", "JointModelRZ"):
        return "R", unit[s[-1]]
    if s in ("JointModelPX", "JointModelPY", "JointModelPZ"):
        return "P", unit[s[-1]]
    if s == "JointModelRevoluteUnaligned":
        return "R", list(j.extract().axis)
    if s == "JointModelPrismaticUnaligned":
        return "P", list(j.extract().axis)
    raise ValueError(s)


def random_q(model, rng):
    q = np.zeros(model.nq)
    for j in model.joints[1:]:
        s = j.shortname()
        i = j.idx_q
        if s == "JointModelFreeFlyer":
            q[i : i + 3] = rng.uniform(-1, 1, 3)
            quat = rng.normal(size=4)
            q[i + 3 : i + 7] = quat / np.linalg.norm(quat)
        elif s == "JointModelSpherical":
            quat = rng.normal(size=4)
            q[i : i + 4] = quat / np.linalg.norm(quat)
        elif s.startswith("JointModelP"):
            q[i] = rng.uniform(-1, 1)
        else:
            q[i] = rng.uniform(-math.pi, math.pi)
    return q


def num(x):
    return repr(float(x))


def arr(xs):
    return "[" + ", ".join(num(x) for x in xs) + "]"


def se3(m):
    return list(m.rotation.flatten()) + list(m.translation)


def add_tool_frame(model, rng):
    """An operational frame at a random placement on a middle joint."""
    joint = model.njoints // 2
    r = pin.rpy.rpyToMatrix(*rng.uniform(-math.pi, math.pi, 3))
    placement = pin.SE3(r, rng.uniform(-0.3, 0.3, 3))
    frame = pin.Frame("tool", joint, model.joints[joint].id, placement, pin.FrameType.OP_FRAME)
    return model.addFrame(frame), joint, placement


def emit_model(name, model, rng):
    fid, fjoint, fplace = add_tool_frame(model, rng)
    out = [f"///|", f"/// Model '{name}': (parent, kind, axis, R, p, mass, com, I) per joint."]
    out.append(f"let {name}_joints : Array[(Int, String, FixedArray[Double])] = [")
    for i in range(1, model.njoints):
        kind, axis = kind_of(model.joints[i])
        inertia = model.inertias[i]
        params = axis + se3(model.jointPlacements[i]) + [inertia.mass] + list(inertia.lever)
        params += list(inertia.inertia.flatten())
        out.append(f'  ({model.parents[i]}, "{kind}", {arr(params)}),')
    out.append("]")
    out.append("")
    out.append("///|")
    out.append(f"/// Operational frame of '{name}': (joint, R, p).")
    out.append(f"let {name}_frame : (Int, FixedArray[Double]) = ({fjoint}, {arr(se3(fplace))})")
    out.append("")
    out.append("///|")
    out.append(f"let {name}_cases : Array[RefCase] = [")
    data = model.createData()
    for case in range(CASES):
        q = random_q(model, rng)
        v = rng.normal(size=model.nv)
        a = rng.normal(size=model.nv)
        tau = rng.normal(size=model.nv)
        pin.forwardKinematics(model, data, q)
        placements = []
        for i in range(1, model.njoints):
            placements += se3(data.oMi[i])
        tau_rnea = pin.rnea(model, data, q, v, a).copy()
        qdd = pin.aba(model, data, q, v, tau).copy()
        mass = pin.crba(model, data, q).copy()
        mass = np.triu(mass) + np.triu(mass, 1).T
        # Cross-check Pinocchio's CRBA against its own RNEA, column by column.
        z = np.zeros(model.nv)
        g0 = pin.rnea(model, data, q, z, z)
        cols = [pin.rnea(model, data, q, z, e) - g0 for e in np.eye(model.nv)]
        assert np.allclose(mass, np.column_stack(cols), atol=1e-10), name
        nle = pin.nonLinearEffects(model, data, q, v).copy()
        grav = pin.computeGeneralizedGravity(model, data, q).copy()
        ke = pin.computeKineticEnergy(model, data, q, v)
        pe = pin.computePotentialEnergy(model, data, q)
        com = pin.centerOfMass(model, data, q).copy()
        last = model.njoints - 1
        pin.computeJointJacobians(model, data, q)
        rf = pin.ReferenceFrame
        jac = {k: pin.getJointJacobian(model, data, last, f).copy()
               for k, f in (("local", rf.LOCAL), ("world", rf.WORLD), ("lwa", rf.LOCAL_WORLD_ALIGNED))}
        pin.framesForwardKinematics(model, data, q)
        fplacement = se3(data.oMf[fid])
        fjac_local = pin.computeFrameJacobian(model, data, q, fid, rf.LOCAL).copy()
        fjac_lwa = pin.computeFrameJacobian(model, data, q, fid, rf.LOCAL_WORLD_ALIGNED).copy()
        com_jac = pin.jacobianCenterOfMass(model, data, q).copy()
        dq, dv, _ = [x.copy() for x in pin.computeRNEADerivatives(model, data, q, v, a)]
        aq, av, minv = [x.copy() for x in pin.computeABADerivatives(model, data, q, v, tau)]
        minv = np.triu(minv) + np.triu(minv, 1).T
        # Cross-check Pinocchio's derivatives with central differences, moving
        # q along the tangent space with pin.integrate.
        h = 1e-6
        for k in range(model.nv):
            e = np.eye(model.nv)[k] * h
            fd = (pin.rnea(model, data, pin.integrate(model, q, e), v, a)
                  - pin.rnea(model, data, pin.integrate(model, q, -e), v, a)) / (2 * h)
            assert np.allclose(fd, dq[:, k], atol=1e-5, rtol=1e-5), (name, k)
            fd = (pin.aba(model, data, q, v + e, tau) - pin.aba(model, data, q, v - e, tau)) / (2 * h)
            assert np.allclose(fd, av[:, k], atol=1e-5, rtol=1e-5), (name, k)
        fields = [
            ("q", q), ("v", v), ("a", a), ("tau", tau),
            ("placements", placements), ("rnea", tau_rnea), ("aba", qdd),
            ("mass_matrix", mass.flatten()), ("nle", nle), ("gravity", grav),
            ("com", com),
            ("jac_local", jac["local"].flatten()), ("jac_world", jac["world"].flatten()),
            ("jac_lwa", jac["lwa"].flatten()), ("frame_placement", fplacement),
            ("frame_jac_local", fjac_local.flatten()), ("frame_jac_lwa", fjac_lwa.flatten()),
            ("com_jac", com_jac.flatten()),
        ]
        # Derivatives are large (5 nv x nv matrices); keep them for the first
        # two states only.
        keep = case < 2
        fields += [
            (k, x.flatten() if keep else [])
            for k, x in (("dtau_dq", dq), ("dtau_dv", dv), ("dqdd_dq", aq),
                         ("dqdd_dv", av), ("minv", minv))
        ]
        body = ", ".join(f"{k}: {arr(x)}" for k, x in fields)
        out.append(f"  {{ {body}, kinetic: {num(ke)}, potential: {num(pe)} }},")
    out.append("]")
    return out


def main():
    rng = np.random.default_rng(20261208)
    models = [
        ("manipulator", pin.buildSampleModelManipulator()),
        ("humanoid", pin.buildSampleModelHumanoid()),
        ("mixed_tree", random_tree(rng)),
    ]
    out = [
        "// Generated by tools/gen_pinocchio.py with Pinocchio "
        + pin.__version__
        + ". Do not edit by hand.",
        "",
        "///|",
        "/// One random state and Pinocchio's results for it. Placements are the",
        "/// world placements of joints 1.. as R (row-major) then p.",
        "struct RefCase {",
        "  q : FixedArray[Double]",
        "  v : FixedArray[Double]",
        "  a : FixedArray[Double]",
        "  tau : FixedArray[Double]",
        "  placements : FixedArray[Double]",
        "  rnea : FixedArray[Double]",
        "  aba : FixedArray[Double]",
        "  mass_matrix : FixedArray[Double]",
        "  nle : FixedArray[Double]",
        "  gravity : FixedArray[Double]",
        "  com : FixedArray[Double]",
        "  /// 6 x nv Jacobians of the last joint, row-major.",
        "  jac_local : FixedArray[Double]",
        "  jac_world : FixedArray[Double]",
        "  jac_lwa : FixedArray[Double]",
        "  frame_placement : FixedArray[Double]",
        "  frame_jac_local : FixedArray[Double]",
        "  frame_jac_lwa : FixedArray[Double]",
        "  /// 3 x nv",
        "  com_jac : FixedArray[Double]",
        "  /// nv x nv derivatives of RNEA at (q, v, a) and of ABA at (q, v, tau);",
        "  /// empty after the first two states.",
        "  dtau_dq : FixedArray[Double]",
        "  dtau_dv : FixedArray[Double]",
        "  dqdd_dq : FixedArray[Double]",
        "  dqdd_dv : FixedArray[Double]",
        "  minv : FixedArray[Double]",
        "  kinetic : Double",
        "  potential : Double",
        "}",
        "",
    ]
    for name, model in models:
        out += emit_model(name, model, rng)
        out.append("")
    path = os.path.join(ROOT, "src/rbd/pinocchio_data_test.mbt")
    with open(path, "w") as f:
        f.write("\n".join(out))
    print("wrote", os.path.relpath(path, ROOT))


if __name__ == "__main__":
    main()
