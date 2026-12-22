# moonrbd

Rigid-body dynamics for robots, in pure MoonBit. moonrbd takes a robot
described as a tree of joints and bodies, or read from a URDF file, and
computes its kinematics and dynamics with the standard O(n) recursive
algorithms. It follows the conventions of
[Pinocchio](https://github.com/stack-of-tasks/pinocchio), the C++
library behind many robot controllers and planners, and every algorithm
is tested against Pinocchio's own results.

中文说明见 [docs/说明.md](docs/说明.md)。

## What it computes

| Function | Result | Algorithm |
| --- | --- | --- |
| `forward_kinematics(model, q)` | Placement of every joint frame | Recursive |
| `frame_placement(model, q, frame)` | Placement of a tool, sensor or foot frame | |
| `rnea(model, q, v, a)` | Joint forces for given accelerations (inverse dynamics) | Recursive Newton-Euler |
| `aba(model, q, v, tau)` | Joint accelerations for given forces (forward dynamics) | Articulated-body |
| `crba(model, q)` | Joint-space mass matrix M(q) | Composite rigid body |
| `nonlinear_effects(model, q, v)` | Coriolis, centrifugal and gravity terms | RNEA |
| `gravity_torques(model, q)` | Joint forces that hold the robot still | RNEA |
| `joint_jacobian`, `frame_jacobian` | 6 x nv Jacobians in the `Local`, `World` or `LocalWorldAligned` frame | |
| `com_jacobian(model, q)` | 3 x nv Jacobian of the centre of mass | |
| `kinetic_energy`, `potential_energy`, `center_of_mass` | Energies, centre of mass | |
| `rnea_derivatives(model, q, v, a)` | ∂τ/∂q, ∂τ/∂v, ∂τ/∂a, exact | Forward-mode RNEA |
| `aba_derivatives(model, q, v, tau)` | ∂q̈/∂q, ∂q̈/∂v, ∂q̈/∂τ = M⁻¹, exact | From the RNEA derivatives |
| `integrate(model, q, v, dt=...)` | q after a time step, quaternions included | Exponential map |
| `difference(model, from, to)` | Velocity that leads from one q to another: the error for a controller | Logarithm |
| `@urdf.load_urdf(text)` | A model from a URDF file, fixed or floating base | |

Joint types: revolute and prismatic about any axis, spherical (unit
quaternion), and free-flyer (floating base: position and quaternion).
Kinematic trees of any shape are supported, including branching robots
such as humanoids and quadrupeds.

## Packages

- `ChrisTu117/moonrbd/spatial`: 3-vectors, rotations, rigid transforms
  (SE3), spatial motion and force vectors, spatial inertias.
- `ChrisTu117/moonrbd/rbd`: models and the algorithms above.
- `ChrisTu117/moonrbd/urdf`: URDF loading, with a small XML reader.

## Example

A two-link arm read from URDF (the full text is in
[src/urdf/README.mbt.md](src/urdf/README.mbt.md), where this example
runs as a test):

```moonbit
let arm = @urdf.load_urdf(two_link_arm)
let q : FixedArray[Double] = [0.5, -0.8]   // joint angles, rad
let v : FixedArray[Double] = [0.2, 0.1]    // joint velocities, rad/s

@rbd.gravity_torques(arm, q)               // [-4.1234, 0.5798] N m
@rbd.crba(arm, q)                          // M00 = 0.6073, M01 = 0.1227, M11 = 0.053 kg m^2
@rbd.aba(arm, q, v, [0.0, 0.0])            // [16.8672, -49.9256] rad/s^2, motors off
let tip = arm.frame_id("tip").unwrap()
@rbd.frame_placement(arm, q, tip).trans    // (0.1215, 0, 0.8209) m
@rbd.frame_jacobian(arm, q, tip, reference=LocalWorldAligned)
```

Building a model by hand:

```moonbit
let model = @rbd.Model::new()
let hinge = model.add_joint(
  0,                                       // parent: the world
  Revolute(@spatial.Vec3::new(1.0, 0.0, 0.0)),
  @spatial.SE3::identity(),                // joint placement in its parent
  "hinge",
)
model.append_body(
  hinge,
  @spatial.Inertia::new(2.0, @spatial.Vec3::new(0.0, 0.0, -0.75), @spatial.Mat3::zero()),
)
```

[src/examples/double_pendulum](src/examples/double_pendulum/main.mbt)
simulates a double pendulum for 10 s; run it with

```
moon run src/examples/double_pendulum
```

## How it is tested

- **Against Pinocchio 4.1.0.** [tools/gen_pinocchio.py](tools/gen_pinocchio.py)
  builds three models with Pinocchio's API (a 6-joint manipulator, a
  floating-base humanoid, and a random tree with every joint type), draws
  five random states for each, and records Pinocchio's forward
  kinematics, RNEA, ABA, CRBA, nonlinear effects, gravity torques,
  energies, centre of mass, joint, frame and centre-of-mass Jacobians,
  and the derivatives of RNEA and ABA (`computeRNEADerivatives`,
  `computeABADerivatives`; the generator first checks those against
  finite differences).
  moonrbd reproduces all of them to 1e-9 relative.
- **URDF against Pinocchio's parser.** [tools/test_robot.urdf](tools/test_robot.urdf)
  is loaded by both libraries; joint order, frame placements, RNEA, the
  mass matrix and centre of mass agree, with fixed and floating base.
- **Published robots against Pinocchio.** [tools/check_robots.py](tools/check_robots.py)
  loads 68 robots from their URDF files (Panda, UR5, Talos, iCub, ANYmal,
  Go2, ...) with both libraries, with a fixed and with a floating base.
  Joint order and every frame are the same, and kinematics and dynamics
  agree to better than 1e-9; the results are in
  [docs/robots.md](docs/robots.md).
- **Against closed forms.** A point-mass pendulum (mass, gravity torque,
  acceleration, energies) and the double pendulum example, where ABA
  matches the textbook equations of motion to about 1e-12 at every step.
- **Invariants.** The mass matrix equals RNEA column by column and is
  positive definite, ABA inverts RNEA, kinetic energy is vᵀMv/2, a freely
  swinging arm conserves energy, and the frame Jacobian matches a finite
  difference of the frame's position, and the dynamics derivatives match
  central finite differences.

CI runs all tests on the wasm, wasm-gc, js and native backends, runs the
example on each, and requires at least 90% line coverage of the library.

The generator scripts need Python with `pin==4.1.0`; the generated data
is checked in, so running the tests needs only MoonBit.

## Derivatives

The derivatives are what gradient-based trajectory optimisation, model
predictive control and system identification need. `rnea_derivatives`
runs one tangent pass of the RNEA per degree of freedom, so the cost is
O(nv n) and the result is exact, not a finite difference. Derivatives with
respect to q are taken in the tangent space, as in Pinocchio: for
spherical and free-flyer joints, column k is the derivative with respect
to a small local rotation or translation of that joint, not with respect
to a quaternion component.

## Conventions

As in Pinocchio: spatial vectors are linear part first; an SE3 maps
coordinates in a child frame to its parent; joint 0 is the world and
every joint's parent has a smaller index; gravity is (0, 0, -9.81) m/s²
and can be changed through `model.gravity`. Free-flyer and spherical
joints use quaternions (x, y, z, w) in q, and body-frame velocities in v,
so nq and nv differ.

## Limits of this version

- URDF `continuous` joints are loaded as revolute joints with one angle;
  Pinocchio uses (cos, sin) for them, so q differs for those joints.
  Planar joints, mimic joints, joint limits and collision or visual
  geometry are not read.
- No contacts or constraints yet.

## License

MIT. Pinocchio is used only to generate test data and is not part of
the library.
