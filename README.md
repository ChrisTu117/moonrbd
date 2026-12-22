# moonrbd

moonrbd works out how a robot moves. Give it a robot, from a URDF file or
joint by joint, and it computes the motor torques a motion needs, how the
robot accelerates under given torques, where each of its parts is, and the
exact derivatives of its dynamics that planners and controllers use.

It is written in pure MoonBit, depends on nothing but the standard library
and runs on the wasm, wasm-gc, js and native backends. The conventions are
those of [Pinocchio](https://github.com/stack-of-tasks/pinocchio), the C++
library behind many robot controllers, and so are the results: on 68
published robots, among them Panda, UR5, Talos, iCub and Go2, the two agree
to better than 1e-9.

中文说明见 [docs/说明.md](https://github.com/ChrisTu117/moonrbd/blob/main/docs/说明.md)。

## Install

Version 0.1.0 is not on mooncakes.io yet. Until it is, clone this
repository next to your project and list both in a `moon.work` file in the
folder above them:

```
members = ["./moonrbd", "./my_robot"]
```

Then name it in `my_robot/moon.mod`:

```
import {
  "ChrisTu117/moonrbd@0.1.0",
}
```

and import the packages you use in `moon.pkg`:

```
import {
  "ChrisTu117/moonrbd/rbd",
  "ChrisTu117/moonrbd/spatial",
  "ChrisTu117/moonrbd/urdf",
}
```

- `rbd`: robot models and all algorithms.
- `spatial`: vectors, rotations, quaternions, rigid transforms (SE3),
  spatial motions, forces and inertias.
- `urdf`: reads URDF files, with a small XML reader.

## A first robot

A two-link arm read from URDF. The full text is in
[src/urdf/README.mbt.md](https://github.com/ChrisTu117/moonrbd/blob/main/src/urdf/README.mbt.md), where this example runs
as a test:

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

`load_urdf(text, floating_base=true)` leaves the robot's base free to move,
as in humanoids and quadrupeds. A model can also be built by hand:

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

## Examples

| Example | What it shows |
| --- | --- |
| [computed_torque](https://github.com/ChrisTu117/moonrbd/blob/main/src/examples/computed_torque/main.mbt) | A six-axis arm follows a fast trajectory. With `rnea` in the controller, the error is less than 2% of what the same gains leave with gravity compensation alone. |
| [inverse_kinematics](https://github.com/ChrisTu117/moonrbd/blob/main/src/examples/inverse_kinematics/main.mbt) | Joint angles for 50 tool poses, found with `frame_jacobian`; every pose is met to better than 1e-10 m and rad. |
| [impedance_control](https://github.com/ChrisTu117/moonrbd/blob/main/src/examples/impedance_control/main.mbt) | The tool behaves like a mass on a spring: pushed with 20 N, it comes to rest 4 cm away. |
| [free_flight](https://github.com/ChrisTu117/moonrbd/blob/main/src/examples/free_flight/main.mbt) | A quadruped jumps and swings its legs. Its centre of mass stays on the parabola and its angular momentum does not change. |
| [double_pendulum](https://github.com/ChrisTu117/moonrbd/blob/main/src/examples/double_pendulum/main.mbt) | 10 s of simulation, compared with the textbook equations at every step. |

Run one from a clone of this repository with

```
moon run --release src/examples/computed_torque
```

Each example checks its own result, aborts if it is wrong and prints `ok`
at the end.

[integrations/moonmcl](https://github.com/ChrisTu117/moonrbd/blob/main/integrations/moonmcl/src/main.mbt) connects moonrbd
to [moonmcl](https://github.com/moonbitstack/moonmcl), a motion control
library for MoonBit. moonmcl's computed-torque controller takes the mass
matrix and gravity forces from moonrbd, and its iterative LQR plans a
motion with moonrbd's dynamics and their exact derivatives:

```
cd integrations/moonmcl && moon run --release src
```

## What it computes

| Function | Result | Algorithm |
| --- | --- | --- |
| `rnea(model, q, v, a)` | Joint forces for given accelerations (inverse dynamics) | Recursive Newton-Euler |
| `aba(model, q, v, tau)` | Joint accelerations for given forces (forward dynamics) | Articulated-body |
| `crba(model, q)` | Joint-space mass matrix M(q) | Composite rigid body |
| `nonlinear_effects(model, q, v)` | Coriolis, centrifugal and gravity terms | RNEA |
| `gravity_torques(model, q)` | Joint forces that hold the robot still | RNEA |
| `forward_kinematics(model, q)` | Placement of every joint frame | |
| `frame_placement(model, q, frame)` | Placement of a tool, sensor or foot frame | |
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

## How it is tested

Here "agree" means that two numbers differ by at most 1e-9 (1 + |value|).

- **Against Pinocchio 4.1.0.** [tools/gen_pinocchio.py](https://github.com/ChrisTu117/moonrbd/blob/main/tools/gen_pinocchio.py)
  builds three models with Pinocchio's API (a 6-joint manipulator, a
  floating-base humanoid, and a random tree with every joint type, free
  flyers inside the tree included), draws five random states for each, and
  records Pinocchio's kinematics, RNEA, ABA, CRBA, nonlinear effects,
  gravity torques, energies, centre of mass, Jacobians, `integrate` and
  `difference`, and for two of the states the derivatives of RNEA and ABA.
  It first checks Pinocchio itself: the derivatives against finite
  differences, the mass matrix against Pinocchio's own RNEA. moonrbd
  agrees with all of it.
- **URDF against Pinocchio's parser.** [tools/test_robot.urdf](https://github.com/ChrisTu117/moonrbd/blob/main/tools/test_robot.urdf)
  is loaded by both libraries, with fixed and floating base; joint order,
  the name, joint and placement of every frame, RNEA, the mass matrix and
  the centre of mass agree.
- **Published robots against Pinocchio.** [tools/check_robots.py](https://github.com/ChrisTu117/moonrbd/blob/main/tools/check_robots.py)
  loads 68 robots from their URDF files with both libraries, with a fixed
  and with a floating base. Joint order and every frame are the same, and
  kinematics and dynamics agree; the results are in
  [docs/robots.md](https://github.com/ChrisTu117/moonrbd/blob/main/docs/robots.md).
- **Against closed forms.** A point-mass pendulum (mass, gravity torque,
  acceleration, energies), the double pendulum example, where ABA matches
  the textbook equations of motion to about 1e-12 at every step, and the
  exponential map, which is compared with a 50-digit matrix exponential.
- **Invariants.** The mass matrix equals RNEA column by column and is
  positive definite, ABA inverts RNEA, kinetic energy is vᵀMv/2, a freely
  swinging arm conserves energy, a humanoid in free flight conserves
  momentum while its motors work, and the frame Jacobians and all dynamics
  derivatives match finite differences.

CI runs all tests and examples on the four backends and requires at least
90% line coverage of the library. The generated data is checked in, so
running the tests needs only MoonBit; the generator needs Python with
`pin==4.1.0` and `mpmath`.

What these checks have caught so far is listed in
[CHANGELOG.md](https://github.com/ChrisTu117/moonrbd/blob/main/CHANGELOG.md).

## Speed

Mean times from `moon bench --release --target native` on a GitHub Actions
Ubuntu machine (22 December 2026):

| | 6-joint arm | Humanoid, 34 degrees of freedom |
| --- | --- | --- |
| `rnea` | 3.3 µs | 15 µs |
| `aba` | 7.3 µs | 39 µs |
| `crba` | 2.9 µs | 17 µs |
| `rnea_derivatives` | 26 µs | 0.27 ms |
| `aba_derivatives` | 35 µs | 0.40 ms |

CI repeats the measurement on every push, in the step "Speed".

## Derivatives

Gradient-based trajectory optimisation, model predictive control and
system identification need the derivatives of the dynamics.
`rnea_derivatives` differentiates each step of the RNEA, one tangent pass
per degree of freedom, so the result is exact, not a finite difference.
Derivatives with respect to q are taken in the tangent space, as in
Pinocchio: for spherical and free-flyer joints, column k is the derivative
with respect to a small local rotation or translation of that joint, not
with respect to a quaternion component. `integrate` makes the same small
moves.

## Conventions

As in Pinocchio: spatial vectors are linear part first; an SE3 maps
coordinates in a child frame to its parent; joint 0 is the world and
every joint's parent has a smaller index; gravity is (0, 0, -9.81) m/s²
and can be changed through `model.gravity`. Free-flyer and spherical
joints use unit quaternions (x, y, z, w) in q, and body-frame velocities
in v, so nq and nv differ: step q with `integrate`, which also keeps the
quaternions normalised, not by adding v.

## Errors

`load_urdf` raises a `UrdfError` that says what is wrong with the file.
Wrong arguments, such as a q of the wrong length or a quaternion that is
not normalised, stop the program: they are mistakes in the calling code.
The js and native backends print the reason; the wasm backends only show
the source line, where the reason can be read.

## Limits of this version

- No contacts or constraints: forces on the robot enter through the joint
  forces, as JᵀF.
- URDF `continuous` joints are loaded as revolute joints with one angle;
  Pinocchio uses (cos, sin) for them, so q differs for those joints.
  Planar joints, mimic joints, joint limits and collision or visual
  geometry are not read.
- `aba` needs every joint to move some mass or inertia. With a moving link
  that has neither, accelerations are not defined, and the result is
  infinite or not a number, as it is in Pinocchio.

## License

MIT. Pinocchio is used only to generate test data and is not part of
the library.
