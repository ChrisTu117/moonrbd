# Changelog

## 0.1.0 (not released yet)

First version.

- Robot models: trees of revolute, prismatic, spherical and free-flyer
  joints, built by hand or read from URDF, with named frames.
- RNEA, ABA, CRBA, bias and gravity forces, energies, centre of mass.
- Joint, frame and centre-of-mass Jacobians in three reference frames.
- Exact derivatives of RNEA and ABA.
- `integrate` and `difference` for configurations with quaternions;
  exponential and logarithm maps for rotations and rigid motions.
- Five examples that check their own results, and a project that uses
  moonrbd as the robot model of moonmcl's controllers.

### Errors the checks caught before this release

Comparing the same 68 published robots with Pinocchio found four errors in
`load_urdf`, which the hand-made test robot had not shown:

- Joints were numbered in the wrong order. Pinocchio visits the children
  of a link alphabetically; MoonBit's `String::compare` puts shorter names
  first. On most humanoids, entries of q and v belonged to other joints
  than in Pinocchio.
- 19 robot files were refused because a fixed joint had
  `<axis xyz="0 0 0"/>`. The axis of a fixed joint is now ignored.
- Links with a rotational inertia but no mass were dropped, which changed
  the accelerations of Bolt by about 0.2%.
- Moving joints had no frame of their own.

Other errors found on the way:

- An axis that did not have unit length gave wrong forces without a
  warning. `add_joint` now scales it.
- A quaternion left at zero in q was taken for "no rotation". Every
  function now stops with a message that names the joint.
- The first random test tree did not number its joints depth-first, and
  there moonrbd's mass matrix disagreed with Pinocchio's. The error was
  Pinocchio's: with such a numbering its `crba` (4.1.0) contradicts its own
  `rnea`. The generator now numbers joints depth-first and compares the two
  before it records anything; moonrbd's mass matrix is also tested column
  by column against RNEA on a tree that is not numbered depth-first.
