# Published robots, moonrbd against Pinocchio

Written by [tools/check_robots.py](../tools/check_robots.py); do not edit by hand.

68 robots from
[example-robot-data](https://github.com/Gepetto/example-robot-data/tree/8f5f4206ef32a3604d3c8f615e11e0c5554fc2dd/robots)
(commit 8f5f420), each loaded with a fixed and with a floating base
(136 models) by moonrbd and by Pinocchio 4.1.0. Joint names and
order, parents, and the name, joint and placement of every frame are the
same. The table gives the largest error `|got - want| / (1 + |want|)` over
2 random states per model, for RNEA, ABA, the mass matrix, bias and
gravity forces, energies, centre of mass and its Jacobian, the placement
and the three Jacobians of the last frame, and the derivatives of RNEA.

| Robot | Joint DoF | Fixed base | Floating base |
| --- | --- | --- | --- |
| a1_description/urdf/a1.urdf | 12 | 1e-15 | 3e-14 |
| alex_description/urdf/alex_nub_hands.urdf | 19 | 2e-14 | 5e-14 |
| alex_description/urdf/alex_psyonic_hands.urdf | 39 | 1e-13 | 1e-13 |
| alex_description/urdf/alex_sake_hands.urdf | 23 | 7e-15 | 2e-13 |
| alexander_description/urdf/alexander_v1.lowerBodyOnly.urdf | 13 | 3e-15 | 6e-14 |
| allegro_hand_description/urdf/allegro_left_hand.urdf | 16 | 1e-15 | 3e-14 |
| allegro_hand_description/urdf/allegro_right_hand.urdf | 16 | 1e-15 | 5e-15 |
| anymal_b_simple_description/robots/anymal-kinova.urdf | 18 | 4e-15 | 1e-14 |
| anymal_b_simple_description/robots/anymal.urdf | 12 | 2e-15 | 2e-14 |
| anymal_c_simple_description/urdf/anymal.urdf | 12 | 2e-15 | 3e-14 |
| asr_twodof_description/urdf/TwoDofs.urdf | 2 | 2e-16 | 2e-15 |
| b1_description/urdf/b1-z1.urdf | 19 | 2e-14 | 6e-14 |
| b1_description/urdf/b1.urdf | 12 | 3e-15 | 3e-14 |
| baxter_description/urdf/baxter.urdf | 19 | 1e-14 | 2e-14 |
| bolt_description/robots/bolt.urdf | 6 | 7e-16 | 4e-15 |
| borinot_description/urdf/borinot_flying_arm_2.urdf | 2 | 4e-16 | 4e-15 |
| centauro_description/urdf/centauro.urdf | 39 | 2e-14 | 8e-14 |
| double_pendulum_description/urdf/double_pendulum.urdf | 2 | 3e-16 | 4e-14 |
| double_pendulum_description/urdf/double_pendulum_continuous.urdf | 2 | 4e-16 | 2e-14 |
| double_pendulum_description/urdf/double_pendulum_simple.urdf | 2 | 3e-16 | 2e-15 |
| finger_edu_description/robots/finger_edu.urdf | 3 | 6e-16 | 3e-15 |
| g1_description/urdf/g1_29dof_rev_1_0.urdf | 29 | 6e-15 | 4e-14 |
| g1_description/urdf/g1_29dof_with_hand_rev_1_0.urdf | 43 | 6e-15 | 3e-14 |
| go1_description/urdf/go1.urdf | 12 | 9e-16 | 1e-14 |
| go2_description/urdf/go2.urdf | 12 | 1e-15 | 8e-15 |
| hector_description/robots/quadrotor_base.urdf | 0 | 0e+00 | 2e-15 |
| hextilt_description/urdf/hextilt_flying_arm_5.urdf | 5 | 4e-15 | 2e-14 |
| human_description/robots/human.urdf | 36 | 2e-14 | 2e-13 |
| hyq_description/robots/hyq_no_sensors.urdf | 12 | 1e-15 | 1e-13 |
| icub_description/robots/icub.urdf | 32 | 2e-10 | 1e-10 |
| icub_description/robots/icub_reduced.urdf | 29 | 2e-14 | 1e-13 |
| iris_description/robots/iris.urdf | 4 | 1e-19 | 4e-15 |
| iris_description/robots/iris_simple.urdf | 0 | 0e+00 | 2e-15 |
| kinova_description/robots/kinova.urdf | 6 | 2e-15 | 2e-14 |
| laikago_description/urdf/laikago.urdf | 12 | 3e-15 | 3e-14 |
| panda_description/urdf/panda.urdf | 9 | 8e-15 | 3e-14 |
| panda_description/urdf/panda_collision.urdf | 9 | 5e-15 | 4e-14 |
| pr2_description/urdf/pr2.urdf | 30 | 2e-14 | 1e-13 |
| quadruped_description/urdf/quadruped.urdf | 8 | 9e-16 | 4e-15 |
| romeo_description/urdf/romeo.urdf (1) | 55 | 2e-15 | 5e-14 |
| romeo_description/urdf/romeo_laas_small.urdf (1) | 33 | 5e-15 | 4e-14 |
| romeo_description/urdf/romeo_small.urdf | 31 | 1e-14 | 6e-14 |
| simple_humanoid_description/urdf/simple_humanoid.urdf | 29 | 9e-15 | 9e-14 |
| simple_humanoid_description/urdf/simple_humanoid_classical.urdf | 29 | 1e-14 | 4e-14 |
| so_arm_description/urdf/so100.urdf | 6 | 2e-14 | 1e-14 |
| so_arm_description/urdf/so101.urdf | 6 | 3e-15 | 2e-14 |
| solo_description/robots/solo.urdf | 8 | 2e-15 | 6e-15 |
| solo_description/robots/solo12.urdf | 12 | 9e-16 | 4e-15 |
| talos_data/robots/talos_full_v2.urdf | 44 | 1e-14 | 7e-14 |
| talos_data/robots/talos_full_v2_box.urdf | 44 | 2e-14 | 6e-14 |
| talos_data/robots/talos_left_arm.urdf | 7 | 3e-15 | 2e-14 |
| talos_data/robots/talos_reduced.urdf | 32 | 5e-14 | 5e-14 |
| talos_data/robots/talos_reduced_box.urdf | 32 | 1e-14 | 5e-14 |
| talos_data/robots/talos_reduced_corrected.urdf | 32 | 1e-14 | 9e-14 |
| tiago_description/robots/tiago.urdf | 48 | 8e-15 | 5e-14 |
| tiago_description/robots/tiago_dual.urdf | 101 | 3e-14 | 1e-13 |
| tiago_description/robots/tiago_no_hand.urdf | 12 | 6e-14 | 1e-13 |
| tiago_pro_description/robots/tiago_pro.urdf | 33 | 5e-14 | 7e-14 |
| ur_description/urdf/ur10_joint_limited_robot.urdf | 6 | 1e-14 | 1e-13 |
| ur_description/urdf/ur10_robot.urdf | 6 | 8e-15 | 2e-14 |
| ur_description/urdf/ur3_gripper.urdf | 6 | 1e-14 | 1e-14 |
| ur_description/urdf/ur3_joint_limited_robot.urdf | 6 | 2e-15 | 1e-14 |
| ur_description/urdf/ur3_robot.urdf | 6 | 2e-15 | 5e-14 |
| ur_description/urdf/ur5_gripper.urdf | 6 | 1e-14 | 3e-14 |
| ur_description/urdf/ur5_joint_limited_robot.urdf | 6 | 4e-15 | 1e-13 |
| ur_description/urdf/ur5_robot.urdf | 6 | 6e-15 | 5e-14 |
| xarm_description/urdf/xarm7.urdf | 7 | 6e-15 | 7e-14 |
| z1_description/urdf/z1.urdf | 7 | 9e-16 | 8e-15 |

(1) Some moving links have no mass or inertia, so the mass matrix is
singular and forward dynamics is undefined; both libraries return
non-finite accelerations. Everything else is compared.

Both libraries reject ur_description/urdf/ur3.urdf, which is not a complete URDF file.
