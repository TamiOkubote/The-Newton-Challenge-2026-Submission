# Findings

All results are computational and use idealised point contacts. No head, phantom or physical device has been tested.

## Summary

1. **A smooth, head-sized surface does not work with short reach.** With support friction 0.6, 1 N at P and at most 5 N per support, supports within 15 mm of P need a surface radius of 14.2 mm or less. On an 80 mm sphere they would have to be about 85 mm away.
2. **A tightly curved surface works only if placement is nearly perfect.** On a 12 mm sphere, 44 of 732 support pairs hold a 20 g device in every orientation. For every one of them, a 1 mm shift of one support in its worst direction causes failure in some orientation.
3. **Pressing harder helps, up to a point.** Raising the force at P from 1 N to 1.5 N increases the sideways error tolerated by the best pair from 0.86 mm to 2.32 mm.
4. **An undercut is the stronger principle.** With friction of only 0.3, an ideal 30° undercut holds 49.9 g in every orientation, and still holds 28.6 g after the worst 1 mm shift tested.

## Model

- P is on a 12 mm radius sphere. Supports A and B are chosen from 40 grid points within 15 mm of P and at least 4 mm apart.
- P carries a 1 N normal force. Each support carries at most 5 N.
- Friction is 0.6 at the supports and 0.3 at P, unless stated.
- The device weighs 20 g. Its centre of mass sits 2.5 mm outward from P, unless stated.
- Contacts can push and rub but never pull. Forces and moments must both balance.

Friction cones are bounded from inside and outside by polygons, so a case is called unresolved when the two disagree. A separate exact circular-cone solver checks the result.

"Every orientation" is a certified bound over all directions, not a sample of poses. The method finds the largest load that can be held in its weakest direction.

## Agreement with the earlier work

The rebuilt solver was written from the first report, then checked against the V2 code. The grid and the force-balance results match.

| Result | Published | Rebuilt |
|---|---|---|
| Eligible pairs, 24 mm span | 732 | 732 |
| Feasible pairs | 44 | 44 |
| Feasible at 20 / 22 / 23 mm span | 0 / 12 / 40 | 0 / 12 / 40 |
| Smallest total support force | 3.1178 N | 3.1178 N |
| Pairs passing all 26 poses at 2.5 / 5 mm offset | 44 / 0 | 44 / 0 |
| Pairs passing the V2 motion screen | 32 | 32 |
| Best load factor in that screen | 1.0831 | 1.0831 |

Two results go further than V2:

- The 8 cases V2 left unresolved are infeasible under the exact cone.
- The 32 pairs that pass V2's 26 sampled directions also pass for every direction.

## Curvature limit

![Smallest workable reach against surface radius](figures/curvature_limit.png)

Let t be the angle at the sphere's centre between P and each support. A support can pull the device inward only through friction, by at most N(μ sin t − cos t). Two opposite supports, each capped at C, can balance a force F at P only if

2C(μ sin t − cos t) ≥ F

This gives a largest radius for a given reach. The exact solver agrees 0.1% either side of the limit.

| Support friction | Largest radius for 15 mm reach |
|---|---|
| 0.3 | 11.8 mm |
| 0.6 | 14.2 mm |
| 1.0 | 18.1 mm |

The formula covers opposite supports with no external load. It is not a proof for every possible surface or layout.

## Movement and mass

![Mass held in every orientation](figures/mass_capacity.png)

At 2.5 mm offset, the best pair holds 23.9 g in every orientation. For a 20 g device that leaves room for 1.9 m/s² of steady head acceleration in any direction. The offset at which 20 g fails is between 3.6 mm and 4.7 mm, depending on the pair.

Friction at P sets this limit. Reducing it from 0.3 to 0.25 leaves no pair able to hold 20 g.

## Placement error

![Sideways error tolerated against force at P](figures/placement_tolerance.png)

Each support was moved 1 mm along the surface in four directions, one support at a time. This was combined with support friction of 0.5 to 0.6, friction at P of 0.25 or 0.3, and offsets of 2.5 or 3.5 mm, giving 108 scenarios per pair.

| Force at P | Pairs whose forces balance in all 108 at 20 g | Of these, always within 15 mm reach | Sideways error tolerated by the best pair |
|---|---|---|---|
| 1 N | 0 | 0 | 0.86 mm |
| 1.25 N | 0 | 0 | 1.73 mm |
| 1.5 N | 4 | 0 | 2.32 mm |
| 2 N | 0 | 0 | 3.08 mm |

At 1.5 N, the four pairs that balance have supports up to 15.4 mm from P after an outward shift, so none meets the 15 mm rule throughout. The failure of all 44 pairs at 1 N does not depend on this: each also fails with a shift that stays within reach.

The tolerance column uses nominal friction and a 2.5 mm offset. At 2 N, every pair fails at least one low-friction scenario because the supports reach their 5 N cap.

V2 described 32 pairs as robust. That holds for the friction and acceleration cases it tested, with perfect placement. The V2 solver confirms the placement failure when given the shifted points.

## Undercut

![Undercut geometry](figures/undercut.png)

The supports sit behind two flanks, so their normal forces already point inward and friction is not needed to hold P in. This is V2's geometry: supports 12 mm apart, 7.2 mm from P, on 30° flanks.

| Support friction | Held in every orientation | After the worst 1 mm shift of A |
|---|---|---|
| 0 | 0 g | cannot balance P |
| 0.1 | 18.5 g | cannot balance P |
| 0.3 | 49.9 g | 28.6 g |
| 0.6 | 77.7 g | 45.0 g |

Shifts were tested along the three axes, with the flank angle unchanged. Friction at P is 0.3.

## Can a passive frame do it?

The results above ask whether suitable forces exist. A real frame must also produce them. A rigid frame on linear contact springs was tested with its preload already installed.

At 2.5 mm offset, 36 of the 44 pairs hold 20 g without slipping when tangential stiffness is 0.1 to 1 times normal stiffness, and 32 hold it at 2 times. For the 36 pairs at a ratio of 0.5, the force at P varies between 0.91 N and 1.09 N as the head turns. Orientations here are 5,000 sampled directions, not a certified bound.

How the frame is fitted and preloaded is not modelled.

## Limits

- The sphere and undercut are ideal shapes. No anatomical site with a suitable undercut has been identified.
- Point contacts say nothing about comfort, skin deformation or pressure over a pad.
- Friction and force values are assumptions. V2's calibration data is invented to test the software.
- Motion is steady acceleration only, with no vibration, impact or rotation.
- Frame clearance was checked on a synthetic sphere mesh only.

## Next experiment

1. Print a rigid block with a 12 mm dome, and another with a 30° undercut.
2. Measure friction and contact stiffness for the pad material.
3. Mount a 20 g frame with a force sensor at P. Rotate it through all orientations and record force and slip.
4. Repeat with one support moved by 0.5, 1 and 2 mm.

The model predicts that the dome fails at about 1 mm with 1 N at P, and that the undercut does not. This test could prove the main conclusion wrong.
