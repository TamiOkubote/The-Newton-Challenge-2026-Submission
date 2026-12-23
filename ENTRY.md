# UniForce: when can one side of the head push back?

**Short answer.** On a smooth, head-sized surface with nearby supports, it cannot. It becomes possible if the surface curves tightly or has a small undercut. The assumption that needs to change is that the side of the head is locally smooth and convex.

**Why the smooth case fails.** The skin at P pushes the device outward. Skin at A and B can also only push, so on a gently curved surface it pushes outward too. The only inward force available is friction. Two opposite supports can hold P only if

2C(μ sin t − cos t) ≥ F

Here F is the force at P, C is the largest force allowed on each support, μ is friction, and t is the angle between P and a support, measured at the centre of curvature. Springs or clever mechanisms inside the device do not change this, because internal forces cancel.

With μ = 0.6, F = 1 N and C = 5 N, supports within 15 mm of P need a surface radius of about 14 mm or less. On an 80 mm sphere, roughly the scale of a head, they would have to be about 85 mm away. They would no longer be nearby.

**Two ways out.** I computed the force and moment balance for each.

1. *A tight curve.* On a 12 mm radius bump, 44 of 732 support pairs work. The best holds 23.9 g in every head orientation, with the centre of mass 2.5 mm from P. However, for every pair, a 1 mm shift of one support in its worst direction means a 20 g device is no longer held in some orientation.
2. *An undercut.* If A and B sit behind two small flanks angled at 30°, their normal forces already point inward, so friction is not needed to hold P in. Friction still matters when the head moves. With friction of 0.3, half the value above, this holds 49.9 g in every orientation. After the worst 1 mm shift I tested, it still holds 28.6 g.

**As the head moves.** Turning the head changes the direction of gravity, and acceleration adds load. For a 20 g device on the tight curve, the best pair can take a further 1.9 m/s² in any direction. Friction at P and the distance of the mass from P set this limit, so a light device with its mass close to P matters more than strong supports. Pressing harder also helps: 1.5 N at P instead of 1 N raises the tolerated sideways error from 0.86 mm to 2.32 mm, at the cost of more pressure on the skin.

**What I have not shown.** This is a calculation with ideal point contacts and assumed friction. I have not tested a head, a phantom or a device, and I have not identified a place on the head with a suitable undercut. The model does not cover comfort, soft skin or how the frame is fitted.

**Questions this raises.**

- Which places on one side of the head have a usable undercut, and how much do they vary between people?
- Could soft skin form its own small undercut around a pad?
- How much force can such a site take comfortably, and for how long?

**A test that could prove me wrong.** Print a 12 mm dome and a 30° undercut, mount a 20 g frame with a force sensor at P, rotate it, and move one support in small steps. The model predicts that the dome fails at about 1 mm and the undercut does not.

**Credits.** Friction-cone contact mechanics follows Lynch and Park, *Modern Robotics*. Calculations use SciPy/HiGHS and Clarabel. The code and this text were developed with AI assistance (Devin). Code, data and full findings: https://github.com/TamiOkubote/The-Newton-Challenge-2026-Submission
