# UniForce V2 — Computationally Optimised Unilateral Ergomechanics

A reproducible research prototype for Voyage's Newton Challenge, 23 December 2026.
The challenge: separate supporting points A and B on the same side of the head
must balance a prescribed normal reaction at P, without opposite-side support,
adhesion or piercing, and the analysis must address head movement.

## Run on Windows / VS Code
Extract the ZIP, open UniForce_V2 in VS Code and use its terminal.
With Python 3.11+ installed, run:

    python -m venv .venv
    .\.venv\Scripts\python.exe -m pip install -r requirements.txt
    .\.venv\Scripts\python.exe -m unittest -v
    .\.venv\Scripts\python.exe uniforce.py --full --out results
    .\.venv\Scripts\python.exe dashboard.py results

Open results/dashboard.html directly in a browser (offline).
On macOS/Linux replace the executable path with .venv/bin/python.
Included CSV, JSON and HTML outputs were generated in the supplied run.
The full run evaluates 104 cases per nominally feasible pair. Expect solver
runtime to depend on hardware and geometry; this is not a runtime benchmark.

## Other reproducible experiments

    python uniforce.py --full --span-mm 15 --out strict_results
    python uniforce.py --full --offset-mm 10 --mu-min 0.45 --out alternative
    python undercut_study.py
    python uniforce.py --calibration calibration_example.csv

Example CSV contains invented phantom measurements; never interpret them as
actual skin/tissue data. The calibration fitter estimates mu and spring stiffness
on train and reports RMSE on holdout. Transfer measured values deliberately into
the contact parameters and passive model; automatic calibration-driven ranking is
not implemented. The passive model currently uses 500 N/m normal and 250 N/m
tangential stiffness, assumed installed initial preload, small displacement,
fixed geometry, sticking only, and a 0.05 N target tolerance.

## Mesh search (experimental)
    python uniforce.py --obj fixture.obj --scale 0.001 --p-face 0 --out mesh_results

OBJ vertices in mm require scale 0.001. Triangular or polygon faces are
triangulated and sampled at face centroids. P-face is zero indexed after
triangulation. Explicitly orient the supplied mesh so the permitted side is
+x through the origin and verify outward winding. Mesh placement is user-defined;
anatomical regions, full finite pad fit, insertion and human compatibility
are not automatically certified. No real anatomical mesh was used.
For known free-frame paths, sphere_frame_clearance and mesh_frame_clearance
provide capsule clearance checks. The mesh certificate is conservative;
overlap of enclosing spheres yields unresolved, not confirmed collision.
The frame checks are standalone functions because no frame geometry was specified.

## Files
- baseline.py: original V1 model, preserved.
- uniforce.py: integrated V2 solver, static and compound motion cases,
  geometry screening, mesh import, passive model, calibration and result export.
- test_uniforce.py: 11 unit tests. The run also checks 102 analytical cases.
- undercut_study.py: compact ideal geometry counterexample, separate from sphere.
- dashboard.py: offline results viewer with pair/status filters and CSV export.
- results/: summary, pairs, scenarios, ranking, passive and dashboard.
- strict_results/: compactness limit experiment.
- calibration_example.csv / calibration_example_result.json: synthetic example.
- undercut_results.json: synthetic ridge results.
- tests.log: actual unit test run.

## Assumptions and limitations
1 N target, 5 N per support, 15 mm from A/B to P, 24 mm max support span by
default, 2 mm bounding pad radius, 20 g device, 2.5 mm COM offset.
The 15 mm all-pair limit is a separate scenario, not a challenge rule.
Coulomb contacts have nonnegative normal loads. Tangential friction may act
at P while its normal load is fixed. Cone bounds classify infeasible/feasible/
unresolved/error to numerical tolerance. The LP allows loads to redistribute
across contacts per case. The 26 directions do not cover continuous motion.
The load factor scales a single scenario wrench and need not be a global
safety factor. Acceleration is prescribed quasi-static inertia, no time
integration. No adhesive/piercing terms or opposite-side support are included.
Real head geometry, frame assembly, pad stress and tissue loading, absolute
wear safety, full dynamic stability and validated force retention remain open.
All figures and results are synthetic. Use only on computational models and
artificial phantoms. Do not test on people on the basis of this work.

Challenge: https://www.voyage.inc/challenge#question
Theory: https://modernrobotics.northwestern.edu/nu-gm-book-resource/12-2-1-friction/
Solver: https://docs.scipy.org/doc/scipy/reference/optimize.linprog-highs.html
