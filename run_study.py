"""Run every study and write CSV tables and summary.json.

Usage: python run_study.py [--jobs N]
"""

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")

import argparse
import json
import platform
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from pathlib import Path

import numpy as np
import scipy

from uniforce import __version__, meshfit
from uniforce.contact import Model, PolygonProblem, Status, solve_exact, utilisation
from uniforce.geometry import (
    P,
    RADIUS,
    RINGS_DEG,
    AZIMUTHS,
    Limits,
    check_fit,
    eligible_pairs,
    grid,
    on_sphere,
    sphere_point,
    surface_distance,
    undercut,
)
from uniforce.loads import G, directions, fibonacci_sphere, gravity_wrench, offset_map
from uniforce.passive import PassiveFrame
from uniforce.records import run_case, write_csv
from uniforce.reserve import load_ball

OUT = Path(__file__).parent / "results"
GRID = grid()
MASS = 20.0
WEIGHT = MASS * 1e-3 * G
SPANS = (15, 18, 20, 22, 23, 24)
OFFSETS = (0, 2.5, 5, 10, 15, 20)
FINE_OFFSETS = tuple(np.round(np.arange(2.5, 5.01, 0.25), 2).tolist())
FRICTIONS = (0.60, 0.55, 0.50, 0.45)
JOINT_MU = (0.60, 0.55, 0.50)
JOINT_MU_P = (0.30, 0.25)
JOINT_OFFSETS = (2.5, 3.5)
PLACEMENT_MM = 1.0
RATIOS = (0.1, 0.25, 0.5, 1.0, 2.0)
FIB = fibonacci_sphere(5000)


def label(k):
    ring, az = divmod(k, AZIMUTHS)
    return f"{RINGS_DEG[ring]}/{az * 360 // AZIMUTHS}"


def name(pair):
    return f"{label(pair[0])}-{label(pair[1])}"


def points(pair):
    return GRID[pair[0]], GRID[pair[1]]


def bounds_job(edges, pair):
    a, b = points(pair)
    sols = [PolygonProblem(on_sphere(a, b), edges=edges, outer=o).solve() for o in (False, True)]
    return [(s.status.value, s.preload) for s in sols]


def exact_job(pair):
    s = solve_exact(on_sphere(*points(pair)))
    return s.status.value, s.preload


def pose_job(offset, edges, pair):
    """Pass flags for the inner and outer polygon over the 26 directions."""
    a, b = points(pair)
    probs = [PolygonProblem(on_sphere(a, b), edges=edges, outer=o) for o in (False, True)]
    return [
        [q.solve(gravity_wrench(u, MASS, offset)).status is Status.FEASIBLE for u in directions()]
        for q in probs
    ]


def friction_job(mu, pair):
    a, b = points(pair)
    return [
        PolygonProblem(on_sphere(a, b), Model(mu_support=mu), 32, o).solve().status
        is Status.FEASIBLE
        for o in (False, True)
    ]


def ball_job(offset, model, pair):
    ball = load_ball(on_sphere(*points(pair)), offset, model)
    return ball.lower, ball.upper


def critical_offset_job(pair):
    """Largest offset (mm) at which 20 g is certified in every orientation."""
    a, b = points(pair)
    lo, hi = 0.0, 10.0
    while hi - lo > 0.005:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if load_ball(on_sphere(a, b), mid).lower >= WEIGHT else (lo, mid)
    return lo


def placements(pair):
    """Nominal pair, then each support moved by +/-1 mm along either surface direction."""
    out = [("nominal", *points(pair))]
    step = np.degrees(PLACEMENT_MM / RADIUS)
    for s, side in enumerate("AB"):
        ring, az = divmod(pair[s], AZIMUTHS)
        t, z = RINGS_DEG[ring], az * 360 / AZIMUTHS
        for sign in (1, -1):
            for kind, moved in (
                ("polar", sphere_point(t + sign * step, z)),
                ("azimuth", sphere_point(t, z + sign * step / np.sin(np.radians(t)))),
            ):
                pts = list(points(pair))
                pts[s] = moved
                out.append((f"{side} {kind} {sign * PLACEMENT_MM:+.0f} mm", *pts))
    return out


def joint_job(target, pair):
    rows = []
    for mu in JOINT_MU:
        for mu_p in JOINT_MU_P:
            for offset in JOINT_OFFSETS:
                for place, a, b in placements(pair):
                    ball = load_ball(on_sphere(a, b), offset, Model(mu, mu_p, target))
                    lower, upper = ball.lower - WEIGHT, ball.upper - WEIGHT
                    status = "pass" if lower >= 0 else "fail" if upper < 0 else "unresolved"
                    w = ball.weakest
                    rows.append(
                        {
                            "pair": name(pair),
                            "mu_support": mu,
                            "mu_p": mu_p,
                            "offset_mm": offset,
                            "placement": place,
                            "within_reach": check_fit(a, b)["rejection"] is None,
                            "status": status,
                            "reserve_lower_N": lower,
                            "reserve_upper_N": upper,
                            "worst_x": w[0] if w is not None else np.nan,
                            "worst_y": w[1] if w is not None else np.nan,
                            "worst_z": w[2] if w is not None else np.nan,
                        }
                    )
    return rows


def explain(row, pair):
    """Contact loads just inside the limit of a scenario's weakest direction."""
    place = {p: on_sphere(a, b) for p, a, b in placements(pair)}[row["placement"]]
    model = Model(mu_support=row["mu_support"], mu_p=row["mu_p"])
    limit = row["reserve_lower_N"] + WEIGHT
    u = np.array([row["worst_x"], row["worst_y"], row["worst_z"]])
    wrench = offset_map(row["offset_mm"]) @ (0.999 * limit * u)
    s = solve_exact(place, model, wrench)
    util = utilisation(s.forces, place, model)
    return dict(zip(("util_P", "util_A", "util_B"), util))


def peak_support(pair):
    """Largest support normal over 26 poses at 2.5 mm, using minimum-preload reactions."""
    a, b = points(pair)
    prob = PolygonProblem(on_sphere(a, b))
    peak = 0.0
    for u in directions():
        f = prob.solve(gravity_wrench(u, MASS, 2.5)).forces
        peak = max(peak, f[1] @ a / RADIUS, f[2] @ b / RADIUS)
    return peak


def curvature_limit(mu, reach, target=1.0, cap=5.0):
    """Largest sphere radius (mm) on which opposite supports at `reach` can balance P.

    Each support pulls inward at most cap * (mu sin t - cos t), t being the angle
    from P. Without a cap the limit is t > 90 deg - atan(mu).
    """
    t = np.pi / 2 - np.arctan(mu) + np.arcsin(target / (2 * cap * np.hypot(1, mu)))
    return reach / (2 * np.sin(t / 2)), np.degrees(t)


def curvature_check(mu, reach=15.0):
    """Closed-form radius limit against the exact cone just inside and outside it."""
    radius, angle = curvature_limit(mu, reach)
    status = []
    for r in (radius * 0.999, radius * 1.001):
        t = 2 * np.arcsin(reach / (2 * r))
        a, b = (r * np.array([np.cos(t), s * np.sin(t), 0]) for s in (1, -1))
        status.append(solve_exact(on_sphere(a, b, r), Model(mu_support=mu)).status.value)
    return {
        "mu_support": mu,
        "max_radius_mm": radius,
        "min_angle_deg": angle,
        "just_inside": status[0],
        "just_outside": status[1],
    }


def undercut_row(mu, mu_p, shift):
    ball = load_ball(undercut(shift), 2.5, Model(mu, mu_p))
    return {
        "mu_support": mu,
        "mu_p": mu_p,
        "shift_A_mm": "/".join(map(str, shift)),
        "mass_g_lower": ball.lower / G * 1e3,
        "mass_g_upper": ball.upper / G * 1e3,
    }


def slide_tolerance(target):
    """Largest sideways error (mm) in one support of the top pair at 20 g and 2.5 mm."""
    a, lo, hi = sphere_point(75, 0), 0.0, 6.0
    while hi - lo > 0.005:
        mid = (lo + hi) / 2
        b = sphere_point(75, 180 + np.degrees(mid / (RADIUS * np.sin(np.radians(75)))))
        ok = load_ball(on_sphere(a, b), 2.5, Model(target=target)).lower >= WEIGHT
        lo, hi = (mid, hi) if ok else (lo, mid)
    return lo


def passive_job(pair):
    row = {"pair": name(pair)}
    for ratio in RATIOS:
        frame = PassiveFrame(on_sphere(*points(pair)), ratio=ratio)
        for d in (0, 2.5, 5):
            row[f"mass_g_ratio{ratio}_offset{d}"] = frame.critical_mass(FIB, d)
    frame = PassiveFrame(on_sphere(*points(pair)), ratio=0.5)
    r = frame.evaluate(WEIGHT * FIB, 2.5)
    row["min_margin_N"] = r["margin"].min()
    row["force_P_min_N"], row["force_P_max_N"] = r["normal"][:, 0].min(), r["normal"][:, 0].max()
    row["rest_preload_N"] = float(sum(f @ n for f, n in zip(frame.rest[1:], frame.normals[1:])))
    return row


def record_job(pair):
    a, b = points(pair)
    return [
        {"pair": name(pair), **run_case(a, b, MASS, d, u)}
        for d in (2.5, 5, 10)
        for u in directions()
    ]


def fit_rows(pairs):
    mesh = meshfit.sphere_mesh()
    ident = meshfit.mesh_id(mesh)
    rows = []
    for pair in pairs:
        a, b = points(pair)
        gaps = [meshfit.pad_footprint(mesh, x, 2.0)[1] for x in (a, P, b)]
        line = meshfit.bridge(a, P, b, standoff=3.0)
        rows.append(
            {
                "pair": name(pair),
                "mesh_id": ident,
                **check_fit(a, b, Limits(pad_radius=2.0)),
                "surface_AP_mm": surface_distance(a, P),
                "surface_BP_mm": surface_distance(b, P),
                "mesh_AP_mm": meshfit.surface_distance(mesh, a, P),
                "max_pad_gap_mm": max(gaps),
                "frame_clearance_mm": meshfit.clearance(mesh, line, 1.0),
                "insertion_clearance_mm": meshfit.insertion_clearance(mesh, line, 1.0, [1, 0, 0]),
            }
        )
    return rows


def finite_json(x):
    """Replace infinities, which JSON cannot hold, with None."""
    if isinstance(x, dict):
        return {k: finite_json(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [finite_json(v) for v in x]
    return None if isinstance(x, float) and not np.isfinite(x) else x


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jobs", type=int, default=os.cpu_count())
    jobs = ap.parse_args().jobs
    OUT.mkdir(exist_ok=True)
    s = {
        "versions": {
            "uniforce": __version__,
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        }
    }
    pairs = eligible_pairs()
    with ProcessPoolExecutor(jobs) as pool:

        def run(fn, items):
            return list(pool.map(fn, items, chunksize=2))

        # Friction bounds
        s["bounds"], by_edges = [], {}
        for m in (8, 16, 32, 64):
            res = by_edges[m] = run(partial(bounds_job, m), pairs)
            inner = [r[0][1] for r in res if r[0][0] == "feasible"]
            outer = [r[1][1] for r in res if r[1][0] == "feasible"]
            s["bounds"].append(
                {
                    "edges": m,
                    "inner": len(inner),
                    "outer": len(outer),
                    "unresolved": len(outer) - len(inner),
                    "preload_lower_N": min(outer),
                    "preload_upper_N": min(inner),
                    "errors": sum("solver_error" in (x[0], y[0]) for x, y in res),
                }
            )
        exact = run(exact_job, pairs)
        s["exact_cone"] = {
            "feasible": sum(e[0] == "feasible" for e in exact),
            "errors": sum(e[0] == "solver_error" for e in exact),
            "preload_N": float(np.nanmin([e[1] for e in exact])),
        }
        feasible = [p for p, r in zip(pairs, by_edges[32]) if r[0][0] == "feasible"]
        write_csv(
            OUT / "pairs.csv",
            [
                {
                    "pair": name(p),
                    **{k: v for k, v in check_fit(*points(p)).items() if k != "rejection"},
                    "status": e[0],
                    "preload_N": e[1],
                }
                for p, e in zip(pairs, exact)
            ],
        )

        # Span
        ok = set(feasible)
        s["span"] = []
        for limit in SPANS:
            fit = eligible_pairs(Limits(max_span=limit))
            s["span"].append(
                {"max_span_mm": limit, "eligible": len(fit), "feasible": len(ok & set(fit))}
            )
        s["min_feasible_span_mm"] = min(check_fit(*points(p))["AB_mm"] for p in feasible)
        s["feasible_with_15mm_surface_limit"] = len(
            ok & set(eligible_pairs(Limits(max_surface_to_p=15.0)))
        )

        # Gravity, sampled poses
        dirs = directions()
        is_axial = np.count_nonzero(dirs, axis=1) == 1
        s["gravity"] = []
        for d in OFFSETS + FINE_OFFSETS[1:-1]:
            res = np.array(run(partial(pose_job, d, 32), feasible))
            s["gravity"].append(
                {
                    "offset_mm": d,
                    "axial": int(res[:, 0][:, is_axial].all(1).sum()),
                    "all26": int(res[:, 0].all(1).sum()),
                    "all26_outer": int(res[:, 1].all(1).sum()),
                    "poses_passed_by_axial_survivors": sorted(
                        {int(r.sum()) for r in res[:, 0] if r[is_axial].all()}
                    ),
                }
            )
        s["friction"] = []
        for mu in FRICTIONS:
            res = np.array(run(partial(friction_job, mu), feasible))
            s["friction"].append(
                {"mu_support": mu, "inner": int(res[:, 0].sum()), "outer": int(res[:, 1].sum())}
            )

        # Every orientation, certified
        s["all_orientations"], mass_rows = [], {p: {"pair": name(p)} for p in feasible}
        for d in (0,) + FINE_OFFSETS:
            res = np.array(run(partial(ball_job, d, Model()), feasible))
            for p, (lo, hi) in zip(feasible, res):
                mass_rows[p][f"mass_g_lower_{d}mm"] = lo / G * 1e3
                mass_rows[p][f"mass_g_upper_{d}mm"] = hi / G * 1e3
            s["all_orientations"].append(
                {
                    "offset_mm": d,
                    "certified_pass": int((res[:, 0] >= WEIGHT).sum()),
                    "certified_fail": int((res[:, 1] < WEIGHT).sum()),
                    "best_mass_g": float(res[:, 0].max() / G * 1e3),
                    "worst_mass_g": float(res[:, 0].min() / G * 1e3),
                }
            )
        crit = run(critical_offset_job, feasible)
        for p, c in zip(feasible, crit):
            mass_rows[p]["critical_offset_mm_20g"] = c
        s["critical_offset_mm_20g"] = {"min": min(crit), "max": max(crit)}
        write_csv(OUT / "critical_mass.csv", list(mass_rows.values()))

        s["friction_at_P"] = []
        for mu_p in (0.2, 0.25, 0.3, 0.35, 0.4):
            res = np.array(run(partial(ball_job, 2.5, Model(mu_p=mu_p)), feasible))
            s["friction_at_P"].append(
                {
                    "mu_p": mu_p,
                    "certified_pass_20g": int((res[:, 0] >= WEIGHT).sum()),
                    "best_mass_g": max(0.0, float(res[:, 0].max() / G * 1e3)),
                }
            )

        # Combined scenarios and ranking
        joint = dict(zip(feasible, run(partial(joint_job, 1.0), feasible)))
        write_csv(OUT / "joint_scenarios.csv", [r for rows in joint.values() for r in rows])
        s["joint"] = {
            "scenarios_per_pair": len(joint[feasible[0]]),
            "pass_every_scenario": sum(
                all(r["status"] == "pass" for r in rows) for rows in joint.values()
            ),
            "by_condition": [
                {
                    "mu_support": mu,
                    "mu_p": mu_p,
                    "offset_mm": d,
                    "pass_nominal": sum(all(r["status"] == "pass" for r in q[:1]) for q in sel),
                    "pass_with_placement": sum(all(r["status"] == "pass" for r in q) for q in sel),
                }
                for mu in JOINT_MU
                for mu_p in JOINT_MU_P
                for d in JOINT_OFFSETS
                for sel in [
                    [
                        [
                            r
                            for r in rows
                            if (r["mu_support"], r["mu_p"], r["offset_mm"]) == (mu, mu_p, d)
                        ]
                        for rows in joint.values()
                    ]
                ]
            ],
        }
        peaks = dict(zip(feasible, run(peak_support, feasible)))
        nominal = {p: e[1] for p, e in zip(pairs, exact)}
        ranking = []
        for p, rows in joint.items():
            worst = min(rows, key=lambda r: r["reserve_lower_N"])
            finite = np.isfinite(worst["reserve_lower_N"])
            ranking.append(
                {
                    "pair": name(p),
                    "scenarios_failed": sum(r["status"] == "fail" for r in rows),
                    "scenarios_unresolved": sum(r["status"] == "unresolved" for r in rows),
                    "worst_reserve_N": worst["reserve_lower_N"],
                    "peak_support_N": peaks[p],
                    "nominal_preload_N": nominal[p],
                    **{
                        f"worst_{k}": worst[k]
                        for k in ("mu_support", "mu_p", "offset_mm", "placement")
                    },
                    **{f"worst_force_{k}": worst[f"worst_{k}"] for k in "xyz"},
                    **(
                        explain(worst, p)
                        if finite
                        else dict.fromkeys(("util_P", "util_A", "util_B"), np.nan)
                    ),
                }
            )
        ranking.sort(
            key=lambda r: (
                -round(r["worst_reserve_N"], 4) if np.isfinite(r["worst_reserve_N"]) else np.inf,
                round(r["peak_support_N"], 4),
                round(r["nominal_preload_N"], 4),
            )
        )
        write_csv(OUT / "ranking.csv", [{"rank": i + 1, **r} for i, r in enumerate(ranking)])
        s["ranking_top"] = ranking[:4]

        # V2 screen, extended to every orientation: 20 g plus 1 m/s2 in any direction
        need = MASS * 1e-3 * (G + 1.0)
        v2 = np.array(
            [run(partial(ball_job, 2.5, Model(mu_support=mu)), feasible) for mu in (0.6, 0.55)]
        )
        s["v2_screen"] = {
            "required_load_N": need,
            "certified_pairs": int((v2[:, :, 0].min(0) >= need).sum()),
            "failing_pairs": int((v2[:, :, 1].min(0) < need).sum()),
            "best_load_factor": float(v2[:, :, 0].min(0).max() / need),
            "best_acceleration_m_s2": float(v2[:, :, 0].min(0).max() / (MASS * 1e-3) - G),
        }

        # Press harder at P: same 108 scenarios at 20 g
        s["target_force"] = []
        for target in (1.0, 1.25, 1.5, 2.0):
            res = run(partial(joint_job, target), feasible)
            s["target_force"].append(
                {
                    "target_N": target,
                    "pairs_passing_108": sum(all(r["status"] == "pass" for r in q) for q in res),
                    "pairs_passing_108_within_reach": sum(
                        all(r["status"] == "pass" and r["within_reach"] for r in q) for q in res
                    ),
                    "mass_g_all_108": max(
                        (min(r["reserve_lower_N"] for r in q) + WEIGHT) / G * 1e3 for q in res
                    ),
                    "slide_tolerance_mm": slide_tolerance(target),
                }
            )
        s["curvature"] = [curvature_check(mu) for mu in (0.3, 0.45, 0.6, 0.8, 1.0)]
        s["undercut"] = [
            undercut_row(mu, mu_p, shift)
            for mu in (0.0, 0.1, 0.3, 0.6)
            for mu_p in (0.3, 0.25)
            for shift in ((0, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, -1), (1, 0, 0), (-1, 0, 0))
        ]
        write_csv(OUT / "undercut.csv", s["undercut"])

        # Passive frame
        passive = run(passive_job, feasible)
        write_csv(OUT / "passive_frame.csv", passive)
        s["passive"] = [
            {
                "stiffness_ratio": ratio,
                "offset_mm": d,
                "pairs_holding_20g": sum(r[k] >= MASS for r in passive),
                "best_mass_g": max(r[k] for r in passive),
                "worst_mass_g": min(r[k] for r in passive),
            }
            for ratio in RATIOS
            for d in (0, 2.5, 5)
            for k in [f"mass_g_ratio{ratio}_offset{d}"]
        ]
        held = [r for r in passive if r["min_margin_N"] >= 0]
        s["passive_force_at_P_20g_2.5mm"] = {
            "pairs_without_slip": len(held),
            "min_N": min((r["force_P_min_N"] for r in held), default=None),
            "max_N": max((r["force_P_max_N"] for r in held), default=None),
        }

        records = [r for rows in run(record_job, feasible) for r in rows]
        write_csv(OUT / "pose_cases.csv", records)
        s["pose_case_status"] = {
            k: sum(r["status"] == k for r in records) for k in (x.value for x in Status)
        }

    fit = fit_rows(feasible)
    write_csv(OUT / "fit.csv", fit)
    s["fit"] = {
        "mesh_id": fit[0]["mesh_id"],
        "rejected": sum(r["rejection"] is not None for r in fit),
        "min_frame_clearance_mm": min(r["frame_clearance_mm"] for r in fit),
        "min_insertion_clearance_mm": min(r["insertion_clearance_mm"] for r in fit),
        "max_pad_gap_mm": max(r["max_pad_gap_mm"] for r in fit),
    }
    text = json.dumps(finite_json(s), indent=2, allow_nan=False)
    (OUT / "summary.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
