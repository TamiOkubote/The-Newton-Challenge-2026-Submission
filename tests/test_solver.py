import numpy as np
import pytest

from uniforce import meshfit
from uniforce.contact import Model, PolygonProblem, Status, classify, solve_exact, utilisation
from uniforce.geometry import (
    P,
    RADIUS,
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
from uniforce.records import read_csv, replay, run_case, write_csv
from uniforce.reserve import load_ball

A, B = sphere_point(75, 0), sphere_point(75, 180)
TOP = on_sphere(A, B)


@pytest.mark.parametrize(
    "span, count", [(15, 320), (18, 484), (20, 576), (22, 700), (23, 728), (24, 732)]
)
def test_published_span_counts(span, count):
    assert len(eligible_pairs(Limits(max_span=span))) == count


def test_published_preload_bounds():
    inner = PolygonProblem(TOP, edges=64).solve()
    outer = PolygonProblem(TOP, edges=64, outer=True).solve()
    exact = solve_exact(TOP)
    assert inner.preload == pytest.approx(3.1178, abs=1e-4)
    assert outer.preload == pytest.approx(3.1110, abs=1e-4)
    assert outer.preload <= exact.preload <= inner.preload + 1e-6


def test_same_grid_and_solver_as_v1():
    import baseline

    p, pts = baseline.sphere_candidates(0.012)
    np.testing.assert_allclose([1000 * c[2] for c in pts], grid(), atol=1e-9)
    res, _, _ = baseline.contact_lp(
        [A / 1000, B / 1000, p], [A / RADIUS, B / RADIUS, [1, 0, 0]], [0.6, 0.6, 0.3], edges=8
    )
    assert res.fun == pytest.approx(PolygonProblem(TOP, edges=8).solve().preload, abs=1e-8)


def test_exact_cone_agrees_with_saved_v2_cases():
    """V2 stores forces on the device in m and N; its wrench uses the same scaling."""
    from conftest import ROOT

    counts = {"feasible": 0, "infeasible": 0, "unresolved": 0}
    for row in read_csv(ROOT / "v2/results/scenarios.csv"):
        if counts["feasible"] >= 200 and row["status"] == "feasible":
            continue
        a, b = (
            sphere_point(float(t), 45 * int(k))
            for t, k in (s.split(":") for s in row["pair"].split("|"))
        )
        wrench = np.array([float(x) for x in row["wrench"].strip("[]").split(",")])
        got = solve_exact(on_sphere(a, b), Model(mu_support=float(row["mu"])), wrench).status
        counts[row["status"]] += 1
        if row["status"] != "unresolved":
            assert got.value == row["status"]
    assert counts == {"feasible": 200, "infeasible": 628, "unresolved": 8}


def test_forces_balance_and_stay_in_cone():
    w = gravity_wrench([0, 0.6, 0.8], 20, 2.5)
    sol = solve_exact(TOP, Model(), w)
    assert np.linalg.norm(sol.forces.sum(0) + w[:3]) < 1e-7
    moment = np.cross(TOP.points - P, sol.forces).sum(0) / 15 + w[3:]
    assert np.linalg.norm(moment) < 1e-7
    assert utilisation(sol.forces, TOP, Model()).max() <= 1 + 1e-6


def test_smooth_broad_head_is_impossible_and_undercut_is_not():
    t = 2 * np.arcsin(15 / 160)
    a, b = (80 * np.array([np.cos(t), s * np.sin(t), 0]) for s in (1, -1))
    assert classify(on_sphere(a, b, 80))["status"] is Status.INFEASIBLE
    frictionless = Model(mu_support=0, mu_p=0)
    assert solve_exact(undercut(), frictionless).preload == pytest.approx(1 / np.cos(np.pi / 6))


def test_load_ball_matches_direct_solves():
    ball = load_ball(TOP, 2.5)
    assert ball.lower <= ball.upper < ball.lower * 1.01
    m = offset_map(2.5)
    for u in np.vstack([directions(), fibonacci_sphere(100)]):
        assert solve_exact(TOP, wrench=m @ (0.999 * ball.lower * u)).status is Status.FEASIBLE
    beyond = m @ (1.01 * ball.upper * ball.weakest)
    assert solve_exact(TOP, wrench=beyond).status is Status.INFEASIBLE


def test_capacity_scales_with_target_force():
    one, two = (load_ball(TOP, 2.5, Model(target=t)).lower for t in (1.0, 1.5))
    assert two == pytest.approx(1.5 * one, rel=1e-3)


def test_infeasible_pair_has_no_load_ball():
    assert load_ball(on_sphere(sphere_point(40, 0), sphere_point(40, 180)), 0).lower == -np.inf


def test_passive_frame_never_beats_free_redistribution():
    frame = PassiveFrame(TOP)
    np.testing.assert_allclose(frame.rest.sum(0), 0, atol=1e-6)
    f = frame.reactions(np.array([[0, 0.1, 0.05]]), 2.5)[0]
    np.testing.assert_allclose(f.sum(0) + [0, 0.1, 0.05], 0, atol=1e-6)
    mass = frame.critical_mass(fibonacci_sphere(2000), 2.5)
    assert 0 < mass <= load_ball(TOP, 2.5).upper / G * 1e3 + 0.05


def test_first_failed_rule():
    assert check_fit(A, sphere_point(80, 0))["rejection"] == "distance_to_P"
    assert check_fit(A, B, Limits(max_span=20))["rejection"] == "support_span"
    assert check_fit(A, sphere_point(70, 0))["rejection"] == "support_separation"
    assert check_fit(A, B, Limits(max_surface_to_p=15))["rejection"] == "surface_distance_to_P"


def test_mesh_against_known_sphere():
    mesh = meshfit.sphere_mesh()
    line = meshfit.bridge(A, P, B, standoff=3)
    assert meshfit.clearance(mesh, line, 1) == pytest.approx(2, abs=0.02)
    assert meshfit.clearance(mesh, np.array([[10.0, 0, 0]]), 1) < 0
    # Mesh-edge paths overestimate, by at most about 15% on a triangulated surface.
    arc = surface_distance(A, P)
    assert arc - 0.2 <= meshfit.surface_distance(mesh, A, P) <= 1.16 * arc


def test_saved_case_replays(tmp_path):
    path = tmp_path / "case.csv"
    case = run_case(A, B, 20.0, 5.0, [0, 1, 0])
    write_csv(path, [case])
    again = replay(read_csv(path)[0])
    assert again["status"] == case["status"] and again["edges"] == case["edges"]


def test_zero_capacity_is_certified_only_when_unloaded_device_balances():
    frictionless = Model(mu_support=0)
    ball = load_ball(undercut(), 2.5, frictionless)
    assert ball.lower == 0 and ball.upper == pytest.approx(0, abs=1e-5)
    assert load_ball(undercut((0, 0, 1)), 2.5, frictionless).lower == -np.inf
