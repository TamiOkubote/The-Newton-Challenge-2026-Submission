"""Static equilibrium with friction: polygon bounds and the exact circular cone.

Forces act on the device. The body pushes outward at P, A and B, so contact normals
are the outward surface normals. The normal force at P is fixed at the target.
"""

from dataclasses import dataclass
from enum import Enum

import clarabel
import numpy as np
from scipy import sparse
from scipy.optimize import linprog

from .loads import TORQUE_SCALE

RESIDUAL_TOL = 1e-7


class Status(str, Enum):
    FEASIBLE = "feasible"
    INFEASIBLE = "infeasible"
    UNRESOLVED = "unresolved"
    ERROR = "solver_error"


@dataclass(frozen=True)
class Model:
    mu_support: float = 0.6
    mu_p: float = 0.3
    target: float = 1.0
    cap: float = 5.0

    @property
    def mu(self):
        return (self.mu_p, self.mu_support, self.mu_support)


@dataclass
class Solution:
    status: Status
    preload: float = np.nan  # N_A + N_B
    forces: np.ndarray | None = None  # rows P, A, B
    residual: float = np.nan


def frame(normal):
    """Outward normal and two tangents. The tangent choice rotates the polygon."""
    n = normal / np.linalg.norm(normal)
    u = np.cross(n, np.eye(3)[np.argmin(np.abs(n))])
    u /= np.linalg.norm(u)
    return n, u, np.cross(n, u)


def wrench_map(arm):
    """6x3 map from a contact force to its scaled wrench about P."""
    return np.vstack([np.eye(3), np.cross(arm, np.eye(3)).T / TORQUE_SCALE])


def cone_rays(normal, mu, edges, outer):
    n, u, v = frame(normal)
    t = 2 * np.pi * np.arange(edges) / edges
    r = mu / np.cos(np.pi / edges) if outer else mu
    return n[:, None] + r * (np.outer(u, np.cos(t)) + np.outer(v, np.sin(t)))


class PolygonProblem:
    """LP data for one support pair; reused across load cases."""

    def __init__(self, contacts, model=Model(), edges=32, outer=False):
        self.model, self.edges = model, edges
        arms = contacts.points - contacts.points[0]
        self.rays = [cone_rays(n, mu, edges, outer) for n, mu in zip(contacts.normals, model.mu)]
        self.wrenches = np.hstack([wrench_map(p) @ r for p, r in zip(arms, self.rays)])
        self.sums = np.kron(np.eye(3), np.ones(edges))
        self.cost = self.sums[1] + self.sums[2]

    def solve(self, wrench=np.zeros(6)):
        """Minimise total support preload under an external wrench."""
        a_eq = np.vstack([self.wrenches, self.sums[:1]])
        b_eq = np.r_[-np.asarray(wrench), self.model.target]
        res = _linprog(self.cost, self.sums[1:], [self.model.cap] * 2, a_eq, b_eq)
        if res.status == 2:
            return Solution(Status.INFEASIBLE)
        if res.status != 0:
            return Solution(Status.ERROR)
        residual = float(np.linalg.norm(a_eq @ res.x - b_eq))
        status = Status.FEASIBLE if residual < RESIDUAL_TOL else Status.ERROR
        parts = res.x.reshape(3, self.edges)
        forces = np.array([r @ x for r, x in zip(self.rays, parts)])
        return Solution(status, float(res.fun), forces, residual)

    def farthest_load(self, direction, load_map):
        """Furthest load along `direction` that some contact reaction balances.

        `load_map` turns a 3-vector load into a wrench. Returns None if even the
        unloaded device has no equilibrium.
        """
        k = self.wrenches.shape[1]
        a_eq = np.block([[self.wrenches, load_map], [self.sums[:1], np.zeros((1, 3))]])
        b_eq = np.r_[np.zeros(6), self.model.target]
        a_ub = np.hstack([self.sums[1:], np.zeros((2, 3))])
        bounds = [(0, None)] * k + [(None, None)] * 3
        cost = np.r_[np.zeros(k), -np.asarray(direction)]
        res = _linprog(cost, a_ub, [self.model.cap] * 2, a_eq, b_eq, bounds)
        if res.status == 2:
            return None
        if res.status != 0 or np.linalg.norm(a_eq @ res.x - b_eq) > RESIDUAL_TOL:
            raise RuntimeError(f"load LP failed with status {res.status}")
        return res.x[k:]


def _linprog(c, a_ub, b_ub, a_eq, b_eq, bounds=(0, None)):
    kw = dict(A_ub=a_ub, b_ub=b_ub, A_eq=a_eq, b_eq=b_eq, bounds=bounds)
    res = linprog(c, method="highs", **kw)
    if res.status not in (0, 2):
        res = linprog(c, method="highs-ipm", options={"presolve": False}, **kw)
    return res


def solve_exact(contacts, model=Model(), wrench=np.zeros(6), maximise_margin=False):
    """Second-order cone solve with circular friction cones.

    With `maximise_margin`, find the reaction with the largest uniform margin t,
    where |T_i| + t <= mu_i N_i and N_i + t <= cap at the supports, instead of the
    lowest preload.
    """
    arms = contacts.points - contacts.points[0]
    normals = contacts.normals
    # x = [f_P, f_A, f_B, t]
    eq = np.zeros((7, 10))
    for i, p in enumerate(arms):
        eq[:6, 3 * i : 3 * i + 3] = wrench_map(p)
    eq[6, :3] = normals[0]
    rows, rhs, cones = [eq], [np.r_[-np.asarray(wrench), model.target]], []
    cones.append(clarabel.ZeroConeT(7))
    cap = np.zeros((3, 10))
    cap[0, 3:6], cap[1, 6:9], cap[2, 9] = normals[1], normals[2], -1
    cap[:2, 9] = 1
    rows.append(cap)
    rhs.append(np.array([model.cap, model.cap, 0.0]))
    cones.append(clarabel.NonnegativeConeT(3))
    for i, mu in enumerate(model.mu):
        n, u, v = frame(normals[i])
        block = np.zeros((3, 10))
        block[:, 3 * i : 3 * i + 3] = -np.array([mu * n, u, v])
        block[0, 9] = 1
        rows.append(block)
        rhs.append(np.zeros(3))
        cones.append(clarabel.SecondOrderConeT(3))
    if not maximise_margin:
        pin = np.zeros((1, 10))
        pin[0, 9] = 1
        rows.append(pin)
        rhs.append(np.zeros(1))
        cones.append(clarabel.ZeroConeT(1))
    cost = np.zeros(10)
    if maximise_margin:
        cost[9] = -1
    else:
        cost[3:6], cost[6:9] = normals[1], normals[2]
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(
        sparse.csc_matrix((10, 10)),
        cost,
        sparse.csc_matrix(np.vstack(rows)),
        np.concatenate(rhs),
        cones,
        settings,
    ).solve()
    name = str(sol.status)
    if name == "PrimalInfeasible":
        return Solution(Status.INFEASIBLE)
    if name != "Solved":
        return Solution(Status.ERROR)
    x = np.array(sol.x)
    residual = float(np.linalg.norm(eq @ x - rhs[0]))
    forces = x[:9].reshape(3, 3)
    preload = float(normals[1] @ forces[1] + normals[2] @ forces[2])
    status = Status.FEASIBLE if residual < RESIDUAL_TOL else Status.ERROR
    return Solution(status, preload, forces, residual)


def classify(contacts, model=Model(), wrench=np.zeros(6), edges=(8, 16, 32, 64)):
    """Refine inner/outer bounds, then use the exact cone if they still disagree."""
    out = {}
    for m in edges:
        inner = PolygonProblem(contacts, model, m).solve(wrench)
        outer = PolygonProblem(contacts, model, m, outer=True).solve(wrench)
        out = {
            "edges": m,
            "method": "polygon",
            "preload_lower_N": outer.preload,
            "preload_upper_N": inner.preload,
            "residual": inner.residual,
        }
        if Status.ERROR in (inner.status, outer.status):
            return {"status": Status.ERROR, **out}
        if inner.status is Status.FEASIBLE:
            return {"status": Status.FEASIBLE, **out}
        if outer.status is Status.INFEASIBLE:
            return {"status": Status.INFEASIBLE, **out}
    exact = solve_exact(contacts, model, wrench)
    status = Status.UNRESOLVED if exact.status is Status.ERROR else exact.status
    out.update(method="exact_cone", preload_upper_N=exact.preload, residual=exact.residual)
    return {"status": status, **out}


def utilisation(forces, contacts, model):
    """|T| / (mu N) at each contact."""
    out = []
    for f, n, mu in zip(forces, contacts.normals, model.mu):
        normal = f @ n
        slip = np.linalg.norm(f - normal * n)
        out.append(slip / (mu * normal) if normal > 0 else np.inf)
    return np.array(out)
