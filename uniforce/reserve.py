"""Largest load a pair can balance at the centre of mass in every direction.

The loads a pair can balance form a convex set K in 3D. The largest origin-centred
ball inside K has radius r (N). A device of weight W is held in every orientation
exactly when W <= r, so r / g is a critical mass and r - W is the reserve against an
extra force in any direction, in any pose. Quasi-static head acceleration a acts as
extra load, so it is tolerated in every direction up to r / m - g.
"""

from dataclasses import dataclass

import numpy as np
from scipy.spatial import ConvexHull

from .contact import Model, PolygonProblem, Status
from .loads import axial, directions, offset_map


@dataclass
class Ball:
    lower: float
    upper: float
    weakest: np.ndarray  # force direction that first reaches the limit


def _ball(problem, load_map, tol, max_iter):
    """Bracket the ball radius of one polygonal problem.

    Hull of support points is inside K, so its nearest facet is a lower bound. Every
    support value is an upper bound. Refining the nearest facet closes the gap.
    """
    pts, upper, weakest = [], np.inf, None

    def query(h):
        nonlocal upper, weakest
        x = problem.farthest_load(h, load_map)
        if x is None:
            return None
        if h @ x < upper:
            upper, weakest = float(h @ x), h
        pts.append(x)
        return x

    for h in np.vstack([axial(), directions()]):
        if query(h) is None:
            return Ball(-np.inf, -np.inf, None)
    lower = -np.inf
    for _ in range(max_iter):
        if upper <= tol:
            if problem.solve().status is Status.FEASIBLE:
                lower, upper = max(lower, 0.0), max(upper, 0.0)
            return Ball(min(lower, upper), upper, weakest)
        eq = ConvexHull(np.array(pts), qhull_options="QJ Pp").equations
        k = np.argmax(eq[:, 3])
        lower = float(-eq[k, 3])
        if upper - lower <= tol:
            break
        query(eq[k, :3] / np.linalg.norm(eq[k, :3]))
    return Ball(min(lower, upper), upper, weakest)


def load_ball(contacts, offset, model=Model(), edges=32, tol=1e-5, max_iter=400):
    """Radius bounds valid for circular cones and for every direction, not a sample."""
    m = offset_map(offset)
    inner = _ball(PolygonProblem(contacts, model, edges), m, tol, max_iter)
    outer = _ball(PolygonProblem(contacts, model, edges, outer=True), m, tol, max_iter)
    return Ball(inner.lower, outer.upper, inner.weakest)
