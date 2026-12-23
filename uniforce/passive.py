"""Rigid frame on linear contact springs with fixed preload settings.

Normal force follows N = k_n * max(0, compression). Tangential stiffness is
ratio * k_n. While every contact stays closed and does not slip, reactions depend
only on `ratio`, not on k_n. The model stops at first slip or contact loss.
"""

import numpy as np

from .contact import Model, Status, solve_exact, wrench_map
from .loads import G, offset_map


class PassiveFrame:
    def __init__(self, contacts, model=Model(), ratio=0.5):
        self.model = model
        rest = solve_exact(contacts, model, maximise_margin=True)
        if rest.status is not Status.FEASIBLE:
            raise ValueError("no preload balances this pair")
        self.rest = rest.forces
        self.normals = contacts.normals
        self.maps = [wrench_map(p) for p in contacts.points - contacts.points[0]]
        self.stiffness = [
            np.outer(n, n) + ratio * (np.eye(3) - np.outer(n, n)) for n in self.normals
        ]
        total = sum(m @ k @ m.T for m, k in zip(self.maps, self.stiffness))
        self.compliance = np.linalg.inv(total)

    def reactions(self, loads, offset):
        """Contact forces, shape (loads, 3 contacts, 3), for forces at the mass centre."""
        q = np.atleast_2d(loads) @ offset_map(offset).T @ self.compliance.T
        change = [q @ m @ k for m, k in zip(self.maps, self.stiffness)]
        return self.rest - np.stack(change, axis=1)

    def evaluate(self, loads, offset):
        f = self.reactions(loads, offset)
        normal = np.einsum("lci,ci->lc", f, self.normals)
        slip = np.linalg.norm(f - normal[..., None] * self.normals, axis=2)
        return {
            "normal": normal,
            "margin": np.array(self.model.mu) * normal - slip,
        }

    def critical_mass(self, dirs, offset, hi=200.0, tol=1e-3):
        """Largest mass (g) with no slip or contact loss over `dirs`.

        The no-slip set is convex and contains the rest state, so bisection is valid.
        """

        def ok(mass):
            r = self.evaluate(mass * 1e-3 * G * dirs, offset)
            return r["margin"].min() >= -1e-9 and r["normal"][:, 1:].max() <= self.model.cap + 1e-9

        lo = 0.0
        if not ok(lo):
            return 0.0
        while hi - lo > tol:
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo
