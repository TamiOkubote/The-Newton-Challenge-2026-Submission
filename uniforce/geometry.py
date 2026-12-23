"""Synthetic sphere, candidate supports and distance rules. Lengths are in mm."""

import itertools
from dataclasses import dataclass

import numpy as np

RADIUS = 12.0
P = np.array([RADIUS, 0.0, 0.0])
# Same grid as v2/baseline.py, whose 80 degree ring lies beyond 15 mm from P.
RINGS_DEG = (40, 55, 65, 70, 75)
AZIMUTHS = 8
TOL = 1e-9


@dataclass(frozen=True)
class Contacts:
    """Points and outward normals, ordered P, A, B."""

    points: np.ndarray
    normals: np.ndarray


@dataclass(frozen=True)
class Limits:
    max_to_p: float = 15.0
    min_separation: float = 4.0
    max_span: float = np.inf
    max_surface_to_p: float = np.inf
    pad_radius: float = 0.0


def sphere_point(polar_deg, azimuth_deg):
    t, a = np.radians([polar_deg, azimuth_deg])
    return RADIUS * np.array([np.cos(t), np.sin(t) * np.cos(a), np.sin(t) * np.sin(a)])


def grid():
    return np.array(
        [sphere_point(t, 360 * k / AZIMUTHS) for t in RINGS_DEG for k in range(AZIMUTHS)]
    )


def on_sphere(a, b, radius=RADIUS):
    pts = np.array([[radius, 0.0, 0.0], a, b])
    return Contacts(pts, pts / np.linalg.norm(pts, axis=1, keepdims=True))


def undercut(shift_a=(0, 0, 0), beta_deg=30):
    """Ideal local undercut from v2/undercut_study.py, with an optional error in A."""
    c, s = np.cos(np.radians(beta_deg)), np.sin(np.radians(beta_deg))
    pts = np.array([[0, 0, 0], [4, 6, 0], [4, -6, 0]], dtype=float)
    pts[1] += shift_a
    return Contacts(pts, np.array([[1, 0, 0], [-c, s, 0], [-c, -s, 0]], dtype=float))


def surface_distance(a, b):
    """Great-circle distance on the sphere."""
    return RADIUS * np.arctan2(np.linalg.norm(np.cross(a, b)), np.dot(a, b))


def check_fit(a, b, limits=Limits()):
    """Return the three distances and the first failed rule (None if the pair fits)."""
    ap, bp, ab = (float(np.linalg.norm(x)) for x in (a - P, b - P, a - b))
    surface = max(surface_distance(a, P), surface_distance(b, P))
    rules = (
        ("distance_to_P", max(ap, bp) > limits.max_to_p + TOL),
        ("surface_distance_to_P", surface > limits.max_surface_to_p + TOL),
        ("support_separation", ab < limits.min_separation - TOL),
        ("pad_overlap", min(ap, bp, ab) < 2 * limits.pad_radius - TOL),
        ("support_span", ab > limits.max_span + TOL),
    )
    failed = next((name for name, bad in rules if bad), None)
    return {"AP_mm": ap, "BP_mm": bp, "AB_mm": ab, "rejection": failed}


def eligible_pairs(limits=Limits()):
    pts = grid()
    return [
        (i, j)
        for i, j in itertools.combinations(range(len(pts)), 2)
        if check_fit(pts[i], pts[j], limits)["rejection"] is None
    ]
