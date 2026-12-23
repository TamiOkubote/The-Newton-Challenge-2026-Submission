"""Finite pads and a simple bridge frame checked against a surface mesh."""

import hashlib

import numpy as np
import trimesh
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra

from .geometry import RADIUS


def sphere_mesh(subdivisions=5):
    return trimesh.creation.icosphere(subdivisions=subdivisions, radius=RADIUS)


def mesh_id(mesh):
    data = np.round(mesh.vertices, 9).tobytes() + mesh.faces.astype(np.int64).tobytes()
    return hashlib.sha256(data).hexdigest()[:16]


def pad_footprint(mesh, centre, radius, rings=3, spokes=16):
    """Project a flat disc onto the mesh. Returns surface points and the pad gap (mm)."""
    hit, _, face = trimesh.proximity.closest_point(mesh, [centre])
    n = mesh.face_normals[face[0]]
    u = np.cross(n, np.eye(3)[np.argmin(np.abs(n))])
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    t = 2 * np.pi * np.arange(spokes) / spokes
    disc = [hit[0]]
    for r in radius * np.arange(1, rings + 1) / rings:
        disc.extend(hit[0] + r * (np.outer(np.cos(t), u) + np.outer(np.sin(t), v)))
    points, gap, _ = trimesh.proximity.closest_point(mesh, np.array(disc))
    return points, float(gap.max())


def surface_distance(mesh, a, b):
    """Shortest path along mesh edges: an upper bound on the true surface distance."""
    e, w = mesh.edges_unique, mesh.edges_unique_length
    n = len(mesh.vertices)
    g = coo_matrix((w, (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    ends = [int(np.argmin(np.linalg.norm(mesh.vertices - x, axis=1))) for x in (a, b)]
    return float(dijkstra(g, directed=False, indices=ends[0])[ends[1]])


def bridge(a, p, b, standoff, samples=24):
    """Centreline of a bridge over A, P and B, `standoff` mm above the sphere."""
    out = []
    for s, e in ((a, p), (p, b)):
        t = np.linspace(0, 1, samples)[:, None]
        chord = (1 - t) * s + t * e
        unit = chord / np.linalg.norm(chord, axis=1, keepdims=True)
        out.append(unit * (RADIUS + standoff))
    return np.vstack(out)


def clearance(mesh, line, thickness):
    """Smallest gap between a round bar of the given radius and the mesh (mm)."""
    return float(-trimesh.proximity.signed_distance(mesh, line).max() - thickness)


def insertion_clearance(mesh, line, thickness, direction, travel=30.0, steps=16):
    """Smallest gap while the rigid frame slides in along `-direction`."""
    d = np.asarray(direction) / np.linalg.norm(direction)
    return min(clearance(mesh, line + s * d, thickness) for s in np.linspace(0, travel, steps))
