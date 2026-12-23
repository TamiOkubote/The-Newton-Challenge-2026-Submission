"""Gravity directions and wrenches acting on the device about P."""

import itertools

import numpy as np

G = 9.81
TORQUE_SCALE = 15.0  # mm; torque rows are divided by this so every row is in newtons


def directions(order=1):
    """Unit vectors along distinct nonzero integer triples from {-order..order}^3."""
    vals = range(-order, order + 1)
    unit = {
        tuple(np.round(np.array(t) / np.linalg.norm(t), 12))
        for t in itertools.product(vals, repeat=3)
        if any(t)
    }
    return np.array(sorted(unit))


def axial():
    return np.vstack([np.eye(3), -np.eye(3)])


def fibonacci_sphere(n):
    z = 1 - (2 * np.arange(n) + 1) / n
    a = np.pi * (3 - np.sqrt(5)) * np.arange(n)
    s = np.sqrt(1 - z**2)
    return np.column_stack([s * np.cos(a), s * np.sin(a), z])


def offset_map(offset):
    """6x3 map from a force at the centre of mass (P + offset * x) to a scaled wrench."""
    d = np.array([offset, 0.0, 0.0])
    return np.vstack([np.eye(3), np.cross(d, np.eye(3)).T / TORQUE_SCALE])


def gravity_wrench(direction, mass_g, offset):
    return offset_map(offset) @ (mass_g * 1e-3 * G * np.asarray(direction))
