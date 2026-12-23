"""Save each case with everything needed to run it again."""

import csv

import numpy as np

from . import __version__
from .contact import Model, classify
from .geometry import on_sphere
from .loads import gravity_wrench

FIELDS = (
    "solver_version surface_id ax ay az bx by bz mass_g offset_mm gx gy gz mu_support mu_p "
    "target_N cap_N status method edges preload_lower_N preload_upper_N residual"
).split()


def run_case(a, b, mass_g, offset, gravity, model=Model(), surface_id="sphere-r12"):
    gravity = np.asarray(gravity, dtype=float)
    out = classify(on_sphere(a, b), model, gravity_wrench(gravity, mass_g, offset))
    geometry = dict(zip(("ax", "ay", "az", "bx", "by", "bz"), map(float, (*a, *b))))
    pose = dict(zip(("gx", "gy", "gz"), map(float, gravity)))
    return {
        "solver_version": __version__,
        "surface_id": surface_id,
        **geometry,
        "mass_g": mass_g,
        "offset_mm": offset,
        **pose,
        "mu_support": model.mu_support,
        "mu_p": model.mu_p,
        "target_N": model.target,
        "cap_N": model.cap,
        **out,
        "status": out["status"].value,
    }


def replay(row):
    """Re-run a saved row. Returns the new record."""
    v = {
        k: float(row[k])
        for k in FIELDS
        if k not in ("solver_version", "surface_id", "status", "method")
    }
    model = Model(v["mu_support"], v["mu_p"], v["target_N"], v["cap_N"])
    return run_case(
        np.array([v["ax"], v["ay"], v["az"]]),
        np.array([v["bx"], v["by"], v["bz"]]),
        v["mass_g"],
        v["offset_mm"],
        [v["gx"], v["gy"], v["gz"]],
        model,
        row["surface_id"],
    )


def write_csv(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def read_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))
