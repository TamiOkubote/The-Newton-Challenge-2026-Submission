"""UniForce reproducible rigid-contact study. Synthetic data only.
Run: python -m pip install numpy scipy
     python UniForce_simulation.py --out results
"""
import argparse
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
import scipy


def planar(mu, theta_deg, target=1.0, cap=5.0):
    """Symmetric planar exact result; force in N, angle in degrees."""
    theta = np.deg2rad(theta_deg)
    d = mu * np.sin(theta) - np.cos(theta)
    capacity = max(0.0, 2 * cap * d)
    required = target / (2 * d) if d > 1e-12 else np.inf
    return capacity, required


def planar_lp(mu, theta_deg, target=1.0, cap=5.0):
    theta = np.deg2rad(theta_deg)
    columns = []
    for sign in (1, -1):
        n = np.array([np.cos(theta), sign * np.sin(theta)])
        t = np.array([-np.sin(theta), sign * np.cos(theta)])
        r = n  # moment scaled by circle radius
        for edge in (-1, 1):
            f = n + edge * mu * t
            columns.append([f[0], f[1], r[0]*f[1]-r[1]*f[0]])
    return linprog(np.ones(4), A_ub=[[1,1,0,0],[0,0,1,1]],
                   b_ub=[cap,cap], A_eq=np.array(columns).T,
                   b_eq=[-target,0,0], bounds=(0,None), method='highs')


def tangent_basis(n):
    n = np.asarray(n, dtype=float)
    n /= np.linalg.norm(n)
    axis = np.eye(3)[np.argmin(np.abs(n))]
    t = np.cross(n, axis)
    t /= np.linalg.norm(t)
    return n, t, np.cross(n, t)


def wrench_matrix(points, normals, mus, edges=8, length=0.015):
    """Each edge coefficient equals a contribution to normal force.
    Rows are [Fx,Fy,Fz,Tx/L,Ty/L,Tz/L], all in N.
    Moments are about P, the final contact point.
    """
    columns = []
    origin = np.asarray(points[-1])
    for point, normal, mu in zip(points, normals, mus):
        n, t1, t2 = tangent_basis(normal)
        for j in range(edges):
            angle = 2 * np.pi * j / edges
            f = n + mu * (np.cos(angle)*t1 + np.sin(angle)*t2)
            moment = np.cross(np.asarray(point)-origin, f) / length
            columns.append(np.r_[f, moment])
    return np.array(columns).T


def contact_lp(points, normals, mus, target=1., cap=5., edges=8,
               length=0.015, external=None, direction=None):
    """Minimise support preload, or maximise directional load reserve.
    P normal is fixed; A/B are individually bounded. External/direction
    are scaled six-vectors. direction=None gives ordinary equilibrium.
    """
    W = wrench_matrix(points, normals, mus, edges, length)
    external = np.zeros(6) if external is None else np.asarray(external)
    C = np.zeros((3, 3*edges))
    for i in range(3):
        C[i, i*edges:(i+1)*edges] = 1
    Aeq = np.vstack([W, C[2]])
    Aub = C[:2]
    cost = C[0] + C[1]
    if direction is not None:
        Aeq = np.column_stack([Aeq, np.r_[direction, 0.]])
        Aub = np.column_stack([Aub, np.zeros(2)])
        cost = np.r_[np.zeros(3*edges), -1.]
    result = linprog(cost, A_ub=Aub, b_ub=[cap, cap], A_eq=Aeq,
                     b_eq=np.r_[-external, target], bounds=(0,None),
                     method='highs')
    return result, W, C


def sphere_candidates(radius, angles=(40,55,65,70,75,80), azimuths=8,
                      max_distance=.015):
    p = np.array([radius, 0., 0.])
    candidates = []
    for theta in angles:
        a = np.deg2rad(theta)
        for k in range(azimuths):
            phi = 2*np.pi*k/azimuths
            n = np.array([np.cos(a), np.sin(a)*np.cos(phi),
                          np.sin(a)*np.sin(phi)])
            r = radius*n
            if np.linalg.norm(r-p) <= max_distance + 1e-12:
                candidates.append((theta, k, r, n))
    return p, candidates


def search(radius, mu=.6, mu_p=.3, edges=8):
    p, candidates = sphere_candidates(radius)
    feasible = []
    count = 0
    for a, b in itertools.combinations(candidates, 2):
        # Distinct pads: minimum centre separation 4 mm (illustrative).
        if np.linalg.norm(a[2]-b[2]) < .004:
            continue
        count += 1
        points = [a[2], b[2], p]
        normals = [a[3], b[3], [1.,0.,0.]]
        result, W, C = contact_lp(points, normals, [mu,mu,mu_p], edges=edges)
        if result.success:
            residual = np.max(np.abs(W @ result.x))
            if residual > 1e-7:
                raise RuntimeError('Unexpected equilibrium residual')
            feasible.append((float(result.fun), a, b, points, normals))
        elif result.status != 2:
            raise RuntimeError(result.message)
    feasible.sort(key=lambda row: row[0])
    return candidates, count, feasible


def reserves(points, normals, mu_p, edges=8):
    values = []
    for axis in range(6):
        for sign in (-1, 1):
            direction = sign * np.eye(6)[axis]
            result, _, _ = contact_lp(points, normals, [.6,.6,mu_p],
                                      edges=edges, direction=direction)
            if not result.success:
                raise RuntimeError(result.message)
            values.append(max(0., float(result.x[-1])))
    return np.array(values).reshape(6,2)


def monte_carlo(seed=42, n=10000):
    rng = np.random.default_rng(seed)
    # Clipped, not fitted to human data; independent draws.
    mu = np.maximum(0, rng.normal(.6,.1,n))
    theta = np.clip(rng.normal(70,3,n),0,89)
    a = np.deg2rad(theta)
    capacity = np.maximum(0,10*(mu*np.sin(a)-np.cos(a)))
    return capacity


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    report = {'numpy':np.__version__, 'scipy':scipy.__version__}
    rows = []
    for angle in (30,45,60,65,70,75,80):
        capacity, required = planar(.6,angle)
        result = planar_lp(.6,angle)
        assert result.success == (capacity >= 1-1e-10)
        if result.success:
            assert abs(result.fun/2-required) < 1e-8
        rows.append({'angle':angle,'capacity':capacity,
                     'required':required if np.isfinite(required) else None,
                     'lp_feasible':bool(result.success)})
    # Broader regression grid, including zero friction.
    checks = 0
    for mu in (0,.2,.4,.6,1.,1.5):
        for angle in range(5,90,5):
            cap, req = planar(mu,angle)
            result = planar_lp(mu,angle)
            assert result.success == (cap >= 1-1e-10)
            if result.success:
                assert abs(result.fun/2-req) < 1e-7
            checks += 1
    report['planar'] = rows
    report['regression_cases'] = checks
    for radius in (.08,.012):
        candidates, count, feasible = search(radius)
        rec = {'radius_mm':radius*1000,'candidates':len(candidates),
               'pairs':count,'feasible':len(feasible)}
        if feasible:
            cost,a,b,points,normals = feasible[0]
            rec.update({'best_total_preload':cost,'best_angles':[a[0],b[0]],
                        'best_azimuth_indices':[a[1],b[1]],
                        'distances_mm': [
                            float(1000*np.linalg.norm(q-points[-1]))
                            for q in points[:2]],
                        'points_m':np.array(points).tolist(),
                        'normals':np.array(normals).tolist(),
                        'reserves_p0':reserves(points,normals,0.).tolist(),
                        'reserves_p03':reserves(points,normals,.3).tolist(),
                        'reserves_p03_32':reserves(points,normals,.3,32).tolist()})
        report[f'sphere_{radius}'] = rec
    # A frictionless, ideal local undercut with inward support normals.
    beta = np.deg2rad(30)
    points = [[.004,.006,0],[.004,-.006,0],[0,0,0]]
    normals = [[-np.cos(beta),np.sin(beta),0],[-np.cos(beta),-np.sin(beta),0],[1,0,0]]
    result, W, C = contact_lp(points,normals,[0,0,0])
    assert result.success and abs(result.fun-1/np.cos(beta)) < 1e-8
    report['undercut'] = {
        'total_preload': float(result.fun),
        'max_scaled_residual': float(np.max(np.abs(W@result.x)))}
    capacity = monte_carlo()
    successes = int(np.sum(capacity >= 1.))
    p = successes/len(capacity)
    report['monte_carlo'] = {'n':len(capacity),'successes':successes,'fraction':p,
                             'q05_q50_q95':np.quantile(capacity,[.05,.5,.95]).tolist()}
    (out/'results.json').write_text(json.dumps(report,indent=2))
    np.save(out/'capacity.npy', capacity)
    print(json.dumps(report,indent=2))
    return report


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path('results'))
    args = parser.parse_args()
    run(args.out)
