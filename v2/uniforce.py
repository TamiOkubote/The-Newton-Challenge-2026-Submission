"""UniForce V2: synthetic / phantom research, not a wearable safety model."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
import scipy
from scipy.optimize import linprog
from baseline import sphere_candidates, tangent_basis, planar, planar_lp, monte_carlo

L = .015
TOL = 1e-7

def solve(points, normals, mus, target=1., cap=5., edges=16, outer=False, load=None, factor=False):
    """LP bound on point-contact equilibrium. Wrench rows scaled by L."""
    if edges < 4 or edges % 4 or target <= 0 or cap <= 0 or min(mus)<0:
        raise ValueError("Use edges divisible by four, nonnegative friction and positive force limits")
    p = np.asarray(points, float)
    load = np.zeros(6) if load is None else np.asarray(load,float)
    if factor and not np.any(load): raise ValueError("Load factor needs a nonzero wrench")
    columns = []
    scale = 1/np.cos(np.pi/edges) if outer else 1.
    angles = np.arange(edges)[:,None]*2*np.pi/edges
    for r,n,mu in zip(p,normals,mus):
        n,t,b = tangent_basis(np.array(n,float))
        f = n + mu*scale*(np.cos(angles)*t+np.sin(angles)*b)
        columns.append(np.c_[f,np.cross(r-p[-1],f)/L])
    W = np.concatenate(columns).T
    C = np.kron(np.eye(3),np.ones((1,edges)))
    Aeq = np.vstack([W,C[2]])
    Aub = C[:2]
    cost = C[0]+C[1]
    rhs = np.r_[-load,target]
    if factor:
        Aeq = np.c_[Aeq,np.r_[load,0]]
        Aub = np.c_[Aub,np.zeros(2)]
        cost = np.r_[np.zeros(3*edges),-1.]
        rhs = np.r_[np.zeros(6),target]
    kwargs = dict(c=cost,A_eq=Aeq,b_eq=rhs,A_ub=Aub,b_ub=[cap,cap],bounds=(0,None))
    r = linprog(**kwargs,method="highs")
    if r.status not in (0,2):
        r = linprog(**kwargs,method="highs-ipm",options={"presolve":False})
    if r.status == 2:
        return dict(status="infeasible")
    if not r.success:
        return dict(status="solver_error",message=r.message)
    residual = float(max(abs(Aeq@r.x-rhs)))
    if residual>TOL or min(r.x)<-TOL or max(Aub@r.x-cap)>TOL:
        return dict(status="solver_error",message="residual or bound violation")
    weights = r.x[:3*edges]
    forces = np.array([W[:3,i*edges:(i+1)*edges]@weights[i*edges:(i+1)*edges] for i in range(3)])
    return dict(status="feasible",total=float((C@weights)[:2].sum()),normal=(C@weights).tolist(),
                forces=forces.tolist(),residual=residual,load_factor=float(r.x[-1]) if factor else None)

def bounded(points,normals,mus,load=None,edges=(8,16,32,64),**kwargs):
    """Refine ambiguity only; outer infeasibility certifies rejection within solver tolerance."""
    for m in edges:
        inner=solve(points,normals,mus,load=load,edges=m,**kwargs)
        if inner["status"]=="feasible":
            return dict(inner,edges=m,bound="inner")
        outer=solve(points,normals,mus,load=load,edges=m,outer=True,**kwargs)
        if "solver_error" in (inner["status"],outer["status"]):
            return dict(status="solver_error",edges=m)
        if outer["status"]=="infeasible":
            return dict(status="infeasible",edges=m,bound="outer")
    return dict(status="unresolved",edges=m)

def directions():
    raw=np.array([v for v in itertools.product([-1.,0.,1.],repeat=3) if any(v)])
    return raw/np.linalg.norm(raw,axis=1)[:,None]

def wrench(mass,com,gravity_direction,acceleration=None,angular_acceleration=None,inertia=None):
    """Effective external wrench in head frame, for prescribed acceleration.
    COM relative to P in metres. Inertia and angular acceleration optional.
    Gyroscopic term not included; no time integration.
    """
    u=np.asarray(gravity_direction,float)
    accel=np.zeros(3) if acceleration is None else np.asarray(acceleration,float)
    if not np.isclose(np.linalg.norm(u),1): raise ValueError("unit gravity direction required")
    f=mass*(9.81*u-accel)
    moment=np.cross(com,f)
    if angular_acceleration is not None: moment-=np.asarray(inertia)@np.asarray(angular_acceleration)
    return np.r_[f,moment/L]

def fit_check(points,normal,distance=.015,span=.024,pad_radius=.002,side_axis=(1,0,0),side_origin=(0,0,0)):
    """Centre distance + conservative circular pad bounding-sphere separation.
    Side plane and P distances enforce selected design region, not anatomical semantics.
    """
    a,b,p=np.asarray(points)
    d=np.array([np.linalg.norm(a-p),np.linalg.norm(b-p),np.linalg.norm(a-b)])
    side=(np.asarray(points)-side_origin)@np.asarray(side_axis)
    if min(side)<-1e-12: return "opposite_side"
    if max(d[:2])>distance+1e-12: return "locality"
    if d[2]>span+1e-12: return "span"
    if min(d)<2*pad_radius-1e-12: return "pad_overlap"
    return "eligible"

def sphere_frame_clearance(path, radius, frame_radius=.001, clearance=.0005):
    """Exact segment-to-centre distance of a swept spherical tube on synthetic sphere.
    Path includes free frame only, excluding intended pad contacts.
    """
    path=np.asarray(path,float); gaps=[]
    for a,b in zip(path[:-1],path[1:]):
        d=b-a
        t=np.clip(-a@d/(d@d),0,1) if d@d else 0.
        gaps.append(np.linalg.norm(a+t*d)-radius-frame_radius)
    if not gaps: raise ValueError("path needs at least two points")
    return {"minimum_gap_m":float(min(gaps)),"clear":bool(min(gaps)>=clearance)}

def mesh_frame_clearance(path, triangles, frame_radius=.001, clearance=.0005):
    """Conservative clearance certificate: enclose each triangle in a sphere
    centred at its centroid, with radius max vertex distance. The frame
    is a union of capsules. If enclosing spheres are disjoint the actual
    mesh is clear; overlap is unresolved, requiring exact collision checks.
    Contact pads must be excluded from the free-frame path."""
    tri=np.asarray(triangles,float); centre=tri.mean(axis=1)
    bounds=np.max(np.linalg.norm(tri-centre[:,None],axis=2),axis=1)
    path=np.asarray(path,float); gaps=[]
    for a,b in zip(path[:-1],path[1:]):
        d=b-a
        u=np.clip((centre-a)@d/(d@d),0,1) if d@d else np.zeros(len(centre))
        gap=np.linalg.norm(centre-(a+u[:,None]*d),axis=1)-bounds-frame_radius
        gaps.append(float(np.min(gap)))
    if not gaps: raise ValueError("path needs at least two points")
    g=min(gaps)
    return dict(lower_gap_m=g,status="clear_certified" if g>=clearance else "unresolved")
 
def mesh_samples(path,scale,axis,origin,p_index):
    """OBJ triangle mesh, face centroids and oriented normals. User must verify winding,
    units and region; no claim that centroid fits full pad or anatomically valid placement.
    """
    vertices=[]; faces=[]
    for line in Path(path).read_text().splitlines():
        v=line.split()
        if not v: continue
        if v[0]=="v": vertices.append([float(x) for x in v[1:4]])
        elif v[0]=="f":
            ids=[int(s.split('/')[0]) for s in v[1:]]
            ids=[i-1 if i>0 else len(vertices)+i for i in ids]
            if any(i<0 or i>=len(vertices) for i in ids): raise ValueError("invalid OBJ index")
            faces.extend((ids[0],ids[j],ids[j+1]) for j in range(1,len(ids)-1))
    tri=np.asarray(vertices)*scale;tri=tri[np.asarray(faces)]
    cent=tri.mean(axis=1);cross=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    area=np.linalg.norm(cross,axis=1)
    if min(area)<=1e-14: raise ValueError("degenerate triangle")
    n=cross/area[:,None]
    p=cent[p_index]
    keep=[i for i,c in enumerate(cent) if i!=p_index and (c-origin)@axis>=0 and np.linalg.norm(c-p)<=.015]
    return p,n[p_index],[(str(i),cent[i],n[i]) for i in keep]

def passive(points,normals,initial_forces,load, mus, kn=500.,kt=250.,target=1.,cap=5., tol=.05):
    """Small displacement, preloaded sticking springs, rigid frame.
    delta f = -K B delta q. q = [translation, L * rotation].
    Reject if lift-off, slip, force cap or P tolerance are violated.
    An initial LP force state is assumed physically installed, not designed here.
    """
    p=np.asarray(points); f0=np.array(initial_forces,float); K=[]; B=[]
    for r,n in zip(p,np.asarray(normals,float)):
        n=n/np.linalg.norm(n); x,y,z=(r-p[-1])/L
        cross=np.array([[0,-z,y],[z,0,-x],[-y,x,0]])
        B.append(np.c_[np.eye(3),-cross])
        K.append(kt*np.eye(3)+(kn-kt)*np.outer(n,n))
    H=sum(b.T@k@b for b,k in zip(B,K))
    q=np.linalg.lstsq(H,load,rcond=None)[0]
    f=np.array([fi-k@b@q for fi,k,b in zip(f0,K,B)])
    normal=np.einsum("ij,ij->i",f,normals)
    tang=np.linalg.norm(f-normal[:,None]*normals,axis=1)
    residual=np.max(abs(H@q-load))
    reasons=[]
    if residual>TOL: reasons.append("unbalanced")
    if min(normal)<=0: reasons.append("contact_loss")
    if np.any(tang>np.array(mus)*normal+TOL): reasons.append("slip")
    if max(normal[:2])>cap: reasons.append("force_cap")
    if abs(normal[2]-target)>tol: reasons.append("P_force_error")
    return dict(pass_sticking=not reasons,reasons=reasons,normal=normal.tolist(),
                displacement_mm=float(np.linalg.norm(q[:3])*1000),rotation_deg=float(np.linalg.norm(q[3:]/L)*180/np.pi),
                residual=float(residual))

def calibrate(path):
    """CSV schema: split, normal_N, breakaway_N, compression_mm, measured_N.
    Only fit on train, evaluate holdout. Input must be phantom data.
    """
    with open(path,newline="") as f: rows=list(csv.DictReader(f))
    arrays={}
    for split in ("train","holdout"):
        a=np.array([[float(r[k]) for k in ("normal_N","breakaway_N","compression_mm","measured_N")] for r in rows if r["split"]==split])
        if a.ndim!=2 or len(a)<2 or not np.all(np.isfinite(a)) or np.min(a)<0: raise ValueError("both splits need >=2 valid nonnegative samples")
        arrays[split]=a
    a=arrays["train"]; b=arrays["holdout"]
    x=a[:,2]/1000
    if a[:,0]@a[:,0]<=0 or x@x<=0:raise ValueError("nonzero training loads and displacements required")
    mu=float(a[:,0]@a[:,1]/(a[:,0]@a[:,0]));k=float(x@a[:,3]/(x@x))
    return dict(mu=mu,k_N_m=k,holdout_friction_rmse_N=float(np.sqrt(np.mean((mu*b[:,0]-b[:,1])**2))),
                holdout_spring_rmse_N=float(np.sqrt(np.mean((k*b[:,2]/1000-b[:,3])**2))),train=len(a),holdout=len(b))

def csvout(path,rows):
    if not rows:return
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with open(path,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)

def run(out, full=False, obj=None, scale=.001, p_face=0, span_mm=24, mu_min=.55,mass_g=20,offset_mm=2.5):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if not (0<=mu_min<=.6 and span_mm>0 and mass_g>0 and offset_mm>=0):raise ValueError("invalid design parameters")
    source="synthetic sphere"
    if obj:
        p,np_,c=mesh_samples(obj,scale,np.array([1.,0,0]),np.zeros(3),p_face)
        source=hashlib.sha256(Path(obj).read_bytes()).hexdigest()
    else:
        p,raw=sphere_candidates(.012)
        c=[(f"{a}:{b}",r,n) for a,b,r,n in raw];np_=np.array([1.,0,0])
    candidates=[]; classifications=[]; mus=[.6,.6,.3]
    for a,b in itertools.combinations(c,2):
        pts=np.array([a[1],b[1],p]);ns=np.array([a[2],b[2],np_]);pid=f"{a[0]}|{b[0]}"
        code=fit_check(pts,np_,span=span_mm/1000)
        row=dict(pair=pid,fit=code,AP_mm=float(np.linalg.norm(pts[0]-p)*1000),BP_mm=float(np.linalg.norm(pts[1]-p)*1000),
                 AB_mm=float(np.linalg.norm(pts[0]-pts[1])*1000),points=pts.tolist(),normals=ns.tolist())
        if code=="eligible":
            r=bounded(pts,ns,mus)
            row.update(nominal=r["status"],edges=r["edges"],preload=r.get("total"),residual=r.get("residual"))
            if r["status"]=="feasible": candidates.append((pid,pts,ns,r))
        classifications.append(row)
    csvout(out/"pairs.csv",classifications)
    loads=[wrench(mass_g/1000,[offset_mm/1000,0,0],u) for u in directions()]
    # Include lower bound and nominal friction in joint scenarios. Acceleration is a separate
    # prescribed 1 m/s^2 head-frame perturbation, aligned opposite gravity.
    scenarios=[(mu,i,acc,wrench(mass_g/1000,[offset_mm/1000,0,0],u,-acc*u))
               for mu in sorted(set([mu_min,.6])) for i,u in enumerate(directions())
               for acc in ([0.,1.] if full else [0.])]
    cases=[];ranking=[];passive_rows=[]
    for pid,pts,ns,base in candidates:
        factors=[];preloads=[];passed=0
        for mu,i,acc,w in scenarios:
            r=bounded(pts,ns,[mu,mu,.3],load=w)
            factor=None
            if r["status"]=="feasible":
                passed+=1;preloads.append(max(r["normal"][:2]))
                fr=solve(pts,ns,[mu,mu,.3],load=w,edges=32,factor=True)
                if fr["status"]=="feasible":factor=fr["load_factor"];factors.append(factor)
            row=dict(pair=pid,mu=mu,pose=i,acceleration_m_s2=acc,wrench=w.tolist(),status=r["status"],edges=r["edges"],
                     support_peak_N=max(r["normal"][:2]) if "normal" in r else None,
                     A_N=r.get("normal",[None]*3)[0],B_N=r.get("normal",[None]*3)[1],
                     P_normal_N=r.get("normal",[None]*3)[2],load_factor=factor,residual=r.get("residual"))
            cases.append(row)
        robust=passed==len(scenarios)
        min_factor=min(factors) if len(factors)==len(scenarios) else None
        ranking.append(dict(pair=pid,passes=passed,scenarios=len(scenarios),robust=robust,
                            min_load_factor=min_factor,worst_peak_N=max(preloads) if preloads else None,nominal_N=base["total"]))
        # Preloaded frame demonstration, separate from LP feasibility. All 26 nominal poses.
        # Choose a preload with added friction slack by solving at reduced friction (.5).
        installed=solve(pts,ns,[.5,.5,.25],edges=32)
        if installed["status"]=="feasible":
            for i,w in enumerate(loads):
                result=passive(pts,ns,installed["forces"],w,[.6,.6,.3])
                passive_rows.append(dict(pair=pid,pose=i,**result))
    ranking.sort(key=lambda r:(not r["robust"],-r["passes"],-(r["min_load_factor"] or 0),r["worst_peak_N"] or 1e9,r["nominal_N"]))
    csvout(out/"scenarios.csv",cases);csvout(out/"ranking.csv",ranking);csvout(out/"passive.csv",passive_rows)
    # Bench fixture clearance example; a free segment through the sphere collides.
    clearance=[sphere_frame_clearance([[.015,-.008,0],[.015,.008,0]],.012),
               sphere_frame_clearance([[.010,-.008,0],[.010,.008,0]],.012)]
    checks=0
    for mu in [0,.2,.4,.6,1,1.5]:
        for th in range(5,90,5):
            cap,req=planar(mu,th);r=planar_lp(mu,th)
            assert r.success==(cap>=1-1e-10)
            if r.success:assert abs(r.fun/2-req)<1e-7
            checks+=1
    mc=monte_carlo()
    summary=dict(source=source,numpy=np.__version__,scipy=scipy.__version__,assumptions=dict(target_N=1,cap_N=5,span_mm=span_mm,
                 mass_g=mass_g,offset_mm=offset_mm,mu_min=mu_min,mu_p=.3,side="+x through origin",full=full),
                 candidate_points=len(c),eligible_pairs=sum(r["fit"]=="eligible" for r in classifications),nominal_feasible=len(candidates),
                 nominal_status_counts={s:sum(r.get("nominal")==s for r in classifications) for s in ("feasible","infeasible","unresolved","solver_error")},
                 scenarios_per_pair=len(scenarios),case_count=len(cases),robust_pairs=sum(r["robust"] for r in ranking),
                 case_status_counts={s:sum(r["status"]==s for r in cases) for s in ("feasible","infeasible","unresolved","solver_error")},
                 top=ranking[:5],passive_trials=len(passive_rows),passive_passes=sum(r["pass_sticking"] for r in passive_rows),
                 analytical_checks=checks,monte_carlo_success=int((mc>=1).sum()),frame_clearance_examples=clearance)
    (out/"summary.json").write_text(json.dumps(summary,indent=2,allow_nan=False))
    return summary

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",default="results");p.add_argument("--full",action="store_true")
    p.add_argument("--obj",type=Path);p.add_argument("--scale",type=float,default=.001);p.add_argument("--p-face",type=int,default=0)
    p.add_argument("--span-mm",type=float,default=24);p.add_argument("--mu-min",type=float,default=.55)
    p.add_argument("--mass-g",type=float,default=20);p.add_argument("--offset-mm",type=float,default=2.5)
    p.add_argument("--calibration",type=Path)
    a=p.parse_args()
    if a.calibration:
        print(json.dumps(calibrate(a.calibration),indent=2))
    else:
        print(json.dumps(run(a.out,a.full,a.obj,a.scale,a.p_face,a.span_mm,a.mu_min,a.mass_g,a.offset_mm),indent=2))
