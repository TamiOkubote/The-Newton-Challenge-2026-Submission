"""Compact ideal undercut: synthetic contact normals, no CAD or anatomical proof."""
import json
from pathlib import Path
import numpy as np
from uniforce import fit_check,solve,bounded,wrench,directions
p=np.array([[.004,.006,0],[.004,-.006,0],[0,0,0]])
b=np.pi/6
n=np.array([[-np.cos(b),np.sin(b),0],[-np.cos(b),-np.sin(b),0],[1,0,0]])
out=dict(points_m=p.tolist(),normals=n.tolist(),fit=fit_check(p,n[-1],span=.015),tests=[])
for mu in [0,.3,.55,.6]:
    r=solve(p,n,[mu,mu,.3],edges=32)
    cases=[bounded(p,n,[mu,mu,.3],load=wrench(.02,[.0025,0,0],u,-a*u)) for u in directions() for a in [0,1]]
    out["tests"].append(dict(mu=mu,preload_N=r.get("total"),cases=len(cases),
                  **{s:sum(r['status']==s for r in cases) for s in ['feasible','infeasible','unresolved','solver_error']}))
Path("undercut_results.json").write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
