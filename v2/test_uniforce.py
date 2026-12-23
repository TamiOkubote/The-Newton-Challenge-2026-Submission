import unittest
import tempfile
from pathlib import Path
import numpy as np
from uniforce import solve,bounded,directions,wrench,fit_check,sphere_frame_clearance,mesh_frame_clearance,mesh_samples,passive,calibrate

class Mechanics(unittest.TestCase):
    def setUp(self):
        self.p=np.array([[.004,.006,0],[.004,-.006,0],[0,0,0]])
        a=np.pi/6
        self.n=np.array([[-np.cos(a),np.sin(a),0],[-np.cos(a),-np.sin(a),0],[1,0,0]])
    def test_undercut(self):
        r=solve(self.p,self.n,[0,0,0]);self.assertEqual(r['status'],'feasible')
        self.assertAlmostEqual(r['total'],1/np.cos(np.pi/6))
    def test_no_go(self):
        self.assertEqual(bounded(self.p,np.tile([1,0,0],(3,1)),[0,0,0])['status'],'infeasible')
    def test_directions(self):
        u=directions();self.assertEqual(len(u),26);np.testing.assert_allclose(np.linalg.norm(u,axis=1),1)
    def test_gravity_torque(self):
        w=wrench(.02,[.01,0,0],[0,1,0]);self.assertAlmostEqual(w[1],.1962);self.assertAlmostEqual(w[5]*.015,.001962)
    def test_span(self):
        self.assertEqual(fit_check(self.p,self.n[-1],span=.010),'span')
    def test_side(self):
        p=self.p.copy();p[0,0]=-.001;self.assertEqual(fit_check(p,self.n[-1]),'opposite_side')
    def test_sphere_collision(self):
        self.assertFalse(sphere_frame_clearance([[.01,-.01,0],[.01,.01,0]],.012)['clear'])
        self.assertTrue(sphere_frame_clearance([[.015,-.01,0],[.015,.01,0]],.012)['clear'])
    def test_mesh_clearance(self):
        tri=[[[0,0,0],[0,.001,0],[0,0,.001]]]
        self.assertEqual(mesh_frame_clearance([[.01,0,0],[.01,.001,0]],tri)['status'],'clear_certified')
        self.assertEqual(mesh_frame_clearance([[0,0,0],[0,.001,0]],tri)['status'],'unresolved')
    def test_obj(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'mesh.obj';f.write_text('v 1 0 0\nv 1 1 0\nv 1 0 1\nv 1 2 0\nf 1 2 3\nf 2 4 3\n')
            p,n,c=mesh_samples(f,.001,np.array([1,0,0]),np.zeros(3),0)
            np.testing.assert_allclose(n,[1,0,0]);self.assertEqual(len(c),1)
    def test_passive_zero_load(self):
        r=solve(self.p,self.n,[0,0,0]);s=passive(self.p,self.n,r['forces'],np.zeros(6),[.5,.5,.3])
        self.assertTrue(s['pass_sticking']);self.assertAlmostEqual(s['normal'][2],1.)
    def test_calibration(self):
        with tempfile.TemporaryDirectory() as tmp:
            f=Path(tmp)/'test.csv';f.write_text('split,normal_N,breakaway_N,compression_mm,measured_N\ntrain,1,.5,2,1\ntrain,2,1,4,2\nholdout,3,1.5,6,3\nholdout,4,2,8,4\n')
            r=calibrate(f);self.assertAlmostEqual(r['mu'],.5);self.assertAlmostEqual(r['k_N_m'],500);self.assertAlmostEqual(r['holdout_spring_rmse_N'],0)
if __name__=='__main__':unittest.main()
