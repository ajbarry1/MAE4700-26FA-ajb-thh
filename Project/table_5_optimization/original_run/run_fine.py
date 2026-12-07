import sys, time, numpy as np
sys.path.insert(0, "/home/claude/partner_check")
from chassis_setup import SYMMETRIC_SETUP
from topopt import SquareChassis, optimize
n = int(sys.argv[1])
ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
print(f"n={n}, h={ch.h*1e3:.3f} mm, elements={ch.ne}, dofs={ch.ndof}, fixed nodes={len(ch.fixed)//3}, passive frac={ch.passive.mean():.4f}, center elems={ch.center_elems.size}", flush=True)
t=time.time()
res = optimize(ch, volfrac=0.3, rmin=0.0075, start_full=True, shrink=0.02, max_iter=1000, verbose=True, mirror_symmetry=True)
h=res["history"]
print(f"done in {time.time()-t:.0f}s, iterations {res['iterations']}, final change {h[-1,3]:.4f}, C={res['C']:.6e}", flush=True)
np.savetxt(f"/home/claude/meshstudy/density_n{n}.csv", res["rho"].reshape(n,n), delimiter=",")
