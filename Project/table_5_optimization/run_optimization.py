"""Fresh solid-start SIMP optimization of the symmetric chassis on an n x n mesh.

Usage:  python run_optimization.py 80     (reproduces make_evolution.py: rmin = 3*h = 7.5 mm)
        python run_optimization.py 160    (reproduces the original run_fine.py: rmin = 0.0075 m)

Writes outputs/n<N>/: history.csv (every iteration), density_filtered.csv (final physical
densities, row 0 at y = 0), mask_binary.csv (density > 0.5), run_info.json.
The solver code in ./code is an unmodified copy of the repository modules.
"""
import sys, os, json, time, platform
import numpy as np, scipy
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "code"))
from chassis_setup import SYMMETRIC_SETUP
from topopt import SquareChassis, optimize

n = int(sys.argv[1])
cfg = json.load(open(os.path.join(HERE, "config.json")))
ch = SquareChassis(**dict(SYMMETRIC_SETUP, n=n))
# Filter radius exactly as in the original runs (both are 7.5 mm in physical units).
rmin = None if n == 80 else cfg["rmin_m"]
out = os.path.join(HERE, "outputs", f"n{n}"); os.makedirs(out, exist_ok=True)
t0 = time.time()
res = optimize(ch, volfrac=cfg["volfrac"], p=cfg["penal"], rmin=rmin, move=cfg["move"],
               max_iter=cfg["max_iter"], tol=cfg["tol"], Emin_ratio=cfg["Emin_ratio"],
               verbose=True, start_full=True, shrink=cfg["shrink"], mirror_symmetry=True)
h = res["history"]
np.savetxt(os.path.join(out, "history.csv"), h, delimiter=",", fmt=["%d", "%.10e", "%.10f", "%.10f"],
           header="iteration,weighted_compliance_Nm_before_update,volume_fraction_after_update,max_design_change", comments="")
rho = res["rho"].reshape(n, n)
np.savetxt(os.path.join(out, "density_filtered.csv"), rho, delimiter=",", fmt="%.17g")
np.savetxt(os.path.join(out, "mask_binary.csv"), (rho > cfg["threshold"]).astype(int), delimiter=",", fmt="%d")
info = dict(n=n, element_size_mm=ch.h*1e3, elements=ch.ne, dofs=ch.ndof, fixed_nodes=len(ch.fixed)//3,
            rmin_m=float(res["rmin"]), iterations=int(res["iterations"]), final_change=float(h[-1, 3]),
            final_weighted_compliance_Nm=float(res["C"]), wall_time_s=round(time.time()-t0, 1),
            python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
json.dump(info, open(os.path.join(out, "run_info.json"), "w"), indent=2)
print(json.dumps(info, indent=2))
