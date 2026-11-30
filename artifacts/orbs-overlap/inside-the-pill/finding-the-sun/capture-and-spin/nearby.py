"""Evolve exactly the five finite-time launches in the committed specification."""
import ctypes
import argparse
from dataclasses import asdict, replace
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(HERE.parent))
from accelerated import GPU
from continue_wave import atomic_npz
from replay import collide, kernels, record

SPEC = json.loads((HERE / "launches.json").read_text())
OUT = HERE / "batch"
COLUMNS = ("t Ebox Jbox cx cy E16 J16 Eoutside24 Emoving Jmoving "
           "Qreal Qimag inertia R80 PxMoving PyMoving").split()
THETA = 2*np.pi*np.arange(128)/128
RADII = np.array([0., 2., 3.])


def observer(folder, gpu, dx, dt):
    library = Path(folder) / "batch_observe.dylib"
    subprocess.run(["cc", "-O3", "-std=c11", "-dynamiclib", str(HERE/"batch_observe.c"),
                    "-o", str(library)], check=True)
    routine = ctypes.CDLL(str(library)).observe
    double = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    single = np.ctypeslib.ndpointer(dtype=np.float32, flags="C_CONTIGUOUS")
    routine.argtypes = [ctypes.POINTER(ctypes.c_float), single, ctypes.c_int, ctypes.c_int,
                        ctypes.c_double, ctypes.c_double, double, double, double, double]
    routine.restype = None
    scratch = [np.empty((gpu.ny, gpu.nx)) for _ in range(3)]

    def read():
        out = np.empty(15)
        routine(gpu.lib.wave_buffer(), gpu.beta, gpu.nx, gpu.ny, dx, dt, *scratch, out)
        return out
    return read


def rings(patch, x0, y0, dx, center):
    col = (center[0]+RADII[:, None]*np.cos(THETA)-x0)/dx
    row = (center[1]+RADII[:, None]*np.sin(THETA)-y0)/dx
    ix, iy = np.floor(col).astype(int), np.floor(row).astype(int)
    if ix.min()<1 or iy.min()<1 or ix.max()+2>=patch.shape[1] or iy.max()+2>=patch.shape[0]:
        raise ArithmeticError("Phase ring outside the saved interpolation footprint")
    wx, _ = record.weights(col-ix)
    wy, _ = record.weights(row-iy)
    knots = np.arange(-1,3)
    vals = patch[iy[:,:,None,None]+knots[None,None,:,None],
                 ix[:,:,None,None]+knots[None,None,None,:]]
    return np.einsum("abij,abi,abj->ab", vals, wy, wx)


def run(case):
    dest = OUT / (case["id"]+".npz")
    if dest.exists():
        with np.load(dest) as previous:
            assert previous["rows"][-1,0]==SPEC["stop"] and len(previous["phase_t"])==1282
        return
    baseline_path = HERE.parents[4] / SPEC["baseline_source"]
    if not baseline_path.is_file():
        baseline_path = HERE / "baseline-config.npz"
    with np.load(baseline_path) as saved:
        for key, expected in SPEC["baseline"].items():
            assert saved[key].item()==expected, (key, saved[key], expected)
        assert float(saved["dx"])==SPEC["baseline_dx"] and float(saved["dt"])==SPEC["baseline_dt"]
    cfg = replace(collide.glancing_launch("g123-b11.89-h"), stop=SPEC["stop"],
                  **{key: case[key] for key in ("speed","offset","phase")})
    for key, val in SPEC["baseline"].items():
        if key not in ("speed","offset","phase"):
            assert getattr(cfg,key)==val
    x,y,dx,dt,beta,relax,q,old = collide.initial_state(cfg)
    launch = np.array(collide.measure(q,old,beta,x,y,dx,dt,round(collide.BLOCK/dx))[0])
    starts = SPEC["phase_windows"]
    fine = sorted({i*.5 for a,b in starts for i in range(2*a,2*b+1)})
    fine_times = set(fine)
    times = sorted(fine_times | set(range(0,cfg.stop+1,SPEC["diagnostic_cadence"])))
    with tempfile.TemporaryDirectory() as folder:
        gpu = GPU(folder, cfg.grid, q,old,relax,dx,dt,False)
        sample = observer(folder,gpu,dx,dt)
        rows, pending, phase_t, waves = [], [], [], []
        _, forward = kernels(folder)
        check_error = None
        last = 0
        ix_all, iy_all = np.arange(len(x)), np.arange(len(y))
        for t in times:
            if last==0 and t>0:
                gpu.step(120)
                forward(q,old,relax,len(x),len(y),120,dt,dx,2)
                a,b = gpu.read(iy_all,ix_all)
                check_error = max(np.max(abs(native[1:-1,1:-1]-metal[1:-1,1:-1]))
                                  for native,metal in ((q,a),(old,b)))
                if check_error>2e-5:
                    raise ArithmeticError(f"Native step comparison {check_error}")
                last = 120*dt
                del a,b
            if t>last:
                gpu.step(round((t-last)/dt))
            last=t
            if t%SPEC["diagnostic_cadence"]==0:
                row = np.r_[t,sample()]
                if not np.all(np.isfinite(row)):
                    raise ArithmeticError("Nonfinite field diagnostic")
                if t==0:
                    np.testing.assert_allclose(row[[1,2]],launch[[0,5]],rtol=1e-8)
                if pending:
                    prev = rows[-1]
                    for stamp, patch, x0,y0 in pending:
                        weight = (stamp-prev[0])/(t-prev[0])
                        center = (1-weight)*prev[3:5]+weight*row[3:5]
                        phase_t.append(stamp)
                        waves.append(rings(patch,x0,y0,dx,center))
                    pending.clear()
                rows.append(row)
                if t%1000==0:
                    print(case["id"], int(t), "fixed E16 / initial E", row[5]/launch[0],flush=True)
            if t in fine_times:
                center = rows[-1][3:5]
                ix = np.flatnonzero(abs(x-center[0])<6)
                iy = np.flatnonzero(abs(y-center[1])<6)
                parts = gpu.parts(iy[:,None],ix[None,:])
                patch = parts[:,:,0]+parts[:,:,2]
                if t==rows[-1][0]:
                    phase_t.append(t)
                    waves.append(rings(patch,x[ix[0]],y[iy[0]],dx,center))
                else:
                    pending.append((t,patch,x[ix[0]],y[iy[0]]))
        assert not pending and phase_t==fine
        endpoint, previous = gpu.read(iy_all,ix_all)
        atomic_npz(OUT / ("state-"+case["id"]+".npz"), t=cfg.stop, q=endpoint,
                   old=previous, dx=dx, dt=dt, config=json.dumps(asdict(cfg)))
        atomic_npz(dest, rows=np.array(rows), columns=COLUMNS, launch=launch,
                   phase_t=phase_t, radii=RADII, theta=THETA, field=np.array(waves,dtype="f"),
                   native_120_step_max_error=check_error, dx=dx, dt=dt, config=json.dumps(asdict(cfg)))


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path,default=OUT,help="Write or resume the five runs in this directory")
    OUT=cli.parse_args().out
    OUT.mkdir(parents=True,exist_ok=True)
    assert len(SPEC["cases"])==5 and SPEC["stop"]==5000
    for entry in SPEC["cases"]:
        run(entry)
