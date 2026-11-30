"""Recover a field within 100 time units of the written flux comparison pitch."""
import argparse
import json
import math
import sys
import tempfile

import numpy as np

sys.dont_write_bytecode = True
from accelerated import GPU
from continue_wave import HERE, atomic_npz
from exterior import exterior
from history import history
from listen import listen
from replay import collide


def record(grid):
    source = HERE / "gpu-runs"
    output = HERE / "opening-runs"
    output.mkdir(exist_ok=True)
    trajectory = history(source,grid)
    crossing = trajectory["mesh_plus_0p0001_crossing"]
    target = 100*math.ceil(crossing["estimate"]/100)
    available = {int(p.stem.split("-")[-1]):p for p in source.glob(f"state-{grid}-*.npz")}
    age = max(t for t in available if t <= target)
    path = output / f"state-{grid}-{target}.npz"
    if not path.exists():
        x,y,dx,dt,_,relax,_,_ = collide.initial_state(collide.glancing_launch("g123-b11.89-" + grid))
        with np.load(available[age]) as d:
            now,old = d["q"],d["old"]
        with tempfile.TemporaryDirectory() as tmp:
            gpu = GPU(tmp,grid,now,old,relax,dx,dt,True)
            for _ in range(age,target,100):
                gpu.step(round(100/dt))
            now,old = gpu.read(np.arange(len(y)),np.arange(len(x)))
        atomic_npz(path,t=target,q=now,old=old,dx=dx,dt=dt)
    listen(grid,target,2,output,640)
    observation = json.loads((output/f"read-{grid}-{target}.json").read_text())
    mode = observation["modes"]["4"]
    finite = observation["angular_flux_at_radii"][3]
    models = [exterior(mode["measured_at_24"],observation["dt"],mode["amplitude_at_24"],finite,dr)
              for dr in (.5,.25)]
    receipt = dict(grid=grid,source_age=age,age=target,estimated_passage=crossing["estimate"],
                   measured_excess=mode["measured_at_24"]-observation["mesh_cutoff"],
                   finite_room_spin_flux_at_40=finite,finite_room_carrier_fraction=mode["carrier_spin_share_at_40"],
                   field=observation,exterior=models)
    (output/f"scored-{grid}.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(grid,"comparison pitch excess",receipt["measured_excess"],"exterior share",
          models[-1]["fraction_of_original_total_spin_flux"],flush=True)


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("grid",choices=("f","h"))
    record(p.parse_args().grid)
