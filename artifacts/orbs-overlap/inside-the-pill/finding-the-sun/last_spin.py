"""Watch for the first low-spin remnant after the four-million continuation."""
import json
import subprocess
import sys

import numpy as np

sys.dont_write_bytecode=True
from continue_wave import HERE


def finish():
    root=HERE/"gpu-runs"
    age=max(int(p.stem.split("-")[-1]) for p in root.glob("state-f-*.npz"))
    if age<4000000:raise ValueError("The four-million continuation is still in progress")
    cap=6000000
    while True:
        means=[]
        for end in (age-2000,age):
            with np.load(root/f"track-f-{end}.npz") as data:
                row=data["rows"]
                means.append(abs(row[:,2].mean()/data["launch"][5]))
        reached=max(means)<.01
        if reached or age>=cap:break
        subprocess.run([sys.executable,"-u",str(HERE/"accelerated.py"),"f",str(age),str(age+40000)],check=True)
        age+=40000
    out=dict(grid="f",final_age=age,cap=cap,two_latest_spin_shares=means,
             below_one_percent_both_intervals=bool(reached))
    (root/"final-horizon.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print(out,flush=True)


if __name__=="__main__":
    finish()
